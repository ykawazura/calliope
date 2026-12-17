#!/usr/bin/env python3
"""Stage 2a OT2D timing calibration; run on TSUBAME with one BLAS thread.

    python -I analyze_ot2d_calib.py [--runs DIR] [--out FILE]

Defaults: runs/ot2d/calib4, RUNS/summary_calib.json. These are performance
gates, not accuracy criteria for the physical OT evolution. A pair is used
only when both 10/110-step runs pass the input, initial-state, output and
timer gates. Its incremental solve time is (T110-T10)/100. SRMHD's timer
reports min/max over ranks; the second column is the rank maximum, not a
proc0 measurement. The aggregation is verified from its printed header.

Future costs use 4 ranks, t_parent=6 and the candidate fixed dt from the
plan. For unmeasured epsilon, the envelope of the two measured epsilons is
used, explicitly as an estimate near the initial state. It is not a bound
on a later shock calculation. Initialization, output, scheduler overhead
and billing points are not estimated here.
"""
import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_a6_v2 as C       # noqa: E402
import gen_ic as G             # noqa: E402
import gen_ot2d as O           # noqa: E402
import gen_v2 as GV            # noqa: E402
import srmhd_case as SC        # noqa: E402
import srmhd_reg as R          # noqa: E402
import srmhd_rhs3d as S3       # noqa: E402
import stop_v2 as V            # noqa: E402

RUNS = HERE.parent / 'runs' / 'ot2d' / 'calib4'
TABLES = {'conservation.dat': 27, 'cfl.dat': 7, 'reg.dat': 6, 'budget.dat': 22}
TOL_REL, TOL_T_DT = 1e-12, 1e-9
FUTURE_EPS = (0.05, 0.1, 0.2, 1/math.sqrt(5))
RANK_HEADER = 'timers [s] (min, max over ranks; % of max step)'
RE_PROC0 = re.compile(r'^\s+step \(solve\)\s+(\S+)\s+\S+\s*%', re.M)


def close(a, b, rtol=TOL_REL):
    return math.isfinite(float(a)) and math.isfinite(float(b)) and abs(float(a) - float(b)) <= rtol*max(abs(float(b)), 1e-300)


def same_value(a, b):
    if isinstance(b, dict):
        return isinstance(a, dict) and all(k in a and same_value(a[k], v) for k, v in b.items())
    if isinstance(b, (list, tuple)):
        return isinstance(a, (list, tuple)) and len(a) == len(b) and all(same_value(x, y) for x, y in zip(a, b))
    if isinstance(b, bool) or isinstance(b, str):
        return type(a) is type(b) and a == b
    if isinstance(b, (int, float)):
        return not isinstance(a, bool) and isinstance(a, (int, float)) and close(a, b)
    return a == b


def read_json(path):
    return json.loads(Path(path).read_text())


def input_check(run, cj):
    """Canonical scalar metadata, full namelist values, ranks, executable and input hashes."""
    notes, rec = [], {}
    try:
        expected = O.expected_case(cj['N'], cj['eps'], cj['branch'], cj['nstep'])
        for key, val in expected.items():
            if key not in cj or not same_value(cj[key], val):
                notes.append('metadata differs from generated specification: ' + key)
        if run.name != expected['case']:
            notes.append('metadata case does not match its directory')
        if cj['N'] not in O.GRIDS or not any(close(cj['eps'], e) for e in O.EPS):
            notes.append('metadata is outside the calibration matrix')
        if cj.get('gates', {}).get('pass_') is not True or cj.get('gates', {}).get('fails'):
            notes.append('recorded generation gate did not pass')
        text = (run / 'calliope.in').read_text()
        run_text = (run / 'calliope_run.in').read_text()
        nml = SC.make_nml(**O.input_parameters(cj['N'], cj['eps'], cj['nstep']))
        nml['reg_parameters'] = dict(reg_on=True, reg_C2=O.REG_C2, cfl_reg=O.CFL_REG)
        for group, entries in nml.items():
            for key, val in entries.items():
                got = GV.get_value(text, group, key)
                want = val.strip("'") if isinstance(val, str) else val
                if isinstance(got, str):
                    got = got.strip("'")
                if not same_value(got, want):
                    notes.append('input value differs: %s:%s' % (group, key))
                if (group, key) != ('terminate', 'max_wall_time'):
                    actual = GV.get_value(run_text, group, key)
                    actual = actual.strip("'") if isinstance(actual, str) else actual
                    if not same_value(actual, want):
                        notes.append('executed input value differs: %s:%s' % (group, key))
        if int((run / 'nproc').read_text()) != O.NPROC:
            notes.append('nproc differs from the calibration rank count')
        if (run / 'exe').read_text().strip() != O.EXE:
            notes.append('executable is not v2e')
        rec['input_md5'] = O.md5(run / 'calliope.in')
        rec['ic_md5'] = O.hashes(run / 'ic')
        names = {name + '.dat' for name in G.NAMES} | {'time.dat'}
        if set(rec['ic_md5']) != names:
            notes.append('IC file set differs from restart format')
        if rec['input_md5'] != cj.get('calliope_in_md5'):
            notes.append('calliope.in hash changed')
        if rec['ic_md5'] != cj.get('ic_md5'):
            notes.append('IC hash changed')
    except (OSError, ValueError, TypeError, KeyError, AssertionError) as err:
        notes.append('input cannot be verified: ' + str(err)[:240])
    return dict(pass_=not notes, notes=notes, **rec)


def initial_check(run, cj):
    """Re-read the actual IC and recheck recovery, geometry and sensor branch."""
    try:
        g = G.Grid(*cj['grid'])
        m = R.RegMap(g, cj['theta'], S3.hyper(cj['c_h']), **R.parse_cand('RJD'))
        lk, sk, bk, tt = G.read_restart(str(run / 'ic'), g)
        state = O.inspect_state(g, m, m.state(lk, sk, bk), O.primitive_fields(g, cj['eps'], cj['branch']), cj['branch'])
        notes = list(state['fails'])
        if tt != 0:
            notes.append('IC time is not zero')
        for key in ('initial_sensor', 'expected', 'actual', 'primitive_errors'):
            if key not in state or key not in cj or not same_value(cj[key], state[key]):
                notes.append('initial diagnostics differ: ' + key)
        return dict(pass_=not notes, notes=notes, diagnostics=state)
    except (OSError, ValueError, TypeError, KeyError, AssertionError, S3.MapError) as err:
        return dict(pass_=False, notes=['IC cannot be checked: ' + str(err)[:240]])


def table_checks(run, cj):
    notes, tables, rec = [], {}, {}
    if C.AV.chunked(run):
        notes.append('calibration run was continued in chunks')
    for name, cols in TABLES.items():
        try:
            a, dropped = C.table(run, name)
        except (OSError, ValueError, IndexError) as err:
            a, dropped = None, 0
            notes.append(name + ': cannot read: ' + str(err)[:150])
        nrow = cj['nstep'] + (name == 'conservation.dat')
        rec[name] = dict(rows=None if a is None else len(a), columns=None if a is None else a.shape[1],
                         expected_rows=nrow, expected_columns=cols, dropped_rows=dropped)
        if a is None or a.shape != (nrow, cols):
            notes.append(name + ': missing or wrong row/column count')
            continue
        if dropped:
            notes.append(name + ': repeated time rows were dropped')
        if not np.isfinite(a).all():
            notes.append(name + ': nonfinite entry')
            continue
        t_error = float(np.max(np.abs(a[:, 0] - np.arange(nrow)*cj['dt']))/cj['dt'])
        rec[name]['time_error_dt'] = t_error
        if t_error > TOL_T_DT:
            notes.append(name + ': time differs from the fixed step sequence')
        if not np.all(np.abs(a[:, 1] - cj['dt']) <= TOL_REL*cj['dt']):
            notes.append(name + ': dt changed')
        tables[name] = a
    cfl, reg = tables.get('cfl.dat'), tables.get('reg.dat')
    if cfl is not None:
        if not np.all(np.abs(cfl[:, 2] - cj['dt_adv']) <= TOL_REL*cj['dt_adv']):
            notes.append('cfl.dat: two-active-direction dt_adv differs')
        rec['dt_adv_range'] = [float(cfl[:, 2].min()), float(cfl[:, 2].max())]
    if reg is not None:
        if not np.all(np.abs(reg[:, 2] - cj['dt_reg']) <= TOL_REL*cj['dt_reg']):
            notes.append('reg.dat: dt_reg differs')
        ratio = reg[:, 3]
        expected_branch = np.all(ratio == 0) if cj['branch'] == 'quiet' else np.all(ratio > 0)
        if not expected_branch:
            notes.append('reg.dat: not all rows follow the ' + cj['branch'] + ' branch')
        if not (np.all(ratio >= 0) and np.all(ratio <= 1 + TOL_REL)
                and np.all(reg[:, 4] >= 0) and np.all(reg[:, 4] <= 1)):
            notes.append('reg.dat: viscosity ratio or fraction outside its range')
        rec.update(nu_ratio_range=[float(ratio.min()), float(ratio.max())],
                   frac_range=[float(reg[:, 4].min()), float(reg[:, 4].max())])
    return dict(pass_=not notes, notes=notes, checks=rec)


def timer_check(run, nstep):
    """Verify the aggregation header; never call an unlabelled column rank-max."""
    notes = []
    try:
        s = (run / 'calliope.out.std').read_text(errors='replace')
        matches, steps = list(C.RE_SOLVE.finditer(s)), list(C.RE_STEPS.finditer(s))
        if RANK_HEADER in s and len(matches) == 1:
            lo, total = (float(x.replace('D', 'E').replace('d', 'e')) for x in matches[0].groups())
            aggregation = 'rank_max'
            if not (math.isfinite(lo) and 0 <= lo <= total):
                notes.append('timer minimum is not finite or exceeds maximum')
        elif 'timers [s] (proc0)' in s:
            found = list(RE_PROC0.finditer(s))
            if len(found) != 1:
                raise ValueError('no unique proc0 solve timer')
            lo, total, aggregation = None, float(found[0].group(1)), 'proc0'
        else:
            raise ValueError('no unique timer with a verified rank-max or proc0 header')
        if not math.isfinite(total) or total <= 0:
            notes.append('solve timer is not finite and positive')
        if len(steps) != 1 or int(steps[0].group(1)) != nstep:
            notes.append('timer advanced-step count differs from nstep')
        return dict(pass_=not notes, notes=notes, solve_seconds=total, minimum_seconds=lo,
                    aggregation=aggregation, advanced_steps=int(steps[0].group(1)) if len(steps) == 1 else None)
    except (OSError, ValueError) as err:
        return dict(pass_=False, notes=['timer cannot be verified: ' + str(err)[:240]])


def check_run(run, cj=None):
    run = Path(run)
    try:
        cj = read_json(run / 'case.json') if cj is None else cj
    except (OSError, ValueError) as err:
        return dict(case=run.name, pass_=False, notes=['metadata missing or invalid: ' + str(err)[:200]])
    inp = input_check(run, cj)
    rec = dict(case=run.name, N=cj.get('N'), eps=cj.get('eps'), branch=cj.get('branch'), nstep=cj.get('nstep'),
               dt=cj.get('dt'), exit=C.AV.exit_of(run), input=inp)
    notes = list(inp['notes'])
    if rec['exit'] != 'exit 0':
        notes.append('run did not complete: ' + (rec['exit'] or 'missing exit_status'))
    if inp['pass_']:
        rec['initial'] = initial_check(run, cj)
        rec['tables'] = table_checks(run, cj)
        rec['timer'] = timer_check(run, cj['nstep'])
        for key in ('initial', 'tables', 'timer'):
            notes.extend(rec[key]['notes'])
    else:
        rec['initial'] = rec['tables'] = rec['timer'] = dict(pass_=False, notes=['input gate did not pass'])
    rec.update(pass_=not notes, notes=notes)
    return rec


def check_pair(short, long, root):
    notes = []
    for label, record in (('short', short), ('long', long)):
        if not record.get('pass_'):
            notes.append(label + ' run failed its gate')
    for key in ('N', 'eps', 'branch', 'dt'):
        if not same_value(short.get(key), long.get(key)):
            notes.append('pair metadata differs: ' + key)
    if short.get('nstep') != 10 or long.get('nstep') != 110:
        notes.append('pair is not 10 and 110 steps')
    hs, hl = short.get('input', {}).get('ic_md5'), long.get('input', {}).get('ic_md5')
    if not hs or hs != hl:
        notes.append('short/long IC hashes differ')
    try:
        keys = GV.changed_keys((root / short['case'] / 'calliope.in').read_text(),
                               (root / long['case'] / 'calliope.in').read_text())
        if keys - {('!', ''), ('time_parameters', 'nstep')} or ('time_parameters', 'nstep') not in keys:
            notes.append('short/long inputs differ beyond nstep and comment')
    except (OSError, AssertionError) as err:
        notes.append('pair input comparison failed: ' + str(err)[:180])
    ta, tb = short.get('timer', {}), long.get('timer', {})
    if ta.get('aggregation') != tb.get('aggregation'):
        notes.append('short/long timer aggregation differs')
    if ta.get('aggregation') != 'rank_max' or tb.get('aggregation') != 'rank_max':
        notes.append('rank-maximum solve times are required for calibration')
    a, b = ta.get('solve_seconds'), tb.get('solve_seconds')
    sec = (b - a)/100 if a is not None and b is not None else None
    if sec is None or not math.isfinite(sec) or sec <= 0:
        notes.append('incremental solve time is not positive and finite')
    valid = not notes
    N = short.get('N')
    return dict(N=N, eps=short.get('eps'), branch=short.get('branch'), cases=[short['case'], long['case']],
                pass_=valid, classification='calibrated' if valid else 'record_only', notes=notes,
                aggregation=ta.get('aggregation'), short_solve_seconds=a, long_solve_seconds=b,
                seconds_per_step=sec, core_h_per_gridpoint_step=O.NPROC*sec/(3600*2*N*N)
                if sec is not None and N else None,
                usable_for_cost=valid)


def future_costs(pairs):
    """12 proposed physical runs; only valid matching paths enter their cost envelope."""
    rows = []
    for N in O.GRIDS:
        adv = math.pi/(2*N)
        for eps in FUTURE_EPS:
            m = math.ceil(0.25/(eps*0.5*adv))
            nstep, dt = 24*m, 0.25/(eps*m)
            branches, missing = {}, []
            sampled = any(close(eps, e) for e in O.EPS)
            wanted = [eps] if sampled else list(O.EPS)
            for branch in O.BRANCHES:
                selected = [p for e in wanted for p in pairs if p['usable_for_cost'] and p['N'] == N
                            and p['branch'] == branch and close(p['eps'], e)]
                if len(selected) != len(wanted):
                    missing.append(branch)
                    continue
                times = [p['seconds_per_step'] for p in selected]
                branches[branch] = dict(seconds_per_step=[min(times), max(times)],
                                        core_h=[O.NPROC*nstep*min(times)/3600, O.NPROC*nstep*max(times)/3600],
                                        measured_eps=[p['eps'] for p in selected],
                                        epsilon_estimate='measured epsilon' if sampled else 'measured endpoint envelope')
            row = dict(N=N, eps=eps, ranks=O.NPROC, m=m, nstep=nstep, dt=dt, t_parent=6.,
                       dt_adv=adv, dt_reg=O.CFL_REG/(O.REG_C2*(2*math.pi/N)*2*(N/2 - 1)**2),
                       paths=branches, missing_paths=missing, complete=not missing,
                       interpretation='initial-state solve-only estimate, not a later-time cost bound')
            if not missing:
                values = [x for b in branches.values() for x in b['core_h']]
                row['core_h_range'] = [min(values), max(values)]
            rows.append(row)
    complete = all(r['complete'] for r in rows)
    total = [sum(r['core_h_range'][i] for r in rows) for i in (0, 1)] if complete else None
    return dict(runs=rows, complete=complete, total_core_h_range=total, points=None,
                omitted='initialization, output, scheduler overhead, h_rt and billing points')


def analyze(root):
    root = Path(root)
    specs = [(N, eps, b, n) for N in sorted(O.GRIDS, reverse=True) for eps in O.EPS
             for b in O.BRANCHES for n in O.NSTEPS]
    names = [O.case_name(*x) for x in specs]
    notes = []
    actual = sorted(p.parent.name for p in root.glob('*/case.json'))
    if set(actual) != set(names):
        notes.append('case matrix is incomplete or has extra cases')
    try:
        lines = (root / 'cases_calib.txt').read_text().splitlines()
        if [(O.ROOT / p).resolve() for p in lines] != [(root / name).resolve() for name in names]:
            notes.append('case list does not match the prescribed sequential order')
    except OSError:
        notes.append('case list is missing')
    cases = [check_run(root / name) for name in names]
    pairs = [check_pair(cases[i], cases[i + 1], root) for i in range(0, len(cases), 2)]
    # A malformed matrix/list invalidates using the batch as the planned calibration.
    if notes:
        for p in pairs:
            p.update(pass_=False, usable_for_cost=False, classification='record_only')
            p['notes'].extend(notes)
    cost = future_costs(pairs)
    return dict(schema='ot2d-calibration-v1', performance_only=True,
                pass_=not notes and all(p['pass_'] for p in pairs), notes=notes,
                cases=cases, pairs=pairs, future_cost=cost,
                timer_interpretation='difference of independently measured solve totals; aggregation recorded per pair')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--runs', type=Path, default=RUNS)
    ap.add_argument('--out', type=Path)
    a = ap.parse_args(argv)
    summary = analyze(a.runs)
    out = a.out or a.runs / 'summary_calib.json'
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(V.jf(summary), ensure_ascii=False, indent=1) + '\n')
    print('%d/%d timing pairs calibrated' % (sum(p['pass_'] for p in summary['pairs']), len(summary['pairs'])))
    for p in summary['pairs']:
        print(p['cases'][0], p['classification'], p['seconds_per_step'], '; '.join(p['notes']))
    print('future solve-only core-h range:', summary['future_cost']['total_core_h_range'])
    return 0 if summary['pass_'] else 1


if __name__ == '__main__':
    sys.exit(main())
