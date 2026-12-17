#!/usr/bin/env python3
"""Verify the four parent-MHD OT timing cases, then estimate parent solve cost.

    python -I analyze_ot2d_parent_calib.py [--runs DIR] [--out FILE]

Run on TSUBAME with one BLAS thread. These checks verify the performance
probe, not physical accuracy or convergence of OT. Only pairs whose full
input, IC, output and rank-maximum timer checks pass enter the cost. The
new summary reports parent costs alone; it does not add the SR calibration.

Source definitions: MHD_COMP_ISOTH/advance.F90:558-584 (table columns),
855-880 (CFL in active x,y only and huge dt_visc when explicit rates vanish),
903-920 (CFL/cons output), 1091-1093 (energies, including ln rho-1), and
1592-1600 (budget). Hyperdissipation remains active: budget columns 16-18
must NOT be required to vanish. The common proc0 Advance steps timer is
never used. Only the dedicated MHD_COMP_ISOTH rank-min/max seconds block
and its second step(solve) column are accepted.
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
import gen_ot2d_parent_calib as Q # noqa: E402
import stop_v2 as V              # noqa: E402

TABLES = {'conservation.dat': 20, 'cfl.dat': 17, 'budget.dat': 30}
RANK_HEADER = 'MHD_COMP_ISOTH timers [s] (min, max over ranks; % of max step)'
RE_SOLVE = re.compile(r'^\s*step \(solve\)\s+(\S+)\s+(\S+)\s+(\S+)\s*%\s*$', re.M)
RE_STEPS = re.compile(r'^\s*# of steps advanced\s+(\d+)\s*$', re.M)
TOL_REL, TOL_ABS, TOL_TIME_DT = 1e-12, 1e-14, 1e-9
FUTURE_STEPS = {128: 3669, 256: 7335}


def same(a, b):
    """Full structural equality, with tolerance only for finite numeric values."""
    if isinstance(b, dict):
        return isinstance(a, dict) and set(a) == set(b) and all(same(a[k], b[k]) for k in b)
    if isinstance(b, (list, tuple)):
        return isinstance(a, (list, tuple)) and len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if isinstance(b, (bool, str)) or b is None:
        return type(a) is type(b) and a == b
    if isinstance(b, (int, float)):
        return isinstance(a, (int, float)) and not isinstance(a, bool) and math.isfinite(a) and math.isfinite(b) \
            and abs(a-b) <= TOL_REL*abs(b)
    return a == b


def nml_value(text):
    s = text.strip().rstrip(',').strip()
    if len(s) >= 2 and s[0] in "'\"" and s[-1] == s[0]:
        return s[1:-1]
    if s.lower() in ('t', '.true.', 'f', '.false.'):
        return s.lower() in ('t', '.true.')
    try:
        return float(s.replace('D', 'E').replace('d', 'e')) if any(c in s.lower() for c in '.de') else int(s)
    except ValueError:
        raise ValueError('unsupported namelist scalar: ' + s[:80])


def parse_namelist(text):
    """Strict scalar namelists; reject unknown syntax, duplicate keys or groups.
    Quoted strings are preserved before removing a possible comment marker.
    The generator writes one assignment per line; rejecting other forms is
    deliberate so a hidden second assignment cannot change the executed input.
    """
    groups, group = {}, None
    for lineno, line in enumerate(text.splitlines(), 1):
        s, quote = '', None
        for char in line:
            if char in "'\"":
                quote = None if quote == char else (char if quote is None else quote)
            if char == '!' and quote is None:
                break
            s += char
        s = s.strip()
        if not s:
            continue
        if s.startswith('&'):
            name = s[1:].strip().lower()
            if group is not None or name in groups or not re.fullmatch(r'\w+', name):
                raise ValueError('duplicate/invalid namelist group at line %d' % lineno)
            group = name
            groups[group] = {}
        elif s == '/':
            if group is None:
                raise ValueError('unexpected namelist terminator')
            group = None
        else:
            m = re.fullmatch(r'(\w+)\s*=\s*(.+)', s)
            if group is None or m is None:
                raise ValueError('invalid assignment at line %d' % lineno)
            key = m.group(1).lower()
            if key in groups[group]:
                raise ValueError('duplicate namelist key: %s:%s' % (group, key))
            groups[group][key] = nml_value(m.group(2))
    if group is not None:
        raise ValueError('unterminated namelist group')
    return groups


def canonical_namelist(N, nstep, dt):
    return parse_namelist(Q.C.render(Q.C.make_nml(**Q.input_parameters(N, nstep, dt))))


def input_changes(a, b, allowed):
    """The exact group/key set must agree; allow differing values only at allowed."""
    if set(a) != set(b):
        return ['namelist group set differs']
    notes = []
    for group in b:
        if set(a[group]) != set(b[group]):
            notes.append('namelist key set differs: ' + group)
            continue
        for key, val in b[group].items():
            if (group, key) not in allowed and not same(a[group][key], val):
                notes.append('namelist value differs: %s:%s' % (group, key))
    return notes


def binary_digest():
    path = Q.ROOT / Q.EXE
    return Q.md5(path) if path.is_file() else None


def input_check(run, cj):
    run = Path(run)
    notes, rec = [], {}
    try:
        N, nstep = cj['N'], cj['nstep']
        if not isinstance(N, int) or isinstance(N, bool) or not isinstance(nstep, int) or isinstance(nstep, bool):
            raise ValueError('N and nstep must be integer metadata')
        want = Q.expected_case(N, nstep)
        for key, val in want.items():
            if key not in cj or not same(cj[key], val):
                notes.append('canonical metadata differs: ' + key)
        if run.name != Q.case_name(N, nstep) or run.is_symlink():
            notes.append('case directory does not match canonical case')
        dt = cj['dt']
        if not isinstance(dt, (float, int)) or isinstance(dt, bool) or not math.isfinite(dt) or dt <= 0:
            raise ValueError('dt must be positive and finite')
        if not same(cj['t_end'], nstep*dt):
            notes.append('t_end differs from nstep*dt')
        gate = cj.get('gates', {})
        for key in ('finite', 'positive_density', 'readback_equal', 'mpi_layout', 'initial_cfl', 'pass_'):
            if gate.get(key) is not True:
                notes.append('recorded generation gate failed: ' + key)
        if gate.get('fails') != []:
            notes.append('recorded generation gate has failures')
        expected = canonical_namelist(N, nstep, dt)
        text = (run / 'calliope.in').read_text()
        actual = parse_namelist(text)
        executed = parse_namelist((run / 'calliope_run.in').read_text())
        notes.extend(input_changes(actual, expected, set()))
        notes.extend('executed ' + n for n in input_changes(executed, expected, {('terminate', 'max_wall_time')}))
        wall = executed.get('terminate', {}).get('max_wall_time')
        if isinstance(wall, bool) or not isinstance(wall, (int, float)) or not math.isfinite(wall) or wall <= 0:
            notes.append('executed max_wall_time is not finite and positive')
        if (run / 'nproc').read_text().strip() != str(Q.NPROC):
            notes.append('nproc differs from four-rank calibration')
        if (run / 'exe').read_text().strip() != Q.EXE:
            notes.append('exe differs from parent calibration binary')
        rec.update(input_md5=Q.md5(run / 'calliope.in'), ic_md5=Q.hashes(run / 'ic'), binary_md5=binary_digest())
        if rec['input_md5'] != cj.get('calliope_in_md5'):
            notes.append('calliope.in hash changed')
        names = {n + '.dat' for n in Q.G.NAMES} | {'time.dat'}
        if set(rec['ic_md5']) != names or rec['ic_md5'] != cj.get('ic_md5'):
            notes.append('IC file set or hashes changed')
        if rec['binary_md5'] != Q.EXE_MD5:
            notes.append('actual binary hash differs from the calibrated source binary')
    except (OSError, ValueError, TypeError, KeyError, AssertionError) as err:
        notes.append('input cannot be verified: ' + str(err)[:200])
    return dict(pass_=not notes, notes=notes, **rec)


def initial_check(run, cj):
    notes = []
    try:
        g, m, expected_u, canonical = Q.setup(cj['N'])
        lk, mk, bk, tt = Q.G.read_restart(str(run / 'ic'), g)
        u = np.array(m.state(lk, mk, bk))
        times = np.atleast_1d(np.loadtxt(run / 'ic/time.dat', skiprows=1))
        if tt != 0 or times.shape != (2,) or not np.array_equal(times, [0., 0.]):
            notes.append('IC time and integrating-factor time are not both zero')
        if u.shape != expected_u.shape or u.dtype != expected_u.dtype or u.tobytes() != expected_u.tobytes():
            notes.append('IC Fourier state differs from the generated canonical state')
        actual = Q.inspect_state(g, m, u)
        notes.extend(actual['fails'])
        if actual.get('pass_') is not True:
            notes.append('initial physical gate failed')
        for key in ('expected', 'actual', 'primitive_errors', 'geometry', 'speeds', 'active_axes',
                    'dt_adv0', 'dt', 'dt_over_adv', 'finite', 'positive_density', 'pass_', 'fails'):
            if not same(cj.get('initial', {}).get(key), actual.get(key)):
                notes.append('initial metadata differs after IC readback: ' + key)
        if not same(actual, canonical):
            notes.append('IC diagnostics differ from independently regenerated initial state')
        if not same(cj.get('dt_adv0'), actual['dt_adv0']) or not same(cj.get('dt'), actual['dt']):
            notes.append('dt or initial two-direction CFL differs from regenerated IC')
        if not same(cj['dt'], Q.DT_FACTOR*cj['dt_adv0']):
            notes.append('dt is not the prescribed small initial-CFL fraction')
        return dict(pass_=not notes, notes=notes, diagnostics=actual)
    except (OSError, ValueError, TypeError, KeyError, AssertionError) as err:
        return dict(pass_=False, notes=['initial state cannot be verified: ' + str(err)[:200]])


def table_checks(run, cj, initial):
    notes, tables, checks = [], {}, {}
    if any(run.glob('chunk_*')):
        notes.append('calibration run has chunks')
    dt, n = cj['dt'], cj['nstep']
    for name, cols in TABLES.items():
        try:
            a = np.atleast_2d(np.loadtxt(run / name))
            rows = n + (name == 'conservation.dat')
            checks[name] = dict(rows=len(a), columns=a.shape[1], expected_rows=rows, expected_columns=cols)
            if a.shape != (rows, cols):
                notes.append(name + ': wrong row/column count')
                continue
            if not np.isfinite(a).all():
                notes.append(name + ': nonfinite value')
                continue
            terr = float(np.max(np.abs(a[:, 0] - np.arange(rows)*dt))/dt)
            checks[name]['time_error_dt'] = terr
            if terr > TOL_TIME_DT:
                notes.append(name + ': wrong fixed-step time sequence')
            if not np.all(np.abs(a[:, 1] - dt) <= TOL_REL*dt):
                notes.append(name + ': dt is not fixed')
            tables[name] = a
        except (OSError, ValueError, IndexError) as err:
            notes.append(name + ': unreadable: ' + str(err)[:160])
    cfl, cons, budget = (tables.get(k) for k in ('cfl.dat', 'conservation.dat', 'budget.dat'))
    if cfl is not None:
        dl = 2*math.pi/cj['N']
        speeds = cfl[:, 4:7]
        if not np.all(speeds > 0):
            notes.append('CFL characteristic speeds are not positive')
        with np.errstate(divide='ignore', invalid='ignore'):
            adv = 0.5/(speeds[:, 0]/dl + speeds[:, 1]/dl)
        if not np.all(np.isfinite(adv)) or not np.all(np.abs(cfl[:, 2] - adv) <= TOL_REL*adv):
            notes.append('CFL dt_adv differs from x/y-only speed formula')
        if not np.all(cfl[:, 3] == np.finfo(float).max):
            notes.append('inactive explicit dt_visc is not finite huge')
        if not np.all((cfl[:, 1] <= cfl[:, 2]) & (cfl[:, 1] <= cfl[:, 3])):
            notes.append('dt exceeds advective or explicit-viscous bound')
        if not np.all(cfl[:, 7:17] == 0):
            notes.append('CFL shock/SVV/resistivity indicators are not zero')
        if not np.allclose(speeds[0], initial['speeds'], rtol=TOL_REL, atol=TOL_ABS):
            notes.append('initial CFL speeds differ from generated actual state')
        checks['CFL'] = dict(active_axes=['x', 'y'], dt_adv_range=[float(cfl[:, 2].min()), float(cfl[:, 2].max())],
                             max_z_speed=float(speeds[:, 2].max()), dt_visc='finite huge, nonlimiting')
    if cons is not None:
        if not np.all(cons[:, 11:13] > 0):
            notes.append('conservation density is not positive')
        if not np.all(cons[:, [13, 15, 16, 17]] == 0):
            notes.append('conservation shock viscosity or mass correction is not zero')
        if not np.all((cons[:, 18:20] >= 0) & (cons[:, 18:20] <= 1e-12)):
            notes.append('magnetic divergence exceeds the solenoidal initial path tolerance')
        actual = initial['actual']
        expected = {2: actual['mass'], 4: actual['momentum'][0], 5: actual['momentum'][1],
                    6: actual['momentum'][2], 7: actual['E_kin'], 8: actual['E_mag'], 9: actual['E_int'],
                    10: actual['E_total'], 11: actual['rho_min'], 12: actual['rho_max']}
        scale = max(abs(actual['mass']), abs(actual['E_kin']), abs(actual['E_mag']), 1.0)
        differences = {}
        for col, value in expected.items():
            error = abs(cons[0, col] - value)
            tol = TOL_REL*(scale if col in (4, 5, 6) else max(abs(value), 1.0))
            differences[str(col+1)] = dict(actual=float(cons[0, col]), expected=value, abs_error=error, tolerance=tol)
            if error > tol:
                notes.append('initial conservation column %d differs from generated state' % (col + 1))
        checks['initial_conservation'] = differences
    if budget is not None:
        zero = list(range(10, 15)) + list(range(20, 30))
        if not np.all(budget[:, zero] == 0):
            notes.append('budget shock/force/SVV/resistivity terms are not zero')
        checks['budget_zero_columns'] = [i + 1 for i in zero]
        checks['hyper_terms_not_forced_zero'] = [16, 17, 18]
    return dict(pass_=not notes, notes=notes, checks=checks)


def timer_check(run, nstep):
    try:
        s = (run / 'calliope.out.std').read_text(errors='replace')
        if s.count(RANK_HEADER) != 1:
            raise ValueError('no unique dedicated parent rank-min/max timer header')
        section = s.split(RANK_HEADER, 1)[1]
        # This dedicated table is printed at termination. A second timer
        # header terminates it so proc0 or another model's values cannot leak in.
        section = re.split(r'\n[^\n]*timers\s*\[', section, maxsplit=1)[0]
        rows, steps = list(RE_SOLVE.finditer(section)), list(RE_STEPS.finditer(s))
        if len(rows) != 1 or len(steps) != 1 or int(steps[0].group(1)) != nstep:
            raise ValueError('solve row or advanced-step count is missing, duplicated or wrong')
        lo, hi, percentage = [float(x.replace('D', 'E').replace('d', 'e')) for x in rows[0].groups()]
        if not all(math.isfinite(x) for x in (lo, hi, percentage)) or not 0 <= lo <= hi or hi <= 0:
            raise ValueError('rank-min/max solve seconds are not finite, ordered and positive')
        return dict(pass_=True, notes=[], solve_seconds=hi, minimum_seconds=lo,
                    aggregation='rank_max', advanced_steps=nstep)
    except (OSError, ValueError) as err:
        return dict(pass_=False, notes=['timer cannot be verified: ' + str(err)[:180]])


def check_run(run, cj=None):
    run = Path(run)
    try:
        cj = json.loads((run / 'case.json').read_text()) if cj is None else cj
        inp = input_check(run, cj)
        rec = dict(case=run.name, N=cj.get('N'), nstep=cj.get('nstep'), dt=cj.get('dt'), input=inp)
        rec['exit'] = (run / 'exit_status').read_text().strip() if (run / 'exit_status').is_file() else ''
        notes = list(inp['notes'])
        if rec['exit'] != 'exit 0':
            notes.append('run did not complete: ' + (rec['exit'] or 'missing exit_status'))
        if inp['pass_']:
            ini = initial_check(run, cj)
            rec['initial'] = ini
            rec['timer'] = timer_check(run, cj['nstep'])
            rec['tables'] = table_checks(run, cj, ini['diagnostics']) if ini['pass_'] \
                else dict(pass_=False, notes=['initial-state gate did not pass'])
            for key in ('initial', 'timer', 'tables'):
                notes.extend(rec[key]['notes'])
        else:
            rec['initial'] = rec['timer'] = rec['tables'] = dict(pass_=False, notes=['input gate did not pass'])
        rec.update(pass_=not notes, notes=notes)
        return rec
    except (OSError, ValueError, TypeError, KeyError) as err:
        return dict(case=run.name, pass_=False, notes=['case cannot be checked: ' + str(err)[:200]])


def check_pair(short, long, root):
    notes = []
    for label, rec in (('short', short), ('long', long)):
        if rec.get('pass_') is not True:
            notes.append(label + ' run failed its gate')
    for key in ('N', 'dt'):
        if not same(short.get(key), long.get(key)):
            notes.append('pair metadata differs: ' + key)
    if short.get('nstep') != 10 or long.get('nstep') != 110:
        notes.append('pair is not 10/110 steps')
    hashes = short.get('input', {}).get('ic_md5')
    if not hashes or hashes != long.get('input', {}).get('ic_md5'):
        notes.append('pair IC hashes differ')
    try:
        a = parse_namelist((root / short['case'] / 'calliope.in').read_text())
        b = parse_namelist((root / long['case'] / 'calliope.in').read_text())
        notes.extend('pair ' + n for n in input_changes(a, b, {('time_parameters', 'nstep')}))
    except (OSError, ValueError, KeyError) as err:
        notes.append('pair inputs cannot be compared: ' + str(err)[:180])
    ta, tb = short.get('timer', {}), long.get('timer', {})
    if ta.get('aggregation') != 'rank_max' or tb.get('aggregation') != 'rank_max':
        notes.append('pair requires dedicated rank-maximum solve times')
    a, b = ta.get('solve_seconds'), tb.get('solve_seconds')
    sec = (b-a)/100 if isinstance(a, (int, float)) and isinstance(b, (int, float)) else None
    if sec is None or not math.isfinite(sec) or sec <= 0:
        notes.append('incremental solve time is not positive and finite')
    valid = not notes
    return dict(N=short.get('N'), cases=[short['case'], long['case']], pass_=valid,
                classification='calibrated' if valid else 'record_only', usable_for_cost=valid,
                notes=notes, seconds_per_step=sec, short_solve_seconds=a, long_solve_seconds=b,
                binary_md5=short.get('input', {}).get('binary_md5'))


def future_costs(pairs):
    rows = []
    for N, steps in FUTURE_STEPS.items():
        found = [p for p in pairs if p.get('usable_for_cost') is True and p.get('pass_') is True and p.get('N') == N]
        sec = found[0].get('seconds_per_step') if len(found) == 1 else None
        valid = isinstance(sec, (int, float)) and not isinstance(sec, bool) and math.isfinite(sec) and sec > 0
        rate = found[0]['seconds_per_step'] if valid else None
        rows.append(dict(N=N, nstep=steps, ranks=Q.NPROC, complete=valid, seconds_per_step=rate,
                         core_h=Q.NPROC*steps*rate/3600 if valid else None))
    complete = all(r['complete'] for r in rows)
    return dict(parent_only=True, complete=complete, runs=rows, total_steps=sum(FUTURE_STEPS.values()),
                total_parent_core_h=sum(r['core_h'] for r in rows) if complete else None,
                interpretation='initial-state solve-only estimate; same per-step cost assumed for dt and dt/2',
                omitted='initialization, I/O, later-time changes of solve cost, scheduler overhead, billing points',
                sr_cost_included=False)


def analyze(root):
    root = Path(root)
    specs = [(N, n) for N in sorted(Q.GRIDS, reverse=True) for n in Q.NSTEPS]
    names = [Q.case_name(*s) for s in specs]
    notes = []
    actual = sorted(p.name for p in root.iterdir() if p.is_dir()) if root.is_dir() else []
    if actual != sorted(names):
        notes.append('case matrix is incomplete or has extra directories')
    try:
        lines = (root / 'cases_parent_calib.txt').read_text().splitlines()
        paths = [(Q.ROOT / line).resolve() for line in lines]
        if paths != [(root / name).resolve() for name in names] or any(not line.strip() for line in lines):
            notes.append('full case paths or prescribed sequential order differ')
    except OSError:
        notes.append('case list missing')
    cases = [check_run(root / name) for name in names]
    pairs = [check_pair(cases[i], cases[i+1], root) for i in range(0, len(cases), 2)]
    if notes:
        for p in pairs:
            p.update(pass_=False, usable_for_cost=False, classification='record_only')
            p['notes'].extend(notes)
    return dict(schema='ot2d-parent-calibration-v1', performance_only=True, parent_binary_md5=Q.EXE_MD5,
                pass_=not notes and all(p['pass_'] for p in pairs), notes=notes, cases=cases,
                pairs=pairs, future_cost=future_costs(pairs))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--runs', type=Path, default=Q.DEFAULT_OUT)
    ap.add_argument('--out', type=Path)
    a = ap.parse_args(argv)
    result = analyze(a.runs)
    out = a.out or a.runs / 'summary_parent_calib.json'
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(V.jf(result), ensure_ascii=False, indent=1) + '\n')
    print('%d/%d parent timing pairs calibrated' % (sum(p['pass_'] for p in result['pairs']), len(result['pairs'])))
    for p in result['pairs']:
        print(p['N'], p['classification'], p['seconds_per_step'], '; '.join(p['notes']))
    print('parent-only initial-state solve core-h:', result['future_cost']['total_parent_core_h'])
    return 0 if result['pass_'] else 1


if __name__ == '__main__':
    sys.exit(main())
