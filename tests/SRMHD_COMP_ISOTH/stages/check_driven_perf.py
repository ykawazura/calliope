#!/usr/bin/env python3
"""Operational checks and timing for the eight fixed driven-cost pilot cases.

No solver, submission, or evolution is performed here. Clock tolerance 1e-9*dt
allows Fortran's repeated time addition. Recovered physical diagnostics use the
existing implementation-check allowance rtol=1e-11 and atol=1e-11*max(M0,E0,1)
for FFT/recovery/MPI reduction rounding; iteration counts are checked separately.
Budget integrals and errors are signed reports, without scientific thresholds.
Short/long prefixes require exact numerical-row bytes, excluding headers/logs.
"""
import argparse
import hashlib
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_driven_perf as Q  # noqa: E402
import check_reg_stage_stats as ST  # noqa: E402
from analyze_ot2d_2c_runs import parse_failure  # noqa: E402

SCHEMA = 'srmhd-driven-perf-run-v1'
SUMMARY, POSTCHECK = 'summary_driven_perf.json', 'postcheck_driven_perf.json'
RTOL, CLOCK = 1e-11, 1e-9
PHYSICAL = list(range(23))+[25, 26]
RE_SOLVE = re.compile(r'^\s+step \(solve\)\s+(\S+)\s+(\S+)\s+\S+\s*%', re.M)
RANK_HEADER = 'timers [s] (min, max over ranks; % of max step)'
ERRORS = (OSError, ValueError, TypeError, KeyError, AssertionError, FloatingPointError, Q.S3.MapError)


def safe(root, relative):
    root = Path(root)
    if root.is_symlink() or not root.is_dir():
        raise ValueError('missing or aliased run root')
    p = root
    for part in Path(relative).parts:
        if part in ('', '.', '..') or Path(relative).is_absolute():
            raise ValueError('unsafe relative path')
        p = p/part
        if p.is_symlink():
            raise ValueError('aliased run artifact')
    if not p.is_file():
        raise ValueError('missing run artifact: '+relative)
    return p


def timer_check(text, nstep):
    rows = list(RE_SOLVE.finditer(text)); steps = ST.RE_STEPS.findall(text)
    if text.count(RANK_HEADER) != 1 or len(rows) != 1 or steps != [str(nstep)]:
        return dict(available=False, reason='unique rank-max timer/step count unavailable')
    try:
        lo, hi = [float(x.replace('D', 'E').replace('d', 'e')) for x in rows[0].groups()]
        if not (math.isfinite(lo) and math.isfinite(hi) and 0 <= lo <= hi and hi > 0):
            raise ValueError('invalid rank timer')
    except ValueError:
        return dict(available=False, reason='invalid timer values')
    return dict(available=True, aggregation='rank_max', minimum_s=lo, solve_s=hi)


def counts(table, ncell, maximum=23, mean=24):
    mx, av = table[:, maximum], table[:, mean]
    if not ((mx >= 0)&(mx <= 100)&(av >= 0)&(av <= mx)).all():
        raise ValueError('recovery counts outside canonical 0..100 bounds')
    total = av*ncell
    if not ((mx == np.floor(mx))&(total == np.floor(total))&(total >= mx)).all():
        raise ValueError('recovery iteration integer/mean consistency failed')


def read_state(run, cj):
    N, dt, nstep = cj['N'], cj['dt'], cj['nstep']; directory = Path(run)/'restart'
    names = {n+'.dat' for n in Q.G.NAMES}|{'time.dat'}
    if directory.is_symlink() or not directory.is_dir() or {p.name for p in directory.iterdir()} != names:
        raise ValueError('final restart file set differs')
    for name in Q.G.NAMES:
        if safe(run, 'restart/'+name+'.dat').stat().st_size != 16*N*N*(N//2+1):
            raise ValueError('restart must contain exactly one native record')
    times = np.atleast_1d(np.loadtxt(safe(run, 'restart/time.dat'), skiprows=1))
    if times.shape != (2,) or not np.isfinite(times).all() or np.max(np.abs(times-nstep*dt)) > CLOCK*dt:
        raise ValueError('restart tt/tsc differs from fixed-step target')
    g = Q.G.Grid(N, N, N); lk, sk, bk, _ = Q.G.read_restart(str(directory), g)
    u = np.asarray([lk]+list(sk)+list(bk))
    if u.shape != (7, N, N, N//2+1) or u.dtype != np.dtype('complex128') or not np.isfinite(u).all():
        raise ValueError('restart shape/dtype/finite gate failed')
    return g, u


def executed_input(run, cj):
    wanted = Q.C.render(Q.namelist(cj)).splitlines()
    actual = safe(run, 'calliope_run.in').read_text().splitlines()
    if len(actual) != len(wanted):
        raise ValueError('executed input line set differs')
    changed = 0
    for a, b in zip(actual, wanted):
        if re.fullmatch(r'\s*max_wall_time\s*=.*', b):
            match = re.fullmatch(r'\s*max_wall_time\s*=\s*([+0-9.eEdD-]+)\s*', a)
            value = float(match[1].replace('d', 'e').replace('D', 'e')) if match else float('nan')
            if not math.isfinite(value) or value <= 0:
                raise ValueError('invalid executed wall limit')
            changed += 1
        elif a != b:
            raise ValueError('executed physical input changed')
    if changed != 1:
        raise ValueError('executed wall field differs')


def physical_rows(a, b, scale):
    delta = np.abs(a[:, PHYSICAL]-b[:, PHYSICAL])
    if not np.isfinite(delta).all() or not np.all(delta <= RTOL*scale+RTOL*np.abs(b[:, PHYSICAL])):
        raise ValueError('recovered restart/native physical diagnostics differ')
    return float(delta.max())


def check_run(run, manifest, pin):
    run = Path(run); result = dict(case=run.name, pass_=False, notes=[], timer=dict(available=False))
    try:
        d = Q.read_manifest(manifest, pin)
        cj = json.loads(safe(run, 'case.json').read_text())
        u0 = Q.load_reference(run, cj, manifest, pin)
        for file in (Q.CASEFILE, Q.GATEFILE):
            if Q.md5(Q.safe(run.parent, file)) != d['input_snapshot'][file]:
                raise ValueError('pinned batch input changed')
        executed_input(run, cj)
        text = safe(run, 'calliope.out.std').read_text(errors='replace')
        status = safe(run, 'exit_status').read_text().strip(); nstep, dt, N = cj['nstep'], cj['dt'], cj['N']
        complete = status == 'exit 0' and ST.RE_STEPS.findall(text) == [str(nstep)]
        modes = re.findall(r'forcing: nk_stir = (\d+) modes per field, stir_seed = (\d+)', text)
        wanted_modes = str(cj['initial']['forcing_initial']['raw_independent_modes'])
        if modes != [(wanted_modes, str(cj['forcing']['stir_seed']))]:
            raise ValueError('native forcing mode-count/seed differs')
        failure = parse_failure(text, status, complete=complete)
        result['native_status'] = dict(complete=complete, exit_status=status, failure=failure,
                                       forcing_modes=int(wanted_modes), forcing_seed=cj['forcing']['stir_seed'])
        if not complete or failure['cause'] is not None or list(run.glob('chunk_*')):
            raise ValueError('normal single-attempt completion not established')
        stats = ST.parse_stage_stats(text)
        if stats['reg_on'] is not True or stats['calls'] != 3*nstep or stats['invalid_calls'] != 0 \
                or not 0 <= stats['active_calls'] <= stats['calls'] or not 0 <= stats['max_nu_ratio'] <= 1:
            raise ValueError('all-stage RJD statistics invalid')
        tables = {}
        for name, shape in {'conservation.dat': (nstep+1, 27), 'budget.dat': (nstep, 27),
                            'cfl.dat': (nstep, 7), 'reg.dat': (nstep, 6)}.items():
            a = np.atleast_2d(np.loadtxt(safe(run, name)))
            if a.shape != shape or not np.isfinite(a).all() or not np.all(a[:, 1] == dt) \
                    or np.max(np.abs(a[:, 0]-np.arange(shape[0])*dt)) > CLOCK*dt:
                raise ValueError('table schema/clock/finite gate failed: '+name)
            tables[name] = a
        cons, cfl, reg = [tables[n] for n in ('conservation.dat', 'cfl.dat', 'reg.dat')]
        counts(cons, N**3); counts(cfl, N**3, 5, 6)
        if not ((cons[:, 17:21] > 0).all() and (cons[:, 21] >= 1).all()
                and ((cons[:, 22] >= 0)&(cons[:, 22] < 1)).all()):
            raise ValueError('positive density or subluminal monitor failed')
        for a, bound in ((cfl, cj['dt_adv']), (reg, cj['dt_reg'])):
            if not np.allclose(a[:, 2], bound, rtol=RTOL, atol=0.) or not np.all(a[:, 1] <= a[:, 2]):
                raise ValueError('CFL/RJD fixed dt exceeds canonical bound')
        if not (((reg[:, 3:5] >= 0)&(reg[:, 3:5] <= 1)).all() and (reg[:, 5] >= 0).all()) \
                or float(reg[:, 3].max()) > stats['max_nu_ratio']+RTOL:
            raise ValueError('RJD viscosity observations invalid')
        for name in ('out1d', 'out2d', 'out3d'):
            p = run/name
            if p.is_symlink() or (p.exists() and (not p.is_dir() or any(p.iterdir()))):
                raise ValueError('unexpected periodic field output')
        g, final = read_state(run, cj)
        num = Q.namelist(cj)['numerics_parameters']
        m = Q.S3.Map(g, cj['theta'], dissip=None, rec_tol=num['rec_tol'], rec_maxit=num['rec_maxit'])
        with np.errstate(over='raise', invalid='raise', divide='raise'):
            p0, p = m.prim(m.filter_state(u0)), m.prim(final)
        if any(np.max(np.abs(primitive['w'][0])) > num['s_abort'] for primitive in (p0, p)):
            raise ValueError('native lnD state bound exceeded')
        for primitive in (p0, p):
            if any(not np.isfinite(primitive[k]).all() for k in ('D', 'rho', 'W', 'v', 'B', 'S')) \
                    or not (primitive['rho'] > 0).all() or not (primitive['D'] > 0).all() \
                    or not (np.sum(primitive['v']**2, axis=0) < 1).all():
                raise ValueError('restart recovery/positive/subluminal gate failed')
        mon0, mon = m.monitors(p0), m.monitors(p)
        expected = np.asarray([m.cons_row(0., dt, mon0, mon0['M']),
                               m.cons_row(nstep*dt, dt, mon, mon0['M'])])
        scale = max(abs(mon0['M']), abs(mon0['E']), 1.)
        recovery_error = physical_rows(cons[[0, -1]], expected, scale)
        budget = tables['budget.dat']
        # Columns 19/20 are endpoint energies, not rates.
        rate_cols = list(range(2, 18))+list(range(20, 27))
        signed = dict(signed_integral_by_column=(np.sum(budget[:, rate_cols]*budget[:, 1, None], axis=0)).tolist(),
                      column_numbers_one_based=[i+1 for i in rate_cols],
                      budget_initial_energy=float(budget[0, 18]), budget_final_energy=float(budget[-1, 19]),
                      actual_energy_rate_integral=float(np.sum(budget[:, 6]*dt)),
                      endpoint_energy_change=float(budget[-1, 19]-budget[0, 18]),
                      energy_telescoping_error=float(np.sum(budget[:, 6]*dt)-(budget[-1, 19]-budget[0, 18])),
                      pure_residual_integral=float(np.sum((budget[:, 9]-budget[:, 23]-budget[:, 20])*dt)),
                      mass_change=float(cons[-1, 2]-cons[0, 2]), energy_change=float(cons[-1, 7]-cons[0, 7]),
                      interpretation='signed reports only; no accuracy, stationary or resolution classification')
        # Validate every scalar, including endpoint differences, before pass_.
        json.dumps(signed, allow_nan=False)
        walls = re.findall(r'^wall (\d+) s$', text, re.M)
        response = dict(t_over_TA=nstep*dt/cj['T_A'],
                        t_over_tau=nstep*dt/cj['forcing']['tau'],
                        final_rho_min=mon['rho_min'], final_W_max=mon['W_max'],
                        final_v_rms=math.sqrt(mon['v2']/(g.Lx*g.Ly*g.Lz)),
                        final_dB_over_B0=math.sqrt(mon['EdB']/mon['EBm']) if mon['EdB'] >= 0 and mon['EBm'] > 0 else None,
                        final_sigma_b_ratio=mon['b2']/(cj['h']*mon['rho']),
                        interpretation='initial OU transient; reported_only; input chi is per field/per mode')
        json.dumps(response, allow_nan=False)
        if nstep == 110:
            short = run.parent/(run.name.rsplit('_n', 1)[0]+'_n10')
            sc = json.loads(Q.safe(short, 'case.json').read_text())
            Q.load_reference(short, sc, manifest, pin)
            result['prefix_pair'] = prefix_pair(short, run)
        result.update(pass_=True, stats=stats, timer=timer_check(text, nstep),
                      native_wall_s=int(walls[0]) if len(walls) == 1 else None, initial_response=response,
                      recovered_physical_max_abs=recovery_error, signed_budget=signed,
                      observed_sha256={name:hashlib.sha256(safe(run, name).read_bytes()).hexdigest() for name in tables})
    except ERRORS as err:
        result['notes'].append(type(err).__name__+': '+str(err)[:180])
    return result


def numerical_lines(path):
    return [line for line in Path(path).read_bytes().splitlines(keepends=True) if line.strip() and not line.lstrip().startswith(b'#')]


def prefix_pair(short, long):
    short, long = Path(short), Path(long)
    sc, lc = [json.loads(safe(p, 'case.json').read_text()) for p in (short, long)]
    if (sc['nstep'], lc['nstep']) != (10, 110):
        raise ValueError('short/long step counts differ')
    for key in ('N', 'theta', 'dt', 'seed', 'exe', 'exe_md5'):
        if sc.get(key) != lc.get(key):
            raise ValueError('short/long fixed input differs: '+key)
    sn, ln = Q.namelist(sc), Q.namelist(lc)
    sn['time_parameters']['nstep'] = ln['time_parameters']['nstep']
    if sn != ln:
        raise ValueError('short/long physical namelists differ')
    for name in Q.G.NAMES+('time',):
        if safe(short, 'ic/'+name+'.dat').read_bytes() != safe(long, 'ic/'+name+'.dat').read_bytes():
            raise ValueError('short/long IC bytes differ')
    rows = {}
    for name, n in (('conservation.dat', 11), ('budget.dat', 10), ('cfl.dat', 10), ('reg.dat', 10)):
        a, b = numerical_lines(safe(short, name)), numerical_lines(safe(long, name))
        if len(a) != n or len(b) < n or a != b[:n]:
            raise ValueError('short/long numerical prefix differs: '+name)
        rows[name] = n
    return dict(pass_=True, numerical_row_bytes_equal=True, rows=rows, stdout_timers_excluded=True)


def analyze(runs, manifest, pin):
    Q.verify_inputs(runs, manifest, pin)
    names = Q.case_names(); records = [check_run(Path(runs)/n, manifest, pin) for n in names]
    pairs = []
    for i in range(0, len(names), 2):
        rec = dict(short=names[i], long=names[i+1], pass_=False, performance=dict(available=False))
        try:
            if not records[i]['pass_'] or not records[i+1]['pass_']:
                raise ValueError('both pair cases must independently pass')
            rec.update(prefix_pair(Path(runs)/names[i], Path(runs)/names[i+1]))
            a, b = records[i]['timer'], records[i+1]['timer']
            if a.get('available') and b.get('available'):
                delta = b['solve_s']-a['solve_s']
                if math.isfinite(delta) and delta > 0:
                    rec['performance'] = dict(available=True, aggregation='rank_max', seconds_per_step=delta/100,
                                              short_solve_s=a['solve_s'], long_solve_s=b['solve_s'],
                                              core_h_per_step=4*delta/100/3600,
                                              interpretation='early forced trajectory; not a long-time cost bound')
                else:
                    rec['performance']['reason'] = 'nonpositive/nonfinite solve difference'
            else:
                rec['performance']['reason'] = 'rank-max timer unavailable'
        except ERRORS as err:
            rec['notes'] = [str(err)[:180]]
        pairs.append(rec)
    Q.verify_inputs(runs, manifest, pin)
    return dict(schema=SCHEMA, pass_=all(r['pass_'] for r in records) and all(p['pass_'] for p in pairs),
                cases=records, pairs=pairs, reference_sha256=pin,
                performance_pairs_available=sum(p['performance']['available'] for p in pairs),
                scientific_verdict='not_assessed', classification='operational_only',
                criteria=dict(clock_atol='1e-9*dt', recovered_physical_rtol=RTOL,
                              recovered_physical_atol='1e-11*max(abs(M0),abs(E0),1)',
                              prefix='exact numerical-row bytes', budget='signed reported_only',
                              nit='0..100, integer maximum and mean*ncell, no equality requirement'))


def write_json(path, result):
    path = Path(path)
    if path.exists() or path.is_symlink() or path.parent.is_symlink():
        raise ValueError('output must be a new nonaliased file')
    with path.open('x') as f:
        f.write(json.dumps(result, indent=2, allow_nan=False)+'\n')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); sub = ap.add_subparsers(dest='command', required=True)
    for command in ('check', 'analyze'):
        p = sub.add_parser(command); p.add_argument('--manifest', type=Path, required=True); p.add_argument('--sha256', required=True)
        if command == 'check': p.add_argument('run', type=Path)
        else: p.add_argument('--runs', type=Path, default=Q.DEFAULT_OUT)
    args = ap.parse_args(argv)
    runs = args.run.parent if args.command == 'check' else args.runs
    if args.command == 'check':
        if args.run.is_symlink() or args.run.name not in Q.case_names():
            raise ValueError('postcheck requires a canonical pilot case')
        cj = json.loads(Q.safe(args.run, 'case.json').read_text())
        Q.load_reference(args.run, cj, args.manifest, args.sha256)
        output = args.run/POSTCHECK
    else:
        Q.verify_inputs(runs, args.manifest, args.sha256)
        output = runs/SUMMARY
    if output.exists() or output.is_symlink():
        raise ValueError('report already exists')
    result = check_run(args.run, args.manifest, args.sha256) if args.command == 'check' else analyze(runs, args.manifest, args.sha256)
    write_json(output, result)
    print('driven cost pilot operational gates:', result['pass_'])
    return 0 if result['pass_'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
