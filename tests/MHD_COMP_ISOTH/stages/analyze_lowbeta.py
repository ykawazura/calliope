#!/usr/bin/env python3
"""Analyze the isolated low-beta CP, calibration and turbulence cases.

    python3 analyze_lowbeta.py ROOT [--json summary.json]

CP thresholds follow Stage 4. Turbulence uses its algebraic budget-identity
threshold; mass drift, RK time error, dt*lambda and N comparisons are reported
separately. A calibration measurement is never called a validation PASS.
Only numpy is required. Existing paper cases and summaries are never written.
"""
import argparse
import json
import math
import re
from pathlib import Path

import numpy as np

import gen_ic
from analyze_stage1 import load, num, read_nml, run_dirs
from gen_stage4 import cp_fields


TOL_INV = 1e-12
TOL_DIVB = 1e-13
TOL_PRED = 1e-11
TOL_DEFAULT = 1e-10
TOL_N = 1e-12
TOL_RES = 1e-10
DT3 = (7.0, 9.0)
RK3_LIMIT = 2.5127453266183286


def grid_of(case):
    d = read_nml(Path(case) / 'calliope.in')
    return gen_ic.Grid(*(int(d['nl' + q]) for q in 'xyz'),
                       *(num(d.get('l' + q, '1.0')) for q in 'xyz'))


def physical_state(g, state, cs):
    """Measured physical quantities; energies are volume averages, not integrals."""
    lk, mk, bk = state[:3]
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        rho, u, b = gen_ic.real_from_state(g, lk, mk, bk)
        finite = bool(all(np.all(np.isfinite(x)) for x in (rho,) + u + b))
        positive = bool(np.all(rho > 0))
        if not finite or not positive:
            return dict(finite=finite, positive_density=positive), (rho, u, b)
        bmean = np.array([np.mean(x) for x in b])
        db = tuple(x - m for x, m in zip(b, bmean))
        u2 = sum(x*x for x in u)
        db2 = sum(x*x for x in db)
        b2 = sum(x*x for x in b)
        div = g.div_d(bk)
        kn = math.sqrt(sum(float(np.max(k*k)) for k in (g.kxd, g.kyd, g.kzd)))
        brms = float(np.sqrt(np.mean(b2)))
        div_rms = float(np.sqrt(np.mean(div*div)))
        urms = float(np.sqrt(np.mean(u2)))
        b0 = float(np.linalg.norm(bmean))
        pmean = cs*cs*float(np.mean(rho))
        out = dict(finite=True, positive_density=True,
                   rho_min=float(np.min(rho)), rho_max=float(np.max(rho)),
                   rho_mean=float(np.mean(rho)), B_mean=bmean.tolist(),
                   B0=b0, urms=urms, dB_rms=float(np.sqrt(np.mean(db2))),
                   Ms=urms/cs, Ma=urms*math.sqrt(float(np.mean(rho)))/b0 if b0 else None,
                   beta_eff=2*pmean/float(np.mean(b2)) if brms else None,
                   beta_local_min=float(np.min(2*cs*cs*rho/np.maximum(b2, np.finfo(float).tiny))),
                   beta_local_max=float(np.max(2*cs*cs*rho/np.maximum(b2, np.finfo(float).tiny))),
                   E_K=float(0.5*np.mean(rho*u2)), E_M_fluc=float(0.5*np.mean(db2)),
                   E_fluc=float(0.5*np.mean(rho*u2 + db2)),
                   divB_rms=div_rms,
                   divB_normalized=div_rms/(kn*brms) if kn*brms else 0.0)
    return out, (rho, u, b)


def selfcheck_initial(case, info=None):
    """Check generated ICs against explicit physical metadata, including actual Ms."""
    case = Path(case)
    info = info or json.loads((case / 'case.json').read_text())
    nml = read_nml(case / 'calliope.in')
    beta = num(nml['beta0'])
    cs = math.sqrt(beta/2)
    g = grid_of(case)
    state = gen_ic.read_restart(case / 'ic', g)
    measured, _ = physical_state(g, state, cs)
    checks = dict(finite=measured['finite'], positive_density=measured['positive_density'],
                  beta_metadata=math.isclose(float(info['beta0']), beta, rel_tol=1e-13),
                  cs_metadata=math.isclose(float(info['cs']), cs, rel_tol=1e-13))
    if measured['finite'] and measured['positive_density']:
        for key in ('Ms', 'urms', 'dB_rms', 'B0'):
            if key in info:
                checks[key] = math.isclose(measured[key], float(info[key]), rel_tol=1e-12, abs_tol=1e-14)
        checks['divB'] = measured['divB_normalized'] <= TOL_DIVB
    return dict(ok=all(checks.values()), checks=checks, measured=measured)


def read_tables(case, filename, min_columns):
    """Read every chunk without silently discarding overlapping budget intervals."""
    tables = []
    for directory in run_dirs(str(case)):
        a = load(str(Path(directory) / filename))
        if a is not None:
            if a.shape[1] < min_columns:
                raise ValueError('%s has fewer than %d columns' % (filename, min_columns))
            tables.append(a)
    if not tables:
        return None
    return np.concatenate(tables)


def latest_restart(case, g):
    candidates = []
    for directory in run_dirs(str(case)):
        path = Path(directory) / 'restart'
        if (path / 'time.dat').exists():
            with (path / 'time.dat').open() as f:
                f.readline()
                t = float(f.readline().split()[0])
            if math.isfinite(t):
                candidates.append((t, path))
    if not candidates:
        return None, None
    _, path = max(candidates, key=lambda x: x[0])
    return gen_ic.read_restart(path, g), path


def text_status(case):
    status_path = Path(case) / 'exit_status'
    status = status_path.read_text().strip() if status_path.exists() else 'not run'
    # Optional groups absent from the input may emit a failed-read message
    # before retaining their defaults. Only explicitly requested groups count.
    groups = set(re.findall(r'^\s*&(\w+)', (Path(case) / 'calliope.in').read_text(), re.M))
    bad = set()
    for directory in run_dirs(str(case)):
        for path in Path(directory).glob('*.std'):
            txt = path.read_text(errors='replace')
            bad.update(re.findall(r'Reading (\w+) failed', txt))
    return status, sorted(bad & groups)


def timing(case):
    rows = []
    for directory in run_dirs(str(case)):
        path = Path(directory)
        budget = load(str(path / 'budget.dat'))
        steps = len(budget) if budget is not None else 0
        wall = None
        for filename in ('wall_seconds', 'wall_seconds.txt'):
            if (path / filename).exists():
                wall = float((path / filename).read_text().strip())
        solve = None
        for log in list(path.glob('*.std')) + list(path.glob('*.err')):
            txt = log.read_text(errors='replace')
            m = re.search(r'^wall\s+(\S+)\s+s', txt, re.M)
            if m and wall is None:
                wall = float(m.group(1))
            m = re.search(r'^\s+step \(solve\)\s+(\S+)\s+(\S+)\s+\S+ %', txt, re.M)
            if m:
                solve = float(m.group(2))
        if steps or wall is not None or solve is not None:
            rows.append(dict(chunk=path.name, completed_steps=steps, wall_seconds=wall, solve_seconds=solve))
    measured = [r for r in rows if r['wall_seconds'] is not None and r['completed_steps'] > 0]
    return dict(chunks=rows, completed_steps=sum(r['completed_steps'] for r in rows),
                wall_per_step=(sum(r['wall_seconds'] for r in measured)/
                               sum(r['completed_steps'] for r in measured)) if measured else None)


def cp_errors(g, state, info):
    cs = float(info['cs'])
    measured, (rho, u, b) = physical_state(g, state, cs)
    if not measured['finite'] or not measured['positive_density']:
        return dict(state=measured)
    t = state[3]
    k = info['kvec']
    basis = tuple(np.array(v) for v in info['basis'])
    B0, amp = float(info.get('B0', 1.0)), float(info['amp'])
    A = B0*amp
    n, e1, e2 = basis
    _, ue, be = cp_fields(g, k, amp, basis, t=t, B0=B0)
    exact = max(float(np.max(np.abs(x-y))) for v, ve in ((u, ue), (b, be)) for x, y in zip(v, ve))/A
    w = float(np.linalg.norm(k))*B0
    dt = float(info['T'])/int(info['n_p'])
    z = -1j*w*dt
    R = 1 + z + z*z/2 + z*z*z/6
    Rn = R**int(round(t/dt))
    _, up, bp = cp_fields(g, k, amp, basis, t=-np.angle(Rn)/w, B0=B0)
    up = tuple(abs(Rn)*x for x in up)
    bp = tuple(B0*n[d] + abs(Rn)*(bp[d] - B0*n[d]) for d in range(3))
    pred = max(float(np.max(np.abs(x-y))) for v, vp in ((u, up), (b, bp)) for x, y in zip(v, vp))/A
    phi = k[0]*g.X + k[1]*g.Y + k[2]*g.Z
    component = sum((b[d]-B0*n[d])*(e1[d] + 1j*e2[d]) for d in range(3))
    coefficient = np.mean(component*np.exp(-1j*phi))/A
    return dict(state=measured, exact_error=exact, rk3_prediction_error=pred,
                rho_error=float(np.max(np.abs(rho-1))),
                u_parallel_error=float(np.max(np.abs(sum(u[d]*n[d] for d in range(3)))))/A,
                amplitude_error=float(abs(coefficient)-1),
                phase_error=float(np.angle(coefficient*np.exp(1j*w*t))))


def budget_metrics(budget, initial_energy):
    """Stage-4 identity residuals plus RK time error normalized by fluctuation energy."""
    visc, eta = -budget[:, 11], -budget[:, 27]
    rz = float(np.max(np.abs(budget[visc > 0, 12])/visc[visc > 0])) if np.any(visc > 0) else 0.0
    re_ = float(np.max(np.abs(budget[eta > 0, 28])/eta[eta > 0])) if np.any(eta > 0) else 0.0
    rs = float(np.max(np.abs(budget[:, 25])))
    intervals = budget[:, 1]
    end = budget[:, 0] + intervals
    tolerance = 1e-9*max(1.0, float(np.max(np.abs(end))))
    contiguous = bool(np.all(intervals > 0) and
                      np.all(np.abs(budget[1:, 0] - end[:-1]) <= tolerance))
    time_error = float(np.sum(intervals*budget[:, 8]))
    change = float(budget[-1, 19] - budget[0, 18])
    stage_change = float(np.sum(intervals*budget[:, 7]))
    return dict(identity_residual=max(rz, rs, re_), R_zeta=rz, R_svv_rounding_scale=rs, R_eta=re_,
                contiguous=contiguous, t_start=float(budget[0, 0]), t_end=float(end[-1]),
                completed_steps=len(budget), time_error=time_error,
                time_error_over_initial_fluctuation_energy=time_error/initial_energy if initial_energy else None,
                accumulated_energy_error=(change-stage_change)/initial_energy if initial_energy else None,
                integrated_ideal_rate=float(np.sum(intervals*budget[:, 9])))


def cfl_coverage(cfl, budget, end_time, tolerance):
    """Every executed interval has its stage-1 CFL sample, including the last step.

    advance.F90 writes CFL only at istage == 1, so its last timestamp is the
    last step's *start*. The final istage == 0 monitor writes conservation and
    budget, but no additional CFL row. Continued chunks can repeat an endpoint
    with a changed dt; either duplicate can match the next budget interval.
    """
    times = cfl[:, 0]
    if (np.any(np.diff(times) < -tolerance) or
            abs(times[-1] + cfl[-1, 1] - end_time) > tolerance):
        return False
    left = np.searchsorted(times, budget[:, 0]-tolerance, side='left')
    right = np.searchsorted(times, budget[:, 0]+tolerance, side='right') - 1
    if np.any(left > right) or np.any(left >= len(times)) or np.any(right < 0):
        return False
    dt = budget[:, 1]
    match = (np.isclose(cfl[left, 1], dt, rtol=1e-10, atol=0) |
             np.isclose(cfl[right, 1], dt, rtol=1e-10, atol=0))
    return bool(np.all(match))


def analyze_case(case):
    case = Path(case)
    info = json.loads((case / 'case.json').read_text())
    status, nml_errors = text_status(case)
    result = dict(info=info, status=status, namelist_errors=nml_errors,
                  complete=False, ok=False, outcome='incomplete')
    try:
        result['initial'] = selfcheck_initial(case, info)
        g = grid_of(case)
        cons = read_tables(case, 'conservation.dat', 20)
        cfl = read_tables(case, 'cfl.dat', 17)
        budget = read_tables(case, 'budget.dat', 30)
        result['timing'] = timing(case)
        tables = [a for a in (cons, cfl, budget) if a is not None]
        finite = bool(tables and all(np.all(np.isfinite(a)) for a in tables))
        result['finite_tables'] = finite
        if not finite:
            if tables:
                result['outcome'] = 'fail'
                result['error'] = 'non-finite diagnostic values'
            return result
        state, restart = latest_restart(case, g)
        if state is None:
            return result
        final, _ = physical_state(g, state, float(info['cs']))
        result['final'] = dict(final, t=float(state[3]), restart=str(restart.relative_to(case)))
        if not final['finite'] or not final['positive_density']:
            result['outcome'] = 'fail'
            return result
        if any(a is None for a in (cons, cfl, budget)):
            result['missing_diagnostics'] = [name for name, a in
                                             (('conservation', cons), ('cfl', cfl), ('budget', budget))
                                             if a is None]
            return result
        nml = read_nml(case / 'calliope.in')
        if info['batch'] == 'cp':
            target = float(info['T'])*int(info.get('nper', 1))
        elif info['batch'] == 'calib':
            target = float(info.get('t_end') or num(nml['dt'])*int(nml['nstep']))
        else:
            target = float(info['t_end'])
        tolerance = 1e-9*max(1.0, target)
        # An exit code alone is insufficient: restarts and diagnostic intervals
        # must reach the requested time, including every continued chunk.
        coverage = (cons is not None and cfl is not None and budget is not None and
                    abs(float(cons[-1, 0])-state[3]) <= tolerance)
        if budget is not None:
            volume = g.Lx*g.Ly*g.Lz
            e0 = result['initial']['measured'].get('E_fluc', 0.0)*volume
            result['budget'] = bm = budget_metrics(budget, e0)
            result['cfl_coverage'] = cfl_coverage(cfl, budget, state[3], tolerance)
            coverage = bool(coverage and bm['contiguous'] and abs(bm['t_start']) <= tolerance and
                            abs(bm['t_end']-state[3]) <= tolerance and result['cfl_coverage'])
        end_tolerance = tolerance
        if info.get('to_t_end') and budget is not None:
            end_tolerance = max(tolerance, 0.5*float(budget[-1, 1]))
        complete = bool(status == 'exit 0' and not nml_errors and coverage and
                        abs(state[3]-target) <= end_tolerance)
        result.update(complete=complete, target_time=target, diagnostic_coverage=bool(coverage))
        if cons is not None:
            mass0 = float(cons[0, 2])
            result['conservation'] = dict(
                mass_relative_drift=float(np.max(np.abs(cons[:, 2]-mass0)))/abs(mass0) if mass0 else None,
                momentum_absolute_drift=np.max(np.abs(cons[:, 4:7]-cons[0, 4:7]), axis=0).tolist(),
                rho_min=float(np.min(cons[:, 11])), rho_max=float(np.max(cons[:, 12])),
                divB_max=float(np.max(np.abs(cons[:, 18:20]))))
        if cfl is not None:
            limit = np.minimum(cfl[:, 2], cfl[:, 3])
            positive_limits = bool(np.all(limit > 0) and np.all(cfl[:, 1] > 0))
            result['cfl'] = dict(dt_min=float(np.min(cfl[:, 1])), dt_max=float(np.max(cfl[:, 1])),
                                 dt_limit_min=float(np.min(limit)),
                                 positive_limits=positive_limits,
                                 max_dt_over_limit=float(np.max(cfl[:, 1]/limit)) if positive_limits else None,
                                 max_dt_lambda=float(np.max(cfl[:, 14])), rk3_real_axis_limit=RK3_LIMIT,
                                 mean_power_iterations=float(np.mean(cfl[:, 15])))
        if info['batch'] == 'calib':
            result['outcome'] = ('measured' if status in ('exit 0', 'dt_changed') and not nml_errors
                                 and result['initial']['ok'] and positive_limits else 'incomplete')
            return result
        positive = result['conservation']['rho_min'] > 0
        if info['batch'] == 'cp':
            result['cp'] = cp = cp_errors(g, state, info)
            checks = dict(initial=result['initial']['ok'], complete=complete, positive_density=positive,
                          positive_dt_limits=positive_limits,
                          rho=cp['rho_error'] <= TOL_INV, u_parallel=cp['u_parallel_error'] <= TOL_INV,
                          divB=max(final['divB_normalized'], result['conservation']['divB_max']) <= TOL_DIVB,
                          rk3_prediction=cp['rk3_prediction_error'] <= TOL_PRED)
        else:
            checks = dict(initial=result['initial']['ok'], complete=complete, positive_density=positive,
                          positive_dt_limits=positive_limits,
                          cfl=result['cfl']['max_dt_over_limit'] is not None and
                          result['cfl']['max_dt_over_limit'] <= 1 + 1e-10,
                          budget_identity=result['budget']['identity_residual'] <= TOL_RES)
            checks['divB'] = max(final['divB_normalized'], result['conservation']['divB_max']) <= TOL_DIVB
        result['checks'] = checks
        result['ok'] = all(checks.values())
        result['outcome'] = 'pass' if result['ok'] else ('fail' if complete else 'incomplete')
    except (OSError, ValueError, KeyError, IndexError, ArithmeticError) as exc:
        result['error'] = '%s: %s' % (type(exc).__name__, exc)
    return result


def field_difference(a, b):
    """Compare complete CP final restarts at identical physical grid points."""
    ga, gb = grid_of(a), grid_of(b)
    sa, _ = latest_restart(a, ga)
    sb, _ = latest_restart(b, gb)
    ra, ua, ba = gen_ic.real_from_state(ga, *sa[:3])
    rb, ub, bb = gen_ic.real_from_state(gb, *sb[:3])
    if any(nb % na for na, nb in zip(ga.nl, gb.nl)):
        raise ValueError('CP grids are not nested')
    step = tuple(nb//na for na, nb in zip(ga.nl, gb.nl))
    sample = (slice(None, None, step[0]), slice(None, None, step[2]), slice(None, None, step[1]))
    info = json.loads((Path(a) / 'case.json').read_text())
    amplitude = float(info['amp'])*float(info.get('B0', 1.0))
    return max(float(np.max(np.abs(x-y[sample]))) for va, vb in ((ua, ub), (ba, bb))
               for x, y in zip(va, vb))/amplitude


def comparisons(cases, root):
    cp = {k: r for k, r in cases.items() if r['info']['batch'] == 'cp'}
    checks = {}
    def select(beta, setting, N, n_p):
        return [(k, r) for k, r in cp.items() if
                (r['info']['beta0'], r['info']['setting'], r['info']['nl'][0], r['info']['n_p']) ==
                (beta, setting, N, n_p)]
    for beta in sorted({r['info']['beta0'] for r in cp.values()}):
        for setting in ('ideal', 'default'):
            seq = [select(beta, setting, 16, n_p) for n_p in (400, 800, 1600)]
            ready = all(len(x) == 1 and x[0][1].get('complete') and 'cp' in x[0][1] for x in seq)
            key = 'dt3 beta=%g %s' % (beta, setting)
            check = dict(complete=ready, ok=False)
            if ready:
                errors = [x[0][1]['cp']['exact_error'] for x in seq]
                ratios = [errors[i]/errors[i+1] if errors[i+1] > 0 else None for i in range(2)]
                check.update(errors=errors, ratios=ratios,
                             ok=all(r is not None and DT3[0] <= r <= DT3[1] for r in ratios))
            checks[key] = check
            pair = [select(beta, setting, N, 400) for N in (16, 32)]
            checks['N beta=%g %s' % (beta, setting)] = pair_check(pair, root, TOL_N)
        for N, n_p in ((16, 400), (16, 800), (16, 1600), (32, 400)):
            pair = [select(beta, setting, N, n_p) for setting in ('ideal', 'default')]
            checks['default beta=%g N%d p%d' % (beta, N, n_p)] = pair_check(pair, root, TOL_DEFAULT)
    turb = {}
    for beta in sorted({r['info']['beta0'] for r in cases.values() if r['info']['batch'] == 'turb'}):
        runs = sorted(((r['info']['nl'][0], r) for r in cases.values() if
                       r['info']['batch'] == 'turb' and r['info']['beta0'] == beta and r['complete']),
                      key=lambda x: x[0])
        pairs = []
        for (na, a), (nb, b) in zip(runs, runs[1:]):
            values = {}
            for q in ('rho_min', 'rho_max', 'E_K', 'E_M_fluc', 'Ms', 'beta_eff'):
                av, bv = a['final'][q], b['final'][q]
                values[q] = abs(av-bv)/abs(bv) if bv else None
            pairs.append(dict(N=[na, nb], relative_differences=values))
        turb[str(beta)] = dict(descriptive_only=True, pairs=pairs)
    return checks, turb


def pair_check(pair, root, tolerance):
    ready = all(len(x) == 1 and x[0][1].get('complete') for x in pair)
    result = dict(complete=ready, tolerance=tolerance, ok=False)
    if ready:
        difference = field_difference(root / pair[0][0][0], root / pair[1][0][0])
        result.update(difference=difference, ok=difference <= tolerance)
    return result


def analyze_root(root):
    root = Path(root)
    files = [root / 'case.json'] if (root / 'case.json').exists() else sorted(root.rglob('case.json'))
    cases = {str(path.parent.relative_to(root)): analyze_case(path.parent) for path in files}
    checks, turb = comparisons(cases, root)
    judged = [r for r in cases.values() if r['info']['batch'] != 'calib']
    return dict(criteria=dict(TOL_INV=TOL_INV, TOL_DIVB=TOL_DIVB, TOL_PRED=TOL_PRED,
                              TOL_DEFAULT=TOL_DEFAULT, TOL_N=TOL_N, TOL_RES=TOL_RES, DT3=DT3),
                cases=cases, cp_comparisons=checks, turbulence_N_comparisons=turb,
                complete=bool(judged) and all(r['complete'] for r in judged),
                ok=bool(judged) and all(r['ok'] for r in judged) and all(c['ok'] for c in checks.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    result = analyze_root(args.root)
    for name, run in result['cases'].items():
        timing_result = run.get('timing', {})
        print('%-48s %-10s status=%s steps=%s wall/step=%s' %
              (name, run['outcome'], run['status'], timing_result.get('completed_steps', 0),
               timing_result.get('wall_per_step')))
        if 'error' in run:
            print('  ' + run['error'])
    for name, check in result['cp_comparisons'].items():
        print('%-48s %s' % (name, 'PASS' if check['ok'] else 'FAIL/INCOMPLETE'))
    print('lowbeta:', 'PASS' if result['ok'] else 'FAIL/INCOMPLETE/MEASUREMENT ONLY')
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
