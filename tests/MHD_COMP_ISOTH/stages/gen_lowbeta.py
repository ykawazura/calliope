#!/usr/bin/env python3
"""Independent low-beta cases; never regenerate or edit the paper's 589 cases.

  python3 gen_lowbeta.py cp    --root tests/MHD_COMP_ISOTH/runs/lowbeta_20261202
  python3 gen_lowbeta.py calib --root ... [--sizes 64 128]
  python3 gen_lowbeta.py turb  --root ... [--sizes 64 128]
  python3 gen_lowbeta.py check --root ...

All fields use rho0=B0=1 and cs^2=beta0/2.  Physical sonic Mach number
and absolute velocity amplitude are stored separately. Existing directories
are refused, including incomplete generations, to protect simulation output.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

import gen_ic
import gen_stage4 as g4

BETAS = (2.0, 0.1, 0.01)
DEFAULT_ROOT = Path(__file__).resolve().parents[1] / 'runs' / 'lowbeta_20261202'
CRITERIA = {
    'version': 1,
    'cp': {'rho_parallel_invariance': 1e-12, 'divB': 1e-13,
           'rk3_prediction': 1e-11, 'ideal_default_difference': 1e-10,
           'same_dt_grid_difference': 1e-12, 'time_error_ratio': [7.0, 9.0]},
    'turb': {'budget_algebra_residual': 1e-10, 'divB': 1e-13,
             'dt_over_limit': 1.0 + 1e-10,
             'mass_drift': 'report; log-density scheme is not exactly conservative',
             'resolution': 'report 64/128 differences; no new K judgment'},
}


def tag(beta):
    return 'b' + ('%g' % beta).replace('.', 'p')


def initial_metrics(g, state, cs):
    """Measure the written, projected state, not the unprojected input arrays."""
    rho, u, b = gen_ic.real_from_state(g, *state)
    mean_b = [float(np.mean(v)) for v in b]
    u2 = sum(v*v for v in u)
    b2 = sum(v*v for v in b)
    db2 = sum((v-m)**2 for v, m in zip(b, mean_b))
    B0 = float(np.linalg.norm(mean_b))
    return dict(rho_min=float(rho.min()), rho_max=float(rho.max()),
                urms=float(np.sqrt(np.mean(u2))),
                dB_rms=float(np.sqrt(np.mean(db2))), mean_B=mean_b,
                Ms=float(np.sqrt(np.mean(u2))/cs),
                MA=float(np.sqrt(np.mean(u2))/B0),
                beta_eff=float(2*cs*cs*np.mean(rho)/np.mean(b2)),
                max_magnetic_to_thermal_pressure=float(np.max(b2/(2*rho*cs*cs))),
                E_K=float(np.mean(rho*u2)/2), E_dB=float(np.mean(db2)/2),
                divB_max=float(np.max(np.abs(g.div_d(state[2])))))


def checksums(case):
    rows = []
    for f in sorted((case/'ic').glob('*.dat')):
        rows.append('%s  %s' % (hashlib.md5(f.read_bytes()).hexdigest(), f.relative_to(case)))
    (case/'generated.md5').write_text('\n'.join(rows)+'\n')


def emit(case, g, fields, info, time, *, setting='default', cons=0.0, planes=0.0):
    if case.exists():
        raise FileExistsError('refusing existing case: %s' % case)
    state = gen_ic.state_from_real(g, *fields)
    cs = math.sqrt(info['beta0']/2)
    metrics = initial_metrics(g, state, cs)
    assert abs(metrics['Ms']-info['Ms']) < 2e-13
    assert metrics['divB_max'] < 1e-13
    info = dict(info, cs=cs, B0=1.0, initial=metrics,
                urms=metrics['urms'], dB_rms=metrics['dB_rms'],
                dt=float(time['dt']), nrun=int(time['nstep']),
                setting=setting, criteria_version=CRITERIA['version'])
    ideal = setting == 'ideal'
    g4.ic_case(str(case), g, state, 1,
               dict(nlx=g.nlx, nly=g.nly, nlz=g.nlz, lx=1.0, ly=1.0, lz=1.0),
               header='Independent low-beta validation (gen_lowbeta.py v1)', info=info,
               phys=dict(beta0=info['beta0']), time=time,
               shock=dict(C_shock=0.0 if ideal else 2.0, C_eta=0.0),
               svv=dict(svv_eps0=0.0 if ideal else 0.5, svv_mass=True),
               isoth_diag=dict(write_intvl_cons=cons, write_intvl_planes=planes, budget=True),
               diag=dict(write_intvl_3D=0.0), estimate=True)
    (case/'ngpu').write_text('1\n')
    if info['batch'] == 'turb':
        (case/'t_end').write_text('%.17g\n' % info['t_end'])
    checksums(case)
    return case


def cp_cases(root):
    cases = []
    kvec = (1, 0, 1)
    basis = g4.cp_basis(kvec)
    T = 2*math.pi/math.sqrt(2)
    for beta in BETAS:
        cs = math.sqrt(beta/2)
        amp = 0.1*cs
        for setting in ('ideal', 'default'):
            for N, n_p in ((16, 400), (16, 800), (16, 1600), (32, 400)):
                g = gen_ic.Grid(N, 2, N)
                fields = g4.cp_fields(g, kvec, amp, basis)
                dt = T/n_p
                assert dt < g4.cfl_dt(g, *fields, cs2=cs*cs)
                info = dict(batch='cp', beta0=beta, Ms=0.1, N=N,
                            kvec=list(kvec), basis=[v.tolist() for v in basis],
                            amp=amp, T=T, nper=1, n_p=n_p, t_end=T)
                cases.append(emit(root/'cp'/('%s_N%d_%s_p%d' % (tag(beta), N, setting, n_p)),
                                  g, fields, info, dict(dt=dt, nstep=n_p), setting=setting))
    return cases


def turb_cases(root, sizes, calibration=False):
    cases = []
    batch = 'calib' if calibration else 'turb'
    for beta in BETAS:
        cs = math.sqrt(beta/2)
        for N in sizes:
            g = gen_ic.Grid(N, N, N)
            fields, tinfo = g4.turb_fields(g, cs, dB=cs)
            tau0 = math.pi/cs
            dt = 0.25*g4.cfl_dt(g, *fields, cs2=cs*cs)
            info = dict(batch=batch, beta0=beta, Ms=1.0, N=N,
                        tau0=tau0, t_end=2*tau0,
                        seed=tinfo['seed'], sigma_c=tinfo['sigma_c'], H_m=tinfo['H_m'])
            if calibration:
                info['t_end'] = None
                time = dict(dt=dt, nstep=50, reset_method="'decrement'")
            else:
                time = dict(dt=dt, nstep=10000000, reset_method="'track'", t_end=2*tau0)
                info.update(track=True, to_t_end=True)
            cases.append(emit(root/batch/('%s_N%d' % (tag(beta), N)), g, fields, info, time,
                              cons=0.0 if calibration else tau0/100,
                              planes=0.0))
    return cases


def check(root):
    found = sorted(root.glob('*/*/case.json'))
    if not found:
        raise ValueError('no cases under %s' % root)
    for f in found:
        m = json.loads(f.read_text())
        g = gen_ic.Grid(*m['nl'])
        *state, tt = gen_ic.read_restart(str(f.parent/'ic'), g)
        measured = initial_metrics(g, state, m['cs'])
        assert abs(measured['Ms']-m['Ms']) < 2e-13, str(f)
        assert abs(m['cs']**2-m['beta0']/2) < 1e-15
        assert measured['divB_max'] < 1e-13
        assert measured['rho_min'] > 0 and measured['rho_max'] == 1
        if m['batch'] in ('turb', 'calib'):
            assert abs(measured['E_K']/measured['E_dB']-1) < 2e-13
            assert abs(measured['beta_eff']-m['beta0']/(1+m['beta0']/2)) < 2e-13
        for row in (f.parent/'generated.md5').read_text().splitlines():
            digest, rel = row.split()
            assert hashlib.md5((f.parent/rel).read_bytes()).hexdigest() == digest
    print('initial conditions: PASS (%d cases)' % len(found))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('batch', choices=('cp', 'calib', 'turb', 'check'))
    parser.add_argument('--root', type=Path, default=DEFAULT_ROOT)
    parser.add_argument('--sizes', type=int, nargs='+', choices=(64, 128), default=[64, 128])
    args = parser.parse_args()
    root = args.root.resolve()
    if args.batch == 'check':
        check(root)
        return
    root.mkdir(parents=True, exist_ok=True)
    criteria = root/'criteria.json'
    contents = json.dumps(CRITERIA, indent=2)+'\n'
    if criteria.exists() and criteria.read_text() != contents:
        raise ValueError('criteria differ: %s' % criteria)
    criteria.write_text(contents)
    cases = cp_cases(root) if args.batch == 'cp' else turb_cases(root, args.sizes, args.batch == 'calib')
    all_cases = sorted(f.parent for f in (root/args.batch).glob('*/case.json'))
    (root/(args.batch+'.txt')).write_text(''.join(str(c.relative_to(root))+'\n' for c in all_cases))
    print('%s: generated %d cases; list %s' % (args.batch, len(cases), root/(args.batch+'.txt')))


if __name__ == '__main__':
    main()
