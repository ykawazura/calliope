#!/usr/bin/env python3
"""Isolated low-beta sonic-Mach scan with a fixed magnetic initial field.

    python gen_lowbeta_mach.py calib --mach 1.5 --sizes 64
    python gen_lowbeta_mach.py turb  --mach 1.5 --sizes 64
    python gen_lowbeta_mach.py check

rho0=B0=1, cs=sqrt(beta0/2), deltaB_rms=cs, u_rms=Ms*cs.
Only velocity changes with Ms at a given beta and resolution. This generator
does not set cost/stop criteria or change the original low-beta criteria.
Existing cases, including partially generated directories, are refused.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

import gen_ic
import gen_lowbeta as gl
import gen_stage4 as g4
from analyze_stage1 import num, read_nml


STUDY = 'lowbeta_mach'
DEFAULT_ROOT = Path(__file__).resolve().parents[1] / 'runs' / 'lowbeta_mach_20261202'
DEFAULT_BETAS = (0.1, 0.01)
DEFAULT_MACHS = (1.5, 2.0)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def parameters(betas, machs, sizes):
    betas, machs, sizes = tuple(betas), tuple(machs), tuple(sizes)
    require(all(values for values in (betas, machs, sizes)), 'empty parameter list')
    for label, values in (('beta', betas), ('Mach', machs)):
        require(all(math.isfinite(x) and x > 0 for x in values), label + ' must be finite and positive')
    require(all(isinstance(n, int) and n >= 16 and n % 2 == 0 for n in sizes),
            'grid sizes must be even integers >= 16')
    require(all(len(set(values)) == len(values) for values in (betas, machs, sizes)),
            'duplicate parameter values')
    return betas, machs, sizes


def case_name(beta, mach, N):
    return '%s_M%s_N%d' % (gl.tag(beta), ('%g' % mach).replace('.', 'p'), N)


def generate_cases(root, betas=DEFAULT_BETAS, machs=DEFAULT_MACHS, sizes=(64,), calibration=False):
    root = Path(root)
    betas, machs, sizes = parameters(betas, machs, sizes)
    batch = 'calib' if calibration else 'turb'
    planned = [(root / batch / case_name(beta, mach, N), beta, mach, N)
               for beta in betas for mach in machs for N in sizes]
    # Refuse the whole request before writing any case if even one path exists.
    for case, _, _, _ in planned:
        if case.exists() or case.is_symlink():
            raise FileExistsError('refusing existing case: ' + case.name)
    for metadata in root.glob('*/*/case.json'):
        require(json.loads(metadata.read_text()).get('study') == STUDY,
                'refusing to mix another study into this root')
    created = []
    for case, beta, mach, N in planned:
        cs = math.sqrt(beta/2)
        urms = mach*cs
        g = gen_ic.Grid(N, N, N)
        fields, tinfo = g4.turb_fields(g, urms, dB=cs, B0=1.0)
        tau0 = math.pi/urms
        dt = 0.25*g4.cfl_dt(g, *fields, cs2=cs*cs)
        info = dict(batch=batch, study=STUDY, study_version=1,
                    beta0=float(beta), Ms=float(mach), N=N, tau0=tau0,
                    t_end=None if calibration else 2*tau0,
                    seed=tinfo['seed'], sigma_c=tinfo['sigma_c'], H_m=tinfo['H_m'],
                    magnetic_amplitude_rule='deltaB_rms=cs; independent of sonic Mach number',
                    kinetic_to_fluctuation_magnetic_energy_ratio=mach*mach)
        if calibration:
            time = dict(dt=dt, nstep=50, reset_method="'decrement'")
        else:
            time = dict(dt=dt, nstep=10000000, reset_method="'track'", t_end=2*tau0)
            info.update(track=True, to_t_end=True)
        created.append(gl.emit(case, g, fields, info, time,
                               cons=0.0 if calibration else tau0/100, planes=0.0))
    return created


def check_hashes(case):
    expected = {'ic/' + name + '.dat' for name in gen_ic.NAMES} | {'ic/time.dat'}
    rows = (case / 'generated.md5').read_text().splitlines()
    got = set()
    for row in rows:
        digest, relative = row.split()
        require(relative in expected and relative not in got, 'invalid IC hash manifest: ' + case.name)
        require(hashlib.md5((case / relative).read_bytes()).hexdigest() == digest,
                'IC hash mismatch: ' + case.name + '/' + relative)
        got.add(relative)
    require(got == expected, 'incomplete IC hash manifest: ' + case.name)
    require({p.name for p in (case / 'ic').glob('*.dat')} == {Path(p).name for p in expected},
            'unexpected IC files: ' + case.name)


def check(root):
    """Verify physical ICs, metadata, hashes and the fixed-B/velocity-only scan."""
    root = Path(root)
    files = sorted(root.glob('*/*/case.json'))
    require(bool(files), 'no Mach-scan cases found')
    references = {}
    for metadata in files:
        info = json.loads(metadata.read_text())
        case = metadata.parent
        require(info.get('study') == STUDY, 'unexpected study: ' + case.name)
        require(info['batch'] in ('calib', 'turb'), 'unexpected batch: ' + case.name)
        beta, mach, N = float(info['beta0']), float(info['Ms']), int(info['N'])
        parameters((beta,), (mach,), (N,))
        require(info['nl'] == [N, N, N], 'inconsistent grid metadata: ' + case.name)
        cs = math.sqrt(beta/2)
        require(math.isclose(float(info['cs']), cs, rel_tol=1e-13), 'inconsistent sound speed')
        nml = read_nml(case / 'calliope.in')
        require(math.isclose(num(nml['beta0']), beta, rel_tol=1e-13), 'input beta differs from metadata')
        require(info['seed'] == g4.TURB_SEED, 'unexpected random seed')
        g = gen_ic.Grid(N, N, N)
        lk, mk, bk, tt = gen_ic.read_restart(case / 'ic', g)
        require(tt == 0.0, 'IC restart time is not zero')
        state = (lk, mk, bk)
        measured = gl.initial_metrics(g, state, cs)
        require(all(math.isfinite(float(measured[q])) for q in
                    ('rho_min', 'rho_max', 'Ms', 'MA', 'urms', 'dB_rms', 'beta_eff', 'E_K', 'E_dB', 'divB_max')),
                'non-finite IC measurement')
        require(measured['rho_min'] == measured['rho_max'] == 1.0, 'initial density differs from one')
        require(np.allclose(measured['mean_B'], [0.0, 0.0, 1.0], atol=1e-13, rtol=0),
                'background magnetic field changed')
        for q, expected in (('Ms', mach), ('MA', mach*cs), ('urms', mach*cs), ('dB_rms', cs),
                            ('beta_eff', beta/(1+beta/2))):
            require(math.isclose(measured[q], expected, rel_tol=5e-13, abs_tol=1e-14),
                    'wrong physical ' + q + ': ' + case.name)
        require(measured['E_dB'] > 0 and
                math.isclose(measured['E_K']/measured['E_dB'], mach*mach, rel_tol=5e-13),
                'kinetic/fluctuation-magnetic energy ratio is not Ms^2')
        require(measured['divB_max'] < 1e-13, 'initial magnetic field is not divergence-free')
        require(math.isclose(float(info['tau0']), math.pi/(mach*cs), rel_tol=1e-13),
                'tau0 differs from pi/(Ms cs)')
        require(math.isclose(float(info['kinetic_to_fluctuation_magnetic_energy_ratio']), mach*mach,
                             rel_tol=1e-13), 'wrong energy-ratio metadata')
        for q in ('urms', 'dB_rms'):
            require(math.isclose(float(info[q]), measured[q], rel_tol=5e-13),
                    'wrong amplitude metadata: ' + q)
        for q in ('Ms', 'MA', 'beta_eff', 'E_K', 'E_dB'):
            require(math.isclose(float(info['initial'][q]), measured[q], rel_tol=5e-13, abs_tol=1e-14),
                    'stored initial measurement differs: ' + q)
        rho, u, b = gen_ic.real_from_state(g, *state)
        expected_dt = 0.25*g4.cfl_dt(g, np.log(rho), u, b, cs2=cs*cs)
        require(math.isclose(float(info['dt']), expected_dt, rel_tol=5e-13),
                'initial dt does not use the specified sound speed and fields')
        if info['batch'] == 'turb':
            require(info.get('track') is True and info.get('to_t_end') is True and info['nrun'] == 10000000,
                    'wrong turbulence integration metadata')
            require(math.isclose(float(info['t_end']), 2*float(info['tau0']), rel_tol=1e-13),
                    'turbulence duration is not two turnover times')
        else:
            require(info['t_end'] is None and info['nrun'] == 50, 'wrong calibration duration')
        check_hashes(case)
        # The B coefficients must be byte-identical at fixed beta and N,
        # across both batches and all requested sonic Mach numbers.
        key = (beta, N)
        if key not in references:
            references[key] = (case, mach)
        else:
            reference, reference_mach = references[key]
            for name in ('bx', 'by', 'bz'):
                require((case / 'ic' / (name+'.dat')).read_bytes() ==
                        (reference / 'ic' / (name+'.dat')).read_bytes(),
                        'magnetic IC changed with Mach number: ' + case.name)
            error, scale = 0.0, 0.0
            for name, current in zip(('mx', 'my', 'mz'), mk):
                ref = gen_ic._read_k(reference / 'ic' / (name+'.dat'), g)[0]/reference_mach
                error = max(error, float(np.max(np.abs(current/mach-ref))))
                scale = max(scale, float(np.max(np.abs(ref))))
            require(scale > 0 and error/scale <= 5e-13,
                    'momentum IC does not scale linearly with Mach number: ' + case.name)
    print('Mach-scan initial conditions: PASS (%d cases)' % len(files))
    return len(files)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('batch', choices=('calib', 'turb', 'check'))
    parser.add_argument('--root', type=Path, default=DEFAULT_ROOT)
    parser.add_argument('--betas', type=float, nargs='+', default=list(DEFAULT_BETAS))
    parser.add_argument('--mach', type=float, nargs='+', default=list(DEFAULT_MACHS))
    parser.add_argument('--sizes', type=int, nargs='+', choices=(64, 128), default=[64])
    args = parser.parse_args()
    root = args.root.resolve()
    if args.batch == 'check':
        check(root)
        return
    cases = generate_cases(root, args.betas, args.mach, args.sizes, args.batch == 'calib')
    # Rebuild from all existing cases so later additions cannot drop earlier
    # Mach numbers or resolutions from the job list.
    all_cases = sorted(path.parent for path in (root / args.batch).glob('*/case.json'))
    (root / (args.batch+'.txt')).write_text(''.join(str(c.relative_to(root))+'\n' for c in all_cases))
    print('%s: generated %d Mach-scan cases' % (args.batch, len(cases)))


if __name__ == '__main__':
    main()
