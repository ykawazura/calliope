#!/usr/bin/env python3
"""Short NP4 timing pairs for the matched, nonrelativistic OT2D parent.

Run generation and tests on TSUBAME, not on the local machine:
    python -I gen_ot2d_parent_calib.py [--out DIR] [--grids 128,256]

Four cases (N=128,256; 10/110 steps) use the existing parent binary and
2x2 pencils in the x-y plane. dt=.0005*initial dt_adv uses x and y only.
These nearly static probes measure initial-state cost, not OT accuracy.
The parent's dedicated min/max solve timer is distinct from its proc0
"Advance steps" timer. Its executed header must be checked by the analyzer.

The C path stores (ln rho,rho*u,B), with no density floor: advance.F90
constructs rho=exp(w_r(:,:,:,ilnrho)), and rejects unsupported formulations.
The input parameter rho_min is not applied there; it is not a floor in this
path. See MHD_COMP_ISOTH/advance.F90:483,706 and params.F90:142,154.
ParentMap.dt_adv includes all three axes, so it is deliberately not used.

Only a new or empty directory is accepted. Existing SR calib/calib4 paths
and their descendants are reserved. Successful generation writes the list
cases_parent_calib.txt in decreasing N and adjacent short/long order.
gates_parent_calib.json and case.json retain the static checks and hashes.
"""
import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
import cutoff as K            # noqa: E402
import gen_ot2d as O          # noqa: E402
import isoth_rhs3d as P       # noqa: E402
import srmhd_rhs3d as S3      # noqa: E402

G, C = P.PG, P.PC
md5, hashes = O.md5, O.hashes
GRIDS = (128, 256)
NSTEPS = (10, 110)
NPROC = 4
MPI_DIMS = (2, 2)
EXE = 'bin/calliope_isoth_tsubame'
EXE_MD5 = '7211774cbc643347c031334c6ced5862'
DT_FACTOR = 0.001*0.5
DEFAULT_OUT = HERE.parent / 'runs/ot2d/parent_calib4'
PROTECTED_OUT = (HERE.parent / 'runs/ot2d/calib', HERE.parent / 'runs/ot2d/calib4')
TOL_GEOMETRY = O.TOL_GEOMETRY
TOL_PHYSICAL = 1e-12
CS2 = 1.0
UNITS = dict(length='box side 2*pi in each direction', density_reference=1.0,
             sound_speed=1.0, time='parent time; no epsilon rescaling',
             means='full N*N*2 grid; uniform in z', beta_lab='2*cs2*mean(rho)/mean(B^2)',
             integrals='full box volume (2*pi)^3, including inactive direction',
             E_int='integral cs2*rho*(lnrho-1) dV', state='lnrho,rho*u,B')


def case_name(N, nstep):
    return 'parent_N%d_n%d' % (N, nstep)


def expected_case(N, nstep):
    """Canonical scalar specification; excludes state-derived dt and diagnostics."""
    if isinstance(N, bool) or not isinstance(N, (int, np.integer)) or N < 16 or N % 16:
        raise ValueError('N must be a multiple of 16, at least 16')
    if isinstance(nstep, bool) or nstep not in NSTEPS:
        raise ValueError('unsupported parent calibration step count')
    layout = O.layout_guard(N, N, 2, nproc=NPROC, dims=MPI_DIMS)
    g = O.G.Grid(N, N, 2)
    ch = K.hyper_coeff(g)
    return dict(test='OT2D_parent_calib', phase='parent_calib', code='parent',
                case=case_name(N, nstep), N=int(N), grid=[int(N), int(N), 2],
                nproc=NPROC, nstep=int(nstep), cs2=CS2, beta0=2*CS2, c_h=ch,
                hyper=S3.hyper(ch), k_c=K.kmax_of(g), dt_factor=DT_FACTOR,
                mpi=dict(dim_decomp=2, dim1=MPI_DIMS[0], iproc=MPI_DIMS[0], jproc=MPI_DIMS[1]),
                layout=layout, exe=EXE, exe_md5=EXE_MD5,
                numerics=dict(formulation='C', mass_correction=False, filter_lnrho=False,
                              filter_mom=True, filter_mag=True),
                dissipation=dict(C_shock=0.0, C_eta=0.0, svv_eps0=0.0, nu=0.0, eta=0.0, lmd=0.0),
                units=UNITS, calibration_only=True, expected_out3d_records=0)


def primitive_fields(g):
    zero = np.zeros_like(g.X)
    rho = np.ones_like(g.X)
    u = (-np.sin(g.Y), np.sin(g.X), zero)
    B = (-math.sqrt(0.6)*np.sin(g.Y), math.sqrt(0.6)*np.sin(2*g.X), zero)
    return rho, u, B


def primitive_summary(g, rho, u, B):
    """Parent conservation columns, plus scalar primitive diagnostics."""
    u, B = np.asarray(u), np.asarray(B)
    u2, B2 = np.sum(u*u, axis=0), np.sum(B*B, axis=0)
    volume = g.Lx*g.Ly*g.Lz
    ek = float(volume*np.mean(0.5*rho*u2))
    eb = float(volume*np.mean(0.5*B2))
    ei = float(volume*np.mean(CS2*rho*(np.log(rho)-1)))
    return dict(rho_min=float(rho.min()), rho_max=float(rho.max()), rho_mean=float(rho.mean()),
                lnrho_absmax=float(np.abs(np.log(rho)).max()), u_max=float(np.sqrt(u2.max())),
                u_rms=float(np.sqrt(u2.mean())), B_rms=float(np.sqrt(B2.mean())),
                beta_lab=float(2*CS2*rho.mean()/B2.mean()), uz_absmax=float(np.abs(u[2]).max()),
                Bz_absmax=float(np.abs(B[2]).max()), mass=float(volume*rho.mean()),
                momentum=[float(volume*np.mean(rho*v)) for v in u],
                E_kin=ek, E_mag=eb, E_int=ei, E_total=ek+eb+ei)


def inspect_state(g, m, u):
    """Recover the parent primitives and check the initial OT, geometry and CFL."""
    rho0, v0, B0 = primitive_fields(g)
    rec = dict(finite=bool(np.isfinite(u).all()), positive_density=False,
               expected=primitive_summary(g, rho0, v0, B0), active_axes=['x', 'y'], fails=[])
    if not rec['finite']:
        rec['fails'].append('nonfinite conserved state')
        rec['pass_'] = False
        return rec
    with np.errstate(over='ignore', divide='ignore', invalid='ignore'):
        p = m.prim(u)
    rec['positive_density'] = bool(np.isfinite(p['rho']).all() and np.all(p['rho'] > 0))
    rec['finite'] = bool(all(np.isfinite(p[k]).all() for k in ('rho', 'v', 'B', 'w')))
    if not rec['positive_density'] or not rec['finite']:
        rec['fails'].append('nonpositive or nonfinite parent primitives')
        rec['pass_'] = False
        return rec
    rec['actual'] = primitive_summary(g, p['rho'], p['v'], p['B'])
    rec['primitive_errors'] = dict(rho_absmax=float(np.abs(p['rho']-rho0).max()),
                                   u_absmax=float(np.abs(p['v']-np.asarray(v0)).max()),
                                   B_absmax=float(np.abs(p['B']-np.asarray(B0)).max()))
    # Same normalization and filtered derivative as get_divb_err in the
    # parent's advance.F90: rms/divisor and max/divisor, with k_N=sqrt(kd2_max).
    div = g.ifft(1j*(m.kxd*u[4]+m.kyd*u[5]+m.kzd*u[6])*m.bfilt)
    kn = math.sqrt(m.kd2_max)
    Bnorm = np.sqrt(np.sum(p['B']**2, axis=0))
    rec['geometry'] = dict(
        divb_rms=float(np.sqrt(np.mean(div*div))/max(np.sqrt(np.mean(Bnorm*Bnorm)), S3.TINY)/kn),
        divb_max=float(np.abs(div).max()/max(float(Bnorm.max()), S3.TINY)/kn),
        inactive_coeff_absmax=float(np.abs(u[:, :, 1, :]).max()),
        inactive_real_absmax=float(np.abs(p['w'][:, :, 1, :]-p['w'][:, :, 0, :]).max()),
        uz_relative=float(np.abs(p['v'][2]).max()/max(float(np.abs(p['v']).max()), S3.TINY)),
        Bz_relative=float(np.abs(p['B'][2]).max()/max(float(np.abs(p['B']).max()), S3.TINY)),
        mz_relative=float(np.abs(u[3]).max()/max(float(np.abs(u[1:4]).max()), S3.TINY)))
    for key, value in rec['geometry'].items():
        if not math.isfinite(value) or value > TOL_GEOMETRY:
            rec['fails'].append('%s exceeds geometry tolerance' % key)
    for key, value in rec['primitive_errors'].items():
        if not math.isfinite(value) or value > TOL_PHYSICAL:
            rec['fails'].append('%s exceeds primitive tolerance' % key)
    if not math.isclose(rec['actual']['beta_lab'], 10/3, rel_tol=TOL_PHYSICAL):
        rec['fails'].append('initial mean beta differs from 10/3')
    speeds = [float(s) for s in m.speeds(p)]
    adv = 0.5/(speeds[0]/(g.Lx/g.nlx)+speeds[1]/(g.Ly/g.nly))
    dt = DT_FACTOR*adv
    rec.update(speeds=speeds, dt_adv0=adv, dt=dt, dt_over_adv=dt/adv)
    if not (all(math.isfinite(s) and s > 0 for s in speeds) and math.isfinite(dt) and 0 < dt <= adv):
        rec['fails'].append('initial two-dimensional CFL fails')
    rec['pass_'] = not rec['fails']
    return rec


def setup(N):
    meta = expected_case(N, NSTEPS[0])
    # The SR Grid supplies dV required by ParentMap's S3.Map base class;
    # its wave numbers and FFT normalization match the parent IC Grid.
    g = O.G.Grid(N, N, 2)
    rho, v, B = primitive_fields(g)
    m = P.ParentMap(g, CS2, meta['hyper'])
    u = m.state(*G.state_from_real(g, np.log(rho), v, B))
    return g, m, u, inspect_state(g, m, u)


def input_parameters(N, nstep, dt):
    """Arguments for the existing parent C.make_nml/write_case, without nproc."""
    meta = expected_case(N, nstep)
    if isinstance(dt, bool):
        raise ValueError('dt must be finite and positive')
    try:
        dt = float(dt)
    except (TypeError, ValueError) as err:
        raise ValueError('dt must be finite and positive') from err
    if not math.isfinite(dt) or dt <= 0:
        raise ValueError('dt must be finite and positive')
    return dict(mpi=dict(dim_decomp=2, dim1=MPI_DIMS[0]),
                box=dict(nlx=int(N), nly=int(N), nlz=2, pruned=False),
                time=dict(dt=float(dt), nstep=int(nstep)),
                phys=dict(dict(beta0=meta['beta0']), **meta['hyper']),
                num=dict(formulation="'C'", mass_correction=False, filter_lnrho=False,
                         filter_mom=True, filter_mag=True),
                shock=dict(C_shock=0.0, C_eta=0.0), svv=dict(svv_eps0=0.0),
                isoth_diag=dict(write_intvl_cons=0.0, write_intvl_1D=0.0, write_intvl_planes=0.0, budget=True),
                diag=dict(write_intvl=0.0, write_intvl_2D=0.0, write_intvl_3D=0.0), ic=('restart', {}))


def generate(out, grids=GRIDS):
    out = Path(out).resolve()
    for protected in PROTECTED_OUT:
        protected = protected.resolve()
        if out == protected or protected in out.parents:
            raise ValueError('SR calibration directory and its descendants are reserved')
    grids = tuple(grids)
    if not grids or len(set(grids)) != len(grids):
        raise ValueError('grids must be nonempty without duplicates')
    for N in grids:
        expected_case(N, NSTEPS[0])
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError('output directory exists and is not empty')
    out.mkdir(parents=True, exist_ok=True)
    records, paths = [], []
    for N in sorted(grids, reverse=True):
        g, m, u, initial = setup(N)
        if not initial['pass_']:
            raise ValueError('initial gates failed: ' + '; '.join(initial['fails']))
        for nstep in NSTEPS:
            meta = expected_case(N, nstep)
            path = out / meta['case']
            C.write_case(str(path), nproc=NPROC, header='OT2D parent timing probe: '+meta['case'],
                         **input_parameters(N, nstep, initial['dt']))
            G.write_restart(str(path/'ic'), g, u[0], tuple(u[1:4]), tuple(u[4:7]))
            lk, mk, bk, tt = G.read_restart(str(path/'ic'), g)
            readback = m.state(lk, mk, bk)
            state = inspect_state(g, m, readback)
            times = np.atleast_1d(np.loadtxt(path/'ic/time.dat', skiprows=1))
            exact = bool(tt == 0 and times.shape == (2,) and np.array_equal(times, [0., 0.])
                         and readback.shape == u.shape and readback.dtype == u.dtype
                         and readback.tobytes() == u.tobytes())
            fails = list(state['fails'])
            if not exact:
                fails.append('restart roundtrip differs bytewise')
            cfl = bool(state.get('dt_adv0') == initial['dt_adv0'] and
                       state.get('dt') == initial['dt'] and 0 < initial['dt'] <= initial['dt_adv0'])
            if not cfl:
                fails.append('initial two-dimensional CFL or readback differs')
            infile = path/'calliope.in'
            meta.update(dt=initial['dt'], dt_adv0=initial['dt_adv0'], t_end=nstep*initial['dt'],
                        initial=state, ic_md5=hashes(path/'ic'), calliope_in_md5=md5(infile),
                        gates=dict(finite=state['finite'], positive_density=state['positive_density'],
                                   readback_equal=exact, mpi_layout=meta['layout']['pass_'], initial_cfl=cfl,
                                   fails=fails, pass_=not fails))
            (path/'exe').write_text(EXE+'\n')
            (path/'case.json').write_text(json.dumps(meta, indent=1)+'\n')
            records.append(dict(case=meta['case'], pass_=not fails, fails=fails,
                                readback_equal=exact, mpi_layout=meta['layout']['pass_'], initial_cfl=cfl))
            paths.append(path)
        del g, m, u, initial
    gates = dict(test='OT2D_parent_calib', phase='parent_calib', case_count=len(records), nproc=NPROC,
                 pass_=all(r['pass_'] for r in records), cases=records,
                 failed_cases=[r['case'] for r in records if not r['pass_']])
    (out/'gates_parent_calib.json').write_text(json.dumps(gates, indent=1)+'\n')
    if gates['pass_']:
        (out/'cases_parent_calib.txt').write_text(''.join(os.path.relpath(p, ROOT)+'\n' for p in paths))
    return gates, paths


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--out', type=Path, default=DEFAULT_OUT)
    ap.add_argument('--grids', default=','.join(str(N) for N in GRIDS))
    args = ap.parse_args(argv)
    try:
        gates, paths = generate(args.out, tuple(int(x.strip()) for x in args.grids.split(',')))
    except ValueError as err:
        print(str(err), file=sys.stderr)
        return 1
    print('%d parent calibration inputs; static gates %s' % (len(paths), 'PASS' if gates['pass_'] else 'FAIL'))
    return 0 if gates['pass_'] else 1


if __name__ == '__main__':
    sys.exit(main())
