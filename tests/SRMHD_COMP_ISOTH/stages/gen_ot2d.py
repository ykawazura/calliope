#!/usr/bin/env python3
"""Inputs of stage 2a: short CPU timing pairs for the OT2D epsilon family.

Run tests and generation on TSUBAME, not on the local machine:
    python -I gen_ot2d.py --phase calib [--out DIR] [--grids 128,256,512]

Defaults to runs/ot2d/calib4. The 24 cases have N = 128,256,512, epsilon =
0.05,1/sqrt(5), quiet/active fields and 10/110 steps. Every case uses 4 MPI
ranks, dim_decomp=2, dim1=2 (2 by 2), the v2e binary, existing filters and RJD settings,
budget=T, no out3d, and dt = 0.001 * (0.5 dt_adv). These are performance
probes near the initial state, not tests of the physical evolution to t_p=6.
The active probe changes ln rho by +1.2 inside a radius-3-cell cylinder.

The input primitives are defined before Fourier truncation. state_from_prim
filters S and B; the recovered primitives of those stored coefficients can
differ at small N. expected and actual in case.json distinguish them, and
primitive_errors records the difference without imposing a low-N accuracy
claim. Static gates check recovery, geometry, magnetic divergence, the two
CFL bounds, the intended initial sensor branch, and exact restart readback.
They do not assert that the sensor branch persists over all timing steps.
The layout guard checks nonempty, in-bounds subarrays in both P3DFFT pencils;
this is an analytic prerequisite, not an MPI runtime test. The README
records the separate NP4 runtime calibration. The failed NP16 directory
runs/ot2d/calib is reserved and cannot be reused, even if empty.

Only a new or empty output directory is accepted. gates_calib.json is always
written after generation; cases_calib.txt is written only if every gate
passes. The list is relative to the repository root, with decreasing N,
then epsilon, quiet/active, and adjacent 10/110 pairs (short first). Small
--grids values are for generator tests; the production default is unchanged.
"""
import argparse
import hashlib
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
import gen_a1a3 as GA         # noqa: E402
import gen_ic as G            # noqa: E402
import srmhd_case as C        # noqa: E402
import srmhd_reg as R         # noqa: E402
import srmhd_rhs3d as S3      # noqa: E402

GRIDS = (128, 256, 512)
EPS = (0.05, 1/math.sqrt(5))
BRANCHES = ('quiet', 'active')
NSTEPS = (10, 110)
NPROC = 4
MPI_DIMS = (2, 2)
DEFAULT_OUT = HERE.parent / 'runs/ot2d/calib4'
FAILED_OUT = HERE.parent / 'runs/ot2d/calib'
EXE = 'bin/calliope_srmhd_v2e'
REG_C2, CFL_REG = 0.5, 2.0
DT_FACTOR = 0.001*0.5
JUMP, RADIUS = 1.2, 3.0
TOL_GEOMETRY = 1e-12
UNITS = dict(c=1.0, rho_reference=1.0, length='box side 2*pi in each direction',
             t_parent='eps*t', velocity_parent='v/eps', magnetic_parent='B/(eps*sqrt(h))',
             means='mean over the full N*N*2 grid; fields uniform in z',
             beta_lab='2*theta*mean(rho)/mean(B^2)', sigma_lab='mean(B^2/(h*rho))',
             sigma_com='mean(b^2/(h*rho))')


def md5(path):
    h = hashlib.md5()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def hashes(path):
    return {p.name: md5(p) for p in sorted(Path(path).iterdir()) if p.is_file()}


def partition_axis(n, p):
    """P3DFFT MapDataToProc: smaller chunks first, zero-based starts."""
    if not all(isinstance(v, (int, np.integer)) and v > 0 for v in (n, p)):
        raise ValueError('axis size and process count must be positive integers')
    q, r = divmod(int(n), int(p))
    sizes = [q]*(p-r) + [q+1]*r
    blocks, start = [], 0
    for size in sizes:
        blocks.append((start, size))
        start += size
    return blocks


def layout_guard(nlx, nly, nlz, nproc=NPROC, dims=MPI_DIMS):
    """Check every pencil's MPI subarray, without calling MPI or evolving a state.

    setup(nly,nlz,nlx), STRIDE1: logical real pencils are (y,z/i,x/j),
    Fourier pencils (x,z/j,(y/2+1)/i). Metadata uses the actual array/file
    order (x,z,y) and (x,z,ky). Coordinates enumerate all processes without
    assuming a particular MPI Cartesian world-rank reordering.
    """
    values = (nlx, nly, nlz, nproc) + tuple(dims)
    if len(dims) != 2 or not all(isinstance(v, (int, np.integer)) and v > 0 for v in values):
        raise ValueError('grid, nproc and two pencil dimensions must be positive integers')
    nlx, nly, nlz, nproc = map(int, (nlx, nly, nlz, nproc))
    iproc, jproc = map(int, dims)
    if iproc*jproc != nproc:
        raise ValueError('pencil dimension product must equal nproc')
    real = dict(axes=['x', 'z', 'y'], sizes=[nlx, nlz, nly], subarrays=[])
    fourier = dict(axes=['x', 'z', 'ky'], sizes=[nlx, nlz, nly//2+1], subarrays=[])
    zi, xj = partition_axis(nlz, iproc), partition_axis(nlx, jproc)
    zj, yi = partition_axis(nlz, jproc), partition_axis(nly//2+1, iproc)
    for i in range(iproc):
        for j in range(jproc):
            real['subarrays'].append(dict(coords=[i, j], starts=[xj[j][0], zi[i][0], 0],
                                           subsizes=[xj[j][1], zi[i][1], nly]))
            fourier['subarrays'].append(dict(coords=[i, j], starts=[0, zj[j][0], yi[i][0]],
                                              subsizes=[nlx, zj[j][1], yi[i][1]]))
    for name, pencil in (('real', real), ('fourier', fourier)):
        volume = 0
        for block in pencil['subarrays']:
            if not all(size > 0 and 0 <= start and start+size <= total
                       for total, start, size in zip(pencil['sizes'], block['starts'], block['subsizes'])):
                raise ValueError('%s pencil has empty or out-of-bounds subarray at %s' % (name, block['coords']))
            volume += math.prod(block['subsizes'])
        if volume != math.prod(pencil['sizes']):
            raise ValueError('%s pencil does not cover the global array' % name)
    return dict(setup_axes=['y', 'z', 'x'], setup_sizes=[nly, nlz, nlx], stride1=True,
                dims=[iproc, jproc], nproc=nproc, starts_base=0,
                partition='q=n//p,r=n%p; [q]*(p-r)+[q+1]*r',
                real=real, fourier=fourier, pass_=True)


def parameters(eps):
    eps = float(eps)
    if not (math.isfinite(eps) and 0 < eps < 0.5):
        raise ValueError('epsilon must be finite and strictly between 0 and 0.5')
    den = 1 - 4*eps**2
    return dict(eps=eps, theta=eps**2/den, h=1/den, a=eps)


def case_name(N, eps, branch, nstep):
    tag = 'e005' if eps == EPS[0] else ('e1sqrt5' if eps == EPS[1]
                                      else 'e' + ('%.12g' % eps).replace('.', 'p'))
    return '%s_%s_N%d_n%d' % (branch, tag, N, nstep)


def bounds(g):
    """CFL bounds of the code, including full derivative modes for dt_reg."""
    m = S3.Map(g, 1.0)
    active = [L/n for n, L in ((g.nlx, g.Lx), (g.nly, g.Ly), (g.nlz, g.Lz)) if n > 2]
    delta = active[0]
    k2max = float(sum(np.max(k*k) for k in (m.kxd, m.kyd, m.kzd)))
    return dict(dt_adv=GA.dt_adv(g), dt_reg=CFL_REG/(REG_C2*delta*k2max),
                Delta=delta, K2max=k2max,
                Delta_equal=all(abs(x - delta) <= TOL_GEOMETRY*delta for x in active))


def expected_case(N, eps, branch, nstep):
    """Scalar metadata shared with the timing analysis; no state generation."""
    if branch not in BRANCHES or nstep not in NSTEPS:
        raise ValueError('unsupported calibration branch or step count')
    if not isinstance(N, (int, np.integer)) or N < 16 or N % 16:
        raise ValueError('N must be a positive multiple of 16, at least 16')
    layout = layout_guard(N, N, 2, nproc=NPROC, dims=MPI_DIMS)
    g = G.Grid(N, N, 2)
    p, b = parameters(eps), bounds(g)
    ch = p['eps']*K.hyper_coeff(g)
    dt = DT_FACTOR*b['dt_adv']
    b.update(dt_over_adv=dt/b['dt_adv'], dt_over_reg=dt/b['dt_reg'])
    return dict(test='OT2D_calib', phase='calib', case=case_name(N, p['eps'], branch, nstep),
                N=int(N), eps=p['eps'], branch=branch, field=branch, grid=[int(N), int(N), 2], nproc=NPROC,
                dt=dt, nstep=int(nstep), t_end=dt*nstep, theta=p['theta'], h=p['h'], a=p['a'],
                a2=p['theta']/p['h'], a2_over_eps2=p['theta']/(p['h']*p['eps']**2),
                c_h=ch, c_h_parent=K.hyper_coeff(g), hyper=S3.hyper(ch), k_c=K.kmax_of(g),
                bounds=b, dt_adv=b['dt_adv'], dt_reg=b['dt_reg'], exe=EXE,
                reg=dict(reg_on=True, reg_C2=REG_C2, cfl_reg=CFL_REG),
                mpi=dict(dim_decomp=2, dim1=MPI_DIMS[0], iproc=MPI_DIMS[0], jproc=MPI_DIMS[1]),
                layout=layout, units=UNITS,
                calibration_only=True, expected_out3d_records=0)


def primitive_fields(g, eps, branch='quiet'):
    """Analytic OT map in the x-y plane; active is a timing probe with added density."""
    if branch not in BRANCHES:
        raise ValueError('unknown branch')
    p = parameters(eps)
    zero = np.zeros_like(g.X)
    rho = np.ones_like(g.X)
    if branch == 'active':
        # Center lies between cells (N/2-1,N/2) along both active axes.
        center = g.nlx/2 - 0.5
        ix = np.arange(g.nlx).reshape(-1, 1, 1)
        iy = np.arange(g.nly).reshape(1, 1, -1)
        rho *= np.exp(np.where((ix - center)**2 + (iy - center)**2 <= RADIUS**2, JUMP, 0.0))
    b = p['eps']*math.sqrt(p['h']*0.6)
    v = (-p['eps']*np.sin(g.Y), p['eps']*np.sin(g.X), zero)
    B = (-b*np.sin(g.Y), b*np.sin(2*g.X), zero)
    return rho, v, B


def primitive_summary(theta, rho, v, B, W=None):
    h = 1 + 4*theta
    v = np.asarray(v)
    B = np.asarray(B)
    v2, B2 = np.sum(v*v, axis=0), np.sum(B*B, axis=0)
    W = 1/np.sqrt(1 - v2) if W is None else W
    vB = np.sum(v*B, axis=0)
    D = rho*W
    b2 = B2/(W*W) + vB*vB
    return dict(rho_min=float(rho.min()), rho_max=float(rho.max()), rho_mean=float(rho.mean()),
                v_max=float(np.sqrt(v2.max())), v_rms=float(np.sqrt(v2.mean())),
                B_rms=float(np.sqrt(B2.mean())), W_max=float(W.max()), D_min=float(D.min()),
                D_max=float(D.max()), lnD_absmax=float(np.max(np.abs(np.log(D)))),
                beta_lab=float(2*theta*rho.mean()/B2.mean()), sigma_lab=float(np.mean(B2/(h*rho))),
                sigma_com=float(np.mean(b2/(h*rho))), a2=float(theta/h),
                vz_absmax=float(np.abs(v[2]).max()), Bz_absmax=float(np.abs(B[2]).max()))


def setup(N, eps, branch):
    """Grid, RegMap, filtered conserved state, analytic primitives and scalar metadata."""
    meta = expected_case(N, eps, branch, NSTEPS[0])
    g = G.Grid(N, N, 2)
    rho, v, B = primitive_fields(g, eps, branch)
    m = R.RegMap(g, meta['theta'], S3.hyper(meta['c_h']), **R.parse_cand('RJD'))
    u = m.state(*G.state_from_prim(g, meta['theta'], rho, v, B))
    return g, m, u, (rho, v, B), meta


def inspect_state(g, m, u, analytic, branch):
    """Static state gates and measured primitives after the conserved-state filtering."""
    rho0, v0, B0 = analytic
    result = dict(finite=bool(np.isfinite(u).all()), recovery=False, fails=[])
    result['expected'] = primitive_summary(m.theta, rho0, v0, B0)
    if branch == 'quiet':
        eps = math.sqrt(m.theta/m.h)
        result['analytic_quiet'] = dict(beta_lab=10/3, sigma_lab=0.6*eps**2,
                                        sigma_com=0.6*eps**2 - 0.3*eps**4,
                                        v_max=math.sqrt(2)*eps, W_max=1/math.sqrt(1 - 2*eps**2))
    try:
        p = m.prim(u)
    except S3.MapError as e:
        result['fails'].append(str(e))
        return result
    result['recovery'] = True
    result['actual'] = primitive_summary(m.theta, p['rho'], p['v'], p['B'], p['W'])
    result['primitive_errors'] = dict(rho_absmax=float(np.abs(p['rho'] - rho0).max()),
                                       v_absmax=float(np.abs(p['v'] - np.asarray(v0)).max()),
                                       B_absmax=float(np.abs(p['B'] - np.asarray(B0)).max()))
    nu = m.viscosity(p)
    J = np.zeros_like(p['rho'])
    lr = np.log(p['rho'])
    for ax in m.axes:
        for shift in (-1, 1):
            J = np.maximum(J, np.abs(np.roll(lr, shift, axis=ax) - lr))
    result['initial_sensor'] = dict(nu_max=float(nu.max()), nu_ratio=float(nu.max()/(m.C2*m.Delta)),
                                     frac=float(np.count_nonzero(nu > 0)/nu.size), J_max=float(J.max()))
    # monitors normalizes divB rms by rms|B|*k_norm and its maximum by
    # max|B|*k_norm, k_norm=sqrt(sum_d max(masked k_d)^2), exactly as the code.
    mo = m.monitors(p)
    scale_B = max(float(np.abs(p['B']).max()), S3.TINY)
    scale_v = max(float(np.abs(p['v']).max()), S3.TINY)
    result['geometry'] = dict(divb_rms=mo['divb_rms'], divb_max=mo['divb_max'],
                              inactive_coeff_absmax=float(np.abs(u[:, :, 1, :]).max()),
                              inactive_real_absmax=float(np.abs(p['w'][:, :, 1, :] - p['w'][:, :, 0, :]).max()),
                              vz_relative=float(np.abs(p['v'][2]).max()/scale_v),
                              Bz_relative=float(np.abs(p['B'][2]).max()/scale_B),
                              sz_relative=float(np.abs(u[3]).max()/max(float(np.abs(u[1:4]).max()), S3.TINY)))
    if not result['finite'] or not np.isfinite(p['w']).all():
        result['fails'].append('nonfinite stored or recovered state')
    if not (result['actual']['rho_min'] > 0 and result['actual']['D_min'] > 0 and result['actual']['v_max'] < 1):
        result['fails'].append('nonpositive density or non-subluminal velocity')
    for key, value in result['geometry'].items():
        if value > TOL_GEOMETRY:
            result['fails'].append('%s exceeds %.3g' % (key, TOL_GEOMETRY))
    sensor_ok = result['initial_sensor']['nu_max'] == 0 if branch == 'quiet' else result['initial_sensor']['nu_max'] > 0
    if not sensor_ok:
        result['fails'].append('initial sensor does not match branch ' + branch)
    return result


def input_parameters(N, eps, nstep):
    """Keyword groups for srmhd_case.write_case; RJD is appended as a new group."""
    meta = expected_case(N, eps, BRANCHES[0], nstep)
    return dict(mpi=dict(dim_decomp=2, dim1=MPI_DIMS[0]), box=dict(nlx=N, nly=N, nlz=2, pruned=False),
                time=dict(dt=meta['dt'], nstep=nstep),
                phys=dict(dict(theta=meta['theta']), **meta['hyper']),
                sr_diag=dict(write_intvl_cons=0.0, budget=True),
                diag=dict(write_intvl=0.0, write_intvl_2D=0.0, write_intvl_3D=0.0), ic=('restart', {}))


def generate_calib(out, grids=GRIDS, eps_values=EPS):
    out = Path(out).resolve()
    failed_out = FAILED_OUT.resolve()
    if out == failed_out:
        raise ValueError('failed NP16 calibration directory is reserved; use calib4 or a new directory')
    grids, eps_values = tuple(grids), tuple(float(x) for x in eps_values)
    if not grids or len(set(grids)) != len(grids) or not eps_values or len(set(eps_values)) != len(eps_values):
        raise ValueError('grids and epsilons must be nonempty and contain no duplicates')
    for N in grids:
        for eps in eps_values:
            expected_case(N, eps, BRANCHES[0], NSTEPS[0])
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError('output directory exists and is not empty')
    out.mkdir(parents=True, exist_ok=True)
    records, paths = [], []
    for N in sorted(grids, reverse=True):
        for eps in eps_values:
            for branch in BRANCHES:
                g, m, u, analytic, _ = setup(N, eps, branch)
                for nstep in NSTEPS:
                    meta = expected_case(N, eps, branch, nstep)
                    path = out / meta['case']
                    C.write_case(str(path), nproc=NPROC,
                                 header='OT2D stage 2a performance probe: ' + meta['case'],
                                 **input_parameters(N, eps, nstep))
                    infile = path / 'calliope.in'
                    infile.write_text(infile.read_text() + C.render({'reg_parameters':
                        dict(reg_on=True, reg_C2=REG_C2, cfl_reg=CFL_REG)}))
                    G.write_restart(str(path / 'ic'), g, u[0], tuple(u[1:4]), tuple(u[4:7]))
                    lk, sk, bk, tt = G.read_restart(str(path / 'ic'), g)
                    readback = m.state(lk, sk, bk)
                    state = inspect_state(g, m, readback, analytic, branch)
                    times = np.atleast_1d(np.loadtxt(path / 'ic/time.dat', skiprows=1))
                    exact = bool(tt == 0 and times.shape == (2,) and np.array_equal(times, [0., 0.])
                                 and np.array_equal(readback, u))
                    fails = list(state['fails'])
                    if not exact:
                        fails.append('restart roundtrip differs')
                    if not meta['bounds']['Delta_equal'] or meta['dt'] > min(meta['dt_adv'], meta['dt_reg']):
                        fails.append('grid spacing or time-step bound fails')
                    state['readback_equal'] = exact
                    meta.update({k: v for k, v in state.items() if k not in ('finite', 'recovery', 'fails')})
                    meta['ic_md5'] = hashes(path / 'ic')
                    meta['calliope_in_md5'] = md5(infile)
                    meta['gates'] = dict(finite=state['finite'], recovery=state['recovery'],
                                         readback_equal=exact, mpi_layout=meta['layout']['pass_'],
                                         fails=fails, pass_=not fails)
                    (path / 'exe').write_text(EXE + '\n')
                    (path / 'case.json').write_text(json.dumps(meta, indent=1) + '\n')
                    records.append(dict(case=meta['case'], pass_=not fails, fails=fails,
                                        initial_sensor=state.get('initial_sensor'), bounds=meta['bounds'],
                                        readback_equal=exact, mpi_layout=meta['layout']['pass_']))
                    paths.append(path)
                del m, u, analytic, g
    gates = dict(phase='calib', test='OT2D_calib', case_count=len(records), nproc=NPROC,
                 pass_=all(r['pass_'] for r in records), cases=records,
                 failed_cases=[r['case'] for r in records if not r['pass_']])
    (out / 'gates_calib.json').write_text(json.dumps(gates, indent=1) + '\n')
    if gates['pass_']:
        (out / 'cases_calib.txt').write_text(''.join(os.path.relpath(p, ROOT) + '\n' for p in paths))
    return gates, paths


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--phase', choices=('calib',), default='calib')
    ap.add_argument('--out', type=Path, default=DEFAULT_OUT)
    ap.add_argument('--grids', default=','.join(str(n) for n in GRIDS))
    args = ap.parse_args(argv)
    try:
        grids = tuple(int(x.strip()) for x in args.grids.split(','))
        gates, paths = generate_calib(args.out, grids)
    except ValueError as e:
        print(str(e), file=sys.stderr)
        return 1
    print('%d calibration inputs; static gates %s' % (len(paths), 'PASS' if gates['pass_'] else 'FAIL'))
    return 0 if gates['pass_'] else 1


if __name__ == '__main__':
    sys.exit(main())
