#!/usr/bin/env python3
"""Freeze eight short driven performance inputs; never run a solver.

Scientific execution is TSUBAME-only. Initial arrays are regenerated with the
existing A6 seed and implementation, independently recovered without forcing,
then pinned in external NPY files. Verification never regenerates arrays or
advances an OU/reference solution. Input amplitude is not attained turbulence
amplitude; completion of this pilot cannot establish stationarity or accuracy.
"""
import argparse
import copy
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path, PurePosixPath

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
import gen_a6 as G6  # noqa: E402
import gen_ic as G  # noqa: E402
import gen_ot2d as O  # noqa: E402
import srmhd_case as C  # noqa: E402
import srmhd_rhs3d as S3  # noqa: E402
import srmhd_reg as R  # noqa: E402
import srmhd_forcing as F  # noqa: E402
import check_stop_a6 as STOP  # noqa: E402

SCHEMA = 'srmhd-driven-perf-input-v1'
RUN_SCHEMA = 'srmhd-driven-perf-run-v1'
EXE = 'bin/calliope_srmhd_driven_8dae206'
EXE_MD5 = '8b3e8550ea1653e6d2c5f38b57478ed4'
DEFAULT_OUT = ROOT/'tests/SRMHD_COMP_ISOTH/runs/driven_perf_20261208'
CASEFILE, GATEFILE = 'cases_driven_perf.txt', 'gates_driven_perf.json'
GRIDS, STATES, STEPS = (64, 32), (('cold', .01), ('hot', 1.)), (10, 110)
SIGMA0, A, CHI, SEED = 10., .1, .03, 314159
REG_C2, CFL_REG = .5, 2.
INPUT_FILES = {'case.json', 'calliope.in', 'nproc', 'exe', 'ic/time.dat'} | {
    'ic/'+name+'.dat' for name in G.NAMES}


def md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _no_alias(path):
    p = Path(os.path.abspath(Path(path).expanduser()))
    if any(q.is_symlink() for q in (p, *p.parents)):
        raise ValueError('symbolic path aliases are forbidden')
    return p


def safe(root, rel):
    root = _no_alias(root)
    if not root.is_dir() or not isinstance(rel, str) or '\\' in rel:
        raise ValueError('unsafe file root/path')
    p = PurePosixPath(rel)
    if not rel or p.is_absolute() or p.as_posix() != rel or any(s in ('.', '..') for s in p.parts):
        raise ValueError('unsafe relative file path')
    dest = _no_alias(root/rel)
    if not dest.is_file():
        raise ValueError('missing regular file: '+rel)
    return dest


def binary_digest(path=EXE):
    p = _no_alias(ROOT/path)
    return md5(p) if p.is_file() and os.access(p, os.X_OK) else None


def case_names():
    return ['%s_N%d_n%d' % (state, N, n) for N in GRIDS for state, _ in STATES for n in STEPS]


def expected_case(name):
    """Canonical metadata, without allocating grid or state arrays."""
    row = next(((N, state, th, n) for N in GRIDS for state, th in STATES for n in STEPS
                if name == '%s_N%d_n%d' % (state, N, n)), None)
    if row is None:
        raise ValueError('unknown dedicated driven performance case')
    N, state, th, n = row
    h = 1+4*th
    B0, vA = math.sqrt(SIGMA0*h), math.sqrt(SIGMA0/(1+SIGMA0))
    TA = 2*math.pi/vA
    dt = TA/(13*N)
    kc = max(k for k in range(N//2+1) if 3*k < 2*(N//2))
    ch = kc*(3.*(N//2)**2/kc**2)**4
    dl = 2*math.pi/N
    k2d = 3.*(N//2-1)**2
    adv, reg = .5/(3*N/(2*math.pi)), CFL_REG/(REG_C2*dl*k2d)
    bounds = dict(Delta=dl, K2max=k2d, dt_adv=adv, dt_reg=reg,
                  dt_over_adv=dt/adv, dt_over_reg=dt/reg)
    return dict(schema=SCHEMA, test='driven_perf', case=name, state=state, N=N, grid=[N]*3,
                theta=th, sigma0=SIGMA0, A=A, h=h, B0=B0, v_A=vA, T_A=TA,
                rho0=1., seed=G6.SEED, grid0=G6.GRID0, nstep=n, dt=dt, t_end=n*dt,
                nproc=4, dims=[2, 2], mpi=dict(dim_decomp=2, dim1=2),
                layout=O.layout_guard(N, N, N, nproc=4, dims=(2, 2)),
                exe=EXE, exe_md5=EXE_MD5, c_h=ch, k_c=kc, hyper=S3.hyper(ch),
                bounds=bounds, dt_adv=adv, dt_reg=reg, rec_tol=1e-14, rec_maxit=100, s_abort=100.,
                forcing=dict(driven=True, chi=CHI, fields=['mx', 'my'],
                             amplitude=CHI*(h+B0**2)/TA, kmin=[0., 0., 1.], kmax=[2., 2., 1.],
                             frequency=[0., -.5*vA], stir_seed=SEED, fix_power=False, elsasser=False,
                             normalization='per raw field per independent Fourier mode; no mode-count normalization',
                             tau=2./vA, initial_ab='a=b=amplitude*(1+i)/2; b=0 after first update'),
                reg=dict(reg_on=True, reg_C2=REG_C2, cfl_reg=CFL_REG, reg_stage_stats=True),
                budget_columns=27, resume=False, out3d_periodic=False,
                ic_origin='same-seed regeneration with frozen gen_a6.base_field/setup',
                interpretation='short cost/initial response only', scientific_verdict='not_assessed')


def namelist(cj):
    """Long/short physical inputs differ only in nstep."""
    N, f = cj['N'], cj['forcing']
    nml = C.make_nml(ic=('restart', {}), mpi=cj['mpi'],
                     box=dict(nlx=N, nly=N, nlz=N, pruned=False),
                     time=dict(dt=cj['dt'], nstep=cj['nstep'], cfl=.5, reset_method="'stop'"),
                     phys=dict(theta=cj['theta'], **cj['hyper']),
                     num=dict(rec_tol=cj['rec_tol'], rec_maxit=cj['rec_maxit'], s_abort=cj['s_abort']),
                     sr_diag=dict(write_intvl_cons=0., budget=True),
                     diag=dict(write_intvl=0., write_intvl_2D=0., write_intvl_3D=0.),
                     force=dict(driven=True, fix_power=False, elsasser=False, nfields=2,
                                kmin=f['kmin'], kmax=f['kmax'], stir_seed=f['stir_seed'],
                                ene_inj=0., xhl_inj=0., res_inj=0.))
    omega = '('+C.fmt(f['frequency'][0])+','+C.fmt(f['frequency'][1])+')'
    nml['forced_fields'] = {'field_names(1)': "'mx'", 'field_names(2)': "'my'",
                            'amplitudes(1)': f['amplitude'], 'amplitudes(2)': f['amplitude'],
                            'frequencies(1)': omega, 'frequencies(2)': omega}
    nml['reg_parameters'] = copy.deepcopy(cj['reg'])
    return nml


def inspect_state(g, u, cj):
    """Recover actual conserved arrays with RegMap, never the forcing map."""
    N = cj['N']
    if u.shape != (7, N, N, N//2+1) or u.dtype != np.dtype('complex128') or not np.isfinite(u).all():
        raise ValueError('invalid initial Fourier state')
    m = R.RegMap(g, cj['theta'], sensor='RJ', C2=REG_C2, form='D',
                 rec_tol=cj['rec_tol'], rec_maxit=cj['rec_maxit'], s_abort=cj['s_abort'])
    # Preserve the raw A6 IC bytes; recover the initial state after the same
    # one-time equation filters as Map.run/native init_work_fields.
    p = m.prim(m.filter_state(u))
    mo = m.monitors(p)
    ratio = float(np.max(m.viscosity(p))/(REG_C2*m.Delta))
    amp = math.sqrt(mo['EdB']/mo['EBm'])
    sigma = mo['b2']/(cj['h']*mo['rho'])
    dl = g.Ly/g.nly
    k2d = float(sum(np.max(k*k) for k in (m.kxd, m.kyd, m.kzd)))
    b = dict(Delta=dl, K2max=k2d, dt_adv=.5/(g.nlx/g.Lx+g.nly/g.Ly+g.nlz/g.Lz),
             dt_reg=CFL_REG/(REG_C2*dl*k2d))
    kdot = g.kx*u[4]+g.ky*u[5]+g.kz*u[6]
    kdot_scaled = float(np.max(np.abs(kdot)))/(A*cj['B0']*cj['k_c'])
    checks = dict(finite=True, positive_density=bool((p['rho'] > 0).all() and (p['D'] > 0).all()),
                  initial_velocity_density=bool(mo['v_max'] <= 1e-12 and np.max(np.abs(p['rho']-1)) <= 1e-12),
                  amplitude=bool(abs(amp/A-1) <= 1e-12), sigma=bool(abs(sigma/(SIGMA0*(1+A*A))-1) <= 1e-12),
                  transverse=bool(np.max(np.abs(g.ifft(u[6])-cj['B0'])) <= 1e-12*cj['B0']),
                  divb=bool(kdot_scaled <= 1e-12 and mo['divb_rms'] <= 1e-12 and mo['divb_max'] <= 1e-12),
                  initial_rjd_inactive=bool(ratio == 0.),
                  initial_cfl=bool(0 < cj['dt'] <= min(b['dt_adv'], b['dt_reg'])),
                  bounds=all(math.isclose(b[k], cj['bounds'][k], rel_tol=1e-12, abs_tol=0.)
                             for k in ('Delta', 'K2max', 'dt_adv', 'dt_reg')),
                  mpi_layout=bool(cj['layout']['pass_']))
    if not all(checks.values()):
        raise ValueError('initial physical gates failed: '+','.join(k for k, v in checks.items() if not v))
    initial_cons = m.cons_row(0., cj['dt'], mo, mo['M'])
    return dict(M0=mo['M'], E0=mo['E'], initial_cons=initial_cons, A_actual=amp, sigma_b_ratio=sigma,
                rho_min=mo['rho_min'], rho_max=mo['rho_max'], D_min=mo['D_min'], D_max=mo['D_max'],
                W_max=mo['W_max'], v_max=mo['v_max'], divb_rms=mo['divb_rms'], divb_max=mo['divb_max'],
                nu_ratio=ratio, dt_adv=b['dt_adv'], dt_reg=b['dt_reg'], gates=checks,
                forcing_initial=initial_force_report(g, cj))


def initial_force_report(g, cj):
    """Report the initial common a+b field, without OU evolution or a gate.

    The band is componentwise, and only representative ky=0 modes are sampled.
    Equal initial mx/my phases are inherited from force_common; no random field
    or mode-count normalization is introduced here.
    """
    raw = np.zeros((3, g.nkx, g.nkz, g.nky), complex)
    value = cj['forcing']['amplitude']*(1+1j)/math.sqrt(2.)
    count, projectors = 0, 0
    for ix, kx in enumerate(g.ikx):
        for iz, kz in enumerate(g.ikz):
            for iy, ky in enumerate(g.iky):
                if abs(kx) > 2 or ky > 2 or abs(kz) != 1 or (ky == 0 and kz < 0):
                    continue
                if not (2*abs(kx) < g.nlx and 2*ky < g.nly and 2*abs(kz) < g.nlz):
                    continue
                count += 1
                projectors += int(kx != 0 or ky != 0)
                raw[:2, ix, iz, iy] = value
                if ky == 0:
                    raw[:2, (-int(kx)) % g.nkx, (-int(kz)) % g.nkz, 0] = np.conj(value)
    projected = F.project_transverse(g, raw)*g.mask
    real = np.array([g.ifft(a) for a in projected])
    rms = math.sqrt(float(np.mean(np.sum(real*real, axis=0))))
    return dict(raw_independent_modes=count, transverse_projectors=projectors,
                projected_rms=rms, projected_rms_TA_over_inertia=rms*cj['T_A']/(cj['h']+cj['B0']**2),
                tau=cj['forcing']['tau'], tau_over_TA=cj['forcing']['tau']/cj['T_A'])


def read_state(run, cj, location='ic'):
    run = _no_alias(run)
    if location != 'ic':
        raise ValueError('generator only reads initial state')
    directory = _no_alias(run/'ic')
    wanted = {n+'.dat' for n in G.NAMES}|{'time.dat'}
    if not directory.is_dir() or {p.name for p in directory.iterdir()} != wanted:
        raise ValueError('IC file set differs')
    N = cj['N']
    for n in G.NAMES:
        if safe(run, 'ic/'+n+'.dat').stat().st_size != 16*N*N*(N//2+1):
            raise ValueError('IC field record length differs')
    times = np.atleast_1d(np.loadtxt(safe(run, 'ic/time.dat'), skiprows=1))
    if times.shape != (2,) or not np.isfinite(times).all() or not np.all(times == 0.):
        raise ValueError('initial clocks must both be exactly zero')
    g = G.Grid(N, N, N)
    lk, sk, bk, _ = G.read_restart(str(directory), g)
    u = np.asarray([lk, *sk, *bk])
    if u.shape != (7, N, N, N//2+1) or u.dtype != np.dtype('complex128') or not np.isfinite(u).all():
        raise ValueError('IC shape/dtype/values differ')
    return u


def _new_tree(path):
    p = _no_alias(path)
    if p.exists():
        raise ValueError('output tree must be new')
    runs = ROOT/'tests/SRMHD_COMP_ISOTH/runs'
    protected = list(runs.iterdir()) if runs.is_dir() else []
    protected += [ROOT/n for n in ('src', 'bin', 'tasks', 'tests/SRMHD_COMP_ISOTH/stages',
                                   'tests/SRMHD_COMP_ISOTH/ref', 'tests/SRMHD_COMP_ISOTH/unit',
                                   'tests/MHD_COMP_ISOTH')]
    protected += [q for q in ROOT.glob('check_*') if q.is_dir()]
    if any(p == q.resolve() or q.resolve() in p.parents for q in protected):
        raise ValueError('old data, source and audit trees are protected')
    return p


def _locations(runs, manifest):
    a, b = _no_alias(runs), _no_alias(manifest).parent
    if a == b or a in b.parents or b in a.parents:
        raise ValueError('reference must be outside and disjoint from runs')


def _sources():
    paths = [Path(__file__), Path(G6.__file__), Path(G.__file__), Path(O.__file__), Path(C.__file__),
             Path(S3.__file__), Path(R.__file__), Path(F.__file__), Path(STOP.__file__),
             Path(G6.K.__file__), Path(G6.R.__file__),
             HERE/'check_driven_perf.py', HERE/'check_reg_stage_stats.py',
             HERE/'analyze_ot2d_2c_runs.py', HERE/'job-driven-perf.sh', HERE/'job-tsubame-cpu.sh']
    return {p.relative_to(HERE.parents[2]).as_posix(): md5(_no_alias(p)) for p in paths}


def _json(path, data):
    with Path(path).open('x') as f:
        f.write(json.dumps(data, indent=2, allow_nan=False)+'\n')


def generate(out, reference_out=None):
    if binary_digest() != EXE_MD5:
        raise ValueError('fixed driven binary hash/permissions differ')
    sources = _sources()
    out = _new_tree(out)
    ref = _new_tree(reference_out or out.with_name(out.name+'_reference'))
    _locations(out, ref/'manifest.json')
    prepared = {}
    for N in GRIDS:
        for state, th in STATES:
            cj = expected_case('%s_N%d_n10' % (state, N))
            g, _, u, info = G6.setup(N, th, A, G6.base_field(), SIGMA0)
            again = G6.setup(N, th, A, G6.base_field(), SIGMA0)[2]
            if u.dtype != again.dtype or u.shape != again.shape or u.tobytes() != again.tobytes():
                raise ValueError('same-seed A6 regeneration differs bytewise')
            if not all(math.isclose(info[k], cj[k], rel_tol=1e-12, abs_tol=0.)
                       for k in ('c_h', 'B0', 'T_A')):
                raise ValueError('A6 physical parameters differ from canonical metadata')
            initial = inspect_state(g, u, cj)
            prepared[(N, state)] = g, u, initial
    out.mkdir(parents=True)
    ref.mkdir(parents=True)
    refs, paths = {}, []
    for (N, state), (_, u, _) in prepared.items():
        digest = hashlib.sha256(u.tobytes()).hexdigest()
        p = ref/('array_'+digest+'.npy')
        with p.open('xb') as f:
            np.save(f, u, allow_pickle=False)
        refs['%s_N%d' % (state, N)] = dict(filename=p.name, shape=list(u.shape), dtype=u.dtype.str,
                                          array_sha256=digest, file_sha256=sha256(p))
    for name in case_names():
        cj = expected_case(name)
        g, u, initial = prepared[(cj['N'], cj['state'])]
        run = out/name
        run.mkdir()
        (run/'calliope.in').write_text(C.render(namelist(cj)))
        (run/'nproc').write_text('4\n')
        (run/'exe').write_text(EXE+'\n')
        G.write_restart(str(run/'ic'), g, u[0], tuple(u[1:4]), tuple(u[4:7]))
        if read_state(run, cj).tobytes() != u.tobytes():
            raise ValueError('IC byte roundtrip failed')
        cj.update(initial=initial, initial_cons=initial['initial_cons'],
                  gates=dict(pass_=True, readback_equal=True, a6_regenerated_equal=True, physical=True),
                  ic_md5={p.name:md5(p) for p in (run/'ic').iterdir()})
        _json(run/'case.json', cj)
        paths.append(run)
    report = dict(schema=SCHEMA, pass_=True, case_count=8, case_order=case_names(), native_jobs=0,
                  scientific_verdict='not_assessed', purpose='short cost/initial forced response only')
    _json(out/GATEFILE, report)
    (out/CASEFILE).write_text(''.join(os.path.relpath(p, ROOT)+'\n' for p in paths))
    snapshot = {rel:md5(safe(out, rel)) for rel in {CASEFILE, GATEFILE}|{
        name+'/'+p for name in case_names() for p in INPUT_FILES}}
    data = dict(schema=SCHEMA, case_order=case_names(), binary=dict(path=EXE, md5=EXE_MD5),
                references=refs, input_snapshot=snapshot, sources=sources)
    manifest = ref/'manifest.json'
    _json(manifest, data)
    pin = sha256(manifest)
    verify_inputs(out, manifest, pin, fresh=True)
    return report, paths, manifest, pin


def read_manifest(path, pin):
    if not isinstance(pin, str) or re.fullmatch(r'[0-9a-f]{64}', pin) is None:
        raise ValueError('external SHA256 manifest pin required')
    path = _no_alias(path)
    if not path.is_file() or sha256(path) != pin:
        raise ValueError('reference manifest hash/path differs')
    d = json.loads(path.read_text())
    wanted = {CASEFILE, GATEFILE}|{n+'/'+p for n in case_names() for p in INPUT_FILES}
    keys = {'%s_N%d' % (s, N) for N in GRIDS for s, _ in STATES}
    if d.get('schema') != SCHEMA or d.get('case_order') != case_names() \
            or d.get('binary') != dict(path=EXE, md5=EXE_MD5) \
            or set(d.get('input_snapshot', {})) != wanted or set(d.get('references', {})) != keys:
        raise ValueError('manifest schema/matrix/binary differs')
    if d.get('sources') != _sources() or binary_digest() != EXE_MD5:
        raise ValueError('scientific/checker source or fixed binary changed')
    if any(not isinstance(h, str) or re.fullmatch(r'[0-9a-f]{32}', h) is None for h in d['input_snapshot'].values()):
        raise ValueError('invalid input hash')
    files = {'manifest.json'}
    for desc in d['references'].values():
        a, f = desc.get('array_sha256'), desc.get('file_sha256')
        if any(not isinstance(h, str) or re.fullmatch(r'[0-9a-f]{64}', h) is None for h in (a, f)) \
                or desc.get('filename') != 'array_'+a+'.npy':
            raise ValueError('unsafe reference descriptor')
        if sha256(safe(path.parent, desc['filename'])) != f:
            raise ValueError('fixed reference NPY file changed')
        files.add(desc['filename'])
    if path.name != 'manifest.json' or {p.name for p in path.parent.iterdir()} != files:
        raise ValueError('reference file set differs')
    return d


def load_reference(run, cj, manifest, pin):
    run = _no_alias(run)
    _locations(run.parent, manifest)
    d = read_manifest(manifest, pin)
    want = expected_case(run.name)
    if any(cj.get(k) != v for k, v in want.items()):
        raise ValueError('canonical driven performance metadata differs')
    for rel in INPUT_FILES:
        if md5(safe(run, rel)) != d['input_snapshot'][run.name+'/'+rel]:
            raise ValueError('original driven performance input changed')
    desc = d['references']['%s_N%d' % (want['state'], want['N'])]
    u = np.load(safe(Path(manifest).parent, desc['filename']), allow_pickle=False)
    N = want['N']
    if u.shape != (7, N, N, N//2+1) or list(u.shape) != desc['shape'] \
            or u.dtype != np.dtype('complex128') or u.dtype.str != desc['dtype'] or not np.isfinite(u).all() \
            or hashlib.sha256(u.tobytes()).hexdigest() != desc['array_sha256']:
        raise ValueError('NPY array shape/dtype/values/hash differ')
    if read_state(run, cj).tobytes() != u.tobytes():
        raise ValueError('actual IC differs bytewise from fixed NPY')
    return u


def _initial_agrees(actual, frozen):
    """Recovered diagnostics may round differently; pinned IC bytes may not.

    The canonical initial physical gates are applied again before this check.
    This comparison is solely the frozen diagnostic annotation, not an evolved
    solution's accuracy criterion. Recovery iteration counts start at zero.
    """
    if not isinstance(frozen, dict) or set(actual) != set(frozen) or actual['gates'] != frozen['gates']:
        return False
    for key in actual:
        if key in ('gates', 'initial_cons'):
            continue
        if key == 'forcing_initial':
            if not isinstance(frozen[key], dict) or set(frozen[key]) != set(actual[key]):
                return False
            if any(not isinstance(frozen[key][k], (int, float)) or not math.isfinite(frozen[key][k])
                   or not math.isclose(actual[key][k], frozen[key][k], rel_tol=1e-12, abs_tol=1e-14)
                   for k in actual[key]):
                return False
            continue
        if not isinstance(frozen[key], (int, float)) or not math.isfinite(frozen[key]) \
                or not math.isclose(actual[key], frozen[key], rel_tol=1e-12, abs_tol=1e-14):
            return False
    a = np.asarray(frozen['initial_cons'])
    if a.shape != (27,) or not np.issubdtype(a.dtype, np.number) or not np.isfinite(a).all():
        return False
    scale = max(abs(actual['M0']), abs(actual['E0']), 1.)
    return bool(np.allclose(actual['initial_cons'], a, rtol=1e-12, atol=1e-12*scale)
                and a[1] == actual['initial_cons'][1] and np.all(a[[0, 23, 24]] == 0.))


def verify_inputs(runs, manifest, pin, fresh=False):
    runs = _no_alias(runs)
    _locations(runs, manifest)
    d = read_manifest(manifest, pin)
    if not runs.is_dir() or sorted(p.name for p in runs.iterdir() if p.is_dir()) != sorted(case_names()) \
            or any(p.is_symlink() for p in runs.iterdir()):
        raise ValueError('driven performance run matrix differs/aliased')
    for rel, digest in d['input_snapshot'].items():
        if md5(safe(runs, rel)) != digest:
            raise ValueError('fixed input hash changed')
    if [(ROOT/p).resolve() for p in safe(runs, CASEFILE).read_text().splitlines()] != [(runs/n).resolve() for n in case_names()]:
        raise ValueError('case order/paths differ')
    pair = {}
    for name in case_names():
        run = runs/name
        cj = json.loads(safe(run, 'case.json').read_text())
        u = load_reference(run, cj, manifest, pin)
        if cj.get('gates') != dict(pass_=True, readback_equal=True, a6_regenerated_equal=True, physical=True) \
                or safe(run, 'calliope.in').read_text() != C.render(namelist(cj)) \
                or safe(run, 'nproc').read_text() != '4\n' or safe(run, 'exe').read_text() != EXE+'\n':
            raise ValueError('input/generation gates differ')
        actual = inspect_state(G.Grid(cj['N'], cj['N'], cj['N']), u, cj)
        if not _initial_agrees(actual, cj.get('initial')) or cj['initial']['initial_cons'] != cj.get('initial_cons'):
            raise ValueError('initial physical metadata differs from recovered pinned state')
        if cj.get('ic_md5') != {p.name:md5(safe(run, 'ic/'+p.name)) for p in (run/'ic').iterdir()}:
            raise ValueError('IC metadata hashes differ')
        if fresh and any(p.name not in {'case.json', 'calliope.in', 'nproc', 'exe', 'ic'} for p in run.iterdir()):
            raise ValueError('run is not fresh')
        key = (cj['N'], cj['state'])
        template = namelist(cj)
        template['time_parameters'].pop('nstep')
        record = (C.render(template), u.tobytes(), safe(run, 'ic/time.dat').read_bytes())
        if key in pair and pair[key] != record:
            raise ValueError('10/110 pair differs beyond nstep')
        pair[key] = record
    return d


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = parser.add_subparsers(dest='command', required=True)
    gen = sub.add_parser('gen')
    gen.add_argument('--out', type=Path, default=DEFAULT_OUT)
    gen.add_argument('--reference-out', type=Path)
    verify = sub.add_parser('verify')
    verify.add_argument('--out', '--runs', dest='out', type=Path, default=DEFAULT_OUT)
    verify.add_argument('--manifest', type=Path, required=True)
    verify.add_argument('--sha256', required=True)
    verify.add_argument('--fresh', action='store_true')
    a = parser.parse_args(argv)
    if a.command == 'gen':
        _, _, manifest, pin = generate(a.out, a.reference_out)
        print(json.dumps(dict(manifest=str(manifest), sha256=pin)))
    else:
        verify_inputs(a.out, a.manifest, a.sha256, fresh=a.fresh)
        print('eight fixed driven performance inputs verified')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
