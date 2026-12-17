#!/usr/bin/env python3
"""Prepare/check seven isolated native forcing implementation cases.

Scientific Python is TSUBAME-only, isolated and single-threaded. This module
never submits or executes a solver. OFF old/candidate pairs require exact
restart/table bytes. Driven states and rates are compared to the independent
prescribed ForcedMap; this is implementation agreement, not an accuracy verdict.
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
import gen_ic as G  # noqa: E402
import gen_ot2d as O  # noqa: E402
import srmhd_case as C  # noqa: E402
import srmhd_forcing as F  # noqa: E402
import srmhd_reg as R  # noqa: E402
import srmhd_rhs3d as S3  # noqa: E402
import check_reg_stage_stats as ST  # noqa: E402
from analyze_ot2d_2c_runs import parse_failure  # noqa: E402

N, DT, NSTEPS, THETA = 16, 1e-4, 4, .01
AMP, OMEGA, SEED = .001, .7, 1729
OLD_EXE = 'bin/calliope_srmhd_v2e_stats_a5a095f'
OLD_MD5 = 'dd5db79236d635ae39363a69367cd8e0'
DEFAULT_OUT = ROOT/'tests/SRMHD_COMP_ISOTH/runs/forcing_native_20261208'
SCHEMA, INPUT_SCHEMA = 'forcing-native-implementation-v2', 'forcing-native-inputs-v1'
SUMMARY, CASEFILE = 'summary_forcing.json', 'cases_forcing.txt'
MATRIX = (('off_quiet_old_np4', 'quiet', 'old', False, False, 4),
          ('off_quiet_candidate_np4', 'quiet', 'candidate', False, False, 4),
          ('off_active_old_np4', 'active', 'old', False, True, 4),
          ('off_active_candidate_np4', 'active', 'candidate', False, True, 4),
          ('driven_quiet_candidate_np4', 'quiet', 'candidate', True, False, 4),
          ('driven_active_candidate_np4', 'active', 'candidate', True, True, 4),
          ('driven_quiet_candidate_np1', 'quiet', 'candidate', True, False, 1))
INPUT_FILES = {'case.json', 'calliope.in', 'nproc', 'exe', 'ic/time.dat'} | {
    'ic/'+n+'.dat' for n in G.NAMES}
REL, ABS, TIME_DT = 1e-11, 2e-13, 1e-9
PHYSICAL = np.asarray(list(range(23))+[25, 26])
ERRORS = (OSError, ValueError, TypeError, KeyError, AssertionError, FloatingPointError, S3.MapError, R.Stop)


def md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def binary_digest(path):
    p = ROOT/path
    return md5(p) if p.is_file() and os.access(p, os.X_OK) else None


def candidate_spec(path, digest, verify=True):
    if not isinstance(path, str) or not re.fullmatch(r'bin/[A-Za-z0-9_][A-Za-z0-9_.-]*', path) or path == OLD_EXE:
        raise ValueError('candidate must be a distinct relative bin/NAME path')
    if not isinstance(digest, str) or re.fullmatch(r'[0-9a-f]{32}', digest) is None:
        raise ValueError('candidate MD5 must be lowercase hexadecimal')
    for p in (ROOT/'bin', ROOT/path):
        if p.is_symlink():
            raise ValueError('candidate path is an alias')
    old, new = ROOT/OLD_EXE, ROOT/path
    if old.exists() and new.exists() and old.samefile(new):
        raise ValueError('candidate aliases the preserved old executable')
    if verify and binary_digest(path) != digest:
        raise ValueError('candidate binary hash or executable permission differs')
    return dict(path=path, md5=digest)


def case_names():
    return [r[0] for r in MATRIX]


def expected_case(name, candidate, candidate_md5):
    row = next((x for x in MATRIX if x[0] == name), None)
    if row is None:
        raise ValueError('unknown forcing implementation case')
    cand = candidate_spec(candidate, candidate_md5, verify=False)
    name, profile, which, driven, reg_on, nproc = row
    dims = (2, 2) if nproc == 4 else (1, 1)
    return dict(case=name, profile=profile, binary=which, driven=driven, reg_on=reg_on,
                N=N, grid=[N]*3, theta=THETA, dt=DT, nstep=NSTEPS, t_end=NSTEPS*DT,
                nproc=nproc, mpi=dict(dim_decomp=2, dim1=dims[0]),
                layout=O.layout_guard(N, N, N, nproc=nproc, dims=dims),
                candidate=cand, old=dict(path=OLD_EXE, md5=OLD_MD5),
                exe=OLD_EXE if which == 'old' else candidate,
                exe_md5=OLD_MD5 if which == 'old' else candidate_md5,
                forcing=dict(field='my', kmin=[1, 0, 1], kmax=[1, 0, 1], amplitude=AMP,
                             frequency=[OMEGA, 0.], stir_seed=SEED),
                budget_columns=(22 if reg_on else 20)+(5 if driven else 0),
                interpretation='implementation agreement only', scientific_verdict='not_assessed')


def namelist(cj):
    nml = C.make_nml(mpi=cj['mpi'], box=dict(nlx=N, nly=N, nlz=N, pruned=False),
                     time=dict(dt=DT, nstep=NSTEPS), phys=dict(theta=THETA),
                     sr_diag=dict(write_intvl_cons=0., budget=True),
                     force=dict(driven=cj['driven']), ic=('restart', {}))
    nml['reg_parameters'] = dict(reg_on=cj['reg_on'], reg_C2=.5, cfl_reg=2., reg_stage_stats=True)
    if cj['driven']:
        nml['force'].update(elsasser=False, fix_power=False, ene_inj=0., xhl_inj=0., res_inj=0.,
                            kmin=[1., 0., 1.], kmax=[1., 0., 1.], nfields=1, stir_seed=SEED)
        nml['forced_fields'] = {'field_names(1)': "'my'", 'amplitudes(1)': AMP,
                                'frequencies(1)': '(0.7d0,0.d0)'}
    return nml


def forcing_callback(g):
    """Raw common-forcing coefficients, before the independent P=e e^T map.

    ky=0 has four Hermitian modes: kx=+/-1,kz=+1 and their negatives.
    update_force sets b=0 at its first update, hence only the t=0 sample
    contains the initial a+b=2a. No stochastic-OU approximation is made.
    """
    def callback(t):
        if not math.isfinite(float(t)):
            raise ValueError('forcing callback time is nonfinite')
        a = AMP*(1+1j)/(2*math.sqrt(2))*np.exp(-1j*OMEGA*t)
        if t == 0:
            a *= 2
        f = np.zeros((3, g.nkx, g.nkz, g.nky), dtype=complex)
        for kx in (-1, 1):
            f[1, kx % N, 1, 0] = a
            f[1, (-kx) % N, (-1) % N, 0] = np.conj(a)
        return f
    return callback


def setup(profile):
    if profile not in ('quiet', 'active'):
        raise ValueError('unknown IC profile')
    g = G.Grid(N, N, N)
    rho = np.exp(.01*np.cos(g.X))
    if profile == 'active':
        ix, iz, iy = np.meshgrid(np.arange(N), np.arange(N), np.arange(N), indexing='ij')
        sphere = (ix-(N/2-.5))**2+(iy-(N/2-.5))**2+(iz-(N/2-.5))**2 <= 9.
        rho = rho*np.exp(1.2*sphere)
    v = (0.*g.X, .02*np.cos(g.X)*np.cos(g.Z), 0.*g.X)
    B = (0.*g.X, 0.*g.X, .1+0.*g.X)
    m = F.ForcedMap(g, THETA, reg_on=True)
    u = np.asarray(m.state(*G.state_from_prim(g, THETA, rho, v, B)))
    return g, u, inspect_state(g, u, profile)


def inspect_state(g, u, profile):
    if u.shape != (7, N, N, N//2+1) or u.dtype != np.dtype('complex128') or not np.isfinite(u).all():
        raise ValueError('invalid initial Fourier state')
    m = F.ForcedMap(g, THETA, reg_on=True)
    p = m.prim(u); mo = m.monitors(p); nu = m.viscosity(p); b = O.bounds(g)
    ratio = float(np.max(nu)/(.5*m.Delta))
    ok = bool(np.min(p['rho']) > 0 and np.min(p['D']) > 0 and np.max(np.sum(p['v']**2, axis=0)) < 1
              and mo['divb_max'] <= 1e-12 and 0 < DT <= min(b['dt_adv'], b['dt_reg'])
              and ((ratio > 0) == (profile == 'active')) and 0 <= ratio <= 1)
    if not ok:
        raise ValueError('initial recovery/geometry/sensor/CFL gate failed')
    return dict(pass_=True, rho_min=float(p['rho'].min()), D_min=float(p['D'].min()),
                W_max=float(p['W'].max()), divb_max=float(mo['divb_max']), nu_ratio=ratio,
                dt_adv=b['dt_adv'], dt_reg=b['dt_reg'])


def safe(root, rel):
    root = Path(root)
    if root.is_symlink() or not root.is_dir() or not isinstance(rel, str) or '\\' in rel:
        raise ValueError('unsafe file root or path')
    p = PurePosixPath(rel)
    if not rel or p.is_absolute() or p.as_posix() != rel or any(x in ('.', '..') for x in p.parts):
        raise ValueError('unsafe relative path')
    out = root
    for part in p.parts:
        out = out/part
        if out.is_symlink():
            raise ValueError('file alias is forbidden')
    if not out.is_file():
        raise ValueError('missing regular file')
    return out


def _pin(pin):
    if not isinstance(pin, str) or re.fullmatch(r'[0-9a-f]{64}', pin) is None:
        raise ValueError('external SHA256 pin required')


def read_state(run, location):
    g = G.Grid(N, N, N); run = Path(run)
    directory = run/location
    if directory.is_symlink() or not directory.is_dir() or {p.name for p in directory.iterdir()} != {s+'.dat' for s in G.NAMES}|{'time.dat'}:
        raise ValueError('restart/IC file set differs')
    for s in G.NAMES:
        if safe(run, location+'/'+s+'.dat').stat().st_size != 16*N*N*(N//2+1):
            raise ValueError('restart/IC field must contain one native record')
    times = np.atleast_1d(np.loadtxt(safe(run, location+'/time.dat'), skiprows=1))
    lk, sk, bk, _ = G.read_restart(str(directory), g)
    u = np.asarray([lk]+list(sk)+list(bk))
    target = 0. if location == 'ic' else NSTEPS*DT
    if times.shape != (2,) or not np.isfinite(times).all() or np.max(np.abs(times-target)) > TIME_DT*DT \
            or u.shape != (7, N, N, N//2+1) or u.dtype != np.dtype('complex128') or not np.isfinite(u).all():
        raise ValueError('restart/IC clock, shape, dtype or values differ')
    return u


def _new_tree(path):
    path = Path(path); dest = path.resolve()
    if path.is_symlink() or path.exists():
        raise ValueError('output tree must be new')
    runs = ROOT/'tests/SRMHD_COMP_ISOTH/runs'
    old = list(runs.iterdir()) if runs.is_dir() else []
    old += [ROOT/n for n in ('src', 'bin', 'tasks')]
    old += [p for p in ROOT.glob('check_*') if p.is_dir()]
    if any(dest == p.resolve() or p.resolve() in dest.parents for p in old):
        raise ValueError('previous data, source and audit trees are protected')
    return path


def generate(out, candidate, candidate_md5, reference_out=None):
    cand = candidate_spec(candidate, candidate_md5)
    if binary_digest(OLD_EXE) != OLD_MD5:
        raise ValueError('preserved old binary hash differs')
    out = _new_tree(out)
    ref = _new_tree(reference_out or out.with_name(out.name+'_reference'))
    if out.resolve() == ref.resolve() or out.resolve() in ref.resolve().parents or ref.resolve() in out.resolve().parents:
        raise ValueError('reference must be outside the run tree')
    prepared = {}
    for profile in ('quiet', 'active'):
        g, u, initial = setup(profile); again = setup(profile)[1]
        if u.dtype != again.dtype or u.shape != again.shape or u.tobytes() != again.tobytes():
            raise ValueError('independent initial arrays differ')
        prepared[profile] = g, u, initial
    out.mkdir(parents=True); ref.mkdir(parents=True)
    refs, paths, rows = {}, [], []
    for profile, (_, u, _) in prepared.items():
        digest = hashlib.sha256(u.tobytes()).hexdigest(); path = ref/('array_'+digest+'.npy')
        with path.open('xb') as f:
            np.save(f, u, allow_pickle=False)
        refs[profile] = dict(filename=path.name, shape=list(u.shape), dtype=u.dtype.str,
                             array_sha256=digest, file_sha256=sha256(path))
    for name in case_names():
        cj = expected_case(name, candidate, candidate_md5); g, u, initial = prepared[cj['profile']]
        run = out/name; run.mkdir()
        (run/'calliope.in').write_text(C.render(namelist(cj)))
        (run/'nproc').write_text(str(cj['nproc'])+'\n'); (run/'exe').write_text(cj['exe']+'\n')
        G.write_restart(str(run/'ic'), g, u[0], tuple(u[1:4]), tuple(u[4:7]))
        if read_state(run, 'ic').tobytes() != u.tobytes():
            raise ValueError('IC byte roundtrip failed')
        cj.update(initial=initial, gates=dict(pass_=True, readback_equal=True),
                  ic_md5={p.name:md5(p) for p in (run/'ic').iterdir()})
        (run/'case.json').write_text(json.dumps(cj, indent=2, allow_nan=False)+'\n')
        rows.append(dict(case=name, pass_=True)); paths.append(run)
    report = dict(schema=INPUT_SCHEMA, candidate=cand, case_order=case_names(), case_count=7,
                  pass_=True, cases=rows, native_jobs=0, classification='implementation_only',
                  resource_proposal=dict(cpu='cpu_4', par=4, h_rt_s=600, budget_minutes=7,
                                         points_upper=.002, core_h_upper=2/3),
                  interpretation='7*4 native steps at N16^3; setup/check overhead unmeasured; capped one job, not a runtime guarantee')
    (out/'gates_forcing.json').write_text(json.dumps(report, indent=2)+'\n')
    (out/CASEFILE).write_text(''.join(os.path.relpath(p, ROOT)+'\n' for p in paths))
    snapshot = {rel:md5(safe(out, rel)) for rel in {CASEFILE, 'gates_forcing.json'}|{
        n+'/'+p for n in case_names() for p in INPUT_FILES}}
    data = dict(schema=INPUT_SCHEMA, candidate=cand, case_order=case_names(), input_snapshot=snapshot,
                references=refs, sources={p.name:md5(p) for p in (Path(__file__), Path(F.__file__))})
    manifest = ref/'manifest.json'
    with manifest.open('x') as f:
        f.write(json.dumps(data, indent=2, allow_nan=False)+'\n')
    pin = sha256(manifest); verify_inputs(out, manifest, pin, fresh=True)
    return report, paths, manifest, pin


def read_manifest(path, pin):
    _pin(pin); path = Path(path)
    if path.is_symlink() or path.parent.is_symlink() or sha256(path) != pin:
        raise ValueError('reference manifest path/hash differs')
    d = json.loads(path.read_text()); cand = d['candidate']
    candidate_spec(cand['path'], cand['md5'])
    wanted = {CASEFILE, 'gates_forcing.json'}|{n+'/'+p for n in case_names() for p in INPUT_FILES}
    if d.get('schema') != INPUT_SCHEMA or d.get('case_order') != case_names() \
            or set(d['input_snapshot']) != wanted or set(d['references']) != {'quiet', 'active'}:
        raise ValueError('forcing manifest schema/matrix differs')
    if d['sources'] != {p.name:md5(p) for p in (Path(__file__), Path(F.__file__))}:
        raise ValueError('forcing scientific source hashes changed')
    if any(re.fullmatch(r'[0-9a-f]{32}', h) is None for h in d['input_snapshot'].values()):
        raise ValueError('invalid input hash')
    if binary_digest(OLD_EXE) != OLD_MD5:
        raise ValueError('preserved old executable changed')
    return d


def load_reference(run, cj, manifest, pin):
    d = read_manifest(manifest, pin); run = Path(run)
    want = expected_case(run.name, d['candidate']['path'], d['candidate']['md5'])
    if any(cj.get(k) != v for k, v in want.items()):
        raise ValueError('canonical forcing metadata differs')
    for rel in INPUT_FILES:
        if md5(safe(run, rel)) != d['input_snapshot'][run.name+'/'+rel]:
            raise ValueError('original forcing input changed')
    desc = d['references'][want['profile']]
    _pin(desc['array_sha256']); _pin(desc['file_sha256'])
    if desc['filename'] != 'array_'+desc['array_sha256']+'.npy':
        raise ValueError('unsafe NPY filename')
    file = safe(Path(manifest).parent, desc['filename'])
    if sha256(file) != desc['file_sha256']:
        raise ValueError('reference NPY file changed')
    u = np.load(file, allow_pickle=False)
    if u.shape != (7, N, N, N//2+1) or list(u.shape) != desc['shape'] or u.dtype != np.dtype('complex128') \
            or u.dtype.str != desc['dtype'] or not np.isfinite(u).all() \
            or hashlib.sha256(u.tobytes()).hexdigest() != desc['array_sha256']:
        raise ValueError('invalid NPY array shape/dtype/hash/values')
    if read_state(run, 'ic').tobytes() != u.tobytes():
        raise ValueError('actual IC differs bytewise from pinned reference')
    return u


def verify_inputs(runs, manifest, pin, fresh=False):
    d = read_manifest(manifest, pin); runs = Path(runs)
    if runs.is_symlink() or not runs.is_dir() or sorted(p.name for p in runs.iterdir() if p.is_dir()) != sorted(case_names()) \
            or any(p.is_symlink() for p in runs.iterdir()):
        raise ValueError('forcing run matrix root differs or is aliased')
    for rel, h in d['input_snapshot'].items():
        if md5(safe(runs, rel)) != h:
            raise ValueError('forcing batch input hash changed')
    if [(ROOT/p).resolve() for p in (runs/CASEFILE).read_text().splitlines()] != [(runs/n).resolve() for n in case_names()]:
        raise ValueError('forcing case order/path differs')
    for name in case_names():
        run = runs/name; cj = json.loads(safe(run, 'case.json').read_text())
        load_reference(run, cj, manifest, pin)
        if cj.get('gates') != dict(pass_=True, readback_equal=True) or (run/'nproc').read_text().strip() != str(cj['nproc']) \
                or (run/'exe').read_text().strip() != cj['exe'] or (run/'calliope.in').read_text() != C.render(namelist(cj)):
            raise ValueError('forcing generation gate/input differs')
        if fresh and any(p.name not in {'case.json', 'calliope.in', 'nproc', 'exe', 'ic'} for p in run.iterdir()):
            raise ValueError('forcing case is not fresh')
    return d


def _executed_input(run, cj):
    expected = C.render(namelist(cj)).splitlines(); actual = safe(run, 'calliope_run.in').read_text().splitlines()
    if len(expected) != len(actual):
        raise ValueError('executed input line set differs')
    changed = 0
    for a, b in zip(actual, expected):
        if re.fullmatch(r'\s*max_wall_time\s*=.*', b):
            m = re.fullmatch(r'\s*max_wall_time\s*=\s*([+0-9.eEdD-]+)\s*', a)
            if m is None or not math.isfinite(float(m[1].replace('d', 'e').replace('D', 'e'))) \
                    or float(m[1].replace('d', 'e').replace('D', 'e')) <= 0:
                raise ValueError('executed wall limit is invalid')
            changed += 1
        elif a != b:
            raise ValueError('executed physical input changed')
    if changed != 1:
        raise ValueError('executed wall-limit field differs')


def _counts(a, maximum_column=23, mean_column=24):
    mx, mean = a[:, maximum_column], a[:, mean_column]
    bounded = (mx >= 0)&(mx <= 100)&(mean >= 0)&(mean <= mx)
    if not bounded.all():
        raise ValueError('recovery iteration count outside canonical bounds')
    total = mean*N**3
    if not ((mx == np.floor(mx)) & (total == np.floor(total)) & (total >= mx)).all():
        raise ValueError('recovery iteration integer arithmetic differs')


def _compare(observed, reference, atol=ABS, rtol=REL):
    if observed.shape != reference.shape or not np.isfinite(observed).all() or not np.isfinite(reference).all():
        raise ValueError('reference comparison shape or finite gate failed')
    delta = np.abs(observed-reference)
    if not np.all(delta <= atol+rtol*np.abs(reference)):
        raise ValueError('independent forcing-map comparison failed')
    return float(delta.max()) if delta.size else 0.


def _off_pair(runs, profile):
    a, b = [Path(runs)/('off_'+profile+'_'+v+'_np4') for v in ('old', 'candidate')]
    names = ['conservation.dat', 'budget.dat', 'cfl.dat']+(['reg.dat'] if profile == 'active' else [])
    names += ['restart/'+n+'.dat' for n in G.NAMES]+['restart/time.dat']
    if any(safe(a, p).read_bytes() != safe(b, p).read_bytes() for p in names):
        raise ValueError('OFF old/candidate native state or tables differ bytewise')
    return dict(pass_=True, files=names, stdout_and_timers_excluded=True)


def _budget_compare(observed, want, scale, driven):
    limits = np.full(want.shape, 1e-11)
    # Difference quotients/cancellation residuals amplify endpoint rounding.
    # This predeclared allowance is separate from the five force rates.
    limits[:, [2, 5, 6, 11, 12, 13, 14]] = 128*np.finfo(float).eps*scale/DT
    error = _compare(observed, want, atol=limits, rtol=1e-10)
    if driven:
        _compare(observed[:, -5:], want[:, -5:], atol=1e-12, rtol=1e-10)
    return error


def _budget_pair_compare(a, b, want, scale):
    """Compare two observations against the same pinned-map rate reference.

    Only endpoint difference quotients use the sum of the two individual
    reference bounds. Other rates retain the original NP4-relative bounds.
    Each observation must still satisfy the unchanged individual comparison.
    """
    _budget_compare(a, want, scale, True)
    _budget_compare(b, want, scale, True)
    limits = 1e-11+1e-10*np.abs(a)
    cols = [2, 5, 6, 11, 12, 13, 14]
    limits[:, cols] = 2*(128*np.finfo(float).eps*scale/DT+1e-10*np.abs(want[:, cols]))
    error = _compare(b, a, atol=limits, rtol=0.)
    _compare(b[:, -5:], a[:, -5:], atol=1e-12, rtol=1e-10)
    return error


def _mpi_pair(runs, manifest, pin):
    a, b = [Path(runs)/('driven_quiet_candidate_np'+str(n)) for n in (4, 1)]
    if read_state(a, 'ic').tobytes() != read_state(b, 'ic').tobytes():
        raise ValueError('MPI pair IC bytes differ')
    au, bu = [read_state(p, 'restart') for p in (a, b)]
    state = _compare(bu, au)
    cj = json.loads(safe(a, 'case.json').read_text())
    u = load_reference(a, cj, manifest, pin)
    g = G.Grid(N, N, N)
    reference = F.ForcedMap(g, THETA, forcing_k=forcing_callback(g), reg_on=False).run(u, DT, NSTEPS)
    ac, bc = [np.atleast_2d(np.loadtxt(safe(p, 'conservation.dat'))) for p in (a, b)]
    scale = max(abs(reference['cons'][0, 2]), abs(reference['cons'][0, 7]), 1.)
    physical = _compare(bc[:, PHYSICAL], ac[:, PHYSICAL], atol=REL*scale)
    ab, bb = [np.atleast_2d(np.loadtxt(safe(p, 'budget.dat'))) for p in (a, b)]
    budget = _budget_pair_compare(ab, bb, reference['budget'], scale)
    return dict(pass_=True, same_ic_bytes=True, same_restart_bytes=au.tobytes() == bu.tobytes(), state_max_abs=state,
                physical_conservation_max_abs=physical, budget_max_abs=budget,
                policy=dict(version='v2', common_reference='pinned quiet IC ForcedMap budget/cons',
                            scale=scale, endpoint_columns_zero_based=[2, 5, 6, 11, 12, 13, 14],
                            endpoint_bound='2*(128*eps64*scale/dt+1e-10*abs(common_reference_rate))',
                            other_budget_bound='1e-11+1e-10*abs(NP4)',
                            forcing_rate_atol=1e-12, forcing_rate_rtol=1e-10,
                            individual_comparison='unchanged'),
                nit_equality_required=False, interpretation='NP1/NP4 implementation agreement only')


def check_run(run, manifest, pin):
    run = Path(run); result = dict(case=run.name, pass_=False, notes=[], reference=None)
    try:
        d = read_manifest(manifest, pin)
        cj = json.loads(safe(run, 'case.json').read_text())
        u = load_reference(run, cj, manifest, pin)
        # Batch files are still part of this case's externally pinned input.
        for p in (CASEFILE, 'gates_forcing.json'):
            if md5(safe(run.parent, p)) != d['input_snapshot'][p]:
                raise ValueError('forcing batch input changed')
        _executed_input(run, cj)
        text = safe(run, 'calliope.out.std').read_text(errors='replace')
        steps = ST.RE_STEPS.findall(text)
        status = safe(run, 'exit_status').read_text().strip()
        complete = status == 'exit 0' and steps == [str(NSTEPS)]
        failure = parse_failure(text, status, complete=complete)
        result['native_status'] = dict(complete=complete, exit_status=status, advanced_steps=steps, failure=failure)
        if not complete or failure['cause'] is not None or list(run.glob('chunk_*')):
            raise ValueError('normal unchunked four-step completion is not verified')
        stats = ST.parse_stage_stats(text)
        expected_calls = 3*NSTEPS if cj['reg_on'] else 0
        if stats['reg_on'] != cj['reg_on'] or stats['calls'] != expected_calls or stats['invalid_calls'] != 0 \
                or stats['active_calls'] != expected_calls or not 0 <= stats['max_nu_ratio'] <= 1:
            raise ValueError('native all-stage regularization statistics differ')
        if cj['reg_on'] and stats['max_nu_ratio'] <= 0:
            raise ValueError('active profile did not exercise regularization')
        if not cj['reg_on'] and stats['max_nu_ratio'] != 0:
            raise ValueError('disabled regularization has nonzero diagnostic')
        specs = {'conservation.dat': (5, 27), 'cfl.dat': (4, 7), 'budget.dat': (4, cj['budget_columns'])}
        if cj['reg_on']:
            specs['reg.dat'] = (4, 6)
        elif (run/'reg.dat').exists() or (run/'reg.dat').is_symlink():
            raise ValueError('reg.dat exists while disabled')
        tables = {}
        for name, shape in specs.items():
            a = np.atleast_2d(np.loadtxt(safe(run, name)))
            if a.shape != shape or not np.isfinite(a).all() or np.max(np.abs(a[:, 0]-np.arange(shape[0])*DT)) > TIME_DT*DT \
                    or not np.all(a[:, 1] == DT):
                raise ValueError('native table shape/clock/finite gate failed: '+name)
            tables[name] = a
        cons = tables['conservation.dat']; _counts(cons)
        if not ((cons[:, 17:21] > 0).all() and (cons[:, 21] >= 1).all()
                and ((cons[:, 22] >= 0)&(cons[:, 22] < 1)).all()):
            raise ValueError('native positive-density/subluminal gate failed')
        bounds = O.bounds(G.Grid(N, N, N)); cfl = tables['cfl.dat']
        _counts(cfl, 5, 6)
        if not np.all(cfl[:, 1] <= cfl[:, 2]) or not np.allclose(cfl[:, 2], bounds['dt_adv'], rtol=REL, atol=0):
            raise ValueError('native causal CFL bound differs')
        if cj['reg_on']:
            reg = tables['reg.dat']
            if not np.allclose(reg[:, 2], bounds['dt_reg'], rtol=REL, atol=0) or not np.all(reg[:, 1] <= reg[:, 2]) \
                    or not ((reg[:, 3] > 0)&(reg[:, 3] <= 1)&(reg[:, 4] > 0)&(reg[:, 4] <= 1)&(reg[:, 5] >= 0)).all():
                raise ValueError('native active regularization bound/observations differ')
            if np.max(reg[:, 3]) > stats['max_nu_ratio']+REL:
                raise ValueError('all-stage viscosity maximum is smaller than stage one')
        for name in ('out1d', 'out2d', 'out3d'):
            if (run/name).is_symlink() or ((run/name).exists() and any((run/name).iterdir())):
                raise ValueError('unexpected periodic field output')
        final = read_state(run, 'restart')
        g = G.Grid(N, N, N)
        m = F.ForcedMap(g, THETA, forcing_k=forcing_callback(g) if cj['driven'] else None, reg_on=cj['reg_on'])
        reference = m.run(u, DT, NSTEPS)
        state_error = _compare(final, reference['u'])
        scale = max(abs(reference['cons'][0, 2]), abs(reference['cons'][0, 7]), 1.)
        cons_error = _compare(cons[:, PHYSICAL], reference['cons'][:, PHYSICAL], atol=REL*scale)
        budget = tables['budget.dat']; want = reference['budget']
        if not cj['driven']:
            want = want[:, :cj['budget_columns']]
        budget_error = _budget_compare(budget, want, scale, cj['driven'])
        if cj['driven']:
            if not np.max(np.abs(budget[:, -4])) > 1e-10:
                raise ValueError('driven test has no resolved mechanical work signal')
        if not cj['driven'] and cj['binary'] == 'candidate':
            result['off_pair'] = _off_pair(run.parent, cj['profile'])
        result.update(pass_=True, stats=stats, reference=dict(state_max_abs=state_error,
                       physical_conservation_max_abs=cons_error, budget_max_abs=budget_error,
                       budget_columns=cj['budget_columns']), observed_md5={p:md5(safe(run, p)) for p in specs})
    except ERRORS as err:
        result['notes'].append(type(err).__name__+': '+str(err)[:180])
    return result


def analyze(runs, manifest, pin):
    verify_inputs(runs, manifest, pin)
    records = [check_run(Path(runs)/n, manifest, pin) for n in case_names()]
    pairs = {}
    for profile in ('quiet', 'active'):
        try:
            pairs[profile] = _off_pair(runs, profile)
        except ERRORS as err:
            pairs[profile] = dict(pass_=False, notes=[str(err)[:180]])
    try:
        if any(not r['pass_'] for r in records if r['case'].startswith('driven_quiet')):
            raise ValueError('both MPI pair runs must independently pass their gates')
        mpi_pair = _mpi_pair(runs, manifest, pin)
    except ERRORS as err:
        mpi_pair = dict(pass_=False, notes=[str(err)[:180]])
    verify_inputs(runs, manifest, pin)
    return dict(schema=SCHEMA, reference_sha256=pin, cases=records, off_pairs=pairs, mpi_pair=mpi_pair,
                pass_=all(r['pass_'] for r in records) and all(r['pass_'] for r in pairs.values()) and mpi_pair['pass_'],
                criteria=dict(state_rtol=REL, state_atol=ABS, physical_conservation_atol='REL*max(M0,E0,1)',
                              budget_rate_rtol=1e-10, budget_rate_atol=1e-11,
                              difference_quotient_atol='128*eps64*max(M0,E0,1)/dt',
                              forcing_rate_rtol=1e-10, forcing_rate_atol=1e-12,
                              off_comparison='exact bytes; state and all native numerical tables'),
                classification='implementation_only', scientific_verdict='not_assessed')


def write_json(path, data):
    path = Path(path)
    if path.exists() or path.is_symlink():
        raise ValueError('output must be a new file')
    payload = json.dumps(data, indent=2, allow_nan=False)+'\n'
    with path.open('x') as f:
        f.write(payload)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); sub = ap.add_subparsers(dest='command', required=True)
    gen = sub.add_parser('gen'); gen.add_argument('--out', type=Path, default=DEFAULT_OUT)
    gen.add_argument('--reference-out', type=Path); gen.add_argument('--candidate', required=True); gen.add_argument('--candidate-md5', required=True)
    for command in ('verify', 'analyze', 'check'):
        p = sub.add_parser(command)
        p.add_argument('--manifest', type=Path, required=True); p.add_argument('--sha256', required=True)
        if command == 'check':
            p.add_argument('run', type=Path)
        else:
            p.add_argument('--runs', type=Path, default=DEFAULT_OUT)
        if command == 'verify':
            p.add_argument('--fresh', action='store_true')
    a = ap.parse_args(argv)
    if a.command == 'gen':
        _, _, path, pin = generate(a.out, a.candidate, a.candidate_md5, a.reference_out)
        print(json.dumps(dict(manifest=str(path), sha256=pin))); return 0
    if a.command == 'verify':
        verify_inputs(a.runs, a.manifest, a.sha256, a.fresh); print('seven forcing inputs verified'); return 0
    if a.command == 'check':
        # Validate the dedicated matrix before choosing a writable destination;
        # an invalid name or alias must not create a report in an old case.
        verify_inputs(a.run.parent, a.manifest, a.sha256)
        if a.run.name not in case_names() or a.run.is_symlink():
            raise ValueError('postcheck requires a dedicated canonical forcing case')
        path = a.run/'postcheck_forcing.json'
        if path.exists() or path.is_symlink():
            raise ValueError('postcheck output exists')
        result = check_run(a.run, a.manifest, a.sha256); write_json(path, result)
    else:
        path = a.runs/SUMMARY
        if path.exists() or path.is_symlink():
            raise ValueError('summary output exists')
        result = analyze(a.runs, a.manifest, a.sha256); write_json(path, result)
    print('forcing implementation gates:', result['pass_'])
    return 0 if result['pass_'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
