#!/usr/bin/env python3
"""Dedicated fresh N128 timing probe; generate/check only, never run a solver.

Scientific execution belongs on TSUBAME after approval of a committed snapshot.
No imported helper globals are changed. Operational completion and initial-mode
controls do not establish accuracy, stationarity or long-time throughput.
"""
import argparse
import ast
import copy
import hashlib
import json
import math
import os
import re
import shutil
import sys
import types
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
import gen_driven_perf as P  # noqa: E402
import check_driven_perf as K  # noqa: E402

SCHEMA = 'srmhd-driven-n128-probe-input-v1'
RUN_SCHEMA = 'srmhd-driven-n128-probe-run-v1'
CASEFILE, GATEFILE = 'cases_driven_n128_probe.txt', 'gates_driven_n128_probe.json'
POSTCHECK, SUMMARY = 'postcheck_driven_n128_probe.json', 'summary_driven_n128_probe.json'
DEFAULT_OUT = ROOT/'tests/SRMHD_COMP_ISOTH/runs/driven_n128_probe_20261209'
EXE, EXE_MD5 = P.EXE, P.EXE_MD5
N, STEPS, CHI = 128, (100, 200), .01
DONOR_SHA256 = 'eb54c849506d9b34f206d65c35e8ea55636d686d8d22c48f0265cc1a2c89a026'
INPUT_FILES = P.INPUT_FILES
ERRORS, ST, RTOL, CLOCK = K.ERRORS, K.ST, K.RTOL, K.CLOCK
safe, md5, sha256, namelist = P.safe, P.md5, P.sha256, P.namelist
counts, physical_rows, read_state, timer_check = K.counts, K.physical_rows, K.read_state, K.timer_check
executed_input, parse_failure = K.executed_input, K.parse_failure
_PROTOCOL_JSON = '''{
  "schema":"srmhd-driven-n128-probe-protocol-v1",
  "case_order":["cold_N128_n100","cold_N128_n200"],
  "N":128,"theta":0.01,"sigma0":10.0,"A":0.1,"chi":0.01,
  "steps":[100,200],"steps_per_TA":1664,"nproc":4,"dims":[2,2],
  "binary":"bin/calliope_srmhd_driven_8dae206",
  "binary_md5":"8b3e8550ea1653e6d2c5f38b57478ed4",
  "seed":20261103,"grid0":16,"stir_seed":314159,
  "hyper":"all fields; existing cutoff coefficient, full k2, exponent4",
  "forcing":"unchanged common OU law; mx/my, 25 raw independent modes, no mode-count normalization",
  "initial_control":"same seeded A6 recipe; independent repeat byte equality; maxabs common post-filter integer coefficient difference/(A*B0)<=1e-12 against pinned N64 donor",
  "donor_manifest_sha256":"eb54c849506d9b34f206d65c35e8ea55636d686d8d22c48f0265cc1a2c89a026",
  "prefix":{"conservation.dat":101,"budget.dat":100,"cfl.dat":100,"reg.dat":100},
  "native_output":"every-step tables; final restart; no periodic field output; no chunks/retry",
  "timing":"positive rank-max solve200-minus-solve100 divided by100; else unavailable",
  "memory":"scheduler observations only; never inferred from file sizes",
  "execution_scope":"all N128 scientific tests, generation, verification and checks run within the single approved CPU allocation, never on a login node",
  "actual_forcing_evidence":"N128 coefficient trace unmeasured; pinned source/order/controls, native mode count/seed and same-N128 numeric prefix only. Old N32/N64 component evidence is not extended to N128. Cross-grid matched-force-path proof is deferred.",
  "scientific_verdict":"not_assessed","classification":"operational_only"
}'''


def protocol_definition():
    """Return a fresh immutable-definition copy, not mutable helper state."""
    return json.loads(_PROTOCOL_JSON)


def protocol_hash():
    return hashlib.sha256(json.dumps(protocol_definition(), sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def case_names():
    return ['cold_N128_n%d' % n for n in STEPS]


def expected_case(name):
    if name not in case_names():
        raise ValueError('unknown N128 probe case')
    nstep = STEPS[case_names().index(name)]
    cj = copy.deepcopy(P.expected_case('cold_N64_n110'))
    h = cj['h']; B0 = math.sqrt(10.*h); TA = 2*math.pi/math.sqrt(10./11.)
    dt = TA/1664; kc = max(k for k in range(N//2+1) if 3*k < N)
    ch = kc*(3.*(N//2)**2/kc**2)**4
    dl = 2*math.pi/N; k2d = 3.*(N//2-1)**2
    adv = .5/(3*N/(2*math.pi)); reg = 2./(.5*dl*k2d)
    cj.update(schema=SCHEMA, test='driven_n128_probe', case=name, N=N, grid=[N]*3, nstep=nstep,
              dt=dt, t_end=nstep*dt, B0=B0, T_A=TA, c_h=ch, k_c=kc, hyper=P.S3.hyper(ch),
              dt_adv=adv, dt_reg=reg, bounds=dict(Delta=dl, K2max=k2d, dt_adv=adv, dt_reg=reg,
                  dt_over_adv=dt/adv, dt_over_reg=dt/reg),
              layout=P.O.layout_guard(N, N, N, nproc=4, dims=(2, 2)),
              protocol_sha256=protocol_hash(), interpretation='short initial transient timing/memory probe only')
    cj['forcing'].update(chi=CHI, amplitude=CHI*(h+B0**2)/TA)
    return cj


def binary_digest():
    p = P._no_alias(ROOT/EXE)
    return md5(p) if p.is_file() and os.access(p, os.X_OK) else None


def source_hashes():
    """Pin imported scientific/parser dependencies transitively and native law.

    Module attributes are inspected, never executed. Restrict to repository
    files so NumPy/stdlib installation paths are not part of the source pool.
    """
    paths = {Path(__file__).resolve()}|{HERE.parents[2]/r for r in P._sources()}
    seen, todo = set(), [P, K]
    base = HERE.parents[2]
    while todo:
        module = todo.pop()
        if id(module) in seen: continue
        seen.add(id(module))
        path = getattr(module, '__file__', None)
        if path is None: continue
        path = Path(path).resolve()
        if base not in path.parents or path.suffix != '.py': continue
        paths.add(path)
        todo.extend(v for v in vars(module).values() if isinstance(v, types.ModuleType))
        # A from-import keeps the imported value, not its provider module, in
        # vars(module). Follow loaded absolute imports as well, including
        # constant-only imports, without importing or executing new modules.
        for node in ast.walk(ast.parse(path.read_text())):
            names = ([node.module] if isinstance(node, ast.ImportFrom) and node.level == 0 and node.module
                     else [a.name for a in node.names] if isinstance(node, ast.Import) else [])
            todo.extend(sys.modules[name] for name in names if name in sys.modules)
    for rel in ('src/force_common.F90', 'src/model/SRMHD_COMP_ISOTH/force.F90',
                'src/model/SRMHD_COMP_ISOTH/advance.F90', 'src/model/SRMHD_COMP_ISOTH/srmhd_recovery.F90',
                'src/model/SRMHD_COMP_ISOTH/srmhd_util.F90', 'src/model/SRMHD_COMP_ISOTH/srmhd_reg.F90',
                'src/model/SRMHD_COMP_ISOTH/params.F90', 'src/grid.F90'):
        paths.add(base/rel)
    paths.update((HERE/'test_driven_n128_probe.py', HERE/'job-driven-n128-probe.sh'))
    return {p.relative_to(base).as_posix():md5(P._no_alias(p)) for p in sorted(paths)}


def _new_tree(path):
    p = P._no_alias(path); root = P._no_alias(ROOT)
    if p.exists() or root not in p.parents:
        raise ValueError('output must be new and inside the current workspace')
    protected = [root/r for r in ('src', 'bin', 'tasks', 'tests/MHD_COMP_ISOTH',
                  'tests/SRMHD_COMP_ISOTH/stages', 'tests/SRMHD_COMP_ISOTH/ref', 'tests/SRMHD_COMP_ISOTH/unit')]
    for directory in (root/'tests/SRMHD_COMP_ISOTH/runs', root/'runs'):
        if directory.exists(): protected += [directory]+list(directory.iterdir())
    protected += [q for q in root.glob('check_*') if q.is_dir()]
    if any(p == q.resolve() or (q not in (root/'tests/SRMHD_COMP_ISOTH/runs', root/'runs')
                               and q.resolve() in p.parents) for q in protected):
        raise ValueError('old data/source/audit trees are protected')
    return p


def _json(path, data):
    payload = json.dumps(data, indent=2, allow_nan=False)+'\n'
    with P._no_alias(path).open('x') as f: f.write(payload)


def _reference_array(directory, desc, n):
    filename = desc.get('filename'); digest = desc.get('array_sha256')
    if not isinstance(digest, str) or re.fullmatch('[0-9a-f]{64}', digest) is None or filename != 'array_'+digest+'.npy':
        raise ValueError('unsafe NPY descriptor')
    path = safe(directory, filename)
    if sha256(path) != desc.get('file_sha256'):
        raise ValueError('NPY file hash differs')
    a = np.load(path, allow_pickle=False)
    if a.shape != (7, n, n, n//2+1) or list(a.shape) != desc.get('shape') or a.dtype != np.dtype('complex128') \
            or a.dtype.str != desc.get('dtype') or not np.isfinite(a).all() or hashlib.sha256(a.tobytes()).hexdigest() != digest:
        raise ValueError('NPY shape/dtype/finite/array hash differs')
    return a


def initial_comparison(u, coarse):
    """Post-initial-filter common integer coefficients, never evolved errors."""
    g, cg = P.G.Grid(N, N, N), P.G.Grid(64, 64, 64)
    fine = P.S3.Map(g, .01).filter_state(u)
    old = P.S3.Map(cg, .01).filter_state(coarse)
    scale = .1*math.sqrt(10.*1.04)
    selection = np.ix_(np.arange(7), cg.ikx % N, cg.ikz % N, cg.iky)
    common = fine[selection]
    mask = np.broadcast_to(cg.mask, old.shape).astype(bool)
    delta = float(np.max(np.abs(common[mask]-old[mask])))/scale
    retained = np.zeros(fine.shape, dtype=bool); retained[selection] = mask
    extra = float(np.max(np.abs(fine[~retained])))/scale
    if not math.isfinite(delta) or not math.isfinite(extra) or max(delta, extra) > 1e-12:
        raise ValueError('initial common-mode control differs from pinned N64 donor')
    return dict(pass_=True, common_max_abs_scaled=delta, extra_fine_max_abs_scaled=extra,
                tolerance=1e-12, scale=scale, comparison='post-initial-filter integer Fourier coefficients',
                scientific_verdict='not_assessed')


def generate(out=DEFAULT_OUT, reference_out=None, *, donor_manifest):
    if binary_digest() != EXE_MD5: raise ValueError('fixed binary hash/permissions differ')
    donor_manifest = P._no_alias(donor_manifest)
    donor = P.read_manifest(donor_manifest, DONOR_SHA256)
    coarse = _reference_array(donor_manifest.parent, donor['references']['cold_N64'], 64)
    sources = source_hashes(); out = _new_tree(out)
    ref = _new_tree(reference_out or out.with_name(out.name+'_reference'))
    P._locations(out, ref/'manifest.json')
    cj = expected_case(case_names()[0])
    g, initial_map, u, info = P.G6.setup(N, .01, .1, P.G6.base_field(), 10.)
    del initial_map
    again = P.G6.setup(N, .01, .1, P.G6.base_field(), 10.)[2]
    if u.shape != again.shape or u.dtype != again.dtype or u.tobytes() != again.tobytes():
        raise ValueError('independent N128 regeneration is not byte equal')
    del again
    if any(not math.isclose(info[k], cj[k], rel_tol=1e-12, abs_tol=0.) for k in ('c_h', 'B0', 'T_A')):
        raise ValueError('N128 A6 controls differ')
    initial = P.inspect_state(g, u, cj); comparison = initial_comparison(u, coarse)
    out.mkdir(parents=True); ref.mkdir(parents=True); donor_dir = ref/'donor_reference'; donor_dir.mkdir()
    for p in donor_manifest.parent.iterdir():
        shutil.copyfile(P._no_alias(p), donor_dir/p.name)
    digest = hashlib.sha256(u.tobytes()).hexdigest(); array_path = ref/('array_'+digest+'.npy')
    with array_path.open('xb') as f: np.save(f, u, allow_pickle=False)
    desc = dict(filename=array_path.name, shape=list(u.shape), dtype=u.dtype.str,
                array_sha256=digest, file_sha256=sha256(array_path))
    paths = []
    for name in case_names():
        cj = expected_case(name); run = out/name; run.mkdir()
        (run/'calliope.in').write_text(P.C.render(namelist(cj))); (run/'nproc').write_text('4\n')
        (run/'exe').write_text(EXE+'\n')
        P.G.write_restart(str(run/'ic'), g, u[0], tuple(u[1:4]), tuple(u[4:7]))
        if P.read_state(run, cj).tobytes() != u.tobytes(): raise ValueError('IC byte roundtrip differs')
        cj.update(initial=initial, initial_cons=initial['initial_cons'], ic_md5={p.name:md5(p) for p in (run/'ic').iterdir()},
                  gates=dict(pass_=True, readback_equal=True, a6_regenerated_equal=True, physical=True, common_modes=True))
        _json(run/'case.json', cj); paths.append(run)
    report = dict(schema=SCHEMA, pass_=True, case_count=2, case_order=case_names(), protocol=protocol_definition(),
                  protocol_sha256=protocol_hash(), native_jobs=0, scientific_verdict='not_assessed', initial_comparison=comparison)
    _json(out/GATEFILE, report); (out/CASEFILE).write_text(''.join(os.path.relpath(p, ROOT)+'\n' for p in paths))
    snapshot = {r:md5(safe(out, r)) for r in {CASEFILE, GATEFILE}|{n+'/'+r for n in case_names() for r in INPUT_FILES}}
    reference_snapshot = {p.relative_to(ref).as_posix():sha256(p) for p in ref.rglob('*') if p.is_file()}
    data = dict(schema=SCHEMA, protocol=protocol_definition(), protocol_sha256=protocol_hash(), case_order=case_names(),
                binary=dict(path=EXE, md5=EXE_MD5), reference=desc, input_snapshot=snapshot,
                reference_snapshot=reference_snapshot, sources=sources, initial_comparison=comparison,
                donor_manifest_sha256=DONOR_SHA256)
    manifest = ref/'manifest.json'; _json(manifest, data); pin = sha256(manifest)
    verify_inputs(out, manifest, pin, fresh=True)
    return report, paths, manifest, pin


def read_manifest(path, pin):
    path = P._no_alias(path)
    if not isinstance(pin, str) or re.fullmatch('[0-9a-f]{64}', pin) is None or not path.is_file() or sha256(path) != pin:
        raise ValueError('external manifest SHA256/path differs')
    d = json.loads(path.read_text())
    expected = {CASEFILE, GATEFILE}|{n+'/'+r for n in case_names() for r in INPUT_FILES}
    if d.get('schema') != SCHEMA or d.get('protocol') != protocol_definition() or d.get('protocol_sha256') != protocol_hash() \
            or d.get('case_order') != case_names() or d.get('binary') != dict(path=EXE, md5=EXE_MD5) \
            or set(d.get('input_snapshot', {})) != expected or d.get('sources') != source_hashes() \
            or binary_digest() != EXE_MD5 or d.get('donor_manifest_sha256') != DONOR_SHA256:
        raise ValueError('manifest definition/matrix/source/binary differs')
    if any(not isinstance(h, str) or re.fullmatch('[0-9a-f]{32}', h) is None for h in d['input_snapshot'].values()):
        raise ValueError('invalid canonical input hash')
    if path.name != 'manifest.json' or any(p.is_symlink() or (not p.is_file() and not p.is_dir()) for p in path.parent.rglob('*')):
        raise ValueError('aliased/nonregular reference tree')
    expected_files = set(d.get('reference_snapshot', {}))|{'manifest.json'}
    actual_files = {p.relative_to(path.parent).as_posix() for p in path.parent.rglob('*') if p.is_file()}
    donor = P.read_manifest(path.parent/'donor_reference/manifest.json', DONOR_SHA256)
    donor_files = {'donor_reference/manifest.json'}|{'donor_reference/'+x['filename'] for x in donor['references'].values()}
    if expected_files != donor_files|{d['reference']['filename'], 'manifest.json'} or actual_files != expected_files \
            or {p.relative_to(path.parent).as_posix() for p in path.parent.rglob('*') if p.is_dir()} != {'donor_reference'}:
        raise ValueError('reference file/directory set differs')
    for rel, h in d['reference_snapshot'].items():
        if sha256(safe(path.parent, rel)) != h: raise ValueError('fixed reference bytes differ')
    _reference_array(path.parent, d['reference'], N)
    return d


def load_reference(run, cj, manifest, pin):
    run = P._no_alias(run); P._locations(run.parent, manifest); d = read_manifest(manifest, pin)
    wanted = expected_case(run.name)
    canonical = lambda value: json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False)
    if set(cj) != set(wanted)|{'initial', 'initial_cons', 'ic_md5', 'gates'} \
            or canonical({k:cj.get(k) for k in wanted}) != canonical(wanted):
        raise ValueError('canonical probe metadata differs')
    for rel in INPUT_FILES:
        if md5(safe(run, rel)) != d['input_snapshot'][run.name+'/'+rel]: raise ValueError('fixed probe input differs')
    u = _reference_array(Path(manifest).parent, d['reference'], N)
    if P.read_state(run, cj).tobytes() != u.tobytes(): raise ValueError('raw IC differs bytewise from fixed NPY')
    return u


def verify_inputs(runs, manifest, pin, fresh=False):
    runs = P._no_alias(runs); P._locations(runs, manifest); d = read_manifest(manifest, pin)
    if not runs.is_dir() or sorted(p.name for p in runs.iterdir() if p.is_dir()) != sorted(case_names()) \
            or any(p.is_symlink() for p in runs.iterdir()): raise ValueError('two-case probe matrix differs')
    for rel, h in d['input_snapshot'].items():
        if md5(safe(runs, rel)) != h: raise ValueError('fixed input snapshot differs')
    if [(ROOT/p).resolve() for p in safe(runs, CASEFILE).read_text().splitlines()] != [(runs/n).resolve() for n in case_names()]:
        raise ValueError('probe list order/full paths differ')
    report = json.loads(safe(runs, GATEFILE).read_text())
    if report != dict(schema=SCHEMA, pass_=True, case_count=2, case_order=case_names(), protocol=protocol_definition(),
            protocol_sha256=protocol_hash(), native_jobs=0, scientific_verdict='not_assessed', initial_comparison=d['initial_comparison']):
        raise ValueError('generation gates differ')
    donor = P.read_manifest(Path(manifest).parent/'donor_reference/manifest.json', DONOR_SHA256)
    coarse = _reference_array(Path(manifest).parent/'donor_reference', donor['references']['cold_N64'], 64)
    pair = []
    for name in case_names():
        run = runs/name; cj = json.loads(safe(run, 'case.json').read_text()); u = load_reference(run, cj, manifest, pin)
        if cj.get('gates') != dict(pass_=True, readback_equal=True, a6_regenerated_equal=True, physical=True, common_modes=True) \
                or safe(run, 'calliope.in').read_text() != P.C.render(namelist(cj)) or safe(run, 'nproc').read_text() != '4\n' \
                or safe(run, 'exe').read_text() != EXE+'\n': raise ValueError('canonical input/gates differ')
        initial = P.inspect_state(P.G.Grid(N, N, N), u, cj)
        if not P._initial_agrees(initial, cj.get('initial')) or cj.get('initial_cons') != cj['initial']['initial_cons'] \
                or initial_comparison(u, coarse) != d['initial_comparison']:
            raise ValueError('recovered initial controls differ')
        if cj.get('ic_md5') != {p.name:md5(safe(run, 'ic/'+p.name)) for p in (run/'ic').iterdir()}:
            raise ValueError('IC metadata hashes differ')
        if fresh and {p.name for p in run.iterdir()} != {'case.json', 'calliope.in', 'nproc', 'exe', 'ic'}:
            raise ValueError('probe input is not fresh')
        template = copy.deepcopy(namelist(cj)); template['time_parameters'].pop('nstep')
        pair.append((P.C.render(template), u.tobytes(), safe(run, 'ic/time.dat').read_bytes()))
    if pair[0] != pair[1]: raise ValueError('probe pair differs beyond nstep')
    if fresh and {p.name for p in runs.iterdir()} != set(case_names())|{CASEFILE, GATEFILE}:
        raise ValueError('fresh batch contains unexpected artifacts')
    return d


def prefix_pair(short, long):
    short, long = P._no_alias(short), P._no_alias(long)
    sc, lc = [json.loads(safe(p, 'case.json').read_text()) for p in (short, long)]
    if (sc['case'], lc['case']) != tuple(case_names()) or (sc['nstep'], lc['nstep']) != STEPS:
        raise ValueError('100/200 pair identities differ')
    sn, ln = copy.deepcopy(namelist(sc)), namelist(lc); sn['time_parameters']['nstep'] = 200
    if sn != ln: raise ValueError('pair physical inputs differ beyond nstep')
    for name in P.G.NAMES+('time',):
        if safe(short, 'ic/'+name+'.dat').read_bytes() != safe(long, 'ic/'+name+'.dat').read_bytes():
            raise ValueError('pair IC bytes differ')
    rows = protocol_definition()['prefix']
    for name, count in rows.items():
        a, b = K.numerical_lines(safe(short, name)), K.numerical_lines(safe(long, name))
        if len(a) != count or len(b) != (201 if name == 'conservation.dat' else 200) or a != b[:count]:
            raise ValueError('exact numerical-row prefix differs: '+name)
    return dict(pass_=True, numerical_row_bytes_equal=True, rows=rows, short_terminal_included=True, stdout_timers_excluded=True)


def check_run(run, manifest, pin):
    """Native operational gates from K, bound to this dedicated input contract."""
    run = Path(run); result = dict(schema=RUN_SCHEMA, case=run.name, pass_=False, notes=[], timer=dict(available=False),
        reference_sha256=pin, protocol_sha256=protocol_hash(), scientific_verdict='not_assessed', classification='operational_only')
    try:
        d = verify_inputs(run.parent, manifest, pin)
        cj = json.loads(safe(run, 'case.json').read_text())
        u0 = load_reference(run, cj, manifest, pin)
        for file in (CASEFILE, GATEFILE):
            if md5(safe(run.parent, file)) != d['input_snapshot'][file]:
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
        num = namelist(cj)['numerics_parameters']
        m = P.S3.Map(g, cj['theta'], dissip=None, rec_tol=num['rec_tol'], rec_maxit=num['rec_maxit'])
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
        if nstep == 200:
            short = run.parent/case_names()[0]
            sc = json.loads(safe(short, 'case.json').read_text())
            load_reference(short, sc, manifest, pin)
            result['prefix_pair'] = prefix_pair(short, run)
        result.update(pass_=True, stats=stats, timer=timer_check(text, nstep),
                      native_wall_s=int(walls[0]) if len(walls) == 1 else None, initial_response=response,
                      recovered_physical_max_abs=recovery_error, signed_budget=signed,
                      observed_sha256={name:sha256(safe(run, name)) for name in list(tables)+
                          ['calliope.out.std', 'exit_status', 'calliope_run.in']+
                          ['restart/'+n+'.dat' for n in P.G.NAMES+('time',)]})
    except ERRORS as err:
        result['notes'].append(type(err).__name__+': '+str(err)[:180])
    return result


def performance_pair(timer100, timer200):
    """Rank-max solve subtraction only; no estimate if subtraction is invalid."""
    unavailable = dict(available=False)
    if not all(t.get('available') is True and t.get('aggregation') == 'rank_max' for t in (timer100, timer200)):
        return dict(unavailable, reason='rank-max timer unavailable')
    a, b = timer100.get('solve_s'), timer200.get('solve_s')
    if any(isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x) or x <= 0 for x in (a, b)):
        return dict(unavailable, reason='invalid rank-max solve value')
    delta = b-a
    if not math.isfinite(delta) or delta <= 0:
        return dict(unavailable, reason='nonpositive/nonfinite solve difference')
    return dict(available=True, aggregation='rank_max', short_solve_s=a, long_solve_s=b,
                solve_difference_s=delta, added_steps=100, seconds_per_step=delta/100,
                core_h_per_step=4*delta/100/3600,
                interpretation='early-trajectory marginal native step(solve) timer, including in-step diagnostic IO and differences between terminal stage0 work; common startup cancellation is not isolated or guaranteed; not a long-time bound')


def analyze(runs, manifest, pin):
    """Keep incomplete cases and unavailable timing explicit in a new report."""
    runs = P._no_alias(runs); d = verify_inputs(runs, manifest, pin)
    names = case_names(); records = [check_run(runs/n, manifest, pin) for n in names]
    pair = dict(short=names[0], long=names[1], pass_=False, performance=dict(available=False), notes=[])
    try:
        if not all(r['pass_'] for r in records): raise ValueError('both pair cases must independently pass')
        pair.update(prefix_pair(runs/names[0], runs/names[1]))
        pair['performance'] = performance_pair(records[0]['timer'], records[1]['timer'])
    except ERRORS as err:
        pair['notes'].append(type(err).__name__+': '+str(err)[:180])
    verify_inputs(runs, manifest, pin)
    return dict(schema=RUN_SCHEMA, pass_=all(r['pass_'] for r in records) and pair['pass_'],
                cases=records, pairs=[pair], reference_sha256=pin, protocol=protocol_definition(),
                protocol_sha256=protocol_hash(), input_snapshot=d['input_snapshot'], sources=d['sources'],
                performance_pairs_available=int(pair['performance']['available']),
                scientific_verdict='not_assessed', classification='operational_only',
                scheduler_memory=None,
                memory_scope='no memory measurement inferred here; scheduler-provided observations need separate provenance',
                criteria=dict(clock_atol='1e-9*dt', recovered_physical_rtol=RTOL,
                    recovered_physical_atol='1e-11*max(abs(M0),abs(E0),1)',
                    prefix='all numerical-row bytes, including short terminal row',
                    nit='integer maximum 0..100; bounded mean; mean*N^3 integer and >=maximum',
                    budget='signed reported_only; no accuracy/stationarity/resolution verdict'))


def write_json(path, result):
    path = P._no_alias(path)
    if path.exists() or not path.parent.is_dir(): raise ValueError('report must be a new regular file')
    if result.get('schema') not in (RUN_SCHEMA, SCHEMA) or result.get('scientific_verdict', 'not_assessed') != 'not_assessed':
        raise ValueError('report classification differs')
    _json(path, result)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__); sub = ap.add_subparsers(dest='command', required=True)
    gen = sub.add_parser('gen'); gen.add_argument('--out', type=Path, default=DEFAULT_OUT)
    gen.add_argument('--reference-out', type=Path); gen.add_argument('--donor-manifest', type=Path, required=True)
    verify = sub.add_parser('verify'); verify.add_argument('--runs', '--out', dest='runs', type=Path, default=DEFAULT_OUT)
    verify.add_argument('--fresh', action='store_true')
    check = sub.add_parser('check'); check.add_argument('run', type=Path); check.add_argument('--out', type=Path)
    agg = sub.add_parser('analyze'); agg.add_argument('--runs', type=Path, default=DEFAULT_OUT); agg.add_argument('--out', type=Path)
    for parser in (verify, check, agg):
        parser.add_argument('--manifest', type=Path, required=True); parser.add_argument('--sha256', required=True)
    args = ap.parse_args(argv)
    if args.command == 'gen':
        _, _, manifest, pin = generate(args.out, args.reference_out, donor_manifest=args.donor_manifest)
        print(json.dumps(dict(manifest=str(manifest), sha256=pin, native_jobs=0))); return 0
    if args.command == 'verify':
        verify_inputs(args.runs, args.manifest, args.sha256, fresh=args.fresh)
        print('two fresh N128 probe inputs verified'); return 0
    parent = P._no_alias(args.run if args.command == 'check' else args.runs)
    if args.command == 'check' and parent.name not in case_names(): raise ValueError('unknown canonical probe run')
    output = P._no_alias(args.out or parent/(POSTCHECK if args.command == 'check' else SUMMARY))
    if output.parent != parent or output.exists(): raise ValueError('new report must remain in its checked run/batch')
    result = check_run(parent, args.manifest, args.sha256) if args.command == 'check' else analyze(parent, args.manifest, args.sha256)
    write_json(output, result); print('N128 probe operational gates:', result['pass_'])
    return 0 if result['pass_'] else 1


if __name__ == '__main__': raise SystemExit(main())
