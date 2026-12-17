#!/usr/bin/env python3
"""Fresh N128 sixteen-TA trajectory preserving the audited eight-TA fixed dt.

Only new inputs/results are written. Old337 sources, OU evidence, raw inputs,
native outputs and decisions remain immutable. No solver or scheduler is run.
"""
import argparse
import copy
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ROOT_NAME = 'calliope_srmhd_driven_extend16_n128_20261212'
OLD_NAME = 'calliope_srmhd_driven_dyadic_dt_native_20261210'
ORIGIN = ROOT.parent/OLD_NAME
CASE, OLD_CASE = 'cold_N128_chi0p01_16TA', 'cold_N128_chi0p01_8TA'
RUNS = ROOT/'tests/SRMHD_COMP_ISOTH/runs/driven_extend16_n128_20261212'
REF = RUNS.with_name(RUNS.name+'_reference')
OLD_RUN = 'tests/SRMHD_COMP_ISOTH/runs/driven_dyadic_dt_20261210'
NSTEPS, OLD_STEPS, PER_TA = 26624, 13312, 1664
DT, MANTISSA, EXPONENT = 0.003960252611094006, 278678002869, -46
BASE_PIN = '7a55fb938cf4cb1905e6ed916b048fdceea5865b8f779082efd443bd566a4f1d'
OLD_EXT_PIN = 'ad3ebf0a1388cff657cec7a84d012934dd57d9ad3b973490886da10e137093fd'
OLD_MF_PIN = '2d8dffc7612451c343cd579b0eeaec8f2f3a6c5f5fddf48bdc072764e9b62a88'
OLD_CTX_PIN = 'f5a550860fcaa620dbfc93894259468f931e47e5b1e4d4fb4a8478800727be37'
OLD_SUM_PIN = '8d13873217fff81540b3fe0e68e874dbb4d60ef733296704266be7ad7d19cc89'
SOURCE_PATHS = ('tests/SRMHD_COMP_ISOTH/stages/driven_extend16_n128.py',
    'tests/SRMHD_COMP_ISOTH/stages/test_driven_extend16_n128.py', 'tests/SRMHD_COMP_ISOTH/stages/job-driven-extend16-n128.sh',
    'tests/SRMHD_COMP_ISOTH/unit/clock_extend16_n128_driver.F90', 'tests/SRMHD_COMP_ISOTH/unit/forcing_extend16_n128_driver.F90',
    'tests/SRMHD_COMP_ISOTH/unit/test_driven_extend16_n128_fortran.py')
CONTEXT, CASEFILE = 'audit/extend16_n128_context.json', 'cases_driven_extend16_n128.txt'
POSTCHECK, SUMMARY = 'postcheck_driven_extend16_n128.json', 'summary_driven_extend16_n128.json'
SCHEMA, INPUT_SCHEMA = 'srmhd-driven-extend16-n128-result-v1', 'srmhd-driven-extend16-n128-input-v1'
CONTEXT_SCHEMA = 'srmhd-driven-extend16-n128-context-v1'
RATE_COLS = list(range(2, 18))+list(range(20, 27))
ERRORS = (OSError, ValueError, TypeError, KeyError, AssertionError, FloatingPointError, RuntimeError)
_MODULES = {}


def need(ok, message):
    if not ok: raise ValueError(message)


def guard():
    need(os.environ.get('NSLOTS') == '4' and os.environ.get('NHOSTS') == '1'
         and re.fullmatch('[1-9][0-9]*', os.environ.get('JOB_ID', '')) is not None, 'four-slot single-host allocation required')
    need(sys.flags.isolated == 1 and sys.dont_write_bytecode, 'Python -I -B required')
    for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'): os.environ[name] = '1'


def relative(name):
    need(isinstance(name, str) and bool(name), 'relative path required')
    p = PurePosixPath(name)
    need(bool(p.parts) and not p.is_absolute() and p.as_posix() == name and '..' not in p.parts and '\\' not in name, 'unsafe relative path')
    return p


def plain(path, *, file=True):
    p = Path(os.path.abspath(path)); need(not any(q.is_symlink() for q in (p, *p.parents)), 'aliased artifact')
    need(not file or p.is_file(), 'missing regular artifact'); return p


def safe(root, name): return plain(Path(root)/relative(name))


def exact_ic(run, names):
    directory = plain(Path(run)/'ic', file=False)
    need(directory.is_dir() and {p.name for p in directory.iterdir()} == {n+'.dat' for n in names}
         and all(p.is_file() and not p.is_symlink() for p in directory.iterdir()), 'exact regular initial-state leaf set required')


def digest(path, algorithm='sha256'):
    h = hashlib.new(algorithm)
    with plain(path).open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''): h.update(block)
    return h.hexdigest()


def descriptor(path):
    p = plain(path); return dict(size=p.stat().st_size, sha256=digest(p), md5=digest(p, 'md5'))


def pinned(path, pin):
    need(isinstance(pin, str) and re.fullmatch('[0-9a-f]{64}', pin) is not None and digest(path) == pin, 'external SHA differs')
    return json.loads(plain(path).read_text())


def write_json(path, data):
    if data.get('schema') == SCHEMA:
        need(data.get('classification') == 'operational_only' and data.get('scientific_verdict') == 'not_assessed', 'result claims differ')
    text = json.dumps(data, indent=2, allow_nan=False)+'\n'; p = plain(path, file=False)
    need(not p.exists() and p.parent.is_dir(), 'new exclusive report required')
    with p.open('x') as f: f.write(text)


def source_contract(data):
    need(isinstance(data, dict) and set(data) == set(SOURCE_PATHS), 'exact six extension sources required')
    for name, pin in data.items():
        relative(name); need(isinstance(pin, str) and re.fullmatch('[0-9a-f]{64}', pin) is not None, 'invalid source digest')


def verify_sources(extension_manifest, extension_sha256, *, root=None):
    data = pinned(extension_manifest, extension_sha256); source_contract(data)
    for name, pin in data.items(): need(digest(safe(ROOT if root is None else root, name)) == pin, 'new source changed: '+name)
    return data


def windows():
    old = [(2, 3), (3, 4), (2, 4), (0, 4), (4, 5), (5, 6), (6, 7), (7, 8), (4, 8), (0, 8)]
    intervals = old+[(i, i+1) for i in range(8, 16)]+[(8, 12), (12, 16), (8, 16), (0, 16)]
    return [dict(name='%d_%dTA' % (a, b), start_step=a*PER_TA, end_step=b*PER_TA) for a, b in intervals]


def protocol():
    return dict(schema='srmhd-driven-extend16-n128-protocol-v1', case=CASE, N=128, nstep=NSTEPS, old_nstep=OLD_STEPS,
        dt=DT, mantissa_integer=MANTISSA, exponent=EXPONENT, nominal_end_TA=16, windows=windows(),
        initial='byte copy of audited rawIC/NPY; fresh zero-origin trajectory; no OU restart',
        clock='preserve old dyadic dt; actual product bound, never re-quantize',
        prefix='all four numeric-row byte prefixes, including old terminal conservation row; no intermediate field equality claim',
        rates_one_based=[i+1 for i in RATE_COLS], RJD='direct RJD is inside nonlinear N, never added twice',
        old_transfer_sha256=OLD_MF_PIN, old_context_sha256=OLD_CTX_PIN, old_summary_sha256=OLD_SUM_PIN,
        scientific_verdict='not_assessed', new_scientific_thresholds=None, resume=False)


def protocol_sha(): return hashlib.sha256(json.dumps(protocol(), sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def preserved_clock(old, nstep=NSTEPS):
    """Metadata derivation only; preserve the audited dt/m/e instead of quantizing."""
    need(type(nstep) is int and nstep == NSTEPS, 'canonical sixteen-TA step count required')
    need(old['steps'] == OLD_STEPS and old['dt'] == DT and old['dt_hex'] == '0x1.038a0372d4000p-8'
         and old['mantissa_integer'] == MANTISSA and old['exponent'] == EXPONENT, 'audited eight-TA clock changed')
    product = nstep*MANTISSA; need(0 < product < 2**53, 'preserved dt exceeds exact integer product bound')
    new = copy.deepcopy(old)
    new.update(steps=nstep, t_end=old['t_end']*2, nominal_t_end=old['nominal_t_end']*2,
        policy='preserve audited eight-TA dyadic dt; actual integer product bound for sixteen TA',
        preserved_from_steps=OLD_STEPS, requantized=False)
    new['bitproof'].update(ceil_log2_steps=(nstep-1).bit_length(), max_product_integer=product,
        integer_limit_exclusive=2**53, integer_bound_satisfied=True, actual_product_bound=True)
    return new


def derive_case(old):
    need(old['case'] == OLD_CASE and old['N'] == 128 and old['nstep'] == OLD_STEPS and old['dt'] == DT
         and (old['theta'], old['sigma0'], old['A'], old['forcing']['chi'], old['forcing']['stir_seed'], old['nproc'])
         == (.01, 10., .1, .01, 314159, 4), 'fixed old physical control differs')
    result = copy.deepcopy(old); clock = preserved_clock(old['clock_plan'])
    result.update(schema=INPUT_SCHEMA, test='driven_extend16_n128', case=CASE, nstep=NSTEPS, clock_plan=clock,
        t_end=clock['t_end'], nominal_t_end=clock['nominal_t_end'], nominal_t_end_TA=16,
        actual_t_end_TA=old['actual_t_end_TA']*2, protocol_sha256=protocol_sha(),
        interpretation='fresh same-condition time extension; exact old table prefix; no stationarity or convergence verdict')
    result.pop('calliope_in_md5', None)
    return result


def origin_metadata(origin):
    origin = plain(origin, file=False)
    need(origin.name == OLD_NAME and origin.is_dir(), 'fixed audited origin required')
    mf = pinned(safe(origin, 'audit/transfer_manifest.json'), OLD_MF_PIN)
    ctx = pinned(safe(origin, 'audit/native_context.json'), OLD_CTX_PIN)
    summary = pinned(safe(origin, OLD_RUN+'/summary_driven_common_dt_native.json'), OLD_SUM_PIN)
    need(origin == Path(ctx['preflight_root']).parent/OLD_NAME, 'fixed absolute origin location differs')
    need(mf['operational_success'] is True and summary['pass_'] is True and summary['schema'] == 'srmhd-driven-common-dt-native-v1'
         and summary['scientific_verdict'] == 'not_assessed', 'audited old decision differs')
    base = pinned(safe(origin, 'audit/source_sha256.json'), BASE_PIN)
    extension = pinned(safe(origin, 'audit/native_extension_source_sha256.json'), OLD_EXT_PIN)
    need(len(base) == 334 and len(extension) == 3 and not set(base)&set(extension), 'old337 authorities differ')
    sources = {**base, **extension}
    for name, pin in sources.items(): need(digest(safe(origin, name)) == pin, 'old source changed: '+name)
    selected = ['audit/native_context.json', OLD_RUN+'/summary_driven_common_dt_native.json']
    selected += [OLD_RUN+'/'+OLD_CASE+'/'+name for name in ('conservation.dat', 'budget.dat', 'cfl.dat', 'reg.dat')]
    for name in selected: need(descriptor(safe(origin, name)) == mf['files'][name], 'old proof/raw bytes changed: '+name)
    return dict(origin=origin, old_transfer=mf, old_context=ctx, old_summary=summary, old_sources=sources)


def old_modules(ctx=None):
    guard(); origin = plain((ctx or {}).get('origin', ORIGIN), file=False)
    meta = origin_metadata(origin); key = str(origin)
    if key not in _MODULES:
        path = safe(origin, 'tests/SRMHD_COMP_ISOTH/stages/driven_common_dt_native.py')
        spec = importlib.util.spec_from_file_location('audited_extend16_n128_native_origin', path)
        N = importlib.util.module_from_spec(spec); spec.loader.exec_module(N)
    else: N = _MODULES[key]
    need(N.ROOT == origin, 'old module root was rebased')
    d = N.verify_inputs(origin/'audit/source_sha256.json', BASE_PIN, origin/'audit/native_extension_source_sha256.json', OLD_EXT_PIN,
        context=origin/'audit/native_context.json', context_sha256=OLD_CTX_PIN, fresh=False)
    np, P, K, G, W = N.science()
    for module in (P, K, G, W): plain(module.__file__).relative_to(origin)
    _MODULES[key] = N
    return dict(meta, N=N, C=N.C, np=np, P=P, K=K, G=G, W=W, old_reference=d, old_case=d['cases'][OLD_CASE],
        compiled_build_receipt=origin/'audit/provenance/build_monitor_bmean.json')


def science(origin=None):
    # Pure table/window kernels do not re-run two-grid recovery for each scalar
    # check. Public input verification still calls the real old verifier.
    guard(); path = plain(ORIGIN if origin is None else origin, file=False); key = str(path)
    if key not in _MODULES: old_modules(dict(origin=str(path)))
    return _MODULES[key].science()


def prepare(extension_manifest, extension_sha256, *, origin=None):
    guard(); need(ROOT.name == ROOT_NAME, 'dedicated fresh extension root required')
    verify_sources(extension_manifest, extension_sha256); plain(extension_manifest).relative_to(ROOT)
    origin = plain(origin or ORIGIN, file=False); need(origin == ORIGIN, 'prepare origin must be the fixed sibling')
    modules = old_modules(dict(origin=str(origin))); P, W, N = [modules[k] for k in ('P', 'W', 'N')]
    old = modules['old_case']; case = derive_case(old); oldrun = origin/OLD_RUN/OLD_CASE
    desc = modules['old_reference']['references'][OLD_CASE]; binary = modules['old_context']['binary']
    for path in (RUNS, REF, ROOT/CONTEXT, ROOT/binary['path']): need(not plain(path, file=False).exists(), 'preserve existing extension outputs')
    RUNS.mkdir(parents=True); REF.mkdir(); run = RUNS/CASE; (run/'ic').mkdir(parents=True)
    for field in P.G.NAMES+('time',): shutil.copyfile(safe(oldrun, 'ic/'+field+'.dat'), run/'ic'/(field+'.dat'))
    shutil.copyfile(safe(origin/Path(OLD_RUN+'_reference'), desc['filename']), REF/desc['filename'])
    target = ROOT/binary['path']; target.parent.mkdir(parents=True, exist_ok=True); shutil.copyfile(safe(origin, binary['path']), target); target.chmod(0o700)
    text = P.C.render(P.namelist(case)); (run/'calliope.in').write_text(text); case['calliope_in_md5'] = digest(run/'calliope.in', 'md5')
    write_json(run/'case.json', case); (run/'nproc').write_text('4\n'); (run/'exe').write_text(binary['path']+'\n')
    (RUNS/CASEFILE).write_text(str(run.relative_to(ROOT))+'\n')
    inputs = {CASE+'/'+name: digest(safe(run, name)) for name in P.INPUT_FILES}; inputs[CASEFILE] = digest(RUNS/CASEFILE)
    ref = dict(schema=INPUT_SCHEMA, case=case, reference=desc, input_snapshot=inputs, binary=binary,
        origin=str(origin), old_transfer_sha256=OLD_MF_PIN, old_context_sha256=OLD_CTX_PIN, old_summary_sha256=OLD_SUM_PIN,
        extension_sha256=extension_sha256, protocol=protocol(), protocol_sha256=protocol_sha())
    write_json(REF/'manifest.json', ref)
    context = dict(schema=CONTEXT_SCHEMA, origin=str(origin), extension_manifest=plain(extension_manifest).relative_to(ROOT).as_posix(),
        extension_sha256=extension_sha256, reference_sha256=digest(REF/'manifest.json'), old_transfer_sha256=OLD_MF_PIN,
        old_context_sha256=OLD_CTX_PIN, old_summary_sha256=OLD_SUM_PIN, old_source_files=337,
        old_base_sha256=BASE_PIN, old_extension_sha256=OLD_EXT_PIN, compiled_source_files=327,
        binary=binary, clock_plan=case['clock_plan'], protocol_sha256=protocol_sha(), scientific_verdict='not_assessed')
    _verify_new(ref, modules, fresh=True); verify_sources(extension_manifest, extension_sha256)
    write_json(ROOT/CONTEXT, context); return context


def _verify_new(d, modules, *, fresh=False):
    P, W, old = modules['P'], modules['W'], modules['old_case']; origin = modules['origin']; run = RUNS/CASE
    need(d['schema'] == INPUT_SCHEMA and d['protocol'] == protocol() and d['protocol_sha256'] == protocol_sha()
         and d['origin'] == str(origin) and d['old_transfer_sha256'] == OLD_MF_PIN
         and d['old_context_sha256'] == OLD_CTX_PIN and d['old_summary_sha256'] == OLD_SUM_PIN, 'new input protocol differs')
    want = derive_case(old); case = json.loads(safe(run, 'case.json').read_text())
    need(set(case) == set(want)|{'calliope_in_md5'} and all(case.get(k) == v for k, v in want.items())
         and case == d['case'], 'derived case differs')
    newnml, oldnml = P.namelist(case), copy.deepcopy(P.namelist(old)); oldnml['time_parameters']['nstep'] = NSTEPS
    need(newnml == oldnml and safe(run, 'calliope.in').read_text() == P.C.render(newnml), 'physical input differs beyond nstep')
    need(safe(run, 'nproc').read_text() == '4\n' and safe(run, 'exe').read_text() == d['binary']['path']+'\n', 'execution controls differ')
    need(d['reference'] == modules['old_reference']['references'][OLD_CASE] and d['binary'] == modules['old_context']['binary'], 'reference/binary binding differs')
    expected = {CASEFILE}|{CASE+'/'+name for name in P.INPUT_FILES}; need(set(d['input_snapshot']) == expected, 'exact one-case input set required')
    for name, pin in d['input_snapshot'].items(): need(digest(safe(RUNS, name)) == pin, 'new input changed')
    need(safe(RUNS, CASEFILE).read_text() == str(run.relative_to(ROOT))+'\n', 'case order differs')
    need(digest(safe(run, 'calliope.in'), 'md5') == case['calliope_in_md5'], 'input annotation differs')
    oldrun = origin/OLD_RUN/OLD_CASE
    exact_ic(run, P.G.NAMES+('time',))
    for field in P.G.NAMES+('time',):
        name = field+'.dat'; need(safe(run, 'ic/'+name).read_bytes() == safe(oldrun, 'ic/'+name).read_bytes(), 'rawIC byte copy differs')
    u = W._reference_array(REF, d['reference'], 128)
    need(P.read_state(run, case).tobytes() == u.tobytes(), 'new rawIC/NPY readback differs')
    need(descriptor(safe(ROOT, d['binary']['path'])) == {k: d['binary'][k] for k in ('size', 'sha256', 'md5')}
         and os.access(ROOT/d['binary']['path'], os.X_OK), 'new copied binary differs')
    need({p.name for p in REF.iterdir()} == {'manifest.json', d['reference']['filename']}, 'reference set differs')
    need(not any(p.is_symlink() for p in RUNS.iterdir()) and {p.name for p in RUNS.iterdir() if p.is_dir()} == {CASE}, 'run matrix differs')
    if fresh:
        need({p.name for p in RUNS.iterdir()} == {CASE, CASEFILE} and {p.name for p in run.iterdir()} == {'case.json', 'calliope.in', 'nproc', 'exe', 'ic'}, 'extension input not fresh')
    return d


def verify_inputs(extension_manifest, extension_sha256, *, context, context_sha256, fresh=False):
    guard(); verify_sources(extension_manifest, extension_sha256)
    ctx = pinned(context, context_sha256)
    need(plain(context) == ROOT/CONTEXT and ctx['schema'] == CONTEXT_SCHEMA and ctx['extension_sha256'] == extension_sha256
         and safe(ROOT, ctx['extension_manifest']) == plain(extension_manifest), 'context source authority differs')
    need(ctx['old_transfer_sha256'] == OLD_MF_PIN and ctx['old_context_sha256'] == OLD_CTX_PIN and ctx['old_summary_sha256'] == OLD_SUM_PIN
         and ctx['old_base_sha256'] == BASE_PIN and ctx['old_extension_sha256'] == OLD_EXT_PIN
         and ctx['old_source_files'] == 337 and ctx['compiled_source_files'] == 327, 'context origin tuple differs')
    need(Path(ctx['origin']).is_absolute(), 'absolute origin required'); modules = old_modules(ctx)
    d = pinned(REF/'manifest.json', ctx['reference_sha256'])
    need(d['extension_sha256'] == extension_sha256 and ctx['binary'] == d['binary']
         and ctx['clock_plan'] == d['case']['clock_plan'] and ctx['protocol_sha256'] == protocol_sha(), 'new context/reference tuple differs')
    return _verify_new(d, modules, fresh=fresh)


def numeric_lines(path):
    return [line for line in plain(path).read_bytes().splitlines(keepends=True) if line.strip() and not line.lstrip().startswith(b'#')]


def prefix_rows(oldrun, newrun):
    rows = {}
    for name, count in (('conservation.dat', OLD_STEPS+1), ('budget.dat', OLD_STEPS), ('cfl.dat', OLD_STEPS), ('reg.dat', OLD_STEPS)):
        a, b = numeric_lines(safe(oldrun, name)), numeric_lines(safe(newrun, name))
        need(len(a) == count and len(b) == (NSTEPS+1 if name == 'conservation.dat' else NSTEPS) and a == b[:count], 'old numeric-row byte prefix differs: '+name)
        rows[name] = count
    return dict(pass_=True, rows=rows, old_terminal_row_included=True, intermediate_field_equality_claim=False)


def table_gates(tables, cj, stats, *, origin=None):
    np, P, K, G, W = science(origin); n, dt = cj['nstep'], cj['dt']
    need(cj['N'] == 128 and n == NSTEPS and dt == DT, 'canonical sixteen-TA table controls required')
    for name, shape in {'conservation.dat': (n+1, 27), 'budget.dat': (n, 27), 'cfl.dat': (n, 7), 'reg.dat': (n, 6)}.items():
        a = tables[name]
        need(a.shape == shape and np.isfinite(a).all() and (a[:, 1] == dt).all()
             and np.max(np.abs(a[:, 0]-np.arange(shape[0])*dt)) <= K.CLOCK*dt, 'table schema/clock/finite failed: '+name)
    need(stats['reg_on'] is True and stats['calls'] == 3*n and stats['invalid_calls'] == 0
         and 0 <= stats['active_calls'] <= stats['calls'] and 0 <= stats['max_nu_ratio'] <= 1, 'all-stage RJD failed')
    cons, cfl, reg = [tables[k] for k in ('conservation.dat', 'cfl.dat', 'reg.dat')]
    need(P.namelist(cj)['numerics_parameters']['rec_maxit'] == 100, 'canonical recovery maximum differs')
    K.counts(cons, 128**3); K.counts(cfl, 128**3, 5, 6)
    need((cons[:, 17:21] > 0).all() and (cons[:, 21] >= 1).all() and ((cons[:, 22] >= 0)&(cons[:, 22] < 1)).all(), 'positive/subluminal monitor failed')
    for a, bound in ((cfl, cj['dt_adv']), (reg, cj['dt_reg'])):
        need(np.allclose(a[:, 2], bound, rtol=K.RTOL, atol=0.) and (a[:, 1] <= a[:, 2]).all(), 'CFL/RJD canonical bound failed')
    need(((reg[:, 3:5] >= 0)&(reg[:, 3:5] <= 1)).all() and (reg[:, 5] >= 0).all()
         and reg[:, 3].max() <= stats['max_nu_ratio']+K.RTOL, 'stage1 RJD observations failed')


def partial_record():
    return dict(schema=SCHEMA, case=CASE, pass_=False, native_status=dict(state='inputs_not_verified'), notes=[],
        observed_sha256={}, timer=dict(available=False), windows=None, final=None, prefix=None,
        classification='operational_only', scientific_verdict='not_assessed')


def window_report(cons,budget,reg,cj,windows,*,origin=None):
    np,P,K,G,W=science(origin)
    nstep=cj['nstep']
    need(cons.shape==(nstep+1,27) and budget.shape==(nstep,27) and reg.shape==(nstep,6) and all(np.isfinite(x).all() for x in (cons,budget,reg)),'window schema/finite gate failed')
    need((cons[:,13]>0).all() and (cons[:,14:17]>=0).all(),'positive rho and quadratic monitors required')
    volume,B0,h,dt=cj['volume'],cj['B0'],cj['h'],cj['dt'];M0=cj['initial']['M0'];EdB0=cj['initial']['initial_cons'][12]
    need(all(math.isfinite(x) and x>0 for x in (volume,B0,h,dt,M0,EdB0,cj['theta'],cj['T_A'])),'fixed positive normalizers required')
    records=[]
    for win in windows:
        start,end=win['start_step'],win['end_step']
        need(type(start) is int and type(end) is int and 0<=start<end<=nstep,'explicit window endpoints invalid')
        c=cons[start:end+1];b=budget[start:end];r=reg[start:end]
        squares=dict(Aeff=float(G._trapezoid_average(2*c[:,12]/(volume*B0**2))),veff=float(G._trapezoid_average(c[:,15]/volume)),ueff=float(G._trapezoid_average(c[:,16]/volume)))
        state={k:math.sqrt(v) if v>=0 else None for k,v in squares.items()}
        state.update(mean_squares=squares,Ms=state['veff']/math.sqrt(cj['theta']/h) if state['veff'] is not None else None,
                     sigma_b_mean=float(G._trapezoid_average(c[:,14]/(h*c[:,13]))),rho_min=float(c[:,17].min()),W_max=float(c[:,21].max()),v_max=float(c[:,22].max()))
        integ=lambda i:float(np.sum(b[:,i]*b[:,1]));de=float(c[-1,7]-c[0,7]);dm=float(c[-1,2]-c[0,2])
        energy=dict(heat=integ(8),force_direct=integ(22),force_work=integ(23),RJD=integ(20),hyper=integ(10),
            pure_alias=float(np.sum((b[:,9]-b[:,23]-b[:,20])*b[:,1])),time_residual=integ(11),energy_change=de,energy_telescoping_error=integ(6)-de)
        mass=dict(change=dm,drift_start=float(c[0,2]-M0),drift_end=float(c[-1,2]-M0),actual_rate_integral=integ(2),hyper=integ(4),
            N_inclusive=integ(3),N_without_RJD=float(np.sum((b[:,3]-b[:,21])*b[:,1])),direct_RJD=integ(21),time_residual=integ(5),mass_telescoping_error=integ(2)-dm)
        record=dict(**win,state=state,duration=(end-start)*dt,
            nominal_start_TA=start/PER_TA,nominal_end_TA=end/PER_TA,
            actual_start_time=float(c[0,0]),actual_end_time=float(c[-1,0]),
            actual_start_TA=float(c[0,0])/cj['T_A'],actual_end_TA=float(c[-1,0])/cj['T_A'],
            time_labels='window names are nominal; actual times/TA use quantized fixed dt',state_scope='closed trapezoid/RMS/extrema',rate_scope='half-open start:end',
            signed=dict(rate_columns_one_based=[i+1 for i in RATE_COLS],rate_integrals=np.sum(b[:,RATE_COLS]*b[:,1,None],axis=0).tolist(),
                energy=energy,energy_over_EdB0={k:v/EdB0 for k,v in energy.items()},mass=mass,mass_over_M0={k:v/M0 for k,v in mass.items()}),
            stage1=dict(active_steps=int(np.count_nonzero(r[:,3]>0)),steps=end-start,max_nu_ratio=float(r[:,3].max()),max_fraction=float(r[:,4].max())))
        json.dumps(record,allow_nan=False);records.append(record)
    return records


def check_run(run, extension_manifest, extension_sha256, *, context, context_sha256):
    guard(); run = plain(run, file=False)
    result = partial_record()
    result.update(context_sha256=context_sha256, old_base_source_sha256=BASE_PIN,
                  extension_source_sha256=extension_sha256, old_transfer_sha256=OLD_MF_PIN,
                  observed_sha256={})
    try:
        need(run == RUNS/CASE, 'canonical extension case path required')
        for p in run.rglob('*'):
            need(not p.is_symlink() and (p.is_dir() or p.is_file()), 'aliased/nonregular native output')
            if p.is_file():
                result['observed_sha256'][p.relative_to(run).as_posix()] = digest(p)
        d = verify_inputs(extension_manifest, extension_sha256,
                          context=context, context_sha256=context_sha256)
        np, P, K, G, W = science(d['origin'])
        cj = d['case']
        result.update(reference_sha256=digest(REF/'manifest.json'),
                      protocol_sha256=d['protocol_sha256'], clock_plan=cj['clock_plan'])
        stdout, exitfile = run/'calliope.out.std', run/'exit_status'
        outputs = any((run/n).exists() for n in ('conservation.dat', 'budget.dat', 'cfl.dat', 'reg.dat', 'restart'))
        if not stdout.exists() and not exitfile.exists() and not outputs:
            result['native_status']['state'] = 'not_run'
            result['notes'].append('native case not started'); return result
        result['native_status']['state'] = 'incomplete_or_failed'
        text = safe(run, 'calliope.out.std').read_text(errors='replace')
        status = safe(run, 'exit_status').read_text().strip()
        complete = status == 'exit 0' and K.ST.RE_STEPS.findall(text) == [str(NSTEPS)]
        failure = K.parse_failure(text, status, complete=complete)
        result['native_status'].update(complete=complete, exit_status=status, failure=failure)
        modes = re.findall(r'forcing: nk_stir = (\d+) modes per field, stir_seed = (\d+)', text)
        need(modes == [('25', '314159')], 'native forcing count/seed differs')
        need(complete and failure['cause'] is None and not list(run.glob('chunk_*'))
             and not (run/'t_end').exists() and not (run/'t_end.dat').exists(), 'normal single-attempt completion not established')
        K.executed_input(run, cj)
        stats = K.ST.parse_stage_stats(text)
        tables = {n: np.atleast_2d(np.loadtxt(safe(run, n))) for n in ('conservation.dat', 'budget.dat', 'cfl.dat', 'reg.dat')}
        table_gates(tables, cj, stats, origin=d['origin'])
        for name in ('out1d', 'out2d', 'out3d'):
            p = run/name
            need(not p.exists() or (p.is_dir() and not any(p.iterdir())), 'unexpected native periodic fields')
        u0 = W._reference_array(REF, d['reference'], cj['N'])
        g, final = K.read_state(run, cj)
        num = P.namelist(cj)['numerics_parameters']
        m = P.S3.Map(g, cj['theta'], dissip=None, rec_tol=num['rec_tol'], rec_maxit=num['rec_maxit'])
        with np.errstate(over='raise', invalid='raise', divide='raise'):
            primitives = (m.prim(m.filter_state(u0)), m.prim(final))
        for p in primitives:
            need(np.max(np.abs(p['w'][0])) <= num['s_abort']
                 and all(np.isfinite(p[k]).all() for k in ('D', 'rho', 'W', 'v', 'B', 'S'))
                 and (p['D'] > 0).all() and (p['rho'] > 0).all() and (p['W'] >= 1).all()
                 and (np.sum(p['v']**2, axis=0) < 1).all(), 'native recovered physical domain failed')
        mon0, mon = [m.monitors(p) for p in primitives]
        expected = np.asarray([m.cons_row(0., cj['dt'], mon0, mon0['M']),
                               m.cons_row(cj['t_end'], cj['dt'], mon, mon0['M'])])
        scale = max(abs(mon0['M']), abs(mon0['E']), 1.)
        error = K.physical_rows(tables['conservation.dat'][[0, -1]], expected, scale)
        K.physical_rows(tables['conservation.dat'][[0]], np.asarray([cj['initial_cons']]), scale)
        result.update(pass_=True, stats=stats, timer=K.timer_check(text, NSTEPS), recovered_physical_max_abs=error,
            windows=window_report(tables['conservation.dat'], tables['budget.dat'], tables['reg.dat'], cj, windows(), origin=d['origin']),
            prefix=prefix_rows(Path(d['origin'])/OLD_RUN/OLD_CASE,run),
            final=dict(rho_min=mon['rho_min'], W_max=mon['W_max'], actual_t_end=cj['t_end'], actual_end_TA=cj['actual_t_end_TA']),
            recovery_scope='initial filter once; final raw restart never re-filtered; existing25physical-column allowance',
            prefix_scope='exact old eight-TA numeric-row byte prefix; no intermediate Fourier-field equality claim')
        result['native_status']['state'] = 'complete'
        json.dumps(result, allow_nan=False)
        verify_inputs(extension_manifest, extension_sha256,
                      context=context, context_sha256=context_sha256)
        need(all(digest(safe(run, name)) == pin for name, pin in result['observed_sha256'].items()), 'native raw bytes changed during analysis')
    except ERRORS as err:
        result['pass_'] = False; result['windows'] = None; result['final'] = None; result['prefix'] = None
        result['notes'].append(type(err).__name__+': '+str(err)[:200])
    return result


def analyze(extension_manifest, extension_sha256, *, context, context_sha256):
    record = check_run(RUNS/CASE, extension_manifest, extension_sha256, context=context, context_sha256=context_sha256)
    return dict(schema=SCHEMA,pass_=record['pass_'],cases=[record],context_sha256=context_sha256,
        extension_sha256=extension_sha256,old_transfer_sha256=OLD_MF_PIN,old_summary_sha256=OLD_SUM_PIN,
        classification='operational_only',scientific_verdict='not_assessed',raw_postchecks_written=False,
        windows=record['windows'] if record['pass_'] else None,new_mass_stationarity_thresholds=None,
        interpretation='fresh same-condition time extension; signed windows reported only; no intermediate field-prefix or stationarity verdict')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__); sub = ap.add_subparsers(dest='command', required=True)
    prep = sub.add_parser('prepare'); prep.add_argument('--origin', type=Path)
    verify = sub.add_parser('verify'); verify.add_argument('--fresh', action='store_true')
    check = sub.add_parser('check'); check.add_argument('run', type=Path); check.add_argument('--out', type=Path)
    agg = sub.add_parser('analyze'); agg.add_argument('--out', type=Path)
    for parser in (prep, verify, check, agg):
        parser.add_argument('--extension-manifest', type=Path, required=True); parser.add_argument('--extension-sha256', required=True)
        if parser != prep: parser.add_argument('--context', type=Path, required=True); parser.add_argument('--context-sha256', required=True)
    args = ap.parse_args(argv); guard(); common = (args.extension_manifest, args.extension_sha256)
    if args.command == 'prepare':
        prepare(*common, origin=args.origin); print(json.dumps(dict(context=str(ROOT/CONTEXT), sha256=digest(ROOT/CONTEXT), native_solver_runs=0))); return 0
    kw = dict(context=args.context, context_sha256=args.context_sha256)
    if args.command == 'verify':
        verify_inputs(*common, **kw, fresh=args.fresh); print('one fresh extend16 N128 input verified' if args.fresh else 'extend16 N128 input verified'); return 0
    parent = RUNS/CASE if args.command == 'check' else RUNS
    if args.command == 'check': need(plain(args.run, file=False) == parent, 'canonical single case required')
    out = plain(args.out or parent/(POSTCHECK if args.command == 'check' else SUMMARY), file=False)
    need(out.parent == parent and not out.exists(), 'new exclusive result in checked case/batch required')
    result = check_run(parent, *common, **kw) if args.command == 'check' else analyze(*common, **kw)
    write_json(out, result); return 0 if result['pass_'] else 1


if __name__ == '__main__': raise SystemExit(main())
