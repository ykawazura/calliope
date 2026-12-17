#!/usr/bin/env python3
"""Guarded short driven pairs; immutable donor bytes, no solver or scheduler here."""
import argparse
import copy
import hashlib
import importlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import platform
import re
import shutil
import sys
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SPEC = HERE/'density_split_driven_spec.json'
SPEC_SHA256 = '32636d174c4cb58dc8fa39982dadd826c4067769ecea62aab12fde54cc6bccbb'
SCHEMA = 'srmhd-density-split-driven-input-v1'
RUN_SCHEMA = 'srmhd-density-split-driven-result-v1'
CASEFILE = 'cases_density_split_driven.txt'
CONTEXT = 'driven_context.json'
POSTCHECK = 'postcheck_density_split_driven.json'
SUMMARY = 'summary_density_split_driven.json'
FIELDS = ('lnD', 'sx', 'sy', 'sz', 'bx', 'by', 'bz')
INPUTS = {'case.json', 'calliope.in', 'nproc', 'exe', 'ic/time.dat'} | {'ic/'+n+'.dat' for n in FIELDS}


def need(ok, message):
    if not ok:
        raise ValueError(message)


def plain(path):
    p = Path(os.path.abspath(path))
    need(not any(q.is_symlink() for q in (p, *p.parents)), 'aliased path')
    return p


def relative(name):
    need(type(name) is str and bool(name), 'relative path required')
    p = PurePosixPath(name)
    need(bool(p.parts) and not p.is_absolute() and p.as_posix() == name and
         '..' not in p.parts and '\\' not in name, 'unsafe relative path')
    return p


def safe(root, name):
    p = plain(plain(root)/relative(name))
    need(p.is_file(), 'missing regular artifact')
    return p


def descriptor(path):
    p = plain(path); need(p.is_file(), 'regular file required')
    sha, md5, size = hashlib.sha256(), hashlib.md5(), 0
    with p.open('rb') as handle:
        for block in iter(lambda: handle.read(1 << 20), b''):
            sha.update(block); md5.update(block); size += len(block)
    return dict(size_bytes=size, sha256=sha.hexdigest(), md5=md5.hexdigest())


def strict_json(path):
    def pairs(items):
        d = {}
        for k, v in items:
            need(k not in d, 'duplicate JSON key'); d[k] = v
        return d
    def bad(value):
        raise ValueError('nonfinite JSON')
    return json.loads(plain(path).read_text(), object_pairs_hook=pairs, parse_constant=bad)


def pinned(path, pin):
    need(type(pin) is str and re.fullmatch('[0-9a-f]{64}', pin), 'invalid external SHA')
    need(descriptor(path)['sha256'] == pin, 'external SHA differs')
    return strict_json(path)


def write_json(path, value):
    text = json.dumps(value, indent=2, sort_keys=True, allow_nan=False)+'\n'
    with plain(path).open('x') as handle: handle.write(text)


def write_new(path, text):
    with plain(path).open('x') as handle: handle.write(text)


def copy_new(source, target):
    with plain(source).open('rb') as src, plain(target).open('xb') as dst:
        shutil.copyfileobj(src, dst)
    need(descriptor(source) == descriptor(target), 'copied bytes differ')


def read_spec():
    return pinned(SPEC, SPEC_SHA256)


def case_names():
    return list(read_spec()['case_names'])


def locations(runs=None, run=None, context=None):
    wanted = plain(ROOT/read_spec()['output'])
    if runs is not None: need(plain(runs) == wanted, 'noncanonical driven output root')
    if run is not None:
        p = plain(run)
        need(p.parent == wanted and p.name in case_names(), 'noncanonical driven case')
    if context is not None: need(plain(context) == wanted/CONTEXT, 'noncanonical driven context')
    return wanted


def compute_guard(environ=None, system=None, isolated=None, no_bytecode=None, root=None, cwd=None):
    e = os.environ if environ is None else environ
    actual = plain(ROOT if root is None else root)
    need((sys.flags.isolated if isolated is None else isolated) == 1 and
         bool(sys.dont_write_bytecode if no_bytecode is None else no_bytecode), 'compute requires -I -B')
    need((platform.system() if system is None else system) == 'Linux' and
         str(actual) == read_spec()['remote_root'] and
         plain(Path.cwd() if cwd is None else cwd) == actual, 'exact dedicated compute root required')
    need(e.get('NSLOTS') == '4' and e.get('NHOSTS') == '1' and
         re.fullmatch('[1-9][0-9]*', e.get('JOB_ID', '')), 'four slots and one host required')


def packages():
    compute_guard()
    if str(HERE) not in sys.path: sys.path.insert(0, str(HERE))
    modules = {}
    for key, name in dict(np='numpy', G='gen_ic', C='srmhd_case', S3='srmhd_rhs3d', K='check_driven_perf').items():
        modules[key] = importlib.import_module(name)
        if key != 'np': need(plain(modules[key].__file__) == HERE/(name+'.py'), 'helper import origin differs')
    return SimpleNamespace(**modules)


def normalized_descriptor(d):
    need(type(d) is dict and set(d) in ({'size', 'md5', 'sha256'}, {'size_bytes', 'md5', 'sha256'}), 'invalid origin descriptor')
    return dict(size_bytes=d.get('size_bytes', d.get('size')), md5=d['md5'], sha256=d['sha256'])


def origin_data():
    """Metadata/byte-only: never imports science or traverses an old tree."""
    result, snapshot = {}, {}
    for name, rule in read_spec()['authorities'].items():
        root = plain(rule['root']); mf = safe(root, rule['manifest'])
        data = pinned(mf, rule['manifest_sha256'])
        need(all(data.get(k) == v for k, v in rule['identity'].items()), 'origin manifest identity differs')
        snapshot[str(mf)] = dict(path=str(mf), **descriptor(mf))
        for leaf in rule['selected_leaves']:
            p = safe(root, leaf); actual = descriptor(p)
            need(actual == normalized_descriptor(data['files'][leaf]), 'selected origin bytes differ')
            snapshot[str(p)] = dict(path=str(p), **actual)
        result[name] = dict(root=root, manifest=data)
    return result, [snapshot[k] for k in sorted(snapshot)]


def authenticate_origins():
    """Public stdlib snapshot API for the allocation wrapper's pre/post checks."""
    return origin_data()[1]


def verify_origin_snapshot(snapshot):
    changed = []
    for row in snapshot:
        try:
            same = descriptor(row['path']) == {k: row[k] for k in ('size_bytes', 'sha256', 'md5')}
        except (OSError, ValueError): same = False
        if not same: changed.append(row['path'])
    return dict(pass_=not changed, checked_files=len(snapshot), changed=changed)


def source_authority(path, pin):
    s = read_spec(); data = pinned(path, pin)
    need(type(data) is dict and set(data) == set(s['runtime_source_paths']) and len(data) == 340,
         'exact340 runtime source map required')
    for n, h in data.items():
        relative(n); need(type(h) is str and re.fullmatch('[0-9a-f]{64}', h) and descriptor(safe(ROOT, n))['sha256'] == h, 'runtime source changed')
    need(all(data.get(n) == h for n, h in s['baseline_sources'].items()), 'prior336 source authority changed')
    return data


def binary_authority(origins):
    s = read_spec()['binary']; root = origins[s['authority']]['root']
    path = safe(root, s['path']); d = descriptor(path)
    need(d == {k: s[k] for k in ('size_bytes', 'sha256', 'md5')} and os.access(path, os.X_OK), 'existing binary differs')
    build = strict_json(safe(root, s['build_receipt']))
    need(build['pass_'] is True and build['source_unchanged'] is True and build['dependencies_unchanged'] is True and
         build['commit'] == s['compiled_commit'] and build['source_files'] == 332 and
         build['source_manifest_sha256'] == s['compiled_source_sha256'] and
         build['binary']['path'] == s['path'] and build['binary']['sha256'] == s['sha256'], 'compiled binary authority differs')
    compiled = pinned(safe(root, s['source_manifest']), s['compiled_source_sha256'])
    need(len(compiled) == 332 and all(read_spec()['baseline_sources'].get(n) == h for n, h in compiled.items()
         if n.startswith('src/') or n in ('Makefile', 'Makefile.in')), 'compiled native source changed')
    return dict(path=str(path), **d, compiled_commit=s['compiled_commit'], compiled_source_sha256=s['compiled_source_sha256'])


def expected_case(name):
    need(name in case_names(), 'unknown driven case')
    family, method, count = name.split('_'); n = int(count[1:]); s = read_spec()
    cj = copy.deepcopy(s['physics'])
    cj.update(schema=SCHEMA, case=name, family=family, method=method, nstep=n, t_end=n*cj['dt'],
              grid=[64]*3, nproc=4, dims=[2, 2], density_diffusion_form='log' if method == 'log' else 'split_D',
              budget_columns=27 if method == 'log' else 29, reg_on=True,
              exe=str(Path(s['authorities']['binary']['root'])/s['binary']['path']),
              exe_sha256=s['binary']['sha256'], spec_sha256=SPEC_SHA256,
              OU_reset=True, original_trajectory_continuation=False, scientific_verdict='not_assessed', production_adoption=False)
    return cj


def namelist(cj):
    C = packages().C; f = cj['forcing']
    nml = C.make_nml(ic=('restart', {}), mpi=cj['mpi'], box=dict(nlx=64, nly=64, nlz=64, pruned=False),
        time=dict(dt=cj['dt'], nstep=cj['nstep'], cfl=.5, reset_method="'stop'"),
        phys=dict(theta=cj['theta'], **cj['hyper']),
        num=dict(filter_lnD=False, filter_mom=True, filter_mag=True, rec_tol=cj['rec_tol'],
                 rec_maxit=cj['rec_maxit'], s_abort=cj['s_abort'], density_diffusion_form="'"+cj['density_diffusion_form']+"'"),
        sr_diag=dict(write_intvl_cons=0., budget=True), diag=dict(write_intvl=0., write_intvl_2D=0., write_intvl_3D=0.),
        force=dict(driven=True, fix_power=False, elsasser=False, nfields=2, kmin=f['kmin'], kmax=f['kmax'],
                   stir_seed=f['stir_seed'], ene_inj=0., xhl_inj=0., res_inj=0.))
    omega = '('+C.fmt(f['frequency'][0])+','+C.fmt(f['frequency'][1])+')'
    nml['forced_fields'] = {'field_names(1)': "'mx'", 'field_names(2)': "'my'", 'amplitudes(1)': f['amplitude'],
                          'amplitudes(2)': f['amplitude'], 'frequencies(1)': omega, 'frequencies(2)': omega}
    nml['reg_parameters'] = copy.deepcopy(cj['reg'])
    return nml


def read_time(path):
    lines = safe(path.parent, path.name).read_text().splitlines()
    need(len(lines) == 2, 'single time record required')
    values = [float(x.replace('D', 'E')) for x in lines[1].split()]
    need(len(values) == 2 and all(math.isfinite(x) for x in values), 'invalid tt/tsc')
    return values


def read_ic(run, cj, q):
    np, G = q.np, q.G
    ic_leaves(run)
    for n in FIELDS: need(safe(run, 'ic/'+n+'.dat').stat().st_size == 16*64*64*33, 'IC record length differs')
    need(read_time(run/'ic/time.dat') == [0., 0.], 'derived clock must start at zero')
    g = G.Grid(64, 64, 64); lk, sk, bk, _ = G.read_restart(str(run/'ic'), g)
    u = np.asarray([lk]+list(sk)+list(bk))
    need(u.shape == (7, 64, 64, 33) and u.dtype == np.dtype('complex128') and np.isfinite(u).all(), 'IC array invalid')
    return g, u


def ic_leaves(run):
    ic = plain(Path(run)/'ic')
    names = {n+'.dat' for n in FIELDS+('time',)}
    need(ic.is_dir() and {p.name for p in ic.iterdir()} == names, 'exact IC eight leaves required before native')
    for name in names: safe(ic, name)


def failure_evidence(run, text):
    """Preserve diagnostics as text/bytes; stored tt is not an RK stage time."""
    files = {p.name: descriptor(p) for p in sorted(run.glob('density_diffusion_fail_p*.dat'))}
    return dict(files=files, stdout_step_stage=[dict(step=int(a), stage=int(b)) for a, b in
        re.findall(r'nonfinite density diffusion at\s+\d+ points \(step\s+(\d+), stage\s+(\d+)\)', text)],
        stored_time_scope='native stored tt; not an RK stage time')


def json_finite_record(record):
    """Validate before committing optional numerical detail to a failure record."""
    json.dumps(record, allow_nan=False)
    return record


def process_metadata(run, cj, status):
    a, p = strict_json(safe(run, 'attempt.json')), strict_json(safe(run, 'process_exit.json'))
    need(a == dict(ordinal=case_names().index(run.name)+1, native_runs=1, resolved_origin_exe=cj['exe'],
        exe_sha256=cj['exe_sha256'], nstep=cj['nstep'], input_sha256=descriptor(safe(run, 'calliope.in'))['sha256'],
        retry=False, independent_zero_origin=True), 'native attempt authority differs')
    need(set(p) == {'status', 'timed_out', 'elapsed_s'} and type(p['status']) is int and
         p['timed_out'] is False and type(p['elapsed_s']) in (int, float) and math.isfinite(p['elapsed_s']) and
         p['elapsed_s'] >= 0 and p['status'] == 0 and status == 'exit 0', 'native process failed or timed out')
    return dict(attempt=a, process=p)


def method_comparison(records):
    indexed = {r['case']: r for r in records}; pairs = []
    for name in ('fresh_n1', 'mature_n1', 'mature_n128'):
        family, count = name.split('_'); a = indexed.get(family+'_log_'+count); b = indexed.get(family+'_split_'+count)
        if not (a and b and a['pass_'] is True and b['pass_'] is True): continue
        log, split = a['signed_budget']['mass_drift_over_M0'], b['signed_budget']['mass_drift_over_M0']
        pairs.append(dict(pair=name, log_case=a['case'], split_case=b['case'], log=log, split=split,
            delta_split_minus_log=split-log, abs_split_over_abs_log=abs(split)/abs(log) if log else None))
    return json_finite_record(dict(pairs=pairs, classification='reported_only', improvement_gate=False, production_adoption=False))


def primitive(m, u, cj, np):
    p = m.prim(u)
    need(float(np.abs(p['w'][0]).max()) <= cj['s_abort'] and
         all(np.isfinite(p[k]).all() for k in ('D', 'rho', 'W', 'v', 'B', 'S')) and
         (p['D'] > 0).all() and (p['rho'] > 0).all() and (p['W'] >= 1).all() and
         (np.sum(p['v']**2, axis=0) < 1).all(), 'recovered physical domain failed')
    return p


def prepare(source_manifest, source_sha256, out_dir):
    compute_guard(); out = locations(runs=out_dir)
    need(not out.exists() and out.parent.is_dir(), 'new output required')
    sources = source_authority(source_manifest, source_sha256)
    origins, snapshot = origin_data(); binary = binary_authority(origins); s = read_spec()
    donor = origins['donor']['root']; donor_case = strict_json(safe(donor, s['donor_case']+'/case.json'))
    need(descriptor(safe(donor, s['donor_case']+'/case.json'))['sha256'] == s['donor_case_sha256'] and
         all(donor_case[k] == v for k, v in s['physics'].items()), 'donor physical controls differ')
    zero = safe(donor, s['donor_case']+'/ic/time.dat'); need(read_time(zero) == [0., 0.], 'fresh donor clock not zero')
    q = packages(); out.mkdir()
    try:
        copy_new(source_manifest, out/'runtime_source_manifest.json')
        write_json(out/'origin_snapshot.json', snapshot)
        initials, provenance = {}, {}
        for name in case_names():
            cj = expected_case(name); run = out/name; run.mkdir(); (run/'ic').mkdir()
            source_dir = 'ic' if cj['family'] == 'fresh' else 'restart'
            source = donor/s['donor_case']/source_dir
            for field in FIELDS: copy_new(safe(source, field+'.dat'), run/'ic'/(field+'.dat'))
            copy_new(zero, run/'ic/time.dat')
            g, u = read_ic(run, cj, q)
            m = q.S3.Map(g, cj['theta'], dissip=None, filters=(False, True, True), rec_tol=cj['rec_tol'], rec_maxit=cj['rec_maxit'])
            filtered = m.filter_state(u)
            p0 = primitive(m, filtered, cj, q.np); mon = m.monitors(p0)
            filter_report = dict(scope='initial raw versus once-filtered state; report only',
                conserved_fourier_max_abs_by_field={field: float(q.np.abs(filtered[i]-u[i]).max()) for i, field in enumerate(FIELDS)})
            try:
                raw = primitive(m, u, cj, q.np)
                filter_report['primitive'] = dict(available=True,
                    max_abs={k: float(q.np.abs(p0[k]-raw[k]).max()) for k in ('D', 'rho', 'W', 'v', 'B', 'S')})
            except (ValueError, q.S3.MapError, FloatingPointError) as error:
                filter_report['primitive'] = dict(available=False, reason=type(error).__name__,
                    scope='raw-state recovery unavailable; filtered physical input is checked independently')
            initial = dict(M0=mon['M'], E0=mon['E'], initial_cons=m.cons_row(0., cj['dt'], mon, mon['M']), filter_report=filter_report)
            if cj['family'] in initials: need(initial == initials[cj['family']], 'pair initial diagnostics differ')
            initials[cj['family']] = initial
            cj['initial'] = initial
            write_json(run/'case.json', cj); write_new(run/'nproc', '4\n'); write_new(run/'exe', binary['path']+'\n')
            write_new(run/'calliope.in', q.C.render(namelist(cj)))
            provenance[name] = dict(field_source=str(source), field_descriptors={f: descriptor(safe(source, f+'.dat')) for f in FIELDS},
                original_time=dict(path=str(source/'time.dat'), **descriptor(source/'time.dat'), values=read_time(source/'time.dat')),
                derived_time=dict(source=str(zero), **descriptor(zero), values=[0., 0.]), clock_rebased=cj['family'] == 'mature', OU_reset=True)
        write_new(out/CASEFILE, '\n'.join(case_names())+'\n'); write_json(out/'input_provenance.json', provenance)
        immutable = {'runtime_source_manifest.json', 'origin_snapshot.json', 'input_provenance.json', CASEFILE}
        input_snapshot = {n: descriptor(safe(out, n)) for n in immutable}
        input_snapshot.update({name+'/'+n: descriptor(safe(out, name+'/'+n)) for name in case_names() for n in INPUTS})
        context = dict(schema=SCHEMA, pass_=True, spec_sha256=SPEC_SHA256, source_manifest_sha256=source_sha256,
            case_names=case_names(), binary=binary, origin_snapshot=snapshot, input_snapshot=input_snapshot,
            initials=initials, native_executions=0, build_executions=0, production_adoption=False)
        write_json(out/CONTEXT, context); pin = descriptor(out/CONTEXT)['sha256']
        verify(out, out/CONTEXT, pin, fresh=True)
        need(verify_origin_snapshot(snapshot)['pass_'], 'origin changed during preparation')
        return dict(pass_=True, runs=str(out), context=str(out/CONTEXT), sha256=pin, cases=6, native_executions=0, build_executions=0)
    except Exception as error:
        write_json(out/'prepare_failure.json', dict(pass_=False, error_type=type(error).__name__, message=str(error)[:180],
            partial_outputs_preserved=True, production_adoption=False))
        raise


def read_context(runs, context, pin, fresh=False):
    compute_guard(); locations(runs=runs, context=context); runs = plain(runs); d = pinned(context, pin)
    need(d['schema'] == SCHEMA and d['pass_'] is True and d['spec_sha256'] == SPEC_SHA256 and
         d['case_names'] == case_names() and d['production_adoption'] is False, 'context scope differs')
    source_authority(safe(runs, 'runtime_source_manifest.json'), d['source_manifest_sha256'])
    origins, snapshot = origin_data(); need(snapshot == d['origin_snapshot'], 'origin authority changed')
    need(binary_authority(origins) == d['binary'], 'binary authority changed')
    expected = {'runtime_source_manifest.json', 'origin_snapshot.json', 'input_provenance.json', CASEFILE} | {name+'/'+n for name in case_names() for n in INPUTS}
    need(set(d['input_snapshot']) == expected, 'immutable input set differs')
    for n, h in d['input_snapshot'].items(): need(descriptor(safe(runs, n)) == h, 'immutable input changed')
    need(strict_json(runs/'origin_snapshot.json') == snapshot, 'saved origin snapshot differs')
    need((runs/CASEFILE).read_text().splitlines() == case_names() and
         {p.name for p in runs.iterdir() if p.is_dir()} == set(case_names()), 'case order/directories differ')
    if fresh: need({p.name for p in runs.iterdir()} == (expected & {n for n in expected if '/' not in n}) | {CONTEXT} | set(case_names()), 'run root not fresh')
    q = packages(); donor = origins['donor']['root']; spec = read_spec()
    for name in case_names():
        run = runs/name; cj = strict_json(safe(run, 'case.json')); wanted = expected_case(name)
        need(set(cj) == set(wanted) | {'initial'} and all(cj[k] == v for k, v in wanted.items()) and
             cj['initial'] == d['initials'][cj['family']], 'canonical case differs')
        need((run/'nproc').read_text() == '4\n' and (run/'exe').read_text() == d['binary']['path']+'\n' and
             (run/'calliope.in').read_text() == q.C.render(namelist(cj)), 'physical/executable input differs')
        source = donor/spec['donor_case']/('ic' if cj['family'] == 'fresh' else 'restart')
        ic_leaves(run)
        for field in FIELDS: need(descriptor(safe(run, 'ic/'+field+'.dat')) == descriptor(safe(source, field+'.dat')), 'donor field copy differs')
        need(descriptor(safe(run, 'ic/time.dat')) == descriptor(safe(donor, spec['donor_case']+'/ic/time.dat')), 'derived zero clock differs')
        if fresh: need({p.name for p in run.iterdir()} == {'ic', 'case.json', 'calliope.in', 'nproc', 'exe'}, 'case not fresh')
    return d, q


def verify(runs, context, pin, fresh=False):
    read_context(runs, context, pin, fresh)
    return dict(pass_=True, cases=6, fresh=bool(fresh), native_executions=0, production_adoption=False)


def executed_input(run, cj, C):
    actual = safe(run, 'calliope_run.in').read_text().splitlines(); wanted = C.render(namelist(cj)).splitlines()
    need(len(actual) == len(wanted), 'executed input shape differs'); count = 0
    for a, b in zip(actual, wanted):
        if re.fullmatch(r'\s*max_wall_time\s*=.*', b):
            m = re.fullmatch(r'\s*max_wall_time\s*=\s*([+0-9.eEdD-]+)\s*', a)
            need(m is not None and math.isfinite(float(m[1].lower().replace('d', 'e'))) and float(m[1].lower().replace('d', 'e')) > 0, 'invalid executed wall limit'); count += 1
        else: need(a == b, 'executed physical input changed')
    need(count == 1, 'one executed wall field required')


def numeric_lines(path):
    return [line for line in safe(path.parent, path.name).read_bytes().splitlines(keepends=True) if line.strip() and not line.lstrip().startswith(b'#')]


def prefix_gate(run):
    if run.name not in ('mature_log_n128', 'mature_split_n128'): return None
    short = run.parent/run.name.replace('_n128', '_n1')
    for leaf, count in {'conservation.dat': 2, 'budget.dat': 1, 'cfl.dat': 1, 'reg.dat': 1}.items():
        a, b = numeric_lines(short/leaf), numeric_lines(run/leaf)
        need(len(a) == count and a == b[:count], 'short/long all-row byte prefix differs: '+leaf)
    return dict(pass_=True, short_case=short.name, terminal_row_included=True)


def check(run, context, pin):
    compute_guard(); locations(run=run, context=context); run = plain(run)
    result = dict(schema=RUN_SCHEMA, case=run.name, pass_=False, notes=[], native_status=dict(state='not_established'),
                  scientific_verdict='not_assessed', production_adoption=False)
    try:
        d, q = read_context(run.parent, context, pin); np, K = q.np, q.K
        cj = strict_json(safe(run, 'case.json')); n, dt = cj['nstep'], cj['dt']
        executed_input(run, cj, q.C)
        text = safe(run, 'calliope.out.std').read_text(errors='replace'); status = safe(run, 'exit_status').read_text().strip()
        complete = status == 'exit 0' and K.ST.RE_STEPS.findall(text) == [str(n)]
        failure = K.parse_failure(text, status, complete=complete)
        # Failure parser fields are original text/scalars, encoded finitely even for NaN diagnostics.
        failure = json.loads(json.dumps(failure, allow_nan=True), parse_constant=lambda value: value)
        result['native_status'] = dict(state='complete' if complete else 'failed_or_incomplete', complete=complete,
                                       exit_status=status, failure=failure, density_correction=failure_evidence(run, text))
        need(complete and failure['cause'] is None and not list(run.glob('chunk_*')), 'native normal completion failed')
        process = process_metadata(run, cj, status)
        need(re.findall(r'forcing: nk_stir = (\d+) modes per field, stir_seed = (\d+)', text) == [('25', '314159')], 'forcing modes/seed differ')
        stats = K.ST.parse_stage_stats(text)
        need(stats['reg_on'] is True and stats['calls'] == 3*n and stats['invalid_calls'] == 0 and
             0 <= stats['active_calls'] <= stats['calls'] and 0 <= stats['max_nu_ratio'] <= 1, 'all-stage RJD stats invalid')
        need(stats['active_calls'] != 0 or stats['max_nu_ratio'] == 0, 'inactive RJD has nonzero maximum')
        tables = {}
        for name, shape in {'conservation.dat': (n+1, 27), 'budget.dat': (n, cj['budget_columns']), 'cfl.dat': (n, 7), 'reg.dat': (n, 6)}.items():
            a = np.atleast_2d(np.loadtxt(safe(run, name)))
            need(a.shape == shape and np.isfinite(a).all() and (a[:, 1] == dt).all() and
                 float(np.abs(a[:, 0]-np.arange(shape[0])*dt).max()) <= 1e-9*dt, 'table schema/clock/finite gate failed: '+name)
            tables[name] = a
        cons, budget, cfl, reg = (tables[k] for k in ('conservation.dat', 'budget.dat', 'cfl.dat', 'reg.dat'))
        K.counts(cons, 64**3); K.counts(cfl, 64**3, 5, 6)
        need((cons[:, 17:21] > 0).all() and (cons[:, 21] >= 1).all() and ((cons[:, 22] >= 0) & (cons[:, 22] < 1)).all(), 'monitor physical domain failed')
        for a, bound in ((cfl, cj['dt_adv']), (reg, cj['dt_reg'])):
            need(np.allclose(a[:, 2], bound, rtol=1e-11, atol=0) and (a[:, 1] <= a[:, 2]).all(), 'fixed CFL/RJD bound failed')
        need(((reg[:, 3:5] >= 0) & (reg[:, 3:5] <= 1)).all() and (reg[:, 5] >= 0).all() and
             float(reg[:, 3].max()) <= stats['max_nu_ratio']+1e-11, 'RJD stage1 observations invalid')
        for leaf in ('out1d', 'out2d', 'out3d'):
            p = plain(run/leaf); need(not p.exists() or p.is_dir() and not any(p.iterdir()), 'unexpected periodic field output')
        g, u0 = read_ic(run, cj, q); _, final = K.read_state(run, cj)
        m = q.S3.Map(g, cj['theta'], dissip=None, filters=(False, True, True), rec_tol=cj['rec_tol'], rec_maxit=cj['rec_maxit'])
        mon0 = m.monitors(primitive(m, m.filter_state(u0), cj, np)); mon1 = m.monitors(primitive(m, final, cj, np))
        scale = max(abs(mon0['M']), abs(mon0['E']), 1.)
        expected = np.asarray([m.cons_row(0., dt, mon0, mon0['M']), m.cons_row(n*dt, dt, mon1, mon0['M'])])
        physical = K.physical_rows(cons[[0, -1]], expected, scale)
        K.physical_rows(cons[[0]], np.asarray([cj['initial']['initial_cons']]), scale)
        corr = budget[:, -2:] if cj['method'] == 'split' else np.zeros((n, 2))
        semimass = budget[:, 3]+budget[:, 4]
        if cj['method'] == 'split':
            need('# split_D: 28:dMdt_density_correction 29:eps_density_correction' in safe(run, 'budget.dat').read_text(), '29-column correction header differs')
            mass_scale = np.maximum(np.maximum(abs(mon0['M'])/cj['dt_adv'], np.abs(budget[:, 3])+np.abs(budget[:, 4])), 1.)
            need((np.abs(semimass) <= 256*np.finfo(float).eps*mass_scale).all(), 'split N+IF mass rate is not roundoff limited')
        integ = lambda a: float(np.sum(a*budget[:, 1]))
        rate_columns = list(range(2, 18))+list(range(20, cj['budget_columns']))
        alias = budget[:, 9]-budget[:, 23]-budget[:, 20]-corr[:, 1]
        signed = dict(mass_change=float(cons[-1, 2]-cons[0, 2]), mass_drift_over_M0=float((cons[-1, 2]-cons[0, 2])/cons[0, 2]),
            normalizers=dict(native_M0=float(cons[0, 2]), reconstructed_M0=float(mon0['M'])),
            N_inclusive=integ(budget[:, 3]), IF=integ(budget[:, 4]), direct_RJD_mass=integ(budget[:, 21]),
            correction_mass=integ(corr[:, 0]), correction_energy=integ(corr[:, 1]), force_direct=integ(budget[:, 22]),
            force_work=integ(budget[:, 23]), pure_alias=integ(alias), mass_time_residual=integ(budget[:, 5]),
            energy_N_inclusive=integ(budget[:, 7]), energy_IF=integ(budget[:, 10]), qW=integ(budget[:, 8]),
            direct_RJD_energy=integ(budget[:, 20]), force_impulse=[integ(budget[:, i]) for i in (24, 25, 26)],
            rate_columns_one_based=[i+1 for i in rate_columns], signed_integral_by_column=[integ(budget[:, i]) for i in rate_columns],
            endpoint_energies_not_rates=[float(budget[0, 18]), float(budget[-1, 19])],
            energy_time_residual=integ(budget[:, 11]), energy_change=float(cons[-1, 7]-cons[0, 7]),
            mass_telescoping_error=integ(budget[:, 2])-float(cons[-1, 2]-cons[0, 2]),
            energy_telescoping_error=integ(budget[:, 6])-float(cons[-1, 7]-cons[0, 7]),
            semidiscrete_mass_rate_max_abs=float(np.abs(semimass).max()), correction_and_RJD_inside_N=True,
            finite_dt_exact_mass_claim=False, classification='reported_only')
        details = dict(stats=stats, timer=K.timer_check(text, n), process_metadata=process, recovered_physical_max_abs=physical,
            prefix=prefix_gate(run), signed_budget=signed, context_sha256=pin,
            state_observations=dict(scope='recovered initial/final and native saved step endpoints; not all-stage extrema',
                recovered_initial={k: mon0[k] for k in ('rho_min', 'rho_max', 'D_min', 'D_max', 'W_max', 'v_max')},
                recovered_final={k: mon1[k] for k in ('rho_min', 'rho_max', 'D_min', 'D_max', 'W_max', 'v_max')},
                native_saved=dict(rho_min=float(cons[:, 17].min()), rho_max=float(cons[:, 18].max()),
                    D_min=float(cons[:, 19].min()), D_max=float(cons[:, 20].max()), W_max=float(cons[:, 21].max()), v_max=float(cons[:, 22].max()))),
            recovery_scope='initial filter once; final raw state not refiltered',
            observed_sha256={leaf: descriptor(safe(run, leaf))['sha256'] for leaf in list(tables)+['calliope.out.std', 'calliope_run.in', 'exit_status']+['restart/'+f+'.dat' for f in FIELDS+('time',)]})
        json_finite_record(details)
        need(verify_origin_snapshot(d['origin_snapshot'])['pass_'], 'origin changed during check')
        result.update(details, pass_=True)
    except Exception as error:
        result['pass_'] = False; result['notes'].append(type(error).__name__+': '+str(error)[:180])
    return result


def analyze(runs, context, pin):
    compute_guard(); locations(runs=runs, context=context); runs = plain(runs)
    d, _ = read_context(runs, context, pin); records = []
    for name in case_names():
        result = check(runs/name, context, pin); records.append(result)
        if result['pass_'] is not True: break
    passed = len(records) == 6 and all(r['pass_'] is True for r in records)
    try: comparison = method_comparison(records)
    except (ValueError, OverflowError) as error:
        passed = False
        comparison = dict(classification='unavailable', notes=[type(error).__name__+': '+str(error)[:160]], production_adoption=False)
    return dict(schema=RUN_SCHEMA, pass_=passed, cases=records, context_sha256=pin, native_runs_observed=sum((runs/n/'attempt.json').is_file() for n in case_names()),
        method_comparison=comparison,
        build_executions=0, original_trajectory_continuation=False, single_OU_realization=True,
        same_forcing_scope='fixed input/seed/dt/source schedule; no native all-stage force dump; work need not agree',
        scientific_verdict='not_assessed', production_adoption=False)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__); sub = parser.add_subparsers(dest='command', required=True)
    prep = sub.add_parser('prepare')
    for key in ('source-manifest', 'out-dir'): prep.add_argument('--'+key, type=Path, required=True)
    prep.add_argument('--source-sha256', required=True)
    ver = sub.add_parser('verify'); ver.add_argument('--runs', type=Path, required=True); ver.add_argument('--fresh', action='store_true')
    chk = sub.add_parser('check'); chk.add_argument('run', type=Path)
    agg = sub.add_parser('analyze'); agg.add_argument('--runs', type=Path, required=True)
    for p in (ver, chk, agg): p.add_argument('--context', type=Path, required=True); p.add_argument('--sha256', required=True)
    a = parser.parse_args(argv)
    if a.command == 'prepare': locations(runs=a.out_dir)
    elif a.command == 'check': locations(run=a.run, context=a.context)
    else: locations(runs=a.runs, context=a.context)
    if a.command == 'prepare': result = prepare(a.source_manifest, a.source_sha256, a.out_dir)
    elif a.command == 'verify': result = verify(a.runs, a.context, a.sha256, a.fresh)
    elif a.command == 'check': result = check(a.run, a.context, a.sha256); write_json(a.run/POSTCHECK, result)
    else: result = analyze(a.runs, a.context, a.sha256); write_json(a.runs/SUMMARY, result)
    print(json.dumps(result if a.command == 'prepare' else dict(pass_=result['pass_'], command=a.command, production_adoption=False), allow_nan=False, sort_keys=True))
    return 0 if result['pass_'] is True else 1


if __name__ == '__main__':
    raise SystemExit(main())
