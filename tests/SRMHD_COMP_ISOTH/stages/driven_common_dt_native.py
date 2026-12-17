#!/usr/bin/env python3
"""Native extension of the frozen dyadic preflight, with separate authorities.

No regeneration, solver launch, submission, old-helper mutation or old-result
rewrite occurs here. Scientific work is compute-only. Comparison reports grid
plus regularization sensitivity along one stochastic path, not convergence.
"""
import argparse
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
_SPEC = importlib.util.spec_from_file_location('native_frozen_dyadic_base', HERE/'driven_common_dt.py')
C = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(C)  # Frozen C has stdlib-only imports.
RUNS, REF, NAMES, NSTEPS = C.RUNS, C.REF, C.NAMES, C.NSTEPS
BASE_PIN = '7a55fb938cf4cb1905e6ed916b048fdceea5865b8f779082efd443bd566a4f1d'
BASE_COMMIT = 'a6df4e0b097b8b9105a1a0158a37ba37c3fea3a7'
PREFLIGHT_PIN = '18e6b64810ca6eb2dcccf04d40d9163322a9735112e945823e0c068c0b818239'
PREFLIGHT_NAME = 'calliope_srmhd_driven_dyadic_dt_preflight_20261210'
NATIVE_NAME = 'calliope_srmhd_driven_dyadic_dt_native_20261210'
EXTENSIONS = ('tests/SRMHD_COMP_ISOTH/stages/driven_common_dt_native.py',
              'tests/SRMHD_COMP_ISOTH/stages/test_driven_common_dt_native.py',
              'tests/SRMHD_COMP_ISOTH/stages/job-driven-common-dt-native.sh')
CONTEXT = 'audit/native_context.json'
POSTCHECK = 'postcheck_driven_common_dt_native.json'
SUMMARY = 'summary_driven_common_dt_native.json'
SCHEMA = 'srmhd-driven-common-dt-native-v1'
CONTEXT_SCHEMA = 'srmhd-driven-common-dt-native-context-v1'
PROOF = 'audit/preflight_source'
EVIDENCE = {'workflow_stdlib': ('stdlib', 8), 'component_stdlib': ('stdlib', 4),
            'clock_stdlib': ('stdlib', 4), 'clock': ('science', 6),
            'analytic': ('analytic', 6), 'forcing_science': ('science', 6),
            'input_tests': ('inputs', 2)}
ERRORS = (OSError, ValueError, TypeError, KeyError, AssertionError, FloatingPointError, RuntimeError)


def need(ok, message):
    if not ok:
        raise ValueError(message)


def relative(name):
    need(isinstance(name, str) and bool(name), 'relative artifact required')
    p = PurePosixPath(name)
    need(not p.is_absolute() and p.as_posix() == name and '..' not in p.parts and '\\' not in name,
         'unsafe relative artifact')
    return p


def plain(path, *, file=True):
    p = Path(os.path.abspath(path))
    need(not any(q.is_symlink() for q in (p, *p.parents)), 'aliased artifact')
    need(not file or p.is_file(), 'missing regular artifact')
    return p


def safe(base, name):
    return plain(Path(base)/relative(name))


def digest(path, algorithm='sha256'):
    h = hashlib.new(algorithm)
    with plain(path).open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def descriptor(path):
    p = plain(path)
    return dict(size=p.stat().st_size, sha256=digest(p), md5=digest(p, 'md5'))


def pinned(path, pin):
    need(isinstance(pin, str) and re.fullmatch('[0-9a-f]{64}', pin) is not None and digest(path) == pin,
         'external artifact SHA differs')
    return json.loads(plain(path).read_text())


def write_json(path, data):
    if data.get('schema') == SCHEMA:
        need(data.get('classification') == 'operational_only' and data.get('scientific_verdict') == 'not_assessed',
             'native report classification differs')
    payload = json.dumps(data, indent=2, sort_keys=True, allow_nan=False)+'\n'
    p = plain(path, file=False)
    need(not p.exists() and p.parent.is_dir(), 'new exclusive output required')
    with p.open('x') as f:
        f.write(payload)


def source_maps(base, extension):
    need(isinstance(base, dict) and len(base) == 334 and isinstance(extension, dict)
         and set(extension) == set(EXTENSIONS) and not set(base).intersection(extension),
         'separate exact base334/extension3 authorities required')
    for name, pin in {**base, **extension}.items():
        relative(name)
        need(isinstance(pin, str) and re.fullmatch('[0-9a-f]{64}', pin) is not None, 'invalid source digest')


def verify_sources(base_manifest, base_sha256, extension_manifest, extension_sha256, *, root=None):
    need(base_sha256 == BASE_PIN, 'frozen a6 base authority differs')
    base, extension = pinned(base_manifest, base_sha256), pinned(extension_manifest, extension_sha256)
    source_maps(base, extension)
    root = ROOT if root is None else plain(root, file=False)
    for name, pin in {**base, **extension}.items():
        need(digest(safe(root, name)) == pin, 'source changed: '+name)
    return base, extension


def science():
    C.guard()  # Before importing NumPy, recovery, or any scientific helper.
    return C.science()


def receipt_gate(data, phase, count):
    need(data.get('pass_') is True and data.get('phase') == phase
         and type(data.get('tests')) is int and data['tests'] == data.get('expected_tests') == count
         and data.get('skips') == data.get('errors') == data.get('failures') == 0
         and data.get('source_unchanged', data.get('sources_unchanged')) is True,
         'complete unchanged prerequisite receipt required')


def proof_contract(transfer, summary, evidence):
    need(transfer.get('job_id') == 9747094 and transfer.get('preflight_success') is True
         and transfer.get('source_commit') == BASE_COMMIT and transfer.get('source_files') == 334
         and transfer.get('source_manifest_sha256') == BASE_PIN, 'successful fixed preflight authority differs')
    need(summary.get('schema') == 'srmhd-driven-common-dt-preflight-v2' and summary.get('pass_') is True
         and summary.get('mode') == 'preflight_only' and summary.get('native_solver_runs') == 0
         and summary.get('source_files') == 334 and summary.get('source_manifest_sha256') == BASE_PIN
         and summary.get('cases') == list(NAMES) and summary.get('nstep') == NSTEPS
         and summary.get('binary') == C.BINARY and summary.get('compiled_build_receipt_sha256') == C.BUILD_PIN,
         'fixed successful preflight summary differs')
    need(set(evidence) == set(EVIDENCE), 'exact seven prerequisite receipts required')
    for name, (phase, count) in EVIDENCE.items():
        receipt_gate(evidence[name], phase, count)
    clock, analytic, forcing = evidence['clock'], evidence['analytic'], evidence['forcing_science']
    need(clock['evidence']['clock_plan'] == summary['clock_plan'] == forcing['clock_plan']
         and clock['threshold_changed'] is False and clock['old_failure_reclassified'] is False,
         'clock/forcing common-dt proof differs')
    seq = analytic['sequential_clock']
    need(seq['clock_plan'] == summary['clock_plan'] and seq['within_original_gate'] is True
         and seq['max_abs_error'] == 0 and seq['nominal_negative_control']['within_original_gate'] is False
         and seq['original_failure_reclassified'] is False, 'unchanged clock/negative-control proof differs')
    need(forcing['source_manifest_sha256'] == BASE_PIN and forcing['binary_sha256'] == C.BINARY['sha256']
         and forcing['protocol_sha256'] == summary['protocol_sha256'] and forcing['nstep'] == NSTEPS
         and forcing['raw_records'] == 2*NSTEPS+1 and forcing['coverage_complete'] is True,
         'actual common forcing evidence differs')


def selected_files(reference):
    """Exact copied leaf set; no old-tree walks or component work copies."""
    runrel, refrel = RUNS.relative_to(ROOT).as_posix(), REF.relative_to(ROOT).as_posix()
    names = {runrel+'/'+name for name in reference['input_snapshot']}
    names |= {refrel+'/manifest.json'}|{refrel+'/'+r['filename'] for r in reference['references'].values()}
    names |= {C.BINARY['path'], 'audit/provenance/build_monitor_bmean.json',
              'audit/provenance/compiled_source_sha256.json', 'audit/provenance/compiled_transfer_manifest.json'}
    mapping = {name: name for name in names}
    mapping.update({PROOF+'/'+name+'.json': 'audit/'+name+'.json' for name in EVIDENCE})
    mapping[PROOF+'/preflight_summary.json'] = 'audit/preflight_summary.json'
    return mapping


def _copied_proof():
    transfer = pinned(safe(ROOT, PROOF+'/transfer_manifest.json'), PREFLIGHT_PIN)
    summary_path = safe(ROOT, PROOF+'/preflight_summary.json')
    need(descriptor(summary_path) == transfer['files']['audit/preflight_summary.json'], 'copied summary bytes differ')
    summary = json.loads(summary_path.read_text()); evidence = {}
    for name in EVIDENCE:
        p = safe(ROOT, PROOF+'/'+name+'.json')
        need(descriptor(p) == transfer['files']['audit/'+name+'.json']
             and digest(p) == summary['evidence_sha256'][name], 'copied proof bytes differ: '+name)
        evidence[name] = json.loads(p.read_text())
    proof_contract(transfer, summary, evidence)
    reference = pinned(safe(REF, 'manifest.json'), summary['manifest_sha256'])
    need(reference['protocol'] == C.protocol() and reference['protocol_sha256'] == C.protocol_sha()
         == summary['protocol_sha256'], 'frozen protocol differs')
    mapping = selected_files(reference)
    copied = {}
    for target, origin in mapping.items():
        actual = descriptor(safe(ROOT, target))
        need(actual == transfer['files'][origin], 'copied preflight artifact changed: '+target)
        copied[target] = actual
    copied[PROOF+'/transfer_manifest.json'] = descriptor(safe(ROOT, PROOF+'/transfer_manifest.json'))
    return reference, summary, copied


def install(base_manifest, base_sha256, extension_manifest, extension_sha256, *, preflight_root=None):
    C.guard()
    need(ROOT.name == NATIVE_NAME, 'dedicated fresh native installation root required')
    verify_sources(base_manifest, base_sha256, extension_manifest, extension_sha256)
    plain(base_manifest).relative_to(ROOT); plain(extension_manifest).relative_to(ROOT)
    origin_arg = Path(preflight_root or ROOT.parent/PREFLIGHT_NAME)
    need(origin_arg.is_absolute(), 'absolute preflight proof origin required')
    origin = plain(origin_arg, file=False)
    need(origin.is_dir() and origin.name == PREFLIGHT_NAME and origin != ROOT, 'fixed original preflight root required')
    for path in (RUNS, REF, ROOT/'audit/provenance', ROOT/PROOF, ROOT/C.BINARY['path'], ROOT/CONTEXT):
        need(not plain(path, file=False).exists(), 'preserve existing native installation')
    transfer_path = safe(origin, 'audit/transfer_manifest.json'); transfer = pinned(transfer_path, PREFLIGHT_PIN)
    summary_path = safe(origin, 'audit/preflight_summary.json')
    need(descriptor(summary_path) == transfer['files']['audit/preflight_summary.json'], 'original preflight summary changed')
    summary = json.loads(summary_path.read_text())
    reference = pinned(safe(origin/REF.relative_to(ROOT), 'manifest.json'), summary['manifest_sha256'])
    need(origin == Path(reference['original_roots']['compiled']).parent/PREFLIGHT_NAME, 'fixed original preflight location differs')
    mapping = selected_files(reference)
    # Validate all source leaves before creating destinations.
    for target, source in mapping.items():
        relative(target); need(descriptor(safe(origin, source)) == transfer['files'][source], 'original preflight leaf changed')
    for target, source in mapping.items():
        dest = ROOT/relative(target); dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(safe(origin, source), dest)
        dest.chmod(0o700 if target == C.BINARY['path'] else 0o600)
    dest = ROOT/PROOF/'transfer_manifest.json'; shutil.copyfile(transfer_path, dest)
    reference, summary, copied = _copied_proof()
    context = dict(schema=CONTEXT_SCHEMA, base_commit=BASE_COMMIT, base_sha256=base_sha256,
        extension_sha256=extension_sha256, base_manifest=plain(base_manifest).relative_to(ROOT).as_posix(),
        extension_manifest=plain(extension_manifest).relative_to(ROOT).as_posix(),
        preflight_root=str(origin), preflight_transfer_sha256=PREFLIGHT_PIN,
        reference_sha256=summary['manifest_sha256'], protocol_sha256=summary['protocol_sha256'],
        clock_plan=summary['clock_plan'], binary=dict(C.BINARY), compiled_source_sha256=C.COMPILED_PIN,
        compiled_build_sha256=C.BUILD_PIN, case_order=list(NAMES), copied_files=copied,
        scientific_verdict='not_assessed', forcing_scope='same-build full OU/RNG trace and selected cache samples; not MPI/native per-stage force dump')
    _verify_reference(reference, base_manifest, summary['manifest_sha256'], fresh=True)
    verify_sources(base_manifest, base_sha256, extension_manifest, extension_sha256)
    write_json(ROOT/CONTEXT, context)
    return context


def _verify_reference(d, base_manifest, reference_sha256, *, fresh=False):
    """Use the exact frozen preflight verifier; fresh=False permits native outputs."""
    actual = C.verify_inputs(REF/'manifest.json', reference_sha256, base_manifest, BASE_PIN, fresh=fresh)
    need(actual == d, 'fixed preflight reference differs')
    return actual


def verify_inputs(base_manifest, base_sha256, extension_manifest, extension_sha256, *, context, context_sha256, fresh=False):
    C.guard()
    base, extension = verify_sources(base_manifest, base_sha256, extension_manifest, extension_sha256)
    ctx = pinned(context, context_sha256)
    need(plain(context) == ROOT/CONTEXT and ctx['schema'] == CONTEXT_SCHEMA and ctx['base_commit'] == BASE_COMMIT
         and ctx['base_sha256'] == base_sha256 and ctx['extension_sha256'] == extension_sha256
         and safe(ROOT, ctx['base_manifest']) == plain(base_manifest)
         and safe(ROOT, ctx['extension_manifest']) == plain(extension_manifest)
         and ctx['preflight_transfer_sha256'] == PREFLIGHT_PIN and ctx['case_order'] == list(NAMES), 'native context authority differs')
    origin = plain(ctx['preflight_root'], file=False)
    need(Path(ctx['preflight_root']).is_absolute() and origin.name == PREFLIGHT_NAME and origin.is_dir() and origin != ROOT, 'proof origin differs')
    d, summary, copied = _copied_proof()
    need(origin == Path(d['original_roots']['compiled']).parent/PREFLIGHT_NAME, 'fixed proof origin differs')
    need(ctx['copied_files'] == copied and ctx['reference_sha256'] == summary['manifest_sha256']
         and ctx['protocol_sha256'] == summary['protocol_sha256'] and ctx['clock_plan'] == summary['clock_plan']
         and ctx['binary'] == C.BINARY and ctx['compiled_source_sha256'] == C.COMPILED_PIN
         and ctx['compiled_build_sha256'] == C.BUILD_PIN, 'native context tuple differs')
    compiled = pinned(safe(ROOT, 'audit/provenance/compiled_source_sha256.json'), C.COMPILED_PIN)
    for name, pin in compiled.items():
        if name.startswith('src/') or name in ('Makefile', 'Makefile.in'):
            need(base.get(name) == pin, 'native build source differs')
    return _verify_reference(d, base_manifest, summary['manifest_sha256'], fresh=fresh)


def table_gates(tables, cj, stats):
    np, P, K, G, W = science(); n, dt, N = cj['nstep'], cj['dt'], cj['N']
    need(n == NSTEPS and N in (64, 128), 'canonical native dimensions required')
    for name, shape in {'conservation.dat': (n+1, 27), 'budget.dat': (n, 27), 'cfl.dat': (n, 7), 'reg.dat': (n, 6)}.items():
        a = tables[name]
        need(a.shape == shape and np.isfinite(a).all() and np.all(a[:, 1] == dt)
             and np.max(np.abs(a[:, 0]-np.arange(shape[0])*dt)) <= K.CLOCK*dt, 'native table schema/finite/fixed-clock failed: '+name)
    need(stats['reg_on'] is True and stats['calls'] == 3*n and stats['invalid_calls'] == 0
         and 0 <= stats['active_calls'] <= stats['calls'] and 0 <= stats['max_nu_ratio'] <= 1, 'native all-stage RJD statistics failed')
    cons, cfl, reg = [tables[k] for k in ('conservation.dat', 'cfl.dat', 'reg.dat')]
    # Canonical maximum is sourced from the executed namelist; K.counts uses100.
    need(P.namelist(cj)['numerics_parameters']['rec_maxit'] == 100, 'canonical recovery maximum differs')
    K.counts(cons, N**3); K.counts(cfl, N**3, 5, 6)
    need((cons[:, 17:21] > 0).all() and (cons[:, 21] >= 1).all()
         and ((cons[:, 22] >= 0)&(cons[:, 22] < 1)).all(), 'native positive/subluminal monitor failed')
    for a, bound in ((cfl, cj['dt_adv']), (reg, cj['dt_reg'])):
        need(np.allclose(a[:, 2], bound, rtol=K.RTOL, atol=0.) and np.all(a[:, 1] <= a[:, 2]), 'native CFL/RJD causal bound failed')
    need(((reg[:, 3:5] >= 0)&(reg[:, 3:5] <= 1)).all() and (reg[:, 5] >= 0).all()
         and reg[:, 3].max() <= stats['max_nu_ratio']+K.RTOL, 'native stage1 RJD observations failed')


def partial_record(name, state='not_run'):
    need(name in NAMES, 'canonical native case required')
    return dict(schema=SCHEMA, case=name, pass_=False, native_status=dict(state=state), notes=[],
                timer=dict(available=False), windows=None, final=None, scientific_verdict='not_assessed', classification='operational_only')


def check_run(run, base_manifest, base_sha256, extension_manifest, extension_sha256, *, context, context_sha256):
    C.guard(); run = plain(run, file=False)
    result = partial_record(run.name, 'inputs_not_verified')
    result.update(context_sha256=context_sha256, base_source_sha256=base_sha256,
                  extension_source_sha256=extension_sha256, preflight_transfer_sha256=PREFLIGHT_PIN,
                  observed_sha256={})
    try:
        need(run == RUNS/run.name, 'canonical native case path required')
        for p in run.rglob('*'):
            need(not p.is_symlink() and (p.is_dir() or p.is_file()), 'aliased/nonregular native output')
            if p.is_file():
                result['observed_sha256'][p.relative_to(run).as_posix()] = digest(p)
        d = verify_inputs(base_manifest, base_sha256, extension_manifest, extension_sha256,
                          context=context, context_sha256=context_sha256)
        np, P, K, G, W = science()
        cj = d['cases'][run.name]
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
        table_gates(tables, cj, stats)
        for name in ('out1d', 'out2d', 'out3d'):
            p = run/name
            need(not p.exists() or (p.is_dir() and not any(p.iterdir())), 'unexpected native periodic fields')
        u0 = W._reference_array(REF, d['references'][run.name], cj['N'])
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
            windows=C.window_report(tables['conservation.dat'], tables['budget.dat'], tables['reg.dat'], cj),
            final=dict(rho_min=mon['rho_min'], W_max=mon['W_max'], actual_t_end=cj['t_end'], actual_end_TA=cj['actual_t_end_TA']),
            recovery_scope='initial filter once; final raw restart never re-filtered; existing25physical-column allowance',
            prefix_scope='old dt prefix not applicable')
        result['native_status']['state'] = 'complete'
        json.dumps(result, allow_nan=False)
        verify_inputs(base_manifest, base_sha256, extension_manifest, extension_sha256,
                      context=context, context_sha256=context_sha256)
        need(all(digest(safe(run, name)) == pin for name, pin in result['observed_sha256'].items()), 'native raw bytes changed during analysis')
    except ERRORS as err:
        result['pass_'] = False; result['windows'] = None; result['final'] = None
        result['notes'].append(type(err).__name__+': '+str(err)[:200])
    return result


def comparison(records):
    answer = dict(available=False, classification='reported_only', scientific_verdict='not_assessed',
                  scope='one stochastic path: grid plus N-dependent hyper/RJD sensitivity; not spatial/time convergence')
    if len(records) != 2 or [r.get('case') for r in records] != list(NAMES) or not all(r.get('pass_') is True for r in records):
        return dict(answer, reason='both canonical native checks must pass')
    C.guard()
    grids = {}
    for record in records:
        byname = {w['name']: w for w in record['windows']}
        early, late = byname['0_4TA'], byname['4_8TA']
        grids[record['case']] = dict(early=early, late=late,
            late_minus_early_mass_change_over_M0=late['signed']['mass_over_M0']['change']-early['signed']['mass_over_M0']['change'])
    coarse, fine = [grids[name] for name in NAMES]
    deltas = dict(early_mass_change_over_M0=fine['early']['signed']['mass_over_M0']['change']-coarse['early']['signed']['mass_over_M0']['change'],
        late_mass_change_over_M0=fine['late']['signed']['mass_over_M0']['change']-coarse['late']['signed']['mass_over_M0']['change'],
        late_minus_early_mass_change_over_M0=fine['late_minus_early_mass_change_over_M0']-coarse['late_minus_early_mass_change_over_M0'])
    json.dumps(deltas, allow_nan=False)
    return dict(answer, available=True, grids=grids, N128_minus_N64=deltas)


def analyze(base_manifest, base_sha256, extension_manifest, extension_sha256, *, context, context_sha256):
    records = [check_run(RUNS/name, base_manifest, base_sha256, extension_manifest, extension_sha256,
                         context=context, context_sha256=context_sha256) for name in NAMES]
    return dict(schema=SCHEMA, pass_=all(r['pass_'] for r in records), cases=records, comparison=comparison(records),
                context_sha256=context_sha256, base_source_sha256=base_sha256, extension_source_sha256=extension_sha256,
                preflight_transfer_sha256=PREFLIGHT_PIN, classification='operational_only', scientific_verdict='not_assessed',
                raw_postchecks_written=False, mass_amplitude_stationarity_thresholds=None)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__); sub = ap.add_subparsers(dest='command', required=True)
    install_parser = sub.add_parser('install'); install_parser.add_argument('--preflight-root', type=Path)
    verify = sub.add_parser('verify'); verify.add_argument('--fresh', action='store_true')
    check = sub.add_parser('check'); check.add_argument('run', type=Path); check.add_argument('--out', type=Path)
    agg = sub.add_parser('analyze'); agg.add_argument('--out', type=Path)
    for parser in (install_parser, verify, check, agg):
        for flag in ('base-manifest', 'extension-manifest'):
            parser.add_argument('--'+flag, type=Path, required=True)
        for flag in ('base-sha256', 'extension-sha256'):
            parser.add_argument('--'+flag, required=True)
        if parser != install_parser:
            parser.add_argument('--context', type=Path, required=True); parser.add_argument('--context-sha256', required=True)
    args = ap.parse_args(argv); C.guard()
    common = [args.base_manifest, args.base_sha256, args.extension_manifest, args.extension_sha256]
    if args.command == 'install':
        install(*common, preflight_root=args.preflight_root)
        print(json.dumps(dict(context=str(ROOT/CONTEXT), sha256=digest(ROOT/CONTEXT), native_solver_runs=0))); return 0
    kw = dict(context=args.context, context_sha256=args.context_sha256)
    if args.command == 'verify':
        verify_inputs(*common, **kw, fresh=args.fresh); print('two fresh native dyadic inputs verified' if args.fresh else 'native dyadic inputs verified'); return 0
    output = plain(args.out or (args.run/POSTCHECK if args.command == 'check' else RUNS/SUMMARY), file=False)
    expected_parent = plain(args.run, file=False) if args.command == 'check' else RUNS
    need(output.parent == expected_parent and not output.exists(), 'new output must remain in checked native case/batch')
    record = check_run(args.run, *common, **kw) if args.command == 'check' else analyze(*common, **kw)
    write_json(output, record); return 0 if record['pass_'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
