#!/usr/bin/env python3
"""Fresh 8TA weak-driven extension, with immutable 4TA prefix evidence.

Scientific Python is TSUBAME-only. No OU restart, shared-module mutation,
solver, or submission is performed. Existing decisions are read as pinned
evidence, not rerun. The embedded approved=false is a frozen planning label;
native authorization belongs to the separate external wrapper/approval record.
"""
import argparse
import copy
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
import gen_driven_perf as P  # noqa: E402
import check_driven_perf as K  # noqa: E402
import driven_grid as G  # noqa: E402
import driven_weak as A  # noqa: E402

N, NSTEPS, SHORT_STEPS = 64, 6656, 3328
EXE, EXE_MD5 = P.EXE, P.EXE_MD5
SCHEMA, RUN_SCHEMA = 'srmhd-driven-long-input-v1', 'srmhd-driven-long-run-v1'
DEFAULT_OUT = ROOT/'tests/SRMHD_COMP_ISOTH/runs/driven_long_20261209'
CASEFILE, GATEFILE = 'cases_driven_long.txt', 'gates_driven_long.json'
POSTCHECK, SUMMARY = 'postcheck_driven_long.json', 'summary_driven_long.json'
INPUT_FILES, TABLES, ERRORS = P.INPUT_FILES, A.TABLES, G.ERRORS
RATE_COLS = G.RATE_COLS

_PROTOCOL_JSON = r'''
{
  "schema": "srmhd-driven-long-control-plan-v1",
  "case_order": [
    "cold_N64_chi0p01_8TA"
  ],
  "N": 64,
  "theta": 0.01,
  "sigma0": 10.0,
  "initial_A": 0.1,
  "chi": 0.01,
  "nproc": 4,
  "dims": [
    2,
    2
  ],
  "dt": 0.007920505222190675,
  "dt_definition": "T_A/832",
  "nstep": 6656,
  "t_end_TA": 8,
  "binary": "bin/calliope_srmhd_driven_8dae206",
  "binary_md5": "8b3e8550ea1653e6d2c5f38b57478ed4",
  "prior": {
    "manifest_sha256": "6c76153f636f197e73a487fe106523f0c9fe68c6e84dbac013185592b03dc90c",
    "summary_sha256": "16b1c68cfb1eb89fd5d55f210e8e50c8ae4fdc1fa4532b9b97d46ba0f42bab0f",
    "case_sha256": "75f98a8290fe1f5d8f204df7e71d2c34d5f8c1b5eae57b8646b2fc3402e1f1f5",
    "component_evidence_sha256": "2e052821144c6151f93cdd84170b1a1e133aa878d5f9a48d047682313f7ff4e1"
  },
  "forcing": "same chi=.01/mode/band/seed314159/frequency/ordered RNG draws and stage update/cache law; fresh IC, no OU restart",
  "regularization": "same N64 hyper/RJD/filters: lnD F, mom/mag T",
  "windows": [
    {
      "name": "2_3TA",
      "start_step": 1664,
      "end_step": 2496
    },
    {
      "name": "3_4TA",
      "start_step": 2496,
      "end_step": 3328
    },
    {
      "name": "2_4TA",
      "start_step": 1664,
      "end_step": 3328
    },
    {
      "name": "0_4TA",
      "start_step": 0,
      "end_step": 3328
    },
    {
      "name": "4_5TA",
      "start_step": 3328,
      "end_step": 4160
    },
    {
      "name": "5_6TA",
      "start_step": 4160,
      "end_step": 4992
    },
    {
      "name": "6_7TA",
      "start_step": 4992,
      "end_step": 5824
    },
    {
      "name": "7_8TA",
      "start_step": 5824,
      "end_step": 6656
    },
    {
      "name": "4_8TA",
      "start_step": 3328,
      "end_step": 6656
    },
    {
      "name": "0_8TA",
      "start_step": 0,
      "end_step": 6656
    }
  ],
  "averaging": "closed state trapezoid/RMS with fixed IC M0/EdB0/B0/h/V; half-open native RK rates excluding stored energies",
  "prefix": {
    "reference_case": "cold_N64_chi0p01",
    "state_rows": 3329,
    "rate_rows": 3328,
    "numerical_row_bytes": "exact all columns including old final row; stdout/timer and accumulated final-stage stats excluded",
    "field_scope": "no new midpoint Fourier output, so table prefix is not proof of full-state bytes",
    "failure_policy": "keep original decision and outputs; no post-hoc row/column exclusions or retries"
  },
  "endpoint_distributions": {
    "W_volume_fractions_above": [
      1.5,
      2.0
    ],
    "quantile_method": "linear",
    "quantile_probabilities": [
      0,
      0.0001,
      0.001,
      0.01,
      0.1,
      0.5,
      0.9,
      0.99,
      0.999,
      0.9999,
      1
    ],
    "rho_volume_fractions_below": [
      0.01,
      0.1
    ],
    "thresholds_are_descriptive_only": true,
    "scope": "all-cell endpoint quantiles, strict volume fractions/counts/percentages only; no CDF curves required in this native workflow"
  },
  "component_scope": "frozen/repeated actual 4TA component evidence only; unchanged driver/reader nstep3328; no 8TA independent actual raw trace claim",
  "all_stage_calls": 19968,
  "scientific_verdict": "not_assessed",
  "interpretation": "single fresh trajectory extension; no stationarity/accuracy/resolution/convergence threshold; initial-condition memory and solution-dependent RJD/hyper effects retained",
  "native_job": {
    "resource": "cpu_4",
    "PAR": 4,
    "h_rt_s": 3600,
    "budget_minutes": 57,
    "points_cap": 0.012,
    "core_h_cap": 4.0,
    "jobs": 1,
    "retry": false,
    "resume": false,
    "approved": false
  }
}
'''
PROTOCOL = json.loads(_PROTOCOL_JSON)


def protocol_definition():
    wanted = json.loads(_PROTOCOL_JSON)
    if PROTOCOL != wanted:
        raise ValueError('canonical long protocol was modified')
    return wanted


def protocol_hash():
    return hashlib.sha256(json.dumps(protocol_definition(), sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def case_names():
    return protocol_definition()['case_order']


def expected_case(name='cold_N64_chi0p01_8TA'):
    if name not in case_names():
        raise ValueError('unknown dedicated long case')
    cj = copy.deepcopy(A.expected_case())
    cj.update(schema=SCHEMA, test='driven_long', case=name, nstep=NSTEPS, t_end=NSTEPS*cj['dt'],
              protocol_sha256=protocol_hash(), interpretation=protocol_definition()['interpretation'])
    if cj['dt'] != protocol_definition()['dt'] or cj['N'] != N or cj['forcing']['chi'] != .01:
        raise ValueError('inherited weak controls differ from the frozen long protocol')
    return cj


def namelist(cj):
    return P.namelist(cj)


def binary_digest():
    p = P._no_alias(ROOT/EXE)
    return P.md5(p) if p.is_file() and os.access(p, os.X_OK) else None


def safe(root, relative):
    return P.safe(root, relative)


def source_hashes():
    hashes = A.source_hashes()
    for p in (Path(__file__), HERE/'test_driven_long.py', HERE/'job-driven-long.sh'):
        hashes[p.relative_to(ROOT).as_posix()] = P.md5(P._no_alias(p))
    return hashes


def _new_tree(path):
    p = P._no_alias(path)
    if P._no_alias(ROOT) not in p.parents or p.exists():
        raise ValueError('output must be a new subtree of current workspace')
    protected = [ROOT/n for n in ('src', 'bin', 'tasks', 'tests/MHD_COMP_ISOTH',
                                 'tests/SRMHD_COMP_ISOTH/stages', 'tests/SRMHD_COMP_ISOTH/ref', 'tests/SRMHD_COMP_ISOTH/unit')]
    for base in (ROOT/'tests/SRMHD_COMP_ISOTH/runs', ROOT/'runs'):
        if base.exists():
            protected += [base]+list(base.iterdir())
    protected += [x for x in ROOT.glob('check_*') if x.is_dir()]
    if any(p == q.resolve() or (q not in (ROOT/'tests/SRMHD_COMP_ISOTH/runs', ROOT/'runs') and q.resolve() in p.parents) for q in protected):
        raise ValueError('previous runs/source/audit trees are protected')
    return p


def write_json(path, value):
    return A.write_json(path, value)


def _pinned_json(path, pin):
    return A._pinned_json(path, pin)


def _component_evidence(path):
    d = _pinned_json(path, protocol_definition()['prior']['component_evidence_sha256'])
    if d.get('pass_') is not True or d.get('coverage_complete') is not True or d.get('sources_unchanged') is not True \
            or d.get('tests_run') != 6 or d.get('skips') != 0 or d.get('nstep') != SHORT_STEPS:
        raise ValueError('the original complete 4TA component evidence is required')
    for rel, pin in d['sources_sha256'].items():
        if P.sha256(safe(ROOT, rel)) != pin:
            raise ValueError('component evidence source changed')
    return d


def prior_context(directory):
    """Validate copied original authority without rerunning its decisions."""
    directory = P._no_alias(directory)
    pins = protocol_definition()['prior']
    original = A.read_manifest(safe(directory, 'prior_reference/manifest.json'), pins['manifest_sha256'])
    cj = _pinned_json(safe(directory, 'weak_case.json'), pins['case_sha256'])
    report = _pinned_json(safe(directory, 'weak_summary.json'), pins['summary_sha256'])
    if any(cj.get(k) != v for k, v in A.expected_case().items()) or \
            P.md5(safe(directory, 'weak_case.json')) != original['input_snapshot'][cj['case']+'/case.json']:
        raise ValueError('prior weak case differs from original manifest')
    if report.get('schema') != A.RUN_SCHEMA or report.get('pass_') is not True or \
            report.get('reference_sha256') != pins['manifest_sha256'] or report.get('protocol') != A.protocol_definition() \
            or report.get('protocol_sha256') != A.protocol_hash() or report.get('scientific_verdict') != 'not_assessed' \
            or len(report.get('cases', [])) != 1 or report['cases'][0].get('case') != cj['case'] \
            or report['cases'][0].get('pass_') is not True:
        raise ValueError('prior weak operational authority differs')
    old = report['cases'][0]
    for name in TABLES:
        if P.sha256(safe(directory, 'prior_'+name)) != old['observed_sha256'][name]:
            raise ValueError('prior numerical table differs from its original summary')
    _component_evidence(safe(directory, 'component_evidence.json'))
    return original, cj, report


def verify_prior_inputs(runs, manifest):
    """Verify original weak bytes without resolving its list through A.ROOT.

    The original one-line list retains its original canonical relative path;
    transporting runtime source elsewhere never rebases or rewrites that file.
    Original check/analyze decisions are not recomputed by this input check.
    """
    runs = P._no_alias(runs); manifest = P._no_alias(manifest)
    P._locations(runs, manifest)
    d = A.read_manifest(manifest, protocol_definition()['prior']['manifest_sha256'])
    if sorted(p.name for p in runs.iterdir() if p.is_dir()) != A.case_names() or any(p.is_symlink() for p in runs.iterdir()):
        raise ValueError('original weak one-case matrix differs')
    for rel, h in d['input_snapshot'].items():
        if P.md5(safe(runs, rel)) != h:
            raise ValueError('original weak canonical input changed')
    canonical_relative = 'tests/SRMHD_COMP_ISOTH/runs/driven_weak_20261209/'+A.case_names()[0]
    if safe(runs, A.CASEFILE).read_text().splitlines() != [canonical_relative]:
        raise ValueError('original weak case-list bytes/path contract differs')
    gate = json.loads(safe(runs, A.GATEFILE).read_text())
    wanted = dict(schema=A.SCHEMA, pass_=True, case_count=1, case_order=A.case_names(), protocol=A.protocol_definition(),
                  protocol_sha256=A.protocol_hash(), native_jobs=0, scientific_verdict='not_assessed')
    if gate != wanted:
        raise ValueError('original weak generation gate differs')
    run = runs/A.case_names()[0]
    cj = _pinned_json(safe(run, 'case.json'), protocol_definition()['prior']['case_sha256'])
    u = A.load_reference(run, cj, manifest, protocol_definition()['prior']['manifest_sha256'])
    if any(cj.get(k) != v for k, v in A.expected_case().items()) or \
            cj.get('gates') != dict(pass_=True, donor_bytes_equal=True, strong_ic_equal=True, readback_equal=True, physical=True) \
            or safe(run, 'calliope.in').read_text() != P.C.render(A.namelist(cj)) or safe(run, 'nproc').read_text() != '4\n' \
            or safe(run, 'exe').read_text() != EXE+'\n':
        raise ValueError('original weak metadata, namelist or execution controls differ')
    actual = P.inspect_state(P.G.Grid(N, N, N), u, cj)
    if not P._initial_agrees(actual, cj.get('initial')) or cj.get('initial_cons') != cj['initial']['initial_cons'] \
            or cj.get('ic_md5') != {p.name:P.md5(safe(run, 'ic/'+p.name)) for p in (run/'ic').iterdir()} \
            or cj.get('calliope_in_md5') != P.md5(safe(run, 'calliope.in')):
        raise ValueError('original weak physical annotation or declared input hashes differ')
    return d


def generate(out=DEFAULT_OUT, reference_out=None, *, prior_runs, prior_manifest, prior_summary, component_evidence):
    pins = protocol_definition()['prior']
    if binary_digest() != EXE_MD5:
        raise ValueError('fixed long binary differs')
    out = _new_tree(out)
    ref = _new_tree(reference_out or out.with_name(out.name+'_reference'))
    P._locations(out, ref/'manifest.json')
    prior_runs, prior_manifest = P._no_alias(prior_runs), P._no_alias(prior_manifest)
    prior_summary, component_path = P._no_alias(prior_summary), P._no_alias(component_evidence)
    for new in (out, ref):
        for old in (prior_runs, prior_manifest.parent, prior_summary.parent, component_path.parent):
            if new == old or new in old.parents or old in new.parents:
                raise ValueError('new and original trees must be disjoint')
    original = verify_prior_inputs(prior_runs, prior_manifest)
    sc = _pinned_json(safe(prior_runs/A.case_names()[0], 'case.json'), pins['case_sha256'])
    old_summary = _pinned_json(prior_summary, pins['summary_sha256'])
    if old_summary.get('pass_') is not True or old_summary.get('reference_sha256') != pins['manifest_sha256']:
        raise ValueError('original weak completion is not established')
    _component_evidence(component_path)
    oldrun = prior_runs/sc['case']
    u = A.load_reference(oldrun, sc, prior_manifest, pins['manifest_sha256'])
    cj = expected_case()
    actual_initial = P.inspect_state(P.G.Grid(N, N, N), u, cj)
    if not P._initial_agrees(actual_initial, sc['initial']):
        raise ValueError('fresh initial annotation differs from original weak IC')
    initial = copy.deepcopy(sc['initial'])
    for name in TABLES:
        if P.sha256(safe(oldrun, name)) != old_summary['cases'][0]['observed_sha256'][name]:
            raise ValueError('original weak table provenance differs')
    sources = source_hashes()
    out.mkdir(parents=True); ref.mkdir(parents=True)
    (ref/'prior_reference').mkdir()
    for p in prior_manifest.parent.iterdir():
        with (ref/'prior_reference'/p.name).open('xb') as f:
            f.write(safe(prior_manifest.parent, p.name).read_bytes())
    for source, name in ((safe(oldrun, 'case.json'), 'weak_case.json'), (prior_summary, 'weak_summary.json'),
                         (component_path, 'component_evidence.json')):
        with (ref/name).open('xb') as f:
            f.write(source.read_bytes())
    for name in TABLES:
        with (ref/('prior_'+name)).open('xb') as f:
            f.write(safe(oldrun, name).read_bytes())
    run = out/cj['case']; (run/'ic').mkdir(parents=True)
    (run/'calliope.in').write_text(P.C.render(namelist(cj)))
    (run/'nproc').write_text('4\n'); (run/'exe').write_text(EXE+'\n')
    for name in list(P.G.NAMES)+['time']:
        with (run/'ic'/(name+'.dat')).open('xb') as f:
            f.write(safe(oldrun, 'ic/'+name+'.dat').read_bytes())
    if P.read_state(run, cj).tobytes() != u.tobytes():
        raise ValueError('fresh IC copy differs from the fixed weak reference')
    cj.update(initial=initial, initial_cons=initial['initial_cons'], ic_md5={p.name:P.md5(p) for p in (run/'ic').iterdir()},
              calliope_in_md5=P.md5(run/'calliope.in'),
              gates=dict(pass_=True, prior_ic_equal=True, readback_equal=True, physical=True))
    write_json(run/'case.json', cj)
    report = dict(schema=SCHEMA, pass_=True, case_order=case_names(), case_count=1, protocol=protocol_definition(),
                  protocol_sha256=protocol_hash(), native_jobs=0, scientific_verdict='not_assessed')
    write_json(out/GATEFILE, report)
    (out/CASEFILE).write_text(os.path.relpath(run, ROOT)+'\n')
    snapshot = {rel:P.md5(safe(out, rel)) for rel in {CASEFILE, GATEFILE}|{run.name+'/'+p for p in INPUT_FILES}}
    ref_snapshot = {p.relative_to(ref).as_posix():P.sha256(p) for p in ref.rglob('*') if p.is_file()}
    data = dict(schema=SCHEMA, protocol=protocol_definition(), protocol_sha256=protocol_hash(),
                case_order=case_names(), prior=pins, reference=original['reference'],
                reference_snapshot=ref_snapshot, input_snapshot=snapshot, sources=sources,
                binary=dict(path=EXE, md5=EXE_MD5))
    manifest = ref/'manifest.json'; write_json(manifest, data); pin = P.sha256(manifest)
    verify_inputs(out, manifest, pin, fresh=True)
    return report, [run], manifest, pin


def read_manifest(path, pin):
    if not isinstance(pin, str) or re.fullmatch('[0-9a-f]{64}', pin) is None:
        raise ValueError('external lowercase SHA256 pin required')
    path = P._no_alias(path)
    d = _pinned_json(path, pin)
    original, _, _ = prior_context(path.parent)
    wanted = {CASEFILE, GATEFILE}|{case_names()[0]+'/'+p for p in INPUT_FILES}
    if path.name != 'manifest.json' or d.get('schema') != SCHEMA or d.get('protocol') != protocol_definition() \
            or d.get('protocol_sha256') != protocol_hash() or d.get('prior') != protocol_definition()['prior'] \
            or d.get('case_order') != case_names() or d.get('binary') != dict(path=EXE, md5=EXE_MD5) \
            or d.get('reference') != original['reference'] or set(d.get('input_snapshot', {})) != wanted:
        raise ValueError('canonical long reference specification differs')
    if d.get('sources') != source_hashes() or binary_digest() != EXE_MD5:
        raise ValueError('long source or binary changed')
    if any(not isinstance(h, str) or re.fullmatch('[0-9a-f]{32}', h) is None for h in d['input_snapshot'].values()):
        raise ValueError('invalid input digest')
    files = {p.relative_to(path.parent).as_posix() for p in path.parent.rglob('*') if p.is_file()}
    expected = {'prior_reference/'+p.name for p in (path.parent/'prior_reference').iterdir()}| \
        {'weak_case.json', 'weak_summary.json', 'component_evidence.json'}|{'prior_'+n for n in TABLES}
    if len(expected) != 18 or files != expected|{'manifest.json'} or set(d.get('reference_snapshot', {})) != expected:
        raise ValueError('the complete nineteen-file reference set is required')
    top = {'prior_reference', 'manifest.json', 'weak_case.json', 'weak_summary.json', 'component_evidence.json'}|{'prior_'+n for n in TABLES}
    if {p.name for p in path.parent.iterdir()} != top:
        raise ValueError('reference top-level artifact set differs')
    if any(p.is_symlink() for p in path.parent.rglob('*')):
        raise ValueError('aliased reference artifacts')
    for rel, h in d['reference_snapshot'].items():
        if P.sha256(safe(path.parent, rel)) != h:
            raise ValueError('copied reference artifact changed')
    return d


def load_reference(run, cj, manifest, pin):
    run = P._no_alias(run); P._locations(run.parent, manifest)
    d = read_manifest(manifest, pin)
    if any(cj.get(k) != v for k, v in expected_case(run.name).items()):
        raise ValueError('canonical long case differs')
    for rel in INPUT_FILES:
        if P.md5(safe(run, rel)) != d['input_snapshot'][run.name+'/'+rel]:
            raise ValueError('fixed long input changed')
    _, old, _ = prior_context(Path(manifest).parent)
    for name in list(P.G.NAMES)+['time']:
        if P.md5(safe(run, 'ic/'+name+'.dat')) != old['ic_md5'][name+'.dat']:
            raise ValueError('fresh IC differs bytewise from original weak IC')
    desc = d['reference']
    file = safe(Path(manifest).parent, 'prior_reference/'+desc['filename'])
    u = np.load(file, allow_pickle=False)
    if P.sha256(file) != desc['file_sha256'] or u.shape != (7, N, N, N//2+1) \
            or list(u.shape) != desc['shape'] or u.dtype != np.dtype('complex128') or u.dtype.str != desc['dtype'] \
            or not np.isfinite(u).all() or hashlib.sha256(u.tobytes()).hexdigest() != desc['array_sha256'] \
            or P.read_state(run, cj).tobytes() != u.tobytes():
        raise ValueError('long IC/NPY shape, dtype, finite or byte binding differs')
    return u


def verify_inputs(runs, manifest, pin, fresh=False):
    runs = P._no_alias(runs); P._locations(runs, manifest)
    d = read_manifest(manifest, pin)
    if sorted(p.name for p in runs.iterdir() if p.is_dir()) != case_names() or any(p.is_symlink() for p in runs.iterdir()):
        raise ValueError('dedicated long one-case matrix differs')
    for rel, h in d['input_snapshot'].items():
        if P.md5(safe(runs, rel)) != h:
            raise ValueError('fixed long batch input changed')
    if [(ROOT/p).resolve() for p in safe(runs, CASEFILE).read_text().splitlines()] != [(runs/n).resolve() for n in case_names()]:
        raise ValueError('long case list order/path differs')
    gate = json.loads(safe(runs, GATEFILE).read_text())
    wanted = dict(schema=SCHEMA, pass_=True, case_order=case_names(), case_count=1, protocol=protocol_definition(),
                  protocol_sha256=protocol_hash(), native_jobs=0, scientific_verdict='not_assessed')
    if gate != wanted:
        raise ValueError('long generation gate differs')
    run = runs/case_names()[0]; cj = json.loads(safe(run, 'case.json').read_text()); u = load_reference(run, cj, manifest, pin)
    if safe(run, 'calliope.in').read_text() != P.C.render(namelist(cj)) or safe(run, 'nproc').read_text() != '4\n' \
            or safe(run, 'exe').read_text() != EXE+'\n' or cj.get('gates') != dict(pass_=True, prior_ic_equal=True, readback_equal=True, physical=True):
        raise ValueError('canonical long input or generation metadata differs')
    actual = P.inspect_state(P.G.Grid(N, N, N), u, cj)
    _, old, _ = prior_context(Path(manifest).parent)
    if not P._initial_agrees(actual, cj.get('initial')) or not P._initial_agrees(actual, old['initial']) \
            or cj.get('initial_cons') != cj['initial']['initial_cons']:
        raise ValueError('fresh/original initial physical annotation differs')
    if cj.get('ic_md5') != {p.name:P.md5(safe(run, 'ic/'+p.name)) for p in (run/'ic').iterdir()} \
            or cj.get('calliope_in_md5') != P.md5(safe(run, 'calliope.in')):
        raise ValueError('long metadata input hashes differ')
    if fresh and ({p.name for p in runs.iterdir()} != set(case_names())|{CASEFILE, GATEFILE} or \
                  {p.name for p in run.iterdir()} != {'case.json', 'calliope.in', 'nproc', 'exe', 'ic'}):
        raise ValueError('long batch/case must be fresh')
    return d


def prefix_pair(run, manifest, pin):
    read_manifest(manifest, pin)
    _, old, report = prior_context(Path(manifest).parent)
    run = P._no_alias(run); cj = json.loads(safe(run, 'case.json').read_text())
    load_reference(run, cj, manifest, pin)
    before, after = namelist(old), namelist(cj)
    before['time_parameters']['nstep'] = after['time_parameters']['nstep']
    if before != after or old['nstep'] != SHORT_STEPS or cj['nstep'] != NSTEPS:
        raise ValueError('short/long namelists differ beyond nstep')
    if old['ic_md5'] != cj['ic_md5'] or old['initial']['M0'] != cj['initial']['M0'] \
            or old['initial']['initial_cons'][12] != cj['initial']['initial_cons'][12]:
        raise ValueError('short/long IC bytes or fixed normalizers differ')
    counts = {}
    for name in TABLES:
        short = K.numerical_lines(safe(Path(manifest).parent, 'prior_'+name))
        long = K.numerical_lines(safe(run, name))
        nr = SHORT_STEPS+(name == 'conservation.dat')
        if len(short) != nr or len(long) < nr or short != long[:nr]:
            raise ValueError('exact original numerical prefix differs: '+name)
        counts[name] = nr
    return dict(pass_=True, rows=counts, numerical_row_bytes_equal=True, original_decision=report['pass_'],
                scope=protocol_definition()['prefix'], original_observed_sha256=report['cases'][0]['observed_sha256'],
                prior_manifest_sha256=protocol_definition()['prior']['manifest_sha256'])


def endpoint_distributions(rho, W):
    if protocol_definition()['endpoint_distributions'] != A.protocol_definition()['endpoint_distributions']:
        raise ValueError('endpoint distribution definitions differ from the original weak control')
    return A.endpoint_distributions(rho, W)


def window_report(cons, budget, reg, cj):
    """Ten fixed windows: state endpoints trapezoidal, RK rates row-integrated.

    No scientific threshold is applied. A negative derived mean square has no
    real RMS: report None and its signed mean square, rather than flooring it.
    Energy normalizers are frozen IC EdB0; mass normalizers are frozen IC M0.
    """
    if cons.shape != (NSTEPS+1, 27) or budget.shape != (NSTEPS, 27) or reg.shape != (NSTEPS, 6) \
            or not all(np.isfinite(a).all() for a in (cons, budget, reg)):
        raise ValueError('window table shapes/finite values differ')
    if not (cons[:, 13] > 0).all() or not (cons[:, 14:17] >= 0).all():
        raise ValueError('rho integral must be positive and native quadratic sums nonnegative')
    volume, B0, h, dt = cj['volume'], cj['B0'], cj['h'], cj['dt']
    M0, EdB0 = cj['initial']['M0'], cj['initial']['initial_cons'][12]
    if not all(math.isfinite(x) and x > 0 for x in (volume, B0, h, dt, M0, EdB0, cj['theta'])):
        raise ValueError('invalid fixed window normalizers')
    records = []
    with np.errstate(over='raise', invalid='raise', divide='raise'):
        for win in protocol_definition()['windows']:
            start, end = win['start_step'], win['end_step']; c = cons[start:end+1]; b = budget[start:end]; r = reg[start:end]
            square = dict(Aeff=float(G._trapezoid_average(2*c[:, 12]/(volume*B0**2))),
                          veff=float(G._trapezoid_average(c[:, 15]/volume)),
                          ueff=float(G._trapezoid_average(c[:, 16]/volume)))
            state = {key:math.sqrt(value) if value >= 0 else None for key, value in square.items()}
            state.update(mean_squares=square, a2=cj['theta']/h,
                         Ms=state['veff']/math.sqrt(cj['theta']/h) if state['veff'] is not None else None,
                         sigma_b_mean=float(G._trapezoid_average(c[:, 14]/(h*c[:, 13]))),
                         rho_min=float(c[:, 17].min()), W_max=float(c[:, 21].max()), v_max=float(c[:, 22].max()))
            integrals = np.sum(b[:, RATE_COLS]*b[:, 1, None], axis=0)
            integ = lambda index:float(np.sum(b[:, index]*b[:, 1]))
            de = float(c[-1, 7]-c[0, 7]); dm = float(c[-1, 2]-c[0, 2])
            energy = dict(heat=integ(8), force_direct=integ(22), force_work=integ(23), RJD=integ(20),
                          hyper=integ(10), pure_alias=float(np.sum((b[:, 9]-b[:, 23]-b[:, 20])*b[:, 1])),
                          time_residual=integ(11), energy_change=de, energy_telescoping_error=integ(6)-de,
                          budget_initial_energy=float(b[0, 18]), budget_final_energy=float(b[-1, 19]),
                          budget_endpoint_change=float(b[-1, 19]-b[0, 18]))
            mass = dict(change=dm, drift_start=float(c[0, 2]-M0), drift_end=float(c[-1, 2]-M0),
                        actual_rate_integral=integ(2), hyper=integ(4), RJD=integ(21), residual=integ(5),
                        N_inclusive=integ(3), N_without_RJD=float(np.sum((b[:, 3]-b[:, 21])*b[:, 1])),
                        direct_RJD=integ(21), time_residual=integ(5))
            record = dict(**win, duration=(end-start)*dt, state=state,
                          state_scope='trapezoid averages and extrema include both endpoints',
                          rate_stage1_scope='half-open rows start:end',
                          signed=dict(rate_columns_one_based=[i+1 for i in RATE_COLS], rate_integrals=integrals.tolist(),
                                      energy=energy, energy_over_EdB0={k:v/EdB0 for k, v in energy.items()},
                                      mass=mass, mass_over_M0={k:v/M0 for k, v in mass.items()}),
                          stage1=dict(active_steps=int(np.count_nonzero(r[:, 3] > 0)), steps=end-start,
                                      max_nu_ratio=float(r[:, 3].max()), max_fraction=float(r[:, 4].max())))
            json.dumps(record, allow_nan=False); records.append(record)
    return records

def window_changes(windows):
    """Five chronological one-TA state changes, without a stationarity gate."""
    names = ('2_3TA', '3_4TA', '4_5TA', '5_6TA', '6_7TA', '7_8TA')
    lookup = {row['name']:row for row in windows}
    keys = ('Aeff', 'veff', 'ueff', 'Ms', 'sigma_b_mean', 'rho_min', 'W_max', 'v_max')
    return [dict(previous=a, current=b, state_difference_current_minus_previous={
        key:lookup[b]['state'][key]-lookup[a]['state'][key]
        if lookup[a]['state'][key] is not None and lookup[b]['state'][key] is not None else None
        for key in keys}, classification='reported_only') for a, b in zip(names[:-1], names[1:])]


def check_run(run, manifest, pin):
    """Native operational gates including exact 4TA prefix; no evolution."""
    run = Path(run); result = dict(case=run.name, pass_=False, notes=[], timer=dict(available=False))
    try:
        d = read_manifest(manifest, pin); cj = json.loads(safe(run, 'case.json').read_text()); u0 = load_reference(run, cj, manifest, pin)
        N = cj['N']
        for file in (CASEFILE, GATEFILE):
            if P.md5(safe(run.parent, file)) != d['input_snapshot'][file]:
                raise ValueError('pinned batch input changed')
        K.executed_input(run, cj)
        text = safe(run, 'calliope.out.std').read_text(errors='replace'); status = safe(run, 'exit_status').read_text().strip()
        complete = status == 'exit 0' and K.ST.RE_STEPS.findall(text) == [str(NSTEPS)]
        modes = re.findall(r'forcing: nk_stir = (\d+) modes per field, stir_seed = (\d+)', text)
        if modes != [(str(cj['initial']['forcing_initial']['raw_independent_modes']), str(cj['forcing']['stir_seed']))]:
            raise ValueError('native forcing mode-count/seed differs')
        failure = K.parse_failure(text, status, complete=complete)
        result['native_status'] = dict(complete=complete, exit_status=status, failure=failure)
        if not complete or failure['cause'] is not None or list(run.glob('chunk_*')):
            raise ValueError('normal single-attempt full completion not established')
        stats = K.ST.parse_stage_stats(text)
        if stats['reg_on'] is not True or stats['calls'] != 3*NSTEPS or stats['invalid_calls'] != 0 \
                or not 0 <= stats['active_calls'] <= stats['calls'] or not 0 <= stats['max_nu_ratio'] <= 1:
            raise ValueError('global all-stage RJD statistics invalid')
        tables = {}
        for name, shape in {'conservation.dat': (NSTEPS+1, 27), 'budget.dat': (NSTEPS, 27),
                            'cfl.dat': (NSTEPS, 7), 'reg.dat': (NSTEPS, 6)}.items():
            a = np.atleast_2d(np.loadtxt(safe(run, name)))
            if a.shape != shape or not np.isfinite(a).all() or not np.all(a[:, 1] == cj['dt']) \
                    or np.max(np.abs(a[:, 0]-np.arange(shape[0])*cj['dt'])) > K.CLOCK*cj['dt']:
                raise ValueError('table shape/clock/finite gate failed: '+name)
            tables[name] = a
        cons, cfl, reg = [tables[k] for k in ('conservation.dat', 'cfl.dat', 'reg.dat')]
        K.counts(cons, N**3); K.counts(cfl, N**3, 5, 6)
        if not ((cons[:, 17:21] > 0).all() and (cons[:, 21] >= 1).all() and ((cons[:, 22] >= 0)&(cons[:, 22] < 1)).all()):
            raise ValueError('positive density/subluminal monitors failed')
        for a, bound in ((cfl, cj['dt_adv']), (reg, cj['dt_reg'])):
            if not np.allclose(a[:, 2], bound, rtol=K.RTOL, atol=0.) or not np.all(a[:, 1] <= a[:, 2]):
                raise ValueError('fixed dt/CFL/RJD bound failed')
        if not (((reg[:, 3:5] >= 0)&(reg[:, 3:5] <= 1)).all() and (reg[:, 5] >= 0).all()) \
                or float(reg[:, 3].max()) > stats['max_nu_ratio']+K.RTOL:
            raise ValueError('RJD stage-one observations invalid')
        for name in ('out1d', 'out2d', 'out3d'):
            p = run/name
            if p.is_symlink() or (p.exists() and (not p.is_dir() or any(p.iterdir()))):
                raise ValueError('unexpected periodic field output')
        g, final = K.read_state(run, cj); num = namelist(cj)['numerics_parameters']
        m = P.S3.Map(g, cj['theta'], dissip=None, rec_tol=num['rec_tol'], rec_maxit=num['rec_maxit'])
        with np.errstate(over='raise', invalid='raise', divide='raise'):
            p0, p = m.prim(m.filter_state(u0)), m.prim(final)
        if any(np.max(np.abs(v['w'][0])) > num['s_abort'] for v in (p0, p)):
            raise ValueError('lnD native state bound exceeded')
        for v in (p0, p):
            if any(not np.isfinite(v[k]).all() for k in ('D', 'rho', 'W', 'v', 'B', 'S')) \
                    or not (v['rho'] > 0).all() or not (v['D'] > 0).all() or not (np.sum(v['v']**2, axis=0) < 1).all():
                raise ValueError('recovery/positive/subluminal state gate failed')
        mo0, mo = m.monitors(p0), m.monitors(p)
        expected = np.asarray([m.cons_row(0., cj['dt'], mo0, mo0['M']), m.cons_row(cj['t_end'], cj['dt'], mo, mo0['M'])])
        recovery_error = K.physical_rows(cons[[0, -1]], expected, max(abs(mo0['M']), abs(mo0['E']), 1.))
        prefix = prefix_pair(run, manifest, pin)
        windows = window_report(cons, tables['budget.dat'], reg, cj)
        difference = {k:(windows[1]['state'][k]-windows[0]['state'][k]) if windows[0]['state'][k] is not None and windows[1]['state'][k] is not None else None
                      for k in ('Aeff', 'veff', 'ueff', 'Ms', 'sigma_b_mean')}
        walls = re.findall(r'^wall (\d+) s$', text, re.M)
        final_A2 = 2*mo['EdB']/(cj['volume']*cj['B0']**2)
        M0, EdB0 = cj['initial']['M0'], cj['initial']['initial_cons'][12]
        final_state = dict(rho_min=mo['rho_min'], W_max=mo['W_max'],
                           vrms=math.sqrt(mo['v2']/cj['volume']), urms=math.sqrt(mo['u2']/cj['volume']),
                           sigma_b=mo['b2']/(cj['h']*mo['rho']),
                           mass_drift_over_M0=(mo['M']-M0)/M0, energy_change_over_EdB0=(mo['E']-cj['initial']['E0'])/EdB0,
                           scope='recovered final restart at 8TA; fixed IC normalizers')
        report = dict(stats=stats, windows=windows, prefix_pair=prefix, adjacent_window_changes=window_changes(windows),
                      window_difference_3_4_minus_2_3=difference,
                      monitor_extrema=dict(rho_min=float(cons[:, 17].min()), W_max=float(cons[:, 21].max()),
                                           v_max=float(cons[:, 22].max()), scope='all state rows 0..6656 inclusive'),
                      final_state=final_state,
                      final_Aeff=math.sqrt(final_A2) if final_A2 >= 0 else None, final_Aeff_square=final_A2,
                      recovered_physical_max_abs=recovery_error, timer=K.timer_check(text, NSTEPS),
                      native_wall_s=int(walls[0]) if len(walls) == 1 else None,
                      observed_sha256={n:P.sha256(safe(run, n)) for n in tables},
                      scientific_verdict='not_assessed', classification='operational_only')
        report['endpoint_distributions'] = endpoint_distributions(p['rho'], p['W'])
        json.dumps(report, allow_nan=False); result.update(report, pass_=True)
    except ERRORS as err:
        result['notes'].append(type(err).__name__+': '+str(err)[:180])
    return result


def analyze(runs, manifest, pin):
    verify_inputs(runs, manifest, pin)
    case = check_run(Path(runs)/case_names()[0], manifest, pin)
    _, _, prior = prior_context(Path(manifest).parent)
    comparison = dict(available=False, reason='long operational gates and exact 4TA prefix required')
    if case['pass_']:
        original = prior['cases'][0]
        rows = []
        for now, old in zip(case['windows'][:4], original['windows']):
            if any(now[k] != old[k] for k in ('name', 'start_step', 'end_step')):
                raise ValueError('original window identity differs')
            rows.append(dict(name=now['name'], state={key:A._pair(now['state'][key], old['state'][key])
                        for key in ('Aeff', 'veff', 'ueff', 'Ms', 'sigma_b_mean', 'rho_min', 'W_max', 'v_max')}))
        comparison = dict(available=True, prefix=case['prefix_pair'], original_windows=rows,
                          original_decision=prior['pass_'], classification='reported_only',
                          component_scope=protocol_definition()['component_scope'])
    verify_inputs(runs, manifest, pin)
    return dict(schema=RUN_SCHEMA, pass_=case['pass_'], cases=[case], comparison=comparison,
                protocol=protocol_definition(), protocol_sha256=protocol_hash(), reference_sha256=pin,
                prior=protocol_definition()['prior'], scientific_verdict='not_assessed',
                interpretation=protocol_definition()['interpretation'])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); sub = ap.add_subparsers(dest='command', required=True)
    gen = sub.add_parser('gen'); gen.add_argument('--out', type=Path, default=DEFAULT_OUT); gen.add_argument('--reference-out', type=Path)
    for key in ('prior-runs', 'prior-manifest', 'prior-summary', 'component-evidence'):
        gen.add_argument('--'+key, type=Path, required=True)
    for command in ('verify', 'check', 'analyze'):
        parser = sub.add_parser(command); parser.add_argument('--manifest', type=Path, required=True); parser.add_argument('--sha256', required=True)
        if command == 'check': parser.add_argument('run', type=Path)
        else: parser.add_argument('--runs', type=Path, default=DEFAULT_OUT)
        if command == 'verify': parser.add_argument('--fresh', action='store_true')
    a = ap.parse_args(argv)
    if a.command == 'gen':
        _, _, path, pin = generate(a.out, a.reference_out, prior_runs=a.prior_runs, prior_manifest=a.prior_manifest,
                                  prior_summary=a.prior_summary, component_evidence=a.component_evidence)
        print(json.dumps(dict(manifest=str(path), sha256=pin))); return 0
    if a.command == 'verify':
        verify_inputs(a.runs, a.manifest, a.sha256, a.fresh); print('one fresh long control input verified'); return 0
    runs = a.run.parent if a.command == 'check' else a.runs
    verify_inputs(runs, a.manifest, a.sha256)
    path = a.run/POSTCHECK if a.command == 'check' else a.runs/SUMMARY
    if path.exists() or path.is_symlink(): raise ValueError('preserve the existing report')
    result = check_run(a.run, a.manifest, a.sha256) if a.command == 'check' else analyze(a.runs, a.manifest, a.sha256)
    write_json(path, result); print('long control operational gates:', result['pass_']); return 0 if result['pass_'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
