#!/usr/bin/env python3
"""One fresh weak-amplitude control against immutable completed strong context.

No solver or submission is executed. Copy pinned donor IC/NPY bytes, preserve
strong native decisions and endpoint diagnostics, and report paired differences
only after the fresh weak case passes its operational checks. Reuse immutable
P/K/G helpers without global mutation. Scientific execution is TSUBAME-only.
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

N, NSTEPS = 64, 3328
EXE, EXE_MD5 = P.EXE, P.EXE_MD5
SCHEMA, RUN_SCHEMA = 'srmhd-driven-weak-input-v1', 'srmhd-driven-weak-run-v1'
DEFAULT_OUT = ROOT/'tests/SRMHD_COMP_ISOTH/runs/driven_weak_20261209'
CASEFILE, GATEFILE = 'cases_driven_weak.txt', 'gates_driven_weak.json'
POSTCHECK, SUMMARY = 'postcheck_driven_weak.json', 'summary_driven_weak.json'
INPUT_FILES = P.INPUT_FILES
TABLES = ('conservation.dat', 'budget.dat', 'cfl.dat', 'reg.dat')
CONTEXT_FILES = {key:key+'.json' for key in ('donor_manifest', 'strong_manifest', 'strong_summary', 'strong_case', 'endpoint_report')}
ERRORS = G.ERRORS

_PROTOCOL_JSON = r'''
{
  "schema": "srmhd-driven-weak-control-plan-v1",
  "case_order": [
    "cold_N64_chi0p01"
  ],
  "N": 64,
  "state": "cold",
  "theta": 0.01,
  "sigma0": 10.0,
  "initial_A": 0.1,
  "nproc": 4,
  "dims": [
    2,
    2
  ],
  "chi": 0.01,
  "strong_chi": 0.03,
  "dt": "T_A/(13*64)",
  "dt_value": 0.007920505222190675,
  "nstep": 3328,
  "t_end_TA": 4,
  "binary": "bin/calliope_srmhd_driven_8dae206",
  "binary_md5": "8b3e8550ea1653e6d2c5f38b57478ed4",
  "contexts": {
    "donor_manifest": "eb54c849506d9b34f206d65c35e8ea55636d686d8d22c48f0265cc1a2c89a026",
    "strong_manifest": "fdf250ee20112ce3a17365e2387b3725b441db1c4b69db6509dbd9fe2b9c08e1",
    "strong_summary": "b584c644a96444555634604ef1069cbcc86e36ca76faf51e5657636771560e1b",
    "strong_case": "b5a872eb9bb4a74ef98eb7aa01c392618447c4fea6d88f7c2c9e9fdcf9d10ae9",
    "endpoint_report": "4dff38b328fdecb32ed04d343a3665ef415560f03b909477b9f765316329d140"
  },
  "donor_case": "cold_N64_n110",
  "strong_case": "cold_N64",
  "forcing": {
    "amplitude": "chi*(h+B0**2)/T_A, per field/per independent mode",
    "frequency": "(0,-v_A/2)",
    "seed": 314159,
    "band_min": [
      0.0,
      0.0,
      1.0
    ],
    "band_max": [
      2.0,
      2.0,
      1.0
    ],
    "mode_order": "unchanged global ordered25 modes /2 fields; include projected-zero kp0 and unused fb draws",
    "step_updates": "2dt/3 then dt/3; stages2/3 use same2dt/3 cache",
    "comparison": "same IC/dt/seed/frequency/ordered draws and update law; raw amplitude-scaled noise, not independent realizations",
    "component": "actual unchanged Fortran force/common and existing forcing_grid_driver, N64/3328steps,6657 raw events; debug/fast separately; RNG and mode headers exact, max abs a/A,b/A difference <=1e-11; selected7projected/cache samples; negative seed/dt controls",
    "component_gate_is_scientific_quality_gate": false
  },
  "regularization": {
    "RJD": "on C2=.5/cfl_reg2 unchanged; active may0",
    "hyper": "unchanged N64 all-fields exponent4 kc21 rule",
    "filter_lnD": false,
    "filter_mom": true,
    "filter_mag": true,
    "changed_parameters": "forcing chi and raw amplitude only; old strong result unchanged"
  },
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
    }
  ],
  "state_averaging": "endpoint-inclusive trapezoid of square for RMS, sqrt; Ms uses a\u00b2=theta/h; sigma mean of instantaneous integral ratio",
  "rate_averaging": "half-open native RK-weighted budget row integrals,23rates excluding cols19/20 stored energies",
  "mass": "N_without_RJD,direct_RJD,hyper,time residual; inclusive N contains RJD, no double-add",
  "energy": "heat,force_direct diagnostic,force_work,RJD,hyper,pure_alias=res_N-work_force-eps_reg,time residual; no duplicate force subtraction",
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
  "field_output": "no periodic out3d; final restart and every-step cons27/budget27/cfl7/reg6; global all-stage stats9984",
  "reference": "copy immutable donor rawIC/NPY; copy full strong-context JSON bytes with fixed pins; no regenerate/old-manifest edit",
  "comparison": "chi01 vs immutable chi03, same4windows and endpoint quantiles/strict fractions; differences and ratios reported only, zero denominator gives null",
  "initial_memory_removed_claim": false,
  "independent_realizations": false,
  "stationarity_assessed": false,
  "accuracy_assessed": false,
  "resolution_assessed": false,
  "scientific_verdict": "not_assessed",
  "native_job_proposal": {
    "count": 1,
    "resource": "cpu_4",
    "par": 4,
    "h_rt_s": 1800,
    "budget_minutes": 27,
    "points_upper": 0.006,
    "allocated_core_h_upper": 2.0,
    "retry": false,
    "resume": false,
    "approved": false
  },
  "cost_basis": {
    "N64_cold_chi03_full_solve_s": 786.0,
    "N64_hot_chi03_full_solve_s": 623.21,
    "not_upper_bound": true,
    "weak_chi_N64_long_active_unmeasured": true
  }
}
'''
PROTOCOL = json.loads(_PROTOCOL_JSON)


def protocol_definition():
    wanted = json.loads(_PROTOCOL_JSON)
    if PROTOCOL != wanted:
        raise ValueError('canonical weak protocol was modified')
    return wanted


def protocol_hash():
    return hashlib.sha256(json.dumps(protocol_definition(), sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def case_names():
    return protocol_definition()['case_order']


def expected_case(name='cold_N64_chi0p01'):
    if name not in case_names():
        raise ValueError('unknown dedicated weak control case')
    cj = copy.deepcopy(G.expected_case('cold_N64'))
    cj.update(schema=SCHEMA, test='driven_weak', case=name, protocol_sha256=protocol_hash(),
              interpretation='paired forcing-amplitude response only; frozen strong decisions unchanged')
    cj['forcing'].update(chi=.01, amplitude=.01*(cj['h']+cj['B0']**2)/cj['T_A'])
    return cj


def namelist(cj):
    return P.namelist(cj)


def window_report(cons, budget, reg, cj):
    if protocol_definition()['windows'] != G.protocol_definition()['windows']:
        raise ValueError('weak observations no longer match immutable grid windows')
    return G.window_report(cons, budget, reg, cj)


def source_hashes():
    hashes = G.source_hashes()
    for p in (Path(__file__), HERE/'test_driven_weak.py', HERE/'job-driven-weak.sh',
              HERE.parent/'unit/test_forcing_amplitude_fortran.py'):
        hashes[p.relative_to(HERE.parents[2]).as_posix()] = P.md5(P._no_alias(p))
    return hashes


def binary_digest():
    p = P._no_alias(ROOT/EXE)
    return P.md5(p) if p.is_file() and os.access(p, os.X_OK) else None


def safe(root, rel):
    return P.safe(root, rel)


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
    path = P._no_alias(path); payload = json.dumps(value, indent=2, allow_nan=False)+'\n'
    if path.exists() or not path.parent.is_dir():
        raise ValueError('output requires a new file in an existing parent')
    with path.open('x') as f:
        f.write(payload)


def _pinned_json(path, pin):
    path = P._no_alias(path)
    if P.sha256(path) != pin:
        raise ValueError('fixed context JSON hash changed')
    return json.loads(path.read_text())


def _contexts(directory):
    """Check immutable JSON authority and copied strong-table provenance only.

    No old operational decision or physical quantity is recalculated here.
    The weak run changes only input chi/raw amplitude, not the OU draw schedule.
    """
    pins = protocol_definition()['contexts']
    c = {key:_pinned_json(safe(directory, name), pins[key]) for key, name in CONTEXT_FILES.items()}
    donor, mf, native, cj, endpoint = [c[k] for k in CONTEXT_FILES]
    if donor.get('sources') != P._sources() or mf.get('sources') != G.source_hashes():
        raise ValueError('immutable donor/strong runtime source changed')
    if donor.get('schema') != P.SCHEMA or mf.get('schema') != G.SCHEMA \
            or donor.get('binary') != dict(path=EXE, md5=EXE_MD5) or mf.get('binary') != dict(path=EXE, md5=EXE_MD5):
        raise ValueError('context schema/binary differs')
    if mf['protocol'] != G.protocol_definition() or mf['protocol_sha256'] != G.protocol_hash() \
            or native['protocol'] != mf['protocol'] or native['protocol_sha256'] != mf['protocol_sha256'] \
            or native['reference_sha256'] != pins['strong_manifest']:
        raise ValueError('strong protocol/reference identity differs')
    expected = G.expected_case('cold_N64')
    if any(cj.get(k) != v for k, v in expected.items()) \
            or hashlib.md5(safe(directory, CONTEXT_FILES['strong_case']).read_bytes()).hexdigest() != mf['input_snapshot']['cold_N64/case.json']:
        raise ValueError('strong case does not match original manifest')
    strong = next(x for x in native['cases'] if x['case'] == 'cold_N64')
    if native['pass_'] is not True or strong['pass_'] is not True or native['scientific_verdict'] != 'not_assessed':
        raise ValueError('required completed strong context differs')
    for name in TABLES:
        if P.sha256(safe(directory, 'strong_'+name)) != strong['observed_sha256'][name]:
            raise ValueError('strong raw table hash differs from frozen native summary')
    if endpoint['prior_manifest_sha256'] != pins['strong_manifest'] or endpoint['prior_summary_sha256'] != pins['strong_summary'] \
            or endpoint['scientific_verdict'] != 'not_assessed':
        raise ValueError('endpoint report lineage differs')
    definition = protocol_definition()['endpoint_distributions']
    keys = ('quantile_method', 'quantile_probabilities', 'rho_volume_fractions_below',
            'W_volume_fractions_above', 'thresholds_are_descriptive_only')
    if any(endpoint['protocol']['distributions'].get(k) != definition[k] for k in keys):
        raise ValueError('endpoint distribution definitions differ')
    weak = expected_case()
    oldn, newn = copy.deepcopy(namelist(cj)), copy.deepcopy(namelist(weak))
    for key in ('amplitudes(1)', 'amplitudes(2)'):
        oldn['forced_fields'][key] = newn['forced_fields'][key]
    if oldn != newn or any(cj[k] != weak[k] for k in ('N', 'theta', 'dt', 'nstep', 'exe', 'exe_md5')):
        raise ValueError('weak and strong controls differ beyond input amplitude')
    if mf['references']['cold_N64'] != donor['references']['cold_N64']:
        raise ValueError('strong and donor fixed NPY identity differs')
    for name in list(P.G.NAMES)+['time']:
        file = name+'.dat'; h = cj['ic_md5'][file]
        if h != mf['input_snapshot']['cold_N64/ic/'+file] or h != donor['input_snapshot']['cold_N64_n110/ic/'+file]:
            raise ValueError('strong IC annotation does not match original input snapshots')
    return c


def generate(out=DEFAULT_OUT, reference_out=None, *, donor_runs, donor_manifest, donor_sha256,
             strong_runs, strong_manifest, strong_summary, endpoint_report):
    pins = protocol_definition()['contexts']
    if donor_sha256 != pins['donor_manifest'] or binary_digest() != EXE_MD5:
        raise ValueError('explicit donor pin or fixed binary differs')
    sources = source_hashes(); out = _new_tree(out); ref = _new_tree(reference_out or out.with_name(out.name+'_reference'))
    donor_runs, strong_runs = P._no_alias(donor_runs), P._no_alias(strong_runs)
    paths = dict(donor_manifest=P._no_alias(donor_manifest), strong_manifest=P._no_alias(strong_manifest),
                 strong_summary=P._no_alias(strong_summary), strong_case=safe(strong_runs/'cold_N64', 'case.json'),
                 endpoint_report=P._no_alias(endpoint_report))
    for left, right in [(out, ref)]+[(target, old) for target in (out, ref) for old in (donor_runs, strong_runs, *[p.parent for p in paths.values()])]:
        if left == right or left in right.parents or right in left.parents:
            raise ValueError('new output/reference and existing contexts must be disjoint')
    contexts = {key:_pinned_json(path, pins[key]) for key, path in paths.items()}
    donor = donor_runs/'cold_N64_n110'; old = json.loads(safe(donor, 'case.json').read_text())
    u = P.load_reference(donor, old, paths['donor_manifest'], donor_sha256)
    sc = contexts['strong_case']
    su = G.load_reference(strong_runs/'cold_N64', sc, paths['strong_manifest'], pins['strong_manifest'])
    if u.tobytes() != su.tobytes():
        raise ValueError('donor and strong IC arrays differ bytewise')
    for name in list(P.G.NAMES)+['time']:
        if safe(donor, 'ic/'+name+'.dat').read_bytes() != safe(strong_runs/'cold_N64', 'ic/'+name+'.dat').read_bytes():
            raise ValueError('donor and strong raw IC bytes differ')
    native = contexts['strong_summary']; strong = next(x for x in native['cases'] if x['case'] == 'cold_N64')
    for name in TABLES:
        if P.sha256(safe(strong_runs/'cold_N64', name)) != strong['observed_sha256'][name]:
            raise ValueError('strong raw table origin changed')
    cj = expected_case(); initial = P.inspect_state(P.G.Grid(N, N, N), u, cj)
    desc = copy.deepcopy(contexts['donor_manifest']['references']['cold_N64'])
    out.mkdir(parents=True); ref.mkdir(parents=True)
    for key, path in paths.items():
        with (ref/CONTEXT_FILES[key]).open('xb') as f:
            f.write(path.read_bytes())
    for name in TABLES:
        with (ref/('strong_'+name)).open('xb') as f:
            f.write(safe(strong_runs/'cold_N64', name).read_bytes())
    with (ref/desc['filename']).open('xb') as f:
        f.write(safe(paths['donor_manifest'].parent, desc['filename']).read_bytes())
    run = out/cj['case']; run.mkdir(); (run/'ic').mkdir()
    (run/'nproc').write_text('4\n'); (run/'exe').write_text(EXE+'\n'); (run/'calliope.in').write_text(P.C.render(namelist(cj)))
    for name in list(P.G.NAMES)+['time']:
        with (run/'ic'/(name+'.dat')).open('xb') as f:
            f.write(safe(donor, 'ic/'+name+'.dat').read_bytes())
    if P.read_state(run, cj).tobytes() != u.tobytes():
        raise ValueError('copied weak IC readback differs')
    cj.update(initial=initial, initial_cons=initial['initial_cons'],
              ic_md5={p.name:P.md5(p) for p in (run/'ic').iterdir()}, calliope_in_md5=P.md5(run/'calliope.in'),
              gates=dict(pass_=True, donor_bytes_equal=True, strong_ic_equal=True, readback_equal=True, physical=True))
    write_json(run/'case.json', cj)
    report = dict(schema=SCHEMA, pass_=True, case_count=1, case_order=case_names(), protocol=protocol_definition(),
                  protocol_sha256=protocol_hash(), native_jobs=0, scientific_verdict='not_assessed')
    write_json(out/GATEFILE, report); (out/CASEFILE).write_text(os.path.relpath(run, ROOT)+'\n')
    snapshot = {f:P.md5(safe(out, f)) for f in {CASEFILE, GATEFILE}|{cj['case']+'/'+f for f in INPUT_FILES}}
    d = dict(schema=SCHEMA, protocol=protocol_definition(), protocol_sha256=protocol_hash(), case_order=case_names(),
             binary=dict(path=EXE, md5=EXE_MD5), reference=desc, contexts=pins, sources=sources, input_snapshot=snapshot)
    manifest = ref/'manifest.json'; write_json(manifest, d); pin = P.sha256(manifest)
    verify_inputs(out, manifest, pin, fresh=True)
    return report, [run], manifest, pin


def read_manifest(path, pin):
    if not isinstance(pin, str) or re.fullmatch('[0-9a-f]{64}', pin) is None:
        raise ValueError('external SHA256 pin required')
    path = P._no_alias(path)
    if P.sha256(path) != pin:
        raise ValueError('new reference manifest hash differs')
    d = json.loads(path.read_text()); c = _contexts(path.parent)
    names = {CASEFILE, GATEFILE}|{case_names()[0]+'/'+f for f in INPUT_FILES}
    if d.get('schema') != SCHEMA or d.get('protocol') != protocol_definition() or d.get('protocol_sha256') != protocol_hash() \
            or d.get('case_order') != case_names() or d.get('contexts') != protocol_definition()['contexts'] \
            or d.get('binary') != dict(path=EXE, md5=EXE_MD5) or set(d.get('input_snapshot', {})) != names \
            or d.get('reference') != c['donor_manifest']['references']['cold_N64']:
        raise ValueError('canonical weak manifest/context/reference differs')
    if d.get('sources') != source_hashes() or binary_digest() != EXE_MD5:
        raise ValueError('weak workflow source/binary changed')
    if any(not isinstance(h, str) or re.fullmatch('[0-9a-f]{32}', h) is None for h in d['input_snapshot'].values()):
        raise ValueError('invalid input hash')
    desc = d['reference']; a, h = desc.get('array_sha256'), desc.get('file_sha256')
    if any(not isinstance(x, str) or re.fullmatch('[0-9a-f]{64}', x) is None for x in (a, h)) \
            or desc['filename'] != 'array_'+a+'.npy' or P.sha256(safe(path.parent, desc['filename'])) != h:
        raise ValueError('unsafe or changed donor NPY')
    files = {'manifest.json', desc['filename']}|set(CONTEXT_FILES.values())|{'strong_'+n for n in TABLES}
    if path.name != 'manifest.json' or {p.name for p in path.parent.iterdir()} != files:
        raise ValueError('self-contained weak reference file set differs')
    return d


def load_reference(run, cj, manifest, pin):
    run = P._no_alias(run); P._locations(run.parent, manifest); d = read_manifest(manifest, pin)
    if any(cj.get(k) != v for k, v in expected_case(run.name).items()):
        raise ValueError('canonical weak metadata differs')
    for rel in INPUT_FILES:
        if P.md5(safe(run, rel)) != d['input_snapshot'][run.name+'/'+rel]:
            raise ValueError('fixed weak input changed')
    context = _contexts(Path(manifest).parent)
    for name in list(P.G.NAMES)+['time']:
        rel = 'ic/'+name+'.dat'; h = P.md5(safe(run, rel))
        if h != context['donor_manifest']['input_snapshot']['cold_N64_n110/'+rel] \
                or h != context['strong_case']['ic_md5'][name+'.dat']:
            raise ValueError('weak IC is not byte-identical to original donor/strong')
    desc = d['reference'];u = np.load(safe(Path(manifest).parent, desc['filename']), allow_pickle=False)
    if u.shape != (7, N, N, N//2+1) or u.dtype != np.dtype('complex128') or list(u.shape) != desc['shape'] \
            or u.dtype.str != desc['dtype'] or not np.isfinite(u).all() or hashlib.sha256(u.tobytes()).hexdigest() != desc['array_sha256'] \
            or P.read_state(run, cj).tobytes() != u.tobytes():
        raise ValueError('weak NPY shape/dtype/finite/array hash or IC differs')
    return u


def verify_inputs(runs, manifest, pin, fresh=False):
    runs = P._no_alias(runs);P._locations(runs, manifest);d = read_manifest(manifest, pin)
    if sorted(p.name for p in runs.iterdir() if p.is_dir()) != case_names() or any(p.is_symlink() for p in runs.iterdir()):
        raise ValueError('dedicated weak one-case matrix differs')
    for rel, h in d['input_snapshot'].items():
        if P.md5(safe(runs, rel)) != h:
            raise ValueError('fixed batch input changed')
    if [(ROOT/p).resolve() for p in safe(runs, CASEFILE).read_text().splitlines()] != [(runs/case_names()[0]).resolve()]:
        raise ValueError('weak case list differs')
    gate = json.loads(safe(runs, GATEFILE).read_text())
    if gate != dict(schema=SCHEMA, pass_=True, case_count=1, case_order=case_names(), protocol=protocol_definition(),
                    protocol_sha256=protocol_hash(), native_jobs=0, scientific_verdict='not_assessed'):
        raise ValueError('weak generation gate differs')
    run = runs/case_names()[0];cj = json.loads(safe(run, 'case.json').read_text());u = load_reference(run, cj, manifest, pin)
    if cj.get('gates') != dict(pass_=True, donor_bytes_equal=True, strong_ic_equal=True, readback_equal=True, physical=True) \
            or safe(run, 'calliope.in').read_text() != P.C.render(namelist(cj)) \
            or safe(run, 'exe').read_text() != EXE+'\n' or safe(run, 'nproc').read_text() != '4\n':
        raise ValueError('weak canonical input/generation gate differs')
    actual = P.inspect_state(P.G.Grid(N, N, N), u, cj)
    if not P._initial_agrees(actual, cj.get('initial')) or cj['initial']['initial_cons'] != cj.get('initial_cons'):
        raise ValueError('weak initial annotations differ')
    if cj.get('calliope_in_md5') != P.md5(safe(run, 'calliope.in')) \
            or cj.get('ic_md5') != {p.name:P.md5(safe(run, 'ic/'+p.name)) for p in (run/'ic').iterdir()}:
        raise ValueError('weak input metadata hashes differ')
    if fresh and ({p.name for p in runs.iterdir()} != set(case_names())|{CASEFILE, GATEFILE} \
                  or {p.name for p in run.iterdir()} != {'case.json', 'calliope.in', 'nproc', 'exe', 'ic'}):
        raise ValueError('weak run/batch is not fresh')
    return d


def endpoint_distributions(rho, W):
    definition = protocol_definition()['endpoint_distributions']
    if rho.shape != W.shape or not rho.size or any(not np.issubdtype(a.dtype, np.number) or np.iscomplexobj(a) for a in (rho, W)) \
            or not np.isfinite(rho).all() or not np.isfinite(W).all() \
            or not (rho > 0).all() or not (W >= 1).all():
        raise ValueError('invalid density/Lorentz endpoint samples')
    result = dict(probabilities=definition['quantile_probabilities'], quantile_method='linear')
    for name, a, direction, thresholds in (
            ('rho', rho, 'below', definition['rho_volume_fractions_below']),
            ('W', W, 'above', definition['W_volume_fractions_above'])):
        flat = a.ravel();count = int(flat.size)
        counts = {str(t):int(np.count_nonzero(flat < t if direction == 'below' else flat > t)) for t in thresholds}
        result[name] = dict(quantiles=np.quantile(flat, result['probabilities'], method='linear').tolist(),
                            sample_count=count, minimum=float(flat.min()), maximum=float(flat.max()),
                            **{'volume_counts_'+direction:counts,
                               'volume_fractions_'+direction:{k:v/count for k, v in counts.items()},
                               'volume_percentages_'+direction:{k:100.*v/count for k, v in counts.items()}})
    json.dumps(result, allow_nan=False);return result


def _pair(weak, strong):
    if weak is None or strong is None:
        return dict(weak=weak, strong=strong, delta_weak_minus_strong=None, ratio_weak_over_strong=None)
    a,b=float(weak),float(strong)
    result=dict(weak=a,strong=b,delta_weak_minus_strong=a-b,ratio_weak_over_strong=a/b if b != 0 else None)
    json.dumps(result,allow_nan=False);return result


def compare_reports(weak, strong_native, strong_endpoint):
    strong = next(c for c in strong_native['cases'] if c['case']=='cold_N64')
    if not weak['pass_'] or not strong['pass_']:
        raise ValueError('completed weak/strong operational records required')
    if len(weak['windows']) != 4 or len(strong['windows']) != 4:
        raise ValueError('four weak/strong windows required')
    windows=[]
    for w,s in zip(weak['windows'],strong['windows']):
        if any(w[k]!=s[k] for k in ('name','start_step','end_step')):
            raise ValueError('weak/strong window mismatch')
        state={k:_pair(w['state'][k],s['state'][k]) for k in ('Aeff','veff','ueff','Ms','sigma_b_mean','rho_min','W_max','v_max')}
        signed={group:{k:_pair(w['signed'][group][k],s['signed'][group][k]) for k in w['signed'][group]}
                for group in ('energy','energy_over_EdB0','mass','mass_over_M0')}
        stage1={k:_pair(w['stage1'][k],s['stage1'][k]) for k in ('active_steps','steps','max_nu_ratio','max_fraction')}
        windows.append(dict(name=w['name'],state=state,signed=signed,stage1=stage1))
    old=strong_endpoint['cases']['cold_N64']['final']['distributions'];new=weak['endpoint_distributions']
    if old['probabilities']!=new['probabilities'] or old['quantile_method']!=new['quantile_method']:
        raise ValueError('weak/strong endpoint distribution definitions differ')
    endpoint={}
    for name,direction in (('rho','below'),('W','above')):
        a,b=new[name],old[name]
        if len(a['quantiles']) != len(new['probabilities']) or len(b['quantiles']) != len(new['probabilities']):
            raise ValueError('endpoint quantile lengths differ')
        record=dict(quantiles=[dict(probability=p,**_pair(x,y)) for p,x,y in zip(new['probabilities'],a['quantiles'],b['quantiles'])],
                    minimum=_pair(a['minimum'],b['minimum']),maximum=_pair(a['maximum'],b['maximum']))
        for group in ('fractions','counts','percentages'):
            key='volume_'+group+'_'+direction;fractions=b['volume_fractions_'+direction]
            old_values=fractions if group=='fractions' else {k:round(v*b['sample_count']) if group=='counts' else 100.*v for k,v in fractions.items()}
            record[key]={k:_pair(v,old_values[k]) for k,v in a[key].items()}
        endpoint[name]=record
    final={k:_pair(weak['final_state'][k],strong['final_state'][k]) for k in weak['final_state'] if k!='scope'}
    final['Aeff']=_pair(weak['final_Aeff'],strong['final_Aeff'])
    stats={k:_pair(weak['stats'][k],strong['stats'][k]) for k in ('calls','active_calls','invalid_calls','max_nu_ratio')}
    stats['reg_on']=dict(weak=weak['stats']['reg_on'],strong=strong['stats']['reg_on'])
    result=dict(available=True,windows=windows,endpoint=endpoint,final_state=final,all_stage_stats=stats,
                classification='reported_only',strong_original_decision=strong_native['pass_'],
                interpretation='paired amplitude response, not independent realizations or a scientific quality verdict')
    json.dumps(result,allow_nan=False);return result


def check_run(run, manifest, pin):
    """Operational native gates only. No short/long pair or reference evolution."""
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
                           scope='recovered final restart at 4TA; fixed IC normalizers')
        report = dict(stats=stats, windows=windows, window_difference_3_4_minus_2_3=difference,
                      monitor_extrema=dict(rho_min=float(cons[:, 17].min()), W_max=float(cons[:, 21].max()),
                                           v_max=float(cons[:, 22].max()), scope='all state rows 0..3328 inclusive'),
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
    verify_inputs(runs, manifest, pin);case=check_run(Path(runs)/case_names()[0],manifest,pin)
    comparison=dict(available=False,reason='weak operational gates did not pass')
    if case['pass_']:
        c=_contexts(Path(manifest).parent)
        try:
            comparison=compare_reports(case,c['strong_summary'],c['endpoint_report'])
        except ERRORS as err:
            comparison=dict(available=False,reason=type(err).__name__+': '+str(err)[:180])
    verify_inputs(runs,manifest,pin)
    return dict(schema=RUN_SCHEMA,pass_=case['pass_'] and comparison['available'],cases=[case],comparison=comparison,
                protocol=protocol_definition(),protocol_sha256=protocol_hash(),reference_sha256=pin,
                contexts=protocol_definition()['contexts'],scientific_verdict='not_assessed',
                interpretation='frozen strong result unchanged; paired weak/strong response reported only')


def main(argv=None):
    ap=argparse.ArgumentParser(description=__doc__.split('\n')[0]);sub=ap.add_subparsers(dest='command',required=True)
    gen=sub.add_parser('gen');gen.add_argument('--out',type=Path,default=DEFAULT_OUT);gen.add_argument('--reference-out',type=Path)
    for name in ('donor-runs','donor-manifest','strong-runs','strong-manifest','strong-summary','endpoint-report'):
        gen.add_argument('--'+name,type=Path,required=True)
    gen.add_argument('--donor-sha256',required=True)
    for command in ('verify','check','analyze'):
        parser=sub.add_parser(command);parser.add_argument('--manifest',type=Path,required=True);parser.add_argument('--sha256',required=True)
        if command=='check':parser.add_argument('run',type=Path)
        else:parser.add_argument('--runs',type=Path,default=DEFAULT_OUT)
        if command=='verify':parser.add_argument('--fresh',action='store_true')
    a=ap.parse_args(argv)
    if a.command=='gen':
        _,_,path,pin=generate(a.out,a.reference_out,donor_runs=a.donor_runs,donor_manifest=a.donor_manifest,donor_sha256=a.donor_sha256,
                              strong_runs=a.strong_runs,strong_manifest=a.strong_manifest,strong_summary=a.strong_summary,endpoint_report=a.endpoint_report)
        print(json.dumps(dict(manifest=str(path),sha256=pin)));return 0
    if a.command=='verify':
        verify_inputs(a.runs,a.manifest,a.sha256,a.fresh);print('one fixed weak control input verified');return 0
    if a.command=='check':
        if a.run.name not in case_names():raise ValueError('canonical weak case required')
        cj=json.loads(safe(a.run,'case.json').read_text());load_reference(a.run,cj,a.manifest,a.sha256);path=a.run/POSTCHECK
    else:
        verify_inputs(a.runs,a.manifest,a.sha256);path=a.runs/SUMMARY
    if path.exists() or path.is_symlink():raise ValueError('report already exists')
    result=check_run(a.run,a.manifest,a.sha256) if a.command=='check' else analyze(a.runs,a.manifest,a.sha256)
    write_json(path,result);print('weak control operational gates:',result['pass_']);return 0 if result['pass_'] else 1


if __name__=='__main__':
    raise SystemExit(main())
