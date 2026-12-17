#!/usr/bin/env python3
"""Prepare/check four fresh matched-forcing grid runs; never execute a solver.

Use immutable perf input/state/diagnostic helpers without mutating their globals.
IC and NPY bytes come only from the fixed donor. The four integer-index windows
and cross-grid changes are reported only. Initial coefficient roundoff controls
are distinct from evolved accuracy or convergence criteria. Scientific execution
is TSUBAME-only, after separate approval; this CLI never submits a job.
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

SCHEMA, RUN_SCHEMA = 'srmhd-driven-grid-input-v1', 'srmhd-driven-grid-run-v1'
GRIDS, NSTEPS = (32, 64), 3328
EXE, EXE_MD5 = P.EXE, P.EXE_MD5
DEFAULT_OUT = ROOT/'tests/SRMHD_COMP_ISOTH/runs/driven_grid_20261208'
CASEFILE, GATEFILE = 'cases_driven_grid.txt', 'gates_driven_grid.json'
POSTCHECK, SUMMARY = 'postcheck_driven_grid.json', 'summary_driven_grid.json'
INPUT_FILES = P.INPUT_FILES
ERRORS = K.ERRORS + (OverflowError, ZeroDivisionError)
RATE_COLS = list(range(2, 18))+list(range(20, 27))

_PROTOCOL_JSON = r'''
{
  "schema": "srmhd-driven-grid-plan-v1",
  "purpose": "exploratory matched-forcing grid/regularization sensitivity; not a convergence-order or accuracy verdict",
  "selection": "focus chi=.03 cold/hot after observing N32 mass loss and cold RJD activity",
  "sigma0": 10.0,
  "initial_A": 0.1,
  "chi": 0.03,
  "states": {
    "cold": 0.01,
    "hot": 1.0
  },
  "grids": [
    32,
    64
  ],
  "case_order": [
    "cold_N32",
    "hot_N32",
    "cold_N64",
    "hot_N64"
  ],
  "nstep": 3328,
  "steps_per_TA": 832,
  "t_end_TA": 4.0,
  "dt": "T_A/(13*64) for BOTH grids",
  "nproc": 4,
  "dims": [
    2,
    2
  ],
  "binary": "bin/calliope_srmhd_driven_8dae206",
  "binary_md5": "8b3e8550ea1653e6d2c5f38b57478ed4",
  "forcing": {
    "same_seed": 314159,
    "same_fields": [
      "mx",
      "my"
    ],
    "same_band_min": [
      0,
      0,
      1
    ],
    "same_band_max": [
      2,
      2,
      1
    ],
    "same_frequency": "(0,-v_A/2)",
    "same_amplitude": "chi*(h+B0**2)/T_A",
    "same_update_sequence": "2dt/3 then dt/3 each step; stage2/3 use common cached 2dt/3 sample",
    "keep_zero_projector_mode_in_rng": true,
    "keep_unused_fb_random_draws": true,
    "raw_modes": 25,
    "transverse_projectors": 24,
    "proof": "pinned source/order/controls and actual Fortran component trace prerequisite; no per-step force dump in native runs"
  },
  "donor": {
    "schema": "srmhd-driven-perf-input-v1",
    "manifest_sha256": "eb54c849506d9b34f206d65c35e8ea55636d686d8d22c48f0265cc1a2c89a026",
    "source_case_template": "{state}_N{N}_n110",
    "initial_state": "copy pinned raw IC and four NPY arrays; no regeneration or reference evolution",
    "reference_origin_manifest": "copy original donor manifest bytes to donor_manifest.json"
  },
  "initial_comparison": {
    "low_mode_max_abs_scaled": "common post-mask Fourier coefficients / (A*B0)",
    "extra_fine_modes_max_abs_scaled": "outside common coarse retained set / (A*B0)",
    "roundoff_allowance": 1e-12,
    "interpretation": "initial-condition control only; not evolved accuracy threshold"
  },
  "RJD": {
    "on": true,
    "C2": 0.5,
    "cfl_reg": 2,
    "all_stage_stats": true,
    "active_may_zero": true
  },
  "hyper": "same existing all-field exponent4 cutoff rule at each N; lambda_N(k)=|k|**8/kc(N)**7; kc32=10,kc64=21",
  "output": "every-step cons27/budget27/cfl7/reg6; final restart only; no periodic out3d",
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
  "state_average": "trapezoid with both endpoints; fixed integer indices",
  "rate_integral": "RK-weighted rows start:end times dt; 23 rates excluding endpoint E columns19/20",
  "Aeff": "sqrt(time-average(2*EdB/(V*B0**2))) with fixed initial B0",
  "veff": "sqrt(time-average(int v**2/V))",
  "ueff": "sqrt(time-average(int W**2*v**2/V))",
  "Ms": "veff/sqrt(theta/h), h=1+4theta",
  "sigma_b": "time average of instantaneous int b2/(h int rho)",
  "energy": "signed heat/work/direct/RJD/hyper/pure_alias/time; fixed IC EdB0 normalization; E includes rest mass",
  "mass": "N_without_RJD, direct_RJD, hyper, time_residual; N already includes RJD; fixed IC M0 normalization",
  "comparison": "N64-N32 and ratio of signed/positive reported observables at matching windows/end; no scientific gate from magnitudes",
  "old_N32_context": "different dt gives a different finite-dt stochastic path/law; do not label old-vs-new as pure time error",
  "independent_realizations": false,
  "stationarity_assessed": false,
  "spatial_accuracy_or_order_assessed": false,
  "periodic_fields_assessed": false,
  "scientific_verdict": "not_assessed",
  "stopping": "native physical/nonfinite/CFL failure, incomplete or postcheck failure stops later cases; preserve partial; no new amplitude or density cutoff",
  "resume": false,
  "native_job_proposal": {
    "count": 1,
    "resource": "cpu_4",
    "par": 4,
    "h_rt_s": 3600,
    "budget_minutes": 57,
    "points_upper": 0.012,
    "allocated_core_h_upper": 4.0,
    "retry": false,
    "approved": false
  },
  "native_forcing_trace": "actual unchanged force_common/SR force with serial grid ownership stubs, N32/N64, two states,3328steps, debug+fast; raw a/b traces bit-equal within each matched pair; no MPI/FFT/solver integration"
}
'''
PROTOCOL = json.loads(_PROTOCOL_JSON)


def protocol_definition():
    """A fresh canonical dict; public mutable annotations cannot change policy."""
    wanted = json.loads(_PROTOCOL_JSON)
    if PROTOCOL != wanted:
        raise ValueError('module canonical protocol was modified')
    return wanted


def protocol_hash():
    return hashlib.sha256(json.dumps(protocol_definition(), sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def case_names():
    return protocol_definition()['case_order']


def expected_case(name):
    if name not in case_names():
        raise ValueError('unknown dedicated grid case')
    state, number = name.split('_N'); n = int(number)
    cj = copy.deepcopy(P.expected_case(state+'_N'+number+'_n110'))
    dt = P.expected_case(state+'_N64_n110')['dt']
    cj.update(schema=SCHEMA, test='driven_grid', case=name, nstep=NSTEPS, dt=dt,
              t_end=NSTEPS*dt, volume=(2*math.pi)**3, protocol_sha256=protocol_hash(),
              donor_case=state+'_N'+number+'_n110',
              donor_manifest_sha256=protocol_definition()['donor']['manifest_sha256'],
              interpretation='matched-forcing grid/regularization sensitivity; no accuracy/order verdict')
    cj['bounds'].update(dt_over_adv=dt/cj['dt_adv'], dt_over_reg=dt/cj['dt_reg'])
    # Exact Fortran traversal: ky outermost, then kz, then kx. Retain the
    # kperp=0 mode: it consumes the same RNG draws before projection to zero.
    full = list(range(n//2+1))+list(range(-n//2+1, 0))
    modes = [[x, y, z] for y in range(n//2+1) for z in full for x in full
             if abs(x) <= 2 and y <= 2 and abs(z) == 1 and (y > 0 or z > 0)
             and 2*abs(x) < n and 2*y < n and 2*abs(z) < n]
    if len(modes) != 25:
        raise ValueError('canonical forcing mode count differs')
    cj['forcing'].update(ordered_modes=modes, update_sequence=protocol_definition()['forcing']['same_update_sequence'],
                         keep_zero_projector_mode_in_rng=True, keep_unused_fb_random_draws=True)
    return cj


def namelist(cj):
    return P.namelist(cj)


def binary_digest():
    p = P._no_alias(ROOT/EXE)
    return P.md5(p) if p.is_file() and os.access(p, os.X_OK) else None


def safe(root, rel):
    return P.safe(root, rel)


def source_hashes():
    hashes = P._sources()
    base = HERE.parents[2]
    paths = [Path(__file__), HERE/'job-driven-grid.sh',
             base/'tests/SRMHD_COMP_ISOTH/unit/forcing_grid_driver.F90',
             base/'tests/SRMHD_COMP_ISOTH/unit/test_forcing_grid_fortran.py',
             base/'src/force_common.F90', base/'src/model/SRMHD_COMP_ISOTH/force.F90',
             base/'src/model/SRMHD_COMP_ISOTH/advance.F90']
    for path in paths:
        hashes[path.relative_to(base).as_posix()] = P.md5(P._no_alias(path))
    return hashes


def _new_tree(path):
    p = P._no_alias(path)
    if P._no_alias(ROOT) not in p.parents:
        raise ValueError('new output must remain inside the current workspace')
    if p.exists():
        raise ValueError('output tree must be new')
    protected = [ROOT/n for n in ('src', 'bin', 'tasks', 'tests/MHD_COMP_ISOTH',
                                 'tests/SRMHD_COMP_ISOTH/stages', 'tests/SRMHD_COMP_ISOTH/ref',
                                 'tests/SRMHD_COMP_ISOTH/unit')]
    for base in (ROOT/'tests/SRMHD_COMP_ISOTH/runs', ROOT/'runs'):
        if base.exists():
            protected += [base]+list(base.iterdir())
    protected += [d for d in ROOT.glob('check_*') if d.is_dir()]
    # New children of runs are allowed, existing run subtrees are protected.
    if any(p == d.resolve() or (d not in (ROOT/'tests/SRMHD_COMP_ISOTH/runs', ROOT/'runs')
                               and d.resolve() in p.parents) for d in protected):
        raise ValueError('old data/source/audit path is protected')
    return p


def write_json(path, value):
    path = P._no_alias(path)
    payload = json.dumps(value, indent=2, allow_nan=False)+'\n'
    if path.exists() or not path.parent.is_dir():
        raise ValueError('output requires an existing parent and a new file')
    with path.open('x') as f:
        f.write(payload)


def read_donor_manifest(path):
    """Verify the exact original manifest, also when copied under a new name."""
    path = P._no_alias(path)
    if P.sha256(path) != protocol_definition()['donor']['manifest_sha256']:
        raise ValueError('donor manifest does not match the fixed original pin')
    d = json.loads(path.read_text())
    if d.get('schema') != P.SCHEMA or d.get('case_order') != P.case_names() \
            or d.get('binary') != dict(path=EXE, md5=EXE_MD5) or d.get('sources') != P._sources():
        raise ValueError('original donor schema/source/binary differs')
    return d


def compare_initials(u32, u64, cj32, cj64):
    """Post-native-filter initial coefficients only; no evolved accuracy gate.

    Compare the common coarse 2/3 cube by integer indices. Fine coefficients
    outside that cube must contain only roundoff. All seven fields use the
    frozen A*B0 control scale, as fixed before this experiment.
    """
    if (cj32['N'], cj64['N']) != (32, 64) or any(cj32[k] != cj64[k] for k in ('theta', 'A', 'B0', 'dt', 'forcing')):
        raise ValueError('initial pair physical/forcing controls differ')
    fields = []
    for u, cj in ((u32, cj32), (u64, cj64)):
        n = cj['N']
        if u.shape != (7, n, n, n//2+1) or u.dtype != np.dtype('complex128') or not np.isfinite(u).all():
            raise ValueError('initial comparison shape/dtype/finite gate failed')
        g = P.G.Grid(n, n, n); fields.append((g, P.S3.Map(g, cj['theta']).filter_state(u)))
    normalizer = cj32['A']*cj32['B0']
    if not math.isfinite(normalizer) or normalizer <= 0:
        raise ValueError('invalid initial coefficient scale')
    blocks = []
    for g, u in fields:
        ix = [i for i, k in enumerate(g.ikx) if 3*abs(int(k)) < 32]
        iz = [i for i, k in enumerate(g.ikz) if 3*abs(int(k)) < 32]
        iy = [i for i, k in enumerate(g.iky) if 3*int(k) < 32]
        # Full FFT ordering differs by N; align actual signed integer modes.
        ix.sort(key=lambda i:int(g.ikx[i])); iz.sort(key=lambda i:int(g.ikz[i]))
        blocks.append(u[:, ix][:, :, iz][:, :, :, iy])
    low = float(np.max(np.abs(blocks[1]-blocks[0])))/normalizer
    g, fine = fields[1]
    common = (3*np.abs(g.ikx[:, None, None]) < 32) & (3*np.abs(g.ikz[None, :, None]) < 32) & (3*g.iky[None, None, :] < 32)
    extra = float(np.max(np.abs(fine[:, ~common])))/normalizer
    if not math.isfinite(low) or not math.isfinite(extra) or max(low, extra) > 1e-12:
        raise ValueError('cross-grid initial coefficient roundoff control failed')
    return dict(pass_=True, low_mode_max_abs_scaled=low, extra_fine_modes_max_abs_scaled=extra,
                normalizer=normalizer, roundoff_allowance=1e-12,
                interpretation='post-mask initial-condition control only; no evolved accuracy threshold')


def generate(out=DEFAULT_OUT, reference_out=None, *, donor_runs, donor_manifest, donor_sha256):
    """Copy pinned donor IC/NPY bytes; never regenerate an A6 initial state."""
    protocol_definition()
    if donor_sha256 != protocol_definition()['donor']['manifest_sha256']:
        raise ValueError('explicit donor SHA differs from canonical original')
    if binary_digest() != EXE_MD5:
        raise ValueError('fixed executable hash/permission differs')
    sources = source_hashes(); out = _new_tree(out)
    ref = _new_tree(reference_out or out.with_name(out.name+'_reference'))
    donor_runs, original = P._no_alias(donor_runs), P._no_alias(donor_manifest)
    for left, right in ((out, ref), (out, donor_runs), (out, original.parent), (ref, donor_runs), (ref, original.parent)):
        if left == right or left in right.parents or right in left.parents:
            raise ValueError('new roots and donor roots must be disjoint')
    d = read_donor_manifest(original)
    prepared, initials, refs = {}, {}, {}
    for name in case_names():
        cj = expected_case(name); donor = donor_runs/cj['donor_case']
        old = json.loads(P.safe(donor, 'case.json').read_text())
        u = P.load_reference(donor, old, original, donor_sha256)
        if cj['forcing'] != expected_case(cj['state']+'_N'+str(64 if cj['N'] == 32 else 32))['forcing']:
            raise ValueError('cross-grid forcing controls differ')
        info = P.inspect_state(P.G.Grid(cj['N'], cj['N'], cj['N']), u, cj)
        prepared[name] = u; initials[name] = info
        refs[cj['state']+'_N'+str(cj['N'])] = copy.deepcopy(d['references'][cj['state']+'_N'+str(cj['N'])])
    comparisons = {state:compare_initials(prepared[state+'_N32'], prepared[state+'_N64'],
                                        expected_case(state+'_N32'), expected_case(state+'_N64')) for state in ('cold', 'hot')}
    out.mkdir(parents=True); ref.mkdir(parents=True)
    (ref/'donor_manifest.json').write_bytes(original.read_bytes())
    for desc in refs.values():
        with (ref/desc['filename']).open('xb') as f:
            f.write(P.safe(original.parent, desc['filename']).read_bytes())
    paths = []
    for name in case_names():
        cj = expected_case(name); run = out/name; donor = donor_runs/cj['donor_case']
        run.mkdir(); (run/'nproc').write_text('4\n'); (run/'exe').write_text(EXE+'\n')
        (run/'calliope.in').write_text(P.C.render(namelist(cj))); (run/'ic').mkdir()
        for f in list(P.G.NAMES)+['time']:
            with (run/'ic'/(f+'.dat')).open('xb') as target:
                target.write(P.safe(donor, 'ic/'+f+'.dat').read_bytes())
        if P.read_state(run, cj).tobytes() != prepared[name].tobytes():
            raise ValueError('copied native IC differs from fixed donor')
        initial = initials[name]
        cj.update(initial=initial, initial_cons=initial['initial_cons'],
                  ic_md5={p.name:P.md5(p) for p in (run/'ic').iterdir()}, calliope_in_md5=P.md5(run/'calliope.in'),
                  gates=dict(pass_=True, donor_bytes_equal=True, readback_equal=True, physical=True))
        write_json(run/'case.json', cj); paths.append(run)
    report = dict(schema=SCHEMA, pass_=True, case_count=4, case_order=case_names(),
                  protocol=protocol_definition(), protocol_sha256=protocol_hash(), initial_comparison=comparisons,
                  native_jobs=0, native_forcing_trace='external unit-test prerequisite; no per-step native force dump',
                  scientific_verdict='not_assessed')
    write_json(out/GATEFILE, report); (out/CASEFILE).write_text(''.join(os.path.relpath(p, ROOT)+'\n' for p in paths))
    snapshot = {rel:P.md5(safe(out, rel)) for rel in {CASEFILE, GATEFILE}|{n+'/'+f for n in case_names() for f in INPUT_FILES}}
    data = dict(schema=SCHEMA, protocol=protocol_definition(), protocol_sha256=protocol_hash(), case_order=case_names(),
                binary=dict(path=EXE, md5=EXE_MD5), references=refs, input_snapshot=snapshot, sources=sources,
                donor_manifest_sha256=donor_sha256, donor_manifest_file='donor_manifest.json')
    manifest = ref/'manifest.json'; write_json(manifest, data); pin = P.sha256(manifest)
    verify_inputs(out, manifest, pin, fresh=True)
    return report, paths, manifest, pin


def read_manifest(path, pin):
    if not isinstance(pin, str) or re.fullmatch(r'[0-9a-f]{64}', pin) is None:
        raise ValueError('external SHA256 pin required')
    path = P._no_alias(path)
    if not path.is_file() or P.sha256(path) != pin:
        raise ValueError('manifest hash/path differs')
    d = json.loads(path.read_text()); wanted = {CASEFILE, GATEFILE}|{n+'/'+f for n in case_names() for f in INPUT_FILES}
    donor = read_donor_manifest(safe(path.parent, 'donor_manifest.json'))
    if d.get('schema') != SCHEMA or d.get('protocol') != protocol_definition() or d.get('protocol_sha256') != protocol_hash() \
            or d.get('case_order') != case_names() or d.get('binary') != dict(path=EXE, md5=EXE_MD5) \
            or set(d.get('input_snapshot', {})) != wanted or d.get('references') != donor['references'] \
            or d.get('donor_manifest_sha256') != protocol_definition()['donor']['manifest_sha256'] \
            or d.get('donor_manifest_file') != 'donor_manifest.json':
        raise ValueError('canonical manifest/protocol/donor references differ')
    if d.get('sources') != source_hashes() or binary_digest() != EXE_MD5:
        raise ValueError('source or binary hash changed')
    if any(not isinstance(h, str) or re.fullmatch(r'[0-9a-f]{32}', h) is None for h in d['input_snapshot'].values()):
        raise ValueError('invalid input hash')
    files = {'manifest.json', 'donor_manifest.json'}
    for desc in d['references'].values():
        a, f = desc.get('array_sha256'), desc.get('file_sha256')
        if any(not isinstance(h, str) or re.fullmatch(r'[0-9a-f]{64}', h) is None for h in (a, f)) \
                or desc.get('filename') != 'array_'+a+'.npy':
            raise ValueError('unsafe fixed NPY descriptor')
        if P.sha256(safe(path.parent, desc['filename'])) != f:
            raise ValueError('fixed donor NPY file hash changed')
        files.add(desc['filename'])
    if path.name != 'manifest.json' or {p.name for p in path.parent.iterdir()} != files:
        raise ValueError('self-contained external reference file set differs')
    return d


def load_reference(run, cj, manifest, pin):
    run = P._no_alias(run); P._locations(run.parent, manifest)
    d = read_manifest(manifest, pin); wanted = expected_case(run.name)
    if any(cj.get(k) != v for k, v in wanted.items()):
        raise ValueError('canonical grid metadata differs')
    for rel in INPUT_FILES:
        if P.md5(safe(run, rel)) != d['input_snapshot'][run.name+'/'+rel]:
            raise ValueError('fixed case input changed')
    desc = d['references'][wanted['state']+'_N'+str(wanted['N'])]
    N = wanted['N']
    donor = read_donor_manifest(safe(Path(manifest).parent, 'donor_manifest.json'))
    for f in list(P.G.NAMES)+['time']:
        rel = 'ic/'+f+'.dat'
        if P.md5(safe(run, rel)) != donor['input_snapshot'][wanted['donor_case']+'/'+rel]:
            raise ValueError('new IC is not byte-identical to original donor')
    u = np.load(safe(Path(manifest).parent, desc['filename']), allow_pickle=False)
    if u.shape != (7, N, N, N//2+1) or list(u.shape) != desc['shape'] or u.dtype != np.dtype('complex128') \
            or u.dtype.str != desc['dtype'] or not np.isfinite(u).all() \
            or hashlib.sha256(u.tobytes()).hexdigest() != desc['array_sha256']:
        raise ValueError('NPY shape/dtype/array hash/finite gate failed')
    if P.read_state(run, cj).tobytes() != u.tobytes():
        raise ValueError('actual IC differs bytewise from fixed NPY')
    return u


def verify_inputs(runs, manifest, pin, fresh=False):
    runs = P._no_alias(runs); P._locations(runs, manifest)
    d = read_manifest(manifest, pin)
    if not runs.is_dir() or sorted(p.name for p in runs.iterdir() if p.is_dir()) != sorted(case_names()) \
            or any(p.is_symlink() for p in runs.iterdir()):
        raise ValueError('dedicated four-case matrix differs or is aliased')
    for rel, h in d['input_snapshot'].items():
        if P.md5(safe(runs, rel)) != h:
            raise ValueError('pinned batch input changed')
    if [(ROOT/p).resolve() for p in safe(runs, CASEFILE).read_text().splitlines()] != [(runs/n).resolve() for n in case_names()]:
        raise ValueError('case list order/paths differ')
    gate = json.loads(safe(runs, GATEFILE).read_text())
    if gate.get('pass_') is not True or gate.get('protocol') != protocol_definition() or gate.get('protocol_sha256') != protocol_hash():
        raise ValueError('generation protocol gates differ')
    initial_states = {}
    for name in case_names():
        run = runs/name; cj = json.loads(safe(run, 'case.json').read_text()); u = load_reference(run, cj, manifest, pin)
        if cj.get('gates') != dict(pass_=True, donor_bytes_equal=True, readback_equal=True, physical=True) \
                or safe(run, 'calliope.in').read_text() != P.C.render(namelist(cj)) \
                or safe(run, 'nproc').read_text() != '4\n' or safe(run, 'exe').read_text() != EXE+'\n':
            raise ValueError('canonical input/generation gates differ')
        actual = P.inspect_state(P.G.Grid(cj['N'], cj['N'], cj['N']), u, cj)
        if not P._initial_agrees(actual, cj.get('initial')) or cj['initial']['initial_cons'] != cj.get('initial_cons'):
            raise ValueError('recovered initial annotations differ')
        if cj.get('calliope_in_md5') != P.md5(safe(run, 'calliope.in')) \
                or cj.get('ic_md5') != {p.name:P.md5(safe(run, 'ic/'+p.name)) for p in (run/'ic').iterdir()}:
            raise ValueError('input metadata hashes differ')
        if fresh and any(p.name not in {'case.json', 'calliope.in', 'nproc', 'exe', 'ic'} for p in run.iterdir()):
            raise ValueError('case is not fresh')
        initial_states[name] = u
    frozen = gate.get('initial_comparison')
    if not isinstance(frozen, dict) or set(frozen) != {'cold', 'hot'}:
        raise ValueError('frozen initial-comparison annotations differ')
    for state in ('cold', 'hot'):
        actual = compare_initials(initial_states[state+'_N32'], initial_states[state+'_N64'],
                                  expected_case(state+'_N32'), expected_case(state+'_N64'))
        annotation = frozen[state]
        if not isinstance(annotation, dict) or set(annotation) != set(actual):
            raise ValueError('frozen initial-comparison keys differ')
        for key, value in actual.items():
            if key in ('low_mode_max_abs_scaled', 'extra_fine_modes_max_abs_scaled', 'normalizer'):
                old = annotation[key]
                if not isinstance(old, (int, float)) or isinstance(old, bool) or not math.isfinite(old) \
                        or not math.isclose(value, old, rel_tol=1e-12, abs_tol=1e-14):
                    raise ValueError('frozen initial-comparison numeric annotation differs')
            elif type(annotation[key]) is not type(value) or annotation[key] != value:
                raise ValueError('frozen initial-comparison control annotation differs')
    if fresh and {p.name for p in runs.iterdir()} != set(case_names())|{CASEFILE, GATEFILE}:
        raise ValueError('batch root is not fresh')
    return d


def _trapezoid_average(a):
    return (np.sum(a[1:-1], axis=0)+.5*a[0]+.5*a[-1])/(len(a)-1)


def window_report(cons, budget, reg, cj):
    """Four fixed windows: state endpoints trapezoidal, RK rates row-integrated.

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
            square = dict(Aeff=float(_trapezoid_average(2*c[:, 12]/(volume*B0**2))),
                          veff=float(_trapezoid_average(c[:, 15]/volume)),
                          ueff=float(_trapezoid_average(c[:, 16]/volume)))
            state = {key:math.sqrt(value) if value >= 0 else None for key, value in square.items()}
            state.update(mean_squares=square, a2=cj['theta']/h,
                         Ms=state['veff']/math.sqrt(cj['theta']/h) if state['veff'] is not None else None,
                         sigma_b_mean=float(_trapezoid_average(c[:, 14]/(h*c[:, 13]))),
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
        json.dumps(report, allow_nan=False); result.update(report, pass_=True)
    except ERRORS as err:
        result['notes'].append(type(err).__name__+': '+str(err)[:180])
    return result


def _number_pair(a, b):
    if a is None or b is None:
        return dict(N32=a, N64=b, delta_N64_minus_N32=None, ratio_N64_over_N32=None)
    a, b = float(a), float(b)
    result = dict(N32=a, N64=b, delta_N64_minus_N32=b-a, ratio_N64_over_N32=b/a if a != 0 else None)
    json.dumps(result, allow_nan=False)
    return result


def _grid_pair(coarse, fine):
    """Report signed changes/ratios only; magnitude never determines pass_."""
    rows = []
    for a, b in zip(coarse['windows'], fine['windows']):
        if (a['name'], a['start_step'], a['end_step']) != (b['name'], b['start_step'], b['end_step']):
            raise ValueError('cross-grid observation window mismatch')
        state = {key:_number_pair(a['state'][key], b['state'][key])
                 for key in ('Aeff', 'veff', 'ueff', 'Ms', 'sigma_b_mean', 'rho_min', 'W_max', 'v_max')}
        signed = {group:{key:_number_pair(a['signed'][group][key], b['signed'][group][key]) for key in a['signed'][group]}
                  for group in ('energy', 'energy_over_EdB0', 'mass', 'mass_over_M0')}
        rows.append(dict(name=a['name'], start_step=a['start_step'], end_step=a['end_step'], state=state, signed=signed))
    final = {key:_number_pair(coarse['final_state'][key], fine['final_state'][key])
             for key in coarse['final_state'] if key != 'scope'}
    final['Aeff'] = _number_pair(coarse['final_Aeff'], fine['final_Aeff'])
    return dict(available=True, windows=rows, final_state=final, classification='reported_only',
                interpretation='same fine dt/forcing controls; grid and regularization both vary; no accuracy/order criterion')


def analyze(runs, manifest, pin):
    verify_inputs(runs, manifest, pin)
    cases = [check_run(Path(runs)/n, manifest, pin) for n in case_names()]
    by_name = {c['case']:c for c in cases}; comparisons = {}
    for state in ('cold', 'hot'):
        a, b = by_name[state+'_N32'], by_name[state+'_N64']
        if a['pass_'] and b['pass_']:
            try:
                comparisons[state] = _grid_pair(a, b)
            except ERRORS as err:
                comparisons[state] = dict(available=False, reason=str(err)[:180])
        else:
            comparisons[state] = dict(available=False, reason='both grid runs must pass operational gates')
    verify_inputs(runs, manifest, pin)
    return dict(schema=RUN_SCHEMA, pass_=all(c['pass_'] for c in cases) and all(c['available'] for c in comparisons.values()),
                cases=cases, grid_comparisons=comparisons,
                protocol=protocol_definition(), protocol_sha256=protocol_hash(), reference_sha256=pin,
                interpretation='paired grid/regularization sensitivity only; no independent realization or stationarity claim',
                scientific_verdict='not_assessed')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); sub = ap.add_subparsers(dest='command', required=True)
    gen = sub.add_parser('gen'); gen.add_argument('--out', type=Path, default=DEFAULT_OUT); gen.add_argument('--reference-out', type=Path)
    gen.add_argument('--donor-runs', type=Path, required=True)
    gen.add_argument('--donor-manifest', type=Path, required=True)
    gen.add_argument('--donor-sha256', required=True)
    for command in ('verify', 'check', 'analyze'):
        p = sub.add_parser(command); p.add_argument('--manifest', type=Path, required=True); p.add_argument('--sha256', required=True)
        if command == 'check': p.add_argument('run', type=Path)
        else: p.add_argument('--runs', type=Path, default=DEFAULT_OUT)
        if command == 'verify': p.add_argument('--fresh', action='store_true')
    a = ap.parse_args(argv)
    if a.command == 'gen':
        _, _, manifest, pin = generate(a.out, a.reference_out, donor_runs=a.donor_runs, donor_manifest=a.donor_manifest, donor_sha256=a.donor_sha256)
        print(json.dumps(dict(manifest=str(manifest), sha256=pin))); return 0
    if a.command == 'verify':
        verify_inputs(a.runs, a.manifest, a.sha256, a.fresh); print('four fixed grid inputs verified'); return 0
    if a.command == 'check':
        if a.run.name not in case_names():
            raise ValueError('canonical dedicated case required')
        cj = json.loads(safe(a.run, 'case.json').read_text()); load_reference(a.run, cj, a.manifest, a.sha256)
        path = a.run/POSTCHECK
    else:
        verify_inputs(a.runs, a.manifest, a.sha256); path = a.runs/SUMMARY
    if path.exists() or path.is_symlink():
        raise ValueError('report already exists')
    result = check_run(a.run, a.manifest, a.sha256) if a.command == 'check' else analyze(a.runs, a.manifest, a.sha256)
    write_json(path, result); print('grid operational gates:', result['pass_'])
    return 0 if result['pass_'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
