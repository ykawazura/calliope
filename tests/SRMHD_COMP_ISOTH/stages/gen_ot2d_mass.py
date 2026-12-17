#!/usr/bin/env python3
"""Pinned mixed-grid OT2D mass-sensitivity inputs; TSUBAME Python only.

The coarse-grid IC is copied byte for byte from an externally pinned, completed
legacy pilot. The fine-grid IC is generated twice independently from the same
analytic primitives. Runtime verification loads frozen arrays and never
regenerates an IC or evolves a state. No solver or submission is started.
"""
import argparse
import copy
import json
import math
import os
import re
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_ot2d_2c as Q  # noqa: E402

G, O, C, K, S3, U = Q.G, Q.O, Q.C, Q.K, Q.S3, Q.U
ROOT, EPS, DEFAULT_N = Q.ROOT, 1/math.sqrt(5), 128
EXE, EXE_MD5 = Q.EXE, Q.EXE_MD5
SCHEMA = 'ot2d-mass-reference-v1'
RUN_SCHEMA = 'ot2d-mass-native-run-v1'
PROTOCOL_SCHEMA = 'ot2d-mass-sensitivity-v1'
DEFAULT_OUT = ROOT/'tests/SRMHD_COMP_ISOTH/runs/ot2d/mass_20261208'
DEFAULT_REFERENCE = DEFAULT_OUT.with_name(DEFAULT_OUT.name+'_reference')
INPUT_FILES = Q.INPUT_FILES
md5, sha256, binary_digest = Q.md5, Q.sha256, Q.binary_digest
namelist, model = Q.namelist, Q.model
step_times, scheduled_times, schedule_check = Q.step_times, Q.scheduled_times, Q.schedule_check


def _base(base_N):
    if isinstance(base_N, bool) or not isinstance(base_N, (int, np.integer)) or int(base_N) not in (16, 128):
        raise ValueError('base grid must be production N128 or explicit test-only N16')
    return int(base_N)


def _grid(N):
    if isinstance(N, bool) or not isinstance(N, (int, np.integer)) or int(N) not in (16, 32, 128, 256):
        raise ValueError('mixed grid must be 128/256 or explicit test-only 16/32')
    N = int(N)
    return N, 16 if N in (16, 32) else 128


def case_names(base_N=DEFAULT_N):
    b = _base(base_N)
    return ['sr_e1sqrt5_N%d_half' % b, 'sr_e1sqrt5_N%d_matched' % (2*b)]


def protocol_definition(base_N=DEFAULT_N):
    b = _base(base_N)
    return dict(schema=PROTOCOL_SCHEMA, base_N=b, grids=[b, 2*b], test_only=b != DEFAULT_N, eps=EPS,
                execution_order=case_names(b), nproc=4, mpi=[2, 2],
                time=dict(source='legacy base-grid pilot at epsilon 1/sqrt(5)', dt='baseline dt/2',
                          stride='2*baseline m', nstep='2*baseline nstep', target_steps={'3':'12*stride','6':'24*stride'},
                          expected_records=26, unique_records=25, clock='sequential binary64 tt+=dt,tsc+=dt',
                          tolerance_dt=Q.TOL_TIME_DT),
                reg=dict(reg_on=True, reg_C2=Q.REG_C2, cfl_reg=Q.CFL_REG, reg_stage_stats=True),
                hyper='eps*cutoff.hyper_coeff(actual Grid(N,N,2)), exponent4, all seven fields',
                initial_origins=dict(half='copied pinned baseline IC bytes',
                                     matched='two independent analytic primitive generations at actual fine grid'),
                classification='reported_only', scientific_verdict='not_assessed',
                role='separate temporal sensitivity from combined grid/hyper/RJD sensitivity; no error bound')


def protocol_hash(base_N=DEFAULT_N):
    return Q.hashlib.sha256(json.dumps(protocol_definition(base_N), sort_keys=True,
                                      separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def expected_case(N, eps=EPS):
    N, base = _grid(N)
    if isinstance(eps, bool) or eps != EPS:
        raise ValueError('mass-sensitivity epsilon is fixed to 1/sqrt(5)')
    old = Q.expected_case(base, EPS)
    g = G.Grid(N, N, 2)
    bounds = O.bounds(g)
    stride, dt = 2*old['m'], old['dt']/2
    fine = N != base
    c = dict(old)
    c.update(test='OT2D_mass_sensitivity', case=case_names(base)[int(fine)], N=N,
             base_N=base, variant='matched' if fine else 'half',
             role='grid_refinement_matched_dt' if fine else 'time_refinement',
             ic_origin='independent_analytic_generation' if fine else 'copied_pinned_baseline',
             grid=[N, N, 2], layout=O.layout_guard(N, N, 2),
             m=stride, dt=dt, nstep=2*old['nstep'], dt_parent=EPS*dt,
             output_interval=(stride+1e-4)*dt,
             expected_output_steps=[0]+[i*stride for i in range(1, 25)]+[24*stride],
             targets={'3':12*stride, '6':24*stride},
             c_h=EPS*K.hyper_coeff(g), c_h_parent=K.hyper_coeff(g),
             hyper=S3.hyper(EPS*K.hyper_coeff(g)), bounds=bounds,
             dt_adv=bounds['dt_adv'], dt_reg=bounds['dt_reg'],
             test_only=base != DEFAULT_N, protocol_sha256=protocol_hash(base))
    return c


def generation_gate_names(cj):
    return ('pass_', 'finite', 'recovery', 'readback_equal', 'mpi_layout', 'initial_cfl',
            'copied_baseline_equal' if cj['variant'] == 'half' else 'independent_generation_equal')


def target_clock_check(baseline, half):
    """Preflight the same native target-clock gate used by aggregation.

    Form each clock with sequential binary64 additions, not step*dt. This
    scalar-only check neither creates an initial field nor evolves a state.
    """
    def targets(cj):
        dt, nstep = cj['dt'], cj['nstep']
        if isinstance(dt, bool) or not isinstance(dt, (int, float)) or not math.isfinite(dt) or dt <= 0 \
                or isinstance(nstep, bool) or not isinstance(nstep, int) or nstep < 1:
            raise ValueError('invalid coupled target clock scalars')
        wanted = cj['targets']
        if set(wanted) != {'3', '6'} or any(isinstance(n, bool) or not isinstance(n, int)
                                            or not 1 <= n <= nstep for n in wanted.values()):
            raise ValueError('invalid coupled target steps')
        times, tt = {}, 0.
        for n in range(1, nstep+1):
            tt += dt
            for label, step in wanted.items():
                if n == step:
                    times[label] = tt
        return times
    old_times, half_times = targets(baseline), targets(half)
    tolerance = Q.TOL_TIME_DT*min(baseline['dt'], half['dt'])
    evidence = {}
    for label in ('3', '6'):
        difference = half_times[label]-old_times[label]
        if not math.isfinite(difference) or abs(difference) > tolerance:
            raise ValueError('coupled target clocks differ beyond tolerance at parent time '+label)
        evidence[label] = dict(baseline_step=baseline['targets'][label], half_step=half['targets'][label],
                               baseline_native_time=old_times[label], half_native_time=half_times[label],
                               native_clock_difference=difference, clock_tolerance=tolerance, pass_=True)
    return dict(pass_=True, clock='sequential binary64 tt+=dt', targets=evidence)


def file_snapshot(root):
    """Every regular file below root, including all legacy outputs; reject aliases."""
    root = Path(root)
    if root.is_symlink() or not root.is_dir():
        raise ValueError('baseline must be a plain directory')
    files = {}
    for p in sorted(root.rglob('*')):
        if p.is_symlink():
            raise ValueError('baseline contains a symlink')
        if p.is_dir():
            continue
        if not p.is_file():
            raise ValueError('baseline contains a nonregular file')
        files[p.relative_to(root).as_posix()] = dict(bytes=p.stat().st_size, md5=md5(p), sha256=sha256(p))
    if not files:
        raise ValueError('baseline snapshot is empty')
    return files


def _baseline(d):
    b = d['baseline']
    run, manifest, pin = Path(b['run']), Path(b['reference_manifest']), b['reference_sha256']
    Q._pin(pin)
    if not run.is_absolute() or not manifest.is_absolute():
        raise ValueError('baseline paths must be explicit absolute paths')
    old = Q.read_reference_manifest(manifest, pin)
    if old['N'] != d['base_N'] or b['case'] != Q.case_name(d['base_N'], EPS) or run.name != b['case']:
        raise ValueError('baseline identity differs')
    canonical = Q.expected_case(d['base_N'], EPS)
    if not Q._same(b['canonical'], canonical):
        raise ValueError('baseline canonical scalars differ')
    if not isinstance(b.get('validation'), dict) or b['validation'].get('pass_') is not True \
            or b['validation'].get('native_status', {}).get('state') != 'complete':
        raise ValueError('baseline lacks completed native-run validation')
    if file_snapshot(run) != b['file_snapshot']:
        raise ValueError('baseline full-file snapshot changed')
    for rel in INPUT_FILES:
        if md5(Q._safe(run, rel)) != old['input_snapshot'][run.name+'/'+rel]:
            raise ValueError('baseline input differs from its old pinned reference')
    for rel in ('cases_2c.txt', 'gates_2c.json'):
        if md5(Q._safe(run.parent, rel)) != old['input_snapshot'][rel]:
            raise ValueError('baseline batch input differs from its old pinned reference')
    old_desc = old['cases'][run.name]['reference']
    if sha256(Q._safe(manifest.parent, old_desc['filename'])) != old_desc['file_sha256']:
        raise ValueError('baseline old reference array file changed')
    return run, manifest, pin


def read_reference_manifest(path, pin):
    Q._pin(pin)
    path = Path(path)
    if path.is_symlink() or path.parent.is_symlink() or not path.is_file() or sha256(path) != pin:
        raise ValueError('reference manifest path/hash differs')
    d = json.loads(path.read_text())
    b = _base(d['base_N'])
    if d.get('schema') != SCHEMA or d.get('protocol') != protocol_definition(b) \
            or d.get('protocol_sha256') != protocol_hash(b) \
            or d.get('generator_source_md5') != md5(Path(__file__)) \
            or d.get('legacy_generator_source_md5') != md5(Path(Q.__file__)):
        raise ValueError('mass reference schema/protocol/source differs')
    names = case_names(b)
    snapshot = d['input_snapshot']
    wanted = {'cases_mass.txt', 'gates_mass.json'}|{n+'/'+p for n in names for p in INPUT_FILES}
    if set(d['cases']) != set(names) or set(snapshot) != wanted:
        raise ValueError('mixed case matrix/input snapshot differs')
    if any(not isinstance(h, str) or re.fullmatch('[0-9a-f]{32}', h) is None for h in snapshot.values()):
        raise ValueError('invalid input digest')
    for i, name in enumerate(names):
        entry = d['cases'][name]
        cj = expected_case(b*(i+1), EPS)
        if not Q._same(entry['canonical'], cj) or entry.get('initial', {}).get('pass_') is not True:
            raise ValueError('mixed canonical reference differs')
        desc = entry['reference']
        Q._pin(desc['file_sha256']); Q._pin(desc['array_byte_sha256'])
        if desc['filename'] != 'array_'+desc['array_byte_sha256']+'.npy' \
                or desc['shape'] != [7, cj['N'], 2, cj['N']//2+1] or desc['dtype'] != np.dtype('complex128').str:
            raise ValueError('invalid mixed reference descriptor')
    _baseline(d)
    if not Q._same(d.get('target_clock_check'),
                   target_clock_check(Q.expected_case(b, EPS), d['cases'][names[0]]['canonical'])):
        raise ValueError('coupled target-clock evidence differs')
    return d


def baseline_reference(manifest_path, pin):
    d = read_reference_manifest(manifest_path, pin)
    b = d['baseline']
    return Path(b['run']), Path(b['reference_manifest']), b['reference_sha256']


def load_reference(run, canonical, path, pin):
    d = read_reference_manifest(path, pin)
    run = Path(run)
    if run.is_symlink() or run.name not in d['cases']:
        raise ValueError('case directory differs')
    entry = d['cases'][run.name]
    if not Q._same(canonical, entry['canonical']):
        raise ValueError('case differs from pinned mixed canonical scalars')
    for rel in INPUT_FILES:
        if md5(Q._safe(run, rel)) != d['input_snapshot'][run.name+'/'+rel]:
            raise ValueError('original mass input changed')
    for rel in ('cases_mass.txt', 'gates_mass.json'):
        if md5(Q._safe(run.parent, rel)) != d['input_snapshot'][rel]:
            raise ValueError('mass batch input changed')
    cj = json.loads((run/'case.json').read_text())
    if any(not Q._same(cj.get(k), v) for k, v in canonical.items()) \
            or not Q._same(cj.get('initial'), entry['initial']):
        raise ValueError('mass metadata binding differs')
    gates = cj.get('gates', {})
    if any(gates.get(k) is not True for k in generation_gate_names(canonical)) \
            or gates.get('schedule', {}).get('pass_') is not True or gates.get('fails', []):
        raise ValueError('mass generation gate failed')
    if gates.get('copied_baseline_equal') is not (canonical['variant'] == 'half') \
            or gates.get('independent_generation_equal') is not (canonical['variant'] == 'matched'):
        raise ValueError('mass IC generation provenance differs')
    if (run/'nproc').read_text().strip() != '4' or (run/'exe').read_text().strip() != EXE:
        raise ValueError('execution metadata differs')
    if U.input_changes(U.parse_namelist((run/'calliope.in').read_text()),
                       U.parse_namelist(C.render(namelist(canonical))), set()):
        raise ValueError('mass physical namelist differs')
    desc = entry['reference']
    file = Q._safe(Path(path).parent, desc['filename'])
    if sha256(file) != desc['file_sha256']:
        raise ValueError('reference NPY hash differs')
    u = np.load(file, allow_pickle=False)
    Q._array(u, canonical, desc)
    actual = Q._ic(run, canonical)
    if actual.dtype != u.dtype or actual.shape != u.shape or actual.tobytes() != u.tobytes():
        raise ValueError('actual IC differs bytewise from fixed mixed array')
    return u, copy.deepcopy(entry['initial']), dict(mode='fixed_canonical_reference', manifest_sha256=pin,
             array_byte_sha256=desc['array_byte_sha256'], bit_equal=True,
             initial_origin=canonical['ic_origin'])


def verify_inputs(runs, path, pin, *, fresh=False, production=False):
    d = read_reference_manifest(path, pin)
    runs = Path(runs)
    if runs.is_symlink() or not runs.is_dir():
        raise ValueError('run root is not a plain directory')
    if production and d['base_N'] != DEFAULT_N:
        raise ValueError('production driver requires the N128/N256 mixed pair')
    if sorted(p.name for p in runs.iterdir() if p.is_dir()) != sorted(case_names(d['base_N'])):
        raise ValueError('mass case directory matrix differs')
    if any(p.is_symlink() for p in runs.iterdir()):
        raise ValueError('mass root contains an alias')
    for rel, digest in d['input_snapshot'].items():
        if md5(Q._safe(runs, rel)) != digest:
            raise ValueError('mass input snapshot changed')
    paths = (runs/'cases_mass.txt').read_text().splitlines()
    if [(ROOT/p).resolve() for p in paths] != [(runs/n).resolve() for n in case_names(d['base_N'])]:
        raise ValueError('mass case order/path differs')
    if binary_digest(EXE) != EXE_MD5:
        raise ValueError('mass binary is missing or changed')
    for name in case_names(d['base_N']):
        load_reference(runs/name, d['cases'][name]['canonical'], path, pin)
        if fresh and any(p.name not in {'case.json', 'calliope.in', 'nproc', 'exe', 'ic'} for p in (runs/name).iterdir()):
            raise ValueError('mass case is not fresh')
    return d


def _initial(cj, g, m, u, analytic):
    initial = O.inspect_state(g, m, u, analytic, 'quiet')
    initial.update(positive_density=initial.get('actual', {}).get('rho_min', 0) > 0,
                   initial_cfl=bool(0 < cj['dt'] <= min(cj['dt_adv'], cj['dt_reg'])),
                   dt=cj['dt'], dt_adv=cj['dt_adv'], dt_reg=cj['dt_reg'])
    if initial['finite'] and initial['recovery']:
        p = m.prim(u); mo = m.monitors(p)
        initial['initial_cons'] = [float(x) for x in m.cons_row(0., cj['dt'], mo, mo['M'])]
    if not initial['initial_cfl']:
        initial['fails'].append('mass fixed dt exceeds its initial bound')
    initial['pass_'] = not initial['fails'] and initial['positive_density']
    return initial


def setup(N, eps=EPS):
    """Generate only the fine-grid analytic state; coarse state must be copied."""
    cj = expected_case(N, eps)
    if cj['variant'] != 'matched':
        raise ValueError('coarse IC must be copied from its pinned baseline')
    g, m = model(cj)
    analytic = O.primitive_fields(g, EPS, 'quiet')
    u = np.asarray(m.state(*G.state_from_prim(g, cj['sr_theta'], *analytic)))
    return g, m, u, _initial(cj, g, m, u, analytic)


def generate(out=DEFAULT_OUT, reference_out=DEFAULT_REFERENCE, *, baseline_run, baseline_manifest,
             baseline_sha256, base_N=DEFAULT_N):
    b = _base(base_N)
    out, ref = Path(out), Path(reference_out)
    baseline_run, baseline_manifest = Path(baseline_run).absolute(), Path(baseline_manifest).absolute()
    for dest in (out, ref):
        resolved = dest.resolve()
        protected = ROOT/'tests/SRMHD_COMP_ISOTH/runs/ot2d'
        if any(resolved == protected/n or protected/n in resolved.parents
               for n in ('calib', 'calib4', 'parent_calib4', 'reg_stats_check', 'early2b',
                         'pilot2c_20261208', 'pilot2c_20261208_reference')):
            raise ValueError('an earlier OT stage tree is reserved')
        if any(p.parent == ROOT and p.name.startswith('check_ot2d') for p in (resolved,)+tuple(resolved.parents)):
            raise ValueError('an existing OT audit/reference tree is reserved')
        if dest.is_symlink() or dest.exists():
            raise ValueError('both mass output trees must be new')
        if dest.resolve() == baseline_run.parent.resolve() or baseline_run.parent.resolve() in dest.resolve().parents:
            raise ValueError('legacy baseline tree is reserved')
        if dest.resolve() == baseline_manifest.parent.resolve() or baseline_manifest.parent.resolve() in dest.resolve().parents:
            raise ValueError('legacy baseline reference tree is reserved')
    if out.resolve() == ref.resolve() or out.resolve() in ref.resolve().parents or ref.resolve() in out.resolve().parents:
        raise ValueError('reference must be outside the case tree')
    if binary_digest(EXE) != EXE_MD5:
        raise ValueError('mass binary is missing or changed')
    old = Q.read_reference_manifest(baseline_manifest, baseline_sha256)
    old_case = Q.expected_case(b, EPS)
    if old['N'] != b or baseline_run.name != old_case['case']:
        raise ValueError('baseline must be the legacy base-grid epsilon 1/sqrt(5) case')
    coupled_clocks = target_clock_check(old_case, expected_case(b, EPS))
    before = file_snapshot(baseline_run)
    # Import lazily: the shared reader can itself import this protocol module.
    import analyze_ot2d_2c_runs as reader
    validation = reader.check_run(baseline_run, reference_manifest=baseline_manifest,
                                 reference_sha256=baseline_sha256)
    if validation.get('pass_') is not True or validation.get('native_status', {}).get('state') != 'complete':
        raise ValueError('baseline is not a verified completed legacy run')
    copied, initial, _ = Q.load_reference(baseline_run, old_case, baseline_manifest, baseline_sha256)
    baseline = dict(run=str(baseline_run), reference_manifest=str(baseline_manifest),
                    reference_sha256=baseline_sha256, case=old_case['case'], canonical=old_case,
                    file_snapshot=before, validation=validation)
    c0 = expected_case(b, EPS)
    # Preserve frozen physical diagnostics and mass; explicitly adapt the clock field.
    initial = copy.deepcopy(initial)
    initial.update(dt=c0['dt'], dt_adv=c0['dt_adv'], dt_reg=c0['dt_reg'],
                   initial_cfl=bool(0 < c0['dt'] <= min(c0['dt_adv'], c0['dt_reg'])),
                   initial_origin='copied_pinned_baseline; frozen physical diagnostics, dt adapted')
    initial['initial_cons'][1] = c0['dt']
    if not initial['initial_cfl']:
        raise ValueError('copied baseline half step exceeds a bound')
    c1 = expected_case(2*b, EPS)
    g1, _, fine, fine_initial = setup(2*b, EPS)
    again = setup(2*b, EPS)[2]
    if not fine_initial['pass_'] or fine.dtype != again.dtype or fine.shape != again.shape or fine.tobytes() != again.tobytes():
        raise ValueError('fine-grid canonical generation did not pass independently')
    prepared = [(c0, G.Grid(*c0['grid']), copied, initial), (c1, g1, fine, fine_initial)]
    for cj, _, _, init in prepared:
        if not init['pass_']:
            raise ValueError('initial physical gates failed')
        schedule_check(cj)
    if file_snapshot(baseline_run) != before:
        raise ValueError('baseline changed during preparation')
    out.mkdir(parents=True); ref.mkdir(parents=True)
    entries, rows, paths = {}, [], []
    for cj, g, u, init in prepared:
        run = out/cj['case']; run.mkdir()
        (run/'calliope.in').write_text(C.render(namelist(cj)))
        (run/'nproc').write_text('4\n'); (run/'exe').write_text(EXE+'\n')
        if cj['variant'] == 'half':
            shutil.copytree(baseline_run/'ic', run/'ic')
        else:
            G.write_restart(str(run/'ic'), g, u[0], tuple(u[1:4]), tuple(u[4:7]))
        readback = Q._ic(run, cj)
        if readback.dtype != u.dtype or readback.shape != u.shape or readback.tobytes() != u.tobytes():
            raise ValueError('saved canonical IC does not roundtrip bytewise')
        schedule = schedule_check(cj)
        gates = dict(pass_=True, readback_equal=True, finite=True, recovery=True,
                     mpi_layout=True, initial_cfl=True, schedule=schedule, fails=[],
                     copied_baseline_equal=cj['variant'] == 'half',
                     independent_generation_equal=cj['variant'] == 'matched')
        metadata = dict(cj, initial=init, ic_md5=O.hashes(run/'ic'),
                        calliope_in_md5=md5(run/'calliope.in'), gates=gates)
        (run/'case.json').write_text(json.dumps(metadata, indent=1, allow_nan=False)+'\n')
        digest = Q.array_sha(u)
        file = ref/('array_'+digest+'.npy')
        with file.open('xb') as f:
            np.save(f, u, allow_pickle=False)
        entries[cj['case']] = dict(canonical=cj, initial=init,
            reference=dict(filename=file.name, shape=list(u.shape), dtype=u.dtype.str,
                           file_sha256=sha256(file), array_byte_sha256=digest))
        rows.append(dict(case=cj['case'], pass_=True, expected_steps=cj['nstep'], schedule=schedule))
        paths.append(run)
    report = dict(schema=PROTOCOL_SCHEMA, base_N=b, test_only=b != DEFAULT_N,
                  protocol=protocol_definition(b), protocol_sha256=protocol_hash(b),
                  case_count=2, pass_=True, cases=rows, target_clock_check=coupled_clocks)
    (out/'gates_mass.json').write_text(json.dumps(report, indent=1, allow_nan=False)+'\n')
    (out/'cases_mass.txt').write_text(''.join(os.path.relpath(p, ROOT)+'\n' for p in paths))
    snapshot = {rel:md5(Q._safe(out, rel)) for rel in ['cases_mass.txt', 'gates_mass.json']+
                [n+'/'+p for n in case_names(b) for p in sorted(INPUT_FILES)]}
    manifest = dict(schema=SCHEMA, base_N=b, protocol=protocol_definition(b), protocol_sha256=protocol_hash(b),
                    generator_source_md5=md5(Path(__file__)), legacy_generator_source_md5=md5(Path(Q.__file__)),
                    input_snapshot=snapshot, cases=entries, baseline=baseline, target_clock_check=coupled_clocks)
    mp = ref/'manifest.json'
    with mp.open('x') as f:
        f.write(json.dumps(manifest, indent=1, allow_nan=False)+'\n')
    pin = sha256(mp)
    verify_inputs(out, mp, pin, fresh=True)
    return report, paths, mp, pin


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='command', required=True)
    gen = sub.add_parser('generate')
    gen.add_argument('--out', type=Path, default=DEFAULT_OUT)
    gen.add_argument('--reference-out', type=Path, default=DEFAULT_REFERENCE)
    gen.add_argument('--baseline-run', type=Path, required=True)
    gen.add_argument('--baseline-manifest', type=Path, required=True)
    gen.add_argument('--baseline-sha256', required=True)
    gen.add_argument('--test-grid', type=int, choices=(16,))
    check = sub.add_parser('verify')
    check.add_argument('--runs', type=Path, required=True)
    check.add_argument('--manifest', type=Path, required=True)
    check.add_argument('--sha256', required=True)
    check.add_argument('--fresh', action='store_true')
    check.add_argument('--production', action='store_true')
    args = ap.parse_args(argv)
    if args.command == 'generate':
        _, _, path, pin = generate(args.out, args.reference_out, baseline_run=args.baseline_run,
                                   baseline_manifest=args.baseline_manifest, baseline_sha256=args.baseline_sha256,
                                   base_N=args.test_grid or DEFAULT_N)
        print(json.dumps(dict(manifest=str(path), sha256=pin)))
    else:
        d = verify_inputs(args.runs, args.manifest, args.sha256, fresh=args.fresh, production=args.production)
        print('mass inputs/reference verified:', len(d['cases']))


if __name__ == '__main__':
    main()
