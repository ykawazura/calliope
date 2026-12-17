#!/usr/bin/env python3
"""Report the matched early OT2D family; no epsilon-scaling acceptance test.

Run on TSUBAME with the dedicated isolated Python and one BLAS thread.
The sixteen native runs must pass the independent input/state/run gates
before any ratio is computed. Output creation is exclusive: old results
are never overwritten. No solver, submission, or NumPy time evolution is
started. A successful exit establishes comparison conditions only.
An optional externally SHA-pinned reference selects a separate schema and
new reference-named outputs. Resume provenance labels the preserved prefix
post-hoc and the newly executed suffix prospective; it never reruns a case
or applies a remaining-case freshness check after completion.
"""
import argparse
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_ot2d_2b as Q  # noqa: E402
import analyze_ot2d_2b_runs as R  # noqa: E402
import ot2d_compare as C  # noqa: E402
import stop_v2 as V  # noqa: E402

LOCATIONS = ('initial', 'final')
SCHEMA = 'ot2d-2b-reported-v1'
REFERENCE_SCHEMA = 'ot2d-2b-reported-reference-v1'
REFERENCE_MODE = 'frozen-canonical-reference-v1'
LEGACY_SUMMARY = 'summary_2b.json'
LEGACY_FIELDS = 'comparison_fields_2b.npz'
REFERENCE_SUMMARY = 'summary_2b_reference.json'
REFERENCE_FIELDS = 'comparison_fields_2b_reference.npz'


def _read_reference_manifest(path, sha256):
    import ot2d_2b_reference as reference
    return reference.read_reference_manifest(path, sha256)


def _read_resume_manifest(path, sha256):
    import prepare_ot2d_2b_resume as resume
    return resume.read_resume_manifest(path, sha256)


def _verify_completed_snapshot(runs, record):
    import prepare_ot2d_2b_resume as resume
    return resume.verify_completed_snapshot(runs, record)


def _job_id(value, label):
    if isinstance(value, bool) or not isinstance(value, (int, str)) \
            or re.fullmatch(r'[1-9][0-9]*', str(value)) is None:
        raise ValueError(label+' must be a positive integer job ID')
    return int(value)


def _options(reference_manifest, reference_sha256, resume_manifest, resume_sha256, native_job):
    """Validate the complete option groups before manifest I/O or recovery."""
    fixed = R.reference_mode(reference_manifest, reference_sha256)
    resumed = any(v is not None for v in (resume_manifest, resume_sha256, native_job))
    if resumed:
        if not fixed or any(v is None for v in (resume_manifest, resume_sha256, native_job)):
            raise ValueError('resume manifest, SHA256 and native job require each other and reference arguments')
        if not isinstance(resume_sha256, str) or re.fullmatch(r'[0-9a-f]{64}', resume_sha256) is None:
            raise ValueError('resume SHA256 must be 64 lowercase hexadecimal characters')
        _job_id(native_job, 'native_job')
    return fixed, resumed


def _pinned_sources(reference_manifest, reference_sha256, resume_manifest, resume_sha256, native_job, *, runs):
    fixed, resumed = _options(reference_manifest, reference_sha256, resume_manifest, resume_sha256, native_job)
    reference, resume = None, None
    if fixed:
        data = _read_reference_manifest(reference_manifest, reference_sha256)
        if not isinstance(data, dict) or data.get('schema') != 'ot2d-2b-canonical-reference-v1':
            raise ValueError('reference reader did not return the canonical reference manifest')
        reference = dict(mode=REFERENCE_MODE, manifest=str(Path(reference_manifest).resolve()),
                         manifest_sha256=reference_sha256, schema=data['schema'])
    if resumed:
        # This is a historical provenance read, not verify_resume: remaining
        # cases now have outputs, so a pre-submission freshness gate is wrong.
        data = _read_resume_manifest(resume_manifest, resume_sha256)
        if not isinstance(data, dict) or data.get('reference_manifest_sha256') != reference_sha256:
            raise ValueError('resume manifest is bound to a different reference SHA256')
        source_job = _job_id(data.get('source_job'), 'resume source_job')
        job = _job_id(native_job, 'native_job')
        if source_job == job:
            raise ValueError('resumed execution must have a different native job ID from the completed prefix')
        if _verify_completed_snapshot(Path(runs), data) is not True:
            raise ValueError('completed prefix snapshot was not verified')
        resume = dict(manifest=str(Path(resume_manifest).resolve()), manifest_sha256=resume_sha256,
                      reference_manifest_sha256=reference_sha256, source_job=source_job, native_job=job,
                      completed=data.get('completed'), remaining=data.get('remaining'), cases=data.get('cases'))
    return fixed, reference, resume


def _bind_resume(resume, names):
    if resume is None:
        return
    completed, remaining, cases = (resume[k] for k in ('completed', 'remaining', 'cases'))
    if not all(isinstance(rows, list) and all(isinstance(c, str) for c in rows)
               for rows in (completed, remaining, cases)):
        raise ValueError('resume cases and prefix/suffix must be canonical case-name lists')
    if cases != names or not completed or not remaining or completed+remaining != names:
        raise ValueError('resume completed/remaining cases do not partition the canonical order')


def _source_labels(run, resume):
    if resume is None:
        return
    if run.get('case') not in resume['cases']:
        return
    completed = run['case'] in resume['completed']
    run.update(source_job=resume['source_job'] if completed else resume['native_job'],
               source_verification='posthoc_fixed_reference_recheck' if completed
               else 'prospective_fixed_reference_execution',
               source_provenance=dict(resume_manifest_sha256=resume['manifest_sha256'],
                                      reference_manifest_sha256=resume['reference_manifest_sha256'],
                                      job_identity='pinned resume source job or caller-supplied resumed native job'))


def matrix_specs(grids=Q.GRIDS):
    grids = tuple(sorted(grids))
    if len(grids) != 2 or len(set(grids)) != 2:
        raise ValueError('exactly two different grids are required')
    return [Q.expected_case(code, n, eps, refinement)
            for n in reversed(grids) for eps in Q.EPS
            for code in Q.CODES for refinement in Q.REFINEMENTS]


def _key(code, n, eps, refinement):
    return Q.case_name(code, n, eps, refinement)


def _label(n, eps, refinement):
    return 'N%d_e%s_%s' % (n, str(eps).replace('.', 'p'), refinement)


def _scale(fields, factor):
    try:
        with np.errstate(over='raise', invalid='raise'):
            out = {k: np.asarray(fields[k])*factor for k in C.FIELDS}
        C.field_norms(out)
    except (FloatingPointError, OverflowError) as err:
        raise ValueError('scaled field is not representable') from err
    return out


def _metric_changes(coarse, half):
    def one(a, b):
        values = {}
        for norm in ('L2', 'Linf'):
            values[norm] = {}
            for metric in ('R', 'p', 'scaled_residual'):
                x, y = a['by_norm'][norm][metric], b['by_norm'][norm][metric]
                value = None if x is None or y is None else y-x
                if value is not None and not math.isfinite(value):
                    raise ValueError('metric sensitivity is not representable')
                values[norm][metric+'_half_minus_coarse'] = value
        return values
    return {field: dict(by_norm=one(coarse['fields'][field], half['fields'][field]),
                        components={axis: one(coarse['fields'][field]['components'][axis],
                                              half['fields'][field]['components'][axis])
                                    for axis in coarse['fields'][field]['components']})
            for field in C.FIELDS}


def compare_fields(states, grids=Q.GRIDS):
    """Pure aggregation of recovered fields, including analytic test inputs.

    states[canonical_case]['initial'|'final'] is a q dictionary accepted
    by ot2d_compare. Return JSON-compatible metrics (via V.jf) and numeric
    arrays for a separate NPZ. No native gate or scientific pass is inferred
    by this function. Initial differences are never subtracted from final.
    """
    specs = matrix_specs(grids)
    names = [s['case'] for s in specs]
    if set(states) != set(names):
        raise ValueError('field matrix is incomplete or has extra cases')
    grids = tuple(sorted(grids))
    arrays, snapshots = {}, {}
    for spec in specs:
        name = spec['case']
        if set(states[name]) != set(LOCATIONS):
            raise ValueError('both initial and final fields are required')
        snapshots[name] = {}
        for location in LOCATIONS:
            fields = states[name][location]
            # Also verifies all components and finite real values.
            snapshots[name][location] = C.field_norms(fields)
            if np.asarray(fields['lnrho']).shape != (spec['N'], 2, spec['N']):
                raise ValueError('recovered grid does not match its case')

    def pack(prefix, fields):
        keys = {}
        for field in C.FIELDS:
            key = prefix+'_'+field
            if key in arrays:
                raise ValueError('duplicate array key')
            arrays[key] = np.asarray(fields[field])
            keys[field] = key
        return keys

    def project(prefix, fields):
        projected, detail = C.common_projection(fields, coarse_N=grids[0], target_N=grids[1])
        clean = {k: v for k, v in detail.items() if k != 'fields'}
        clean['fields'] = {}
        for field, values in detail['fields'].items():
            key = prefix+'_coeff_'+field
            arrays[key] = values['coefficients']
            clean['fields'][field] = {k: v for k, v in values.items() if k != 'coefficients'}
            clean['fields'][field]['coefficient_array'] = key
        return projected, clean

    differences, delta_fields = {}, {}
    epsilon, temporal, spatial_q, spatial_delta = {}, {}, {}, {}
    for location in LOCATIONS:
        differences[location], epsilon[location] = {}, {}
        temporal[location] = dict(q={}, delta={}, epsilon_metrics={})
        spatial_q[location], spatial_delta[location] = {}, {}
        for n in grids:
            for eps in Q.EPS:
                for refinement in Q.REFINEMENTS:
                    sr = states[_key('sr', n, eps, refinement)][location]
                    parent = states[_key('parent', n, eps, refinement)][location]
                    delta = C.field_difference(sr, parent)
                    delta_fields[(n, eps, refinement, location)] = delta
                    label = _label(n, eps, refinement)
                    prefix = 'delta_'+label+'_'+location
                    differences[location][label] = dict(
                        N=n, eps=eps, refinement=refinement, norms=C.field_norms(delta),
                        arrays=pack(prefix, delta),
                        epsilon_squared_arrays=pack('scaled_'+prefix, _scale(delta, 1/(eps*eps))))
            for refinement in Q.REFINEMENTS:
                epsilon[location]['N%d_%s' % (n, refinement)] = C.epsilon_report(
                    delta_fields[(n, 0.1, refinement, location)],
                    delta_fields[(n, 0.05, refinement, location)])
            temporal[location]['epsilon_metrics']['N%d' % n] = _metric_changes(
                epsilon[location]['N%d_coarse' % n], epsilon[location]['N%d_half' % n])
            for eps in Q.EPS:
                label = 'N%d_e%s' % (n, str(eps).replace('.', 'p'))
                for code in Q.CODES:
                    change = C.field_difference(states[_key(code, n, eps, 'half')][location],
                                                states[_key(code, n, eps, 'coarse')][location])
                    temporal[location]['q'][code+'_'+label] = C.field_norms(change)
                change = C.field_difference(delta_fields[(n, eps, 'half', location)],
                                            delta_fields[(n, eps, 'coarse', location)])
                temporal[location]['delta'][label] = C.field_norms(change)

        for eps in Q.EPS:
            for refinement in Q.REFINEMENTS:
                label = 'e%s_%s' % (str(eps).replace('.', 'p'), refinement)
                for code in Q.CODES:
                    projected, details = [], []
                    for n in grids:
                        case = _key(code, n, eps, refinement)
                        p, d = project('q_'+case+'_'+location, states[case][location])
                        projected.append(p)
                        details.append(d)
                    spatial_q[location][code+'_'+label] = dict(
                        difference_norms=C.field_norms(C.field_difference(projected[1], projected[0])),
                        projections=details)
                projected, details = [], []
                for n in grids:
                    p, d = project('delta_'+_label(n, eps, refinement)+'_'+location,
                                   delta_fields[(n, eps, refinement, location)])
                    projected.append(p)
                    details.append(d)
                change = C.field_difference(projected[1], projected[0])
                spatial_delta[location][label] = dict(
                    delta_difference_norms=C.field_norms(change),
                    epsilon_squared_difference_norms=C.field_norms(_scale(change, 1/(eps*eps))),
                    projections=details)

    return dict(classification='reported_only', scientific_verdict='not_assessed',
                grids=list(grids), normalization=C.NORMALIZATION,
                snapshot_norms=snapshots, sr_minus_parent=differences,
                epsilon_scaling=epsilon, temporal_sensitivity=temporal,
                spatial_q_sensitivity=spatial_q, spatial_delta_sensitivity=spatial_delta,
                signal_resolution='not_established',
                limitations=[
                    'Two epsilon values do not independently bound higher-order terms.',
                    'Initial differences are reported separately and are not subtracted.',
                    'Two time steps do not establish an asymptotic order or a difference/7 error bound.',
                    'N sensitivity includes changed hyper coefficients and time steps.',
                    'Common-grid Linf is a discrete maximum, not a continuous bound.',
                    'Projection tails, gradients and z nonuniformity are reports, not smoothness acceptance.',
                    'Hyper acts on different conserved variables in the two models.',
                    'No scientific precision, signal floor, or ratio-four tolerance has been specified.']), arrays


def _matrix_check(root, grids):
    specs = matrix_specs(grids)
    names = [s['case'] for s in specs]
    notes = []
    actual = sorted(p.name for p in root.iterdir() if p.is_dir()) if root.is_dir() else []
    if actual != sorted(names):
        notes.append('case directories differ from the complete prescribed matrix')
    try:
        paths = (root/'cases_2b.txt').read_text().splitlines()
        if [(Q.ROOT/p).resolve() for p in paths] != [(root/n).resolve() for n in names]:
            notes.append('case list paths or order differ from the prescribed matrix')
        gates = json.loads((root/'gates_2b.json').read_text())
        if gates.get('pass_') is not True or gates.get('grids') != list(sorted(grids)) \
                or gates.get('test_only') != (tuple(sorted(grids)) != tuple(Q.GRIDS)) \
                or gates.get('protocol') != Q.protocol_definition(tuple(sorted(grids))) \
                or gates.get('protocol_sha256') != Q.protocol_hash(tuple(sorted(grids))):
            notes.append('static gates or prospectively stored protocol differ')
    except (OSError, ValueError, TypeError) as err:
        notes.append('matrix provenance cannot be read: '+str(err)[:180])
    return specs, notes


def analyze(root, grids=Q.GRIDS, *, reference_manifest=None, reference_sha256=None,
            resume_manifest=None, resume_sha256=None, native_job=None):
    fixed, reference, resume = _pinned_sources(reference_manifest, reference_sha256,
                                              resume_manifest, resume_sha256, native_job, runs=root)
    root = Path(root)
    grids = tuple(sorted(grids))
    specs, notes = _matrix_check(root, grids)
    _bind_resume(resume, [s['case'] for s in specs])
    ref_options = dict(reference_manifest=reference_manifest, reference_sha256=reference_sha256) if fixed else {}
    runs = [R.check_run(root/s['case'], **ref_options) for s in specs]
    if fixed:
        for spec, run in zip(specs, runs):
            if run.get('case') != spec['case'] or run.get('schema') != R.REFERENCE_SCHEMA \
                    or run.get('mode') != REFERENCE_MODE \
                    or run.get('input', {}).get('reference', {}).get('manifest_sha256') != reference_sha256:
                notes.append('run reference mode or externally pinned SHA256 differs: '+spec['case'])
            _source_labels(run, resume)
    if any(r.get('pass_') is not True for r in runs):
        notes.append('one or more runs fail the prescribed comparison conditions')
    result = dict(schema=SCHEMA, classification='reported_only', scientific_verdict='not_assessed',
                  comparison_conditions_met=False, notes=notes, cases=runs, comparisons=None,
                  protocol=Q.protocol_definition(grids), protocol_sha256=Q.protocol_hash(grids),
                  test_only=grids != tuple(Q.GRIDS), artifacts=None)
    if fixed:
        result.update(schema=REFERENCE_SCHEMA, mode=REFERENCE_MODE, reference=reference,
                      validation_origin='fixed generation-side reference; original legacy results are unchanged')
        if resume is not None:
            result['resume'] = resume
    if notes:
        return result, {}
    states = {}
    try:
        for spec, run in zip(specs, runs):
            case = spec['case']
            states[case] = {}
            run['recovered'] = {}
            for location, folder in (('initial', 'ic'), ('final', 'restart')):
                fields, detail = R.recover_fields(root/case, location=folder,
                                                  expected_hashes=run[folder]['hashes'], **ref_options)
                if fixed and (detail.get('mode') != REFERENCE_MODE
                              or detail.get('reference', {}).get('manifest_sha256') != reference_sha256):
                    raise ValueError('recovered field reference mode or SHA256 differs: '+case)
                states[case][location] = fields
                run['recovered'][location] = detail
        report, arrays = compare_fields(states, grids)
    except (OSError, ValueError, KeyError, FloatingPointError, OverflowError) as err:
        result['notes'].append('recovered comparison cannot be formed: '+str(err)[:240])
        return result, {}
    result.update(comparison_conditions_met=True, comparisons=report)
    return result, arrays


def _digest(path, algorithm):
    h = hashlib.new(algorithm)
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def report_paths(root, *, summary=None, fields=None, reference_manifest=None, reference_sha256=None):
    fixed = R.reference_mode(reference_manifest, reference_sha256)
    root = Path(root)
    summary = Path(summary) if summary is not None else root/(REFERENCE_SUMMARY if fixed else LEGACY_SUMMARY)
    fields = Path(fields) if fields is not None else root/(REFERENCE_FIELDS if fixed else LEGACY_FIELDS)
    if summary.resolve() == fields.resolve():
        raise ValueError('summary and array output must differ')
    for path in (summary, fields):
        if fixed:
            for old in (root/LEGACY_SUMMARY, root/LEGACY_FIELDS):
                if path.name == old.name or path.resolve() == old.resolve():
                    raise ValueError('reference mode may not write a legacy output name or alias')
                if path.exists() and old.exists() and path.samefile(old):
                    raise ValueError('reference mode may not write a hardlink alias of a legacy output')
        if path.exists() or path.is_symlink():
            raise FileExistsError('analysis output already exists: '+str(path))
    return summary, fields


def write_report(result, arrays, root, *, summary=None, fields=None,
                 reference_manifest=None, reference_sha256=None,
                 resume_manifest=None, resume_sha256=None, native_job=None):
    fixed, reference, resume = _pinned_sources(reference_manifest, reference_sha256,
                                              resume_manifest, resume_sha256, native_job, runs=root)
    if result.get('schema') != (REFERENCE_SCHEMA if fixed else SCHEMA) \
            or result.get('classification') != 'reported_only' \
            or result.get('scientific_verdict') != 'not_assessed':
        raise ValueError('writer requires a matching labelled reported-only result')
    if fixed:
        if result.get('mode') != REFERENCE_MODE or result.get('reference') != reference:
            raise ValueError('reference writer requires a matching externally pinned reference result')
        _bind_resume(resume, Q.case_names(result['protocol']['actual_grids']))
        if result.get('resume') != resume:
            raise ValueError('reference writer resume provenance differs from the requested source')
        if resume is not None:
            for run in result['cases']:
                expected = dict(case=run['case'])
                _source_labels(expected, resume)
                if any(run.get(k) != v for k, v in expected.items()):
                    raise ValueError('run source provenance differs from the pinned resume partition')
    elif 'mode' in result or 'reference' in result or 'resume' in result:
        raise ValueError('legacy writer cannot write a reference-labelled result')
    summary, fields = report_paths(root, summary=summary, fields=fields,
                                  reference_manifest=reference_manifest, reference_sha256=reference_sha256)
    if resume is not None:
        for name in resume['completed']:
            preserved = (Path(root)/name).resolve()
            if any(path.resolve() == preserved or preserved in path.resolve().parents for path in (summary, fields)):
                raise ValueError('analysis outputs may not change the preserved completed-prefix file set')
    payload = dict(result)
    if result['comparison_conditions_met']:
        if not arrays or any(not isinstance(a, np.ndarray) or a.dtype.kind not in 'fc' for a in arrays.values()):
            raise ValueError('successful comparison requires numeric arrays')
        fields.parent.mkdir(parents=True, exist_ok=True)
        with fields.open('xb') as handle:
            np.savez(handle, **arrays)
        payload['artifacts'] = dict(fields=dict(filename=os.path.relpath(fields.resolve(), summary.resolve().parent), md5=_digest(fields, 'md5'),
            sha256=_digest(fields, 'sha256'), size_bytes=fields.stat().st_size,
            arrays={k: dict(shape=list(a.shape), dtype=str(a.dtype)) for k, a in arrays.items()}))
    elif arrays:
        raise ValueError('failed comparison may not save field arrays')
    summary.parent.mkdir(parents=True, exist_ok=True)
    with summary.open('x') as handle:
        json.dump(V.jf(payload), handle, ensure_ascii=False, indent=1, allow_nan=False)
        handle.write('\n')
    return payload


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--runs', type=Path, default=Q.DEFAULT_OUT)
    ap.add_argument('--grids', default=','.join(str(n) for n in Q.GRIDS))
    ap.add_argument('--summary', type=Path)
    ap.add_argument('--fields', type=Path)
    ap.add_argument('--reference-manifest', type=Path)
    ap.add_argument('--reference-sha256')
    ap.add_argument('--resume-manifest', type=Path)
    ap.add_argument('--resume-sha256')
    ap.add_argument('--native-job')
    args = ap.parse_args(argv)
    options = dict(reference_manifest=args.reference_manifest, reference_sha256=args.reference_sha256,
                   resume_manifest=args.resume_manifest, resume_sha256=args.resume_sha256, native_job=args.native_job)
    _options(**options)
    report_paths(args.runs, summary=args.summary, fields=args.fields,
                 reference_manifest=args.reference_manifest, reference_sha256=args.reference_sha256)
    grids = tuple(int(s) for s in args.grids.split(','))
    result, arrays = analyze(args.runs, grids, **options)
    write_report(result, arrays, args.runs, summary=args.summary, fields=args.fields, **options)
    print('comparison conditions:', result['comparison_conditions_met'], '; scientific verdict: not_assessed')
    for note in result['notes']:
        print(note)
    return 0 if result['comparison_conditions_met'] else 1


if __name__ == '__main__':
    sys.exit(main())
