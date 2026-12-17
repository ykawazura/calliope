#!/usr/bin/env python3
"""Report time-step and grid/regularization sensitivity; no accuracy verdict.

Reads one pinned legacy baseline and two dedicated mass-sensitivity runs.
Only independently valid complete runs supply fields. Original products are
never overwritten. Run scientific Python on TSUBAME, isolated and single-threaded.
"""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_ot2d_mass as M  # noqa: E402
import analyze_ot2d_2c as A  # noqa: E402
import ot2d_compare as C  # noqa: E402

Q, R, V = A.Q, A.R, A.V
SCHEMA = 'ot2d-mass-reported-v1'
SUMMARY, ARRAYS = 'summary_mass.json', 'diagnostics_mass.npz'
ROLES = ('baseline', 'time_half', 'grid_fine')


def _mass_history(run, canonical, metrics, arrays):
    cons = np.atleast_2d(np.loadtxt(R.regular(run/'conservation.dat')))
    if cons.shape != (canonical['nstep']+1, 27) or not np.isfinite(cons).all() or not np.all(cons[:, 2] > 0):
        raise ValueError('invalid native mass history')
    m0 = float(cons[0, 2])
    relative = (cons[:, 2]-m0)/m0
    metrics['mass_history'] = dict(M0=m0, final_relative_change=float(relative[-1]),
                                   maximum_absolute_relative_change=float(np.abs(relative).max()),
                                   rows=len(cons), interpretation='reported, no mass-conservation tolerance')
    arrays.update(native_mass=cons[:, 2].copy(), native_time=cons[:, 0].copy())
    for record in metrics['series']:
        record['mass']['relative_change'] = (record['mass']['native']-m0)/m0
    return metrics, arrays


def _target_fields(arrays, role, label):
    return {k: arrays[role+'__target_'+label+'_'+k] for k in C.FIELDS}


def projection_report(detail):
    """Keep tails and z variation; complex coefficients remain reproducible from raw fields."""
    return {**{k: v for k, v in detail.items() if k != 'fields'},
            'fields': {field: {k: v for k, v in data.items() if k != 'coefficients'}
                       for field, data in detail['fields'].items()}}


def comparison(coarse, fine, arrays, *, spatial, base_N):
    if coarse['metrics'] is None or fine['metrics'] is None:
        return dict(status='not_available', reason='both complete valid runs are required')
    cm, fm = coarse['metrics'], fine['metrics']
    cr, fr = coarse['role'], fine['role']
    targets = {}
    for label in ('3', '6'):
        cq, fq = _target_fields(arrays, cr, label), _target_fields(arrays, fr, label)
        projections = None
        if spatial:
            cq, cd = C.common_projection(cq, coarse_N=base_N, target_N=2*base_N)
            fq, fd = C.common_projection(fq, coarse_N=base_N, target_N=2*base_N)
            projections = dict(coarse=projection_report(cd), fine=projection_report(fd))
        ci, fi = cm['targets'][label]['record'], fm['targets'][label]['record']
        clock_difference = fm['targets'][label]['tt']-cm['targets'][label]['tt']
        clock_tolerance = R.TOL_TIME_DT*min(coarse['run']['canonical']['dt'], fine['run']['canonical']['dt'])
        if abs(clock_difference) > clock_tolerance:
            raise ValueError('comparison target clocks do not match the prescribed steps')
        a, b = cm['series'][ci]['mass'], fm['series'][fi]['mass']
        targets[label] = dict(coarse_mass_relative_change=a['relative_change'],
                               fine_mass_relative_change=b['relative_change'],
                               difference=b['relative_change']-a['relative_change'],
                               native_clock_difference=clock_difference, clock_tolerance=clock_tolerance,
                               projections=projections,
                               field_difference_norms=C.field_norms(C.field_difference(fq, cq)))
    rates = ('mass_actual', 'mass_nonlinear_including_reg', 'mass_hyper', 'mass_reg', 'mass_time_residual')
    terms = {}
    for k in rates:
        a = cm['budget']['weighted_sums'][k]/cm['mass_history']['M0']
        b = fm['budget']['weighted_sums'][k]/fm['mass_history']['M0']
        terms[k] = dict(coarse=a, fine=b, difference=b-a)
    return V.jf(dict(status='reported_only', scientific_verdict='not_assessed', targets=targets,
                     normalized_signed_mass_budget=terms,
                     final_relative_change_difference=fm['mass_history']['final_relative_change']-
                     cm['mass_history']['final_relative_change'],
                     definition='common coarse Fourier band; grid and regularization both change' if spatial
                     else 'same grid and IC bytes; half time step',
                     interpretation='sensitivity only; no convergence order or true-error bound'))


def initial_sensitivity(coarse, fine, *, manifest, pin, base_N):
    if coarse['metrics'] is None or fine['metrics'] is None:
        return dict(status='not_available', reason='both complete valid runs are required')
    samples = []
    for entry, protocol, mp, sha in ((coarse, Q, *M.baseline_reference(manifest, pin)[1:]),
                                     (fine, M, manifest, pin)):
        run, cj = Path(entry['path']), entry['run']['canonical']
        u, initial, _ = protocol.load_reference(run, cj, mp, sha)
        fields, recovered = R.recover_frame(cj, u, tt=0., tsc=0., M0=initial['initial_cons'][2])
        q, detail = C.common_projection({k: fields[k] for k in C.FIELDS}, coarse_N=base_N, target_N=2*base_N)
        kc = (base_N-1)//3
        modes = np.arange(-kc, kc+1, dtype=int)
        coefficients = np.take(u[:, :, 0, :kc+1], modes % cj['N'], axis=1)
        samples.append((q, coefficients, float(recovered['native_cons'][2]), projection_report(detail)))
    (cq, cu, cm, cd), (fq, fu, fm, fd) = samples
    return V.jf(dict(status='reported_only', coarse_M0=cm, fine_M0=fm, relative_initial_mass_difference=(fm-cm)/cm,
                     primitive_common_band_difference=C.field_norms(C.field_difference(fq, cq)),
                     projections=dict(coarse=cd, fine=fd),
                     conserved_common_coefficient_max_abs={name: float(np.abs(fu[i]-cu[i]).max())
                                                          for i, name in enumerate(R.G.NAMES)},
                     definition='actual pinned ICs; normalized Fourier coefficients, kz=0, 3|kx,ky|<base_N',
                     interpretation='initial differences reported separately; no byte identity across N assumed'))


def analyze(runs, *, reference_manifest, reference_sha256):
    runs, mp = Path(runs), Path(reference_manifest)
    manifest = M.read_reference_manifest(mp, reference_sha256)
    base_N = manifest['base_N']
    baseline, old_manifest, old_pin = M.baseline_reference(mp, reference_sha256)
    new = M.case_names(base_N)
    definitions = [('baseline', baseline, Q, old_manifest, old_pin),
                   ('time_half', runs/new[0], M, mp, reference_sha256),
                   ('grid_fine', runs/new[1], M, mp, reference_sha256)]
    summary = dict(schema=SCHEMA, classification='reported_only', scientific_verdict='not_assessed',
                   base_N=base_N, role_order=list(ROLES), reference_sha256=reference_sha256,
                   reference_manifest=str(mp.resolve()), runs=str(runs.resolve()),
                   batch_input=dict(pass_=False, notes=[]), cases={}, valid_roles=[], invalid_roles=[],
                   all_runs_valid=False, artifacts=None, comparisons=None)
    arrays = {}
    try:
        M.verify_inputs(runs, mp, reference_sha256)
        summary['batch_input']['pass_'] = True
    except (OSError, ValueError, KeyError, TypeError) as err:
        summary['batch_input']['notes'].append(str(err)[:240])
    for role, path, protocol, ref, pin in definitions:
        checked = R.check_run(path, reference_manifest=ref, reference_sha256=pin, protocol=protocol)
        entry = dict(role=role, path=str(path), run=checked, metrics=None)
        if checked['pass_']:
            try:
                metrics, values = A.case_diagnostics(path, checked, reference_manifest=ref,
                                                     reference_sha256=pin, protocol=protocol,
                                                     mass_reconstruction=True)
                metrics, values = _mass_history(path, checked['canonical'], metrics, values)
                # The extra table read must still describe the checked immutable files.
                if any(R.digest(R.regular(path/name)) != h for name, h in checked['observed_file_md5'].items()):
                    raise ValueError('native files changed while reading mass history')
                entry['metrics'] = metrics
                arrays.update({role+'__'+k: v for k, v in values.items()})
                summary['valid_roles'].append(role)
            except (OSError, ValueError, KeyError, TypeError, FloatingPointError, AssertionError) as err:
                checked['pass_'] = False
                checked['notes'].append('mass reduction failed: '+str(err)[:240])
        if not checked['pass_']:
            summary['invalid_roles'].append(role)
        summary['cases'][role] = entry
    cases = summary['cases']
    summary['comparisons'] = dict(time=comparison(cases['baseline'], cases['time_half'], arrays,
                                                 spatial=False, base_N=base_N),
                                   grid_regularization=comparison(cases['time_half'], cases['grid_fine'], arrays,
                                                                  spatial=True, base_N=base_N),
                                   initial_grid=initial_sensitivity(cases['baseline'], cases['grid_fine'],
                                                                    manifest=mp, pin=reference_sha256, base_N=base_N))
    # Re-pin all new inputs and the complete baseline before publishing any artifact.
    if summary['batch_input']['pass_']:
        M.verify_inputs(runs, mp, reference_sha256)
    summary['all_runs_valid'] = not summary['invalid_roles'] and summary['batch_input']['pass_']
    return V.jf(summary), arrays


def array_specs(cj):
    n, ns = cj['N'], math.ceil(math.sqrt(2)*cj['N']/2)+1
    shape = (n, 2, n)
    specs = dict(times=((25, 2), 'float64'), steps=((25,), 'int64'),
                 shell_k=((25, ns), 'int64'), E_Khat_shell=((25, ns), 'float64'),
                 E_Bhat_shell=((25, ns), 'float64'), native_mass=((cj['nstep']+1,), 'float64'),
                 native_time=((cj['nstep']+1,), 'float64'))
    specs.update({k: ((25,), 'float64') for k in ('E_Khat', 'E_Bhat', 'rho_min', 'rho_max', 'W_min', 'W_max',
                                                'mass_exp_lnD', 'mass_rhoW', 'mass_native')})
    specs.update({'target_'+label+'_'+key: ((3,)+shape if key in ('velocity', 'magnetic') else shape, 'float64')
                  for label in ('3', '6') for key in ('rho', 'W', 'lnrho', 'velocity', 'magnetic')})
    return specs


def write_results(summary, arrays, runs):
    if summary.get('schema') != SCHEMA or summary.get('classification') != 'reported_only' or \
            summary.get('scientific_verdict') != 'not_assessed':
        raise ValueError('mass summary classification/schema differs')
    root = Path(runs)
    if root.is_symlink() or not root.is_dir():
        raise ValueError('mass output root must be a plain directory')
    root = root.resolve()
    if root != Path(summary['runs']).resolve():
        raise ValueError('output root differs from the analyzed matrix')
    baseline, _, _ = M.baseline_reference(summary['reference_manifest'], summary['reference_sha256'])
    names = M.case_names(summary['base_N'])
    if sorted(p.name for p in root.iterdir() if p.is_dir()) != sorted(names) or \
            any(p.is_symlink() for p in root.iterdir()):
        raise ValueError('output root must be the dedicated mixed-grid mass matrix')
    specs = {}
    if set(summary['valid_roles']) | set(summary['invalid_roles']) != set(ROLES) or \
            set(summary['valid_roles']) & set(summary['invalid_roles']):
        raise ValueError('role partition differs')
    if set(summary['cases']) != set(ROLES) or summary['all_runs_valid'] != \
            (not summary['invalid_roles'] and summary['batch_input']['pass_'] is True):
        raise ValueError('mass validity summary differs')
    expected = dict(baseline=Q.expected_case(summary['base_N'], M.EPS),
                    time_half=M.expected_case(summary['base_N'], M.EPS),
                    grid_fine=M.expected_case(2*summary['base_N'], M.EPS))
    for role in ROLES:
        entry = summary['cases'][role]
        expected_path = baseline if role == 'baseline' else root/expected[role]['case']
        if Path(entry['path']).resolve() != expected_path.resolve():
            raise ValueError('mass source path differs from its role')
        if entry['role'] != role or (role in summary['valid_roles'] and
                                     entry['run'].get('canonical') != expected[role]):
            raise ValueError('mixed-grid canonical role differs')
        if role in summary['invalid_roles'] and (entry['metrics'] is not None or entry['run']['pass_']):
            raise ValueError('invalid role cannot supply metrics')
    for role in summary['valid_roles']:
        entry = summary['cases'][role]
        if entry['run'].get('pass_') is not True or entry['metrics'] is None:
            raise ValueError('fields require a complete independently valid role')
        specs.update({role+'__'+k: v for k, v in array_specs(entry['run']['canonical']).items()})
    if set(arrays) != set(specs):
        raise ValueError('mass array key set differs')
    for key, (shape, dtype) in specs.items():
        a = arrays[key]
        if not isinstance(a, np.ndarray) or a.shape != shape or a.dtype != np.dtype(dtype) or not np.isfinite(a).all():
            raise ValueError('mixed-grid array shape/dtype/finite differs: '+key)
    json.dumps(summary, allow_nan=False)
    js, npz = root/SUMMARY, root/ARRAYS
    for path in (js, npz):
        if path.exists() or path.is_symlink():
            raise ValueError('mass output already exists or is an alias')
    with js.open('x') as jf:
        try:
            nf = npz.open('xb')
        except BaseException:
            js.unlink()
            raise
        with nf:
            np.savez_compressed(nf, **arrays)
        blob = npz.read_bytes()
        report = dict(summary, artifacts=dict(fields=dict(filename=ARRAYS, size_bytes=len(blob),
                      md5=hashlib.md5(blob).hexdigest(), sha256=hashlib.sha256(blob).hexdigest(),
                      arrays={k: dict(shape=list(v.shape), dtype=v.dtype.str) for k, v in sorted(arrays.items())})))
        jf.write(json.dumps(report, sort_keys=True, indent=2, allow_nan=False)+'\n')
    return js, npz


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('runs', type=Path)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--sha256', required=True)
    args = parser.parse_args(argv)
    try:
        if any((args.runs/name).exists() or (args.runs/name).is_symlink() for name in (SUMMARY, ARRAYS)):
            raise ValueError('mass output already exists or is an alias')
        summary, arrays = analyze(args.runs, reference_manifest=args.manifest, reference_sha256=args.sha256)
        write_results(summary, arrays, args.runs)
    except (OSError, ValueError) as err:
        parser.error(str(err))
    return 0 if summary['all_runs_valid'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
