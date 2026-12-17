#!/usr/bin/env python3
"""Report valid cases of the exploratory OT2D pilot, with no accuracy verdict.

Failed and unexecuted cases retain their native records and have metrics=None.
Each valid case supplies 25 snapshots, all shell spectra, and full-precision
fields at the preselected steps 12m and 24m. No epsilon convergence criterion
is fitted. Output JSON and NPZ are new files only; no source file is changed.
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
import gen_ot2d_2c as Q  # noqa: E402
import analyze_ot2d_2c_runs as R  # noqa: E402
import ot2d_2c_diagnostics as D  # noqa: E402
import stop_v2 as V  # noqa: E402

SCHEMA = 'ot2d-2c-pilot-reported-v1'
SUMMARY = 'summary_2c_pilot.json'
ARRAYS = 'diagnostics_2c_pilot.npz'


def _unchanged(run, checked, times, states, detail):
    if detail['hashes'] != checked['out3d']['hashes'] or \
            R.state_hashes(run/'restart') != checked['restart']['hashes'] or \
            R.state_hashes(run/'ic') != checked['ic']['hashes']:
        raise ValueError('raw snapshot hashes changed after the run gate')
    if any(R.digest(R.regular(run/name)) != value for name, value in checked['observed_file_md5'].items()):
        raise ValueError('native input or diagnostic hashes changed after the run gate')
    if not R.R.same_state_bytes(states[-1], states[-2]):
        raise ValueError('terminal duplicate changed')


def case_diagnostics(run, checked, *, reference_manifest, reference_sha256,
                     protocol=Q, mass_reconstruction=False):
    """Return reported diagnostics only for an independently valid run.

    The array dictionary is committed to aggregation only if the entire case
    succeeds, including the before/after raw hash and reference checks.
    """
    if checked.get('pass_') is not True:
        raise ValueError('scientific fields require a valid native case')
    run = Path(run)
    cj, canonical = R.canonical_case(run, protocol=protocol)
    if checked.get('case') != run.name or checked.get('canonical') != canonical or \
            checked.get('input', {}).get('reference', {}).get('manifest_sha256') != reference_sha256:
        raise ValueError('checked case or reference identity differs')
    wanted, initial, ref = protocol.load_reference(run, canonical, reference_manifest, reference_sha256)
    times, states, detail = R.read_out3d(run, canonical)
    _unchanged(run, checked, times, states, detail)
    if not R.R.same_state_bytes(states[0], wanted):
        raise ValueError('initial out3d differs bytewise from the fixed canonical IC')
    M0 = initial['initial_cons'][2]
    reports, products, targets = [], {}, {}
    mass_grid = R.G.Grid(*canonical['grid']) if mass_reconstruction else None
    mass_cons = np.atleast_2d(np.loadtxt(R.regular(run/'conservation.dat'))) if mass_reconstruction else None
    keff = dict(status='not_assessed', reason='mass sensitivity study does not apply a spectral agreement threshold') \
        if mass_reconstruction else dict(status='not_available', reason='the pilot has no N/2N resolution pair')
    for record, step in enumerate(canonical['expected_output_steps'][:-1]):
        fields, recovery = R.recover_frame(canonical, states[record], tt=times[record, 0],
                                           tsc=times[record, 1], M0=M0)
        report, arrays = D.diagnose_frame(fields)
        if mass_reconstruction:
            report['k_eff'] = dict(keff)
        frame_report = dict(record=record, step=step, tt=float(times[record, 0]),
                            tsc=float(times[record, 1]), t_parent=float(times[record, 0]*canonical['eps']),
                            mathematical_time_error=float(times[record, 0]-step*canonical['dt']),
                            diagnostics=report, recovery=recovery)
        if mass_reconstruction:
            with np.errstate(over='raise', invalid='raise'):
                mass_exp = float(mass_grid.dV*np.sum(np.exp(mass_grid.ifft(states[record, 0]))))
                mass_rhoW = float(mass_grid.dV*np.sum(fields['rho']*fields['W']))
            mass_native = float(mass_cons[step, 2])
            tolerance = R.TOL_REL*max(abs(M0), abs(mass_native), 1.)
            if not all(math.isfinite(v) for v in (mass_exp, mass_rhoW, mass_native)) or \
                    max(abs(mass_exp-mass_native), abs(mass_rhoW-mass_native)) > tolerance:
                raise ValueError('independent stored-field mass reconstruction differs')
            frame_report['mass'] = dict(exp_lnD=mass_exp, rhoW=mass_rhoW,
                                        native=mass_native, tolerance=tolerance)
        reports.append(frame_report)
        for key, a in arrays.items():
            products.setdefault(key, []).append(np.asarray(a))
        for label, target in canonical['targets'].items():
            if step == target:
                targets[label] = dict(step=step, record=record, tt=float(times[record, 0]),
                                      t_parent=float(times[record, 0]*canonical['eps']))
                for key, a in fields.items():
                    products['target_'+label+'_'+key] = np.asarray(a).copy()
    if set(targets) != set(canonical['targets']):
        raise ValueError('one of the preselected target steps is missing')
    output = {}
    for key, value in products.items():
        a = np.stack(value) if isinstance(value, list) else value
        if a.dtype.kind not in 'fi' or not np.isfinite(a).all():
            raise ValueError('invalid diagnostic array: '+key)
        output[key] = a
    output['times'] = times[:-1].copy()
    output['steps'] = np.asarray(canonical['expected_output_steps'][:-1], dtype=np.int64)
    for key in ('E_Khat', 'E_Bhat', 'rho_min', 'rho_max', 'W_min', 'W_max'):
        output[key] = np.asarray([r['diagnostics'][key] for r in reports], dtype=np.float64)
    if mass_reconstruction:
        for key in ('exp_lnD', 'rhoW', 'native'):
            output['mass_'+key] = np.asarray([r['mass'][key] for r in reports], dtype=np.float64)
    budget = np.atleast_2d(np.loadtxt(R.regular(run/'budget.dat')))
    cons = np.atleast_2d(np.loadtxt(R.regular(run/'conservation.dat')))
    balance = D.budget_diagnostics(budget, cons)
    # Re-pin inputs and all products after reading. A valid case cannot combine
    # fields from one raw snapshot with a later edited native table.
    protocol.load_reference(run, canonical, reference_manifest, reference_sha256)
    for name, table in checked['tables']['checks'].items():
        if name.endswith('.dat') and R.digest(R.regular(run/name)) != table['md5']:
            raise ValueError('native diagnostic table changed after the run gate')
    final_times, final_states, final_detail = R.read_out3d(run, canonical)
    _unchanged(run, checked, final_times, final_states, final_detail)
    if not np.array_equal(times, final_times):
        raise ValueError('snapshot times changed during reduction')
    return V.jf(dict(classification='reported_only', scientific_verdict='not_assessed',
                     reference=ref, series=reports, targets=targets, budget=balance,
                     k_eff=keff)), output


def analyze(runs, *, reference_manifest, reference_sha256):
    R.reference_options(reference_manifest, reference_sha256)
    runs = Path(runs)
    manifest = Q.read_reference_manifest(reference_manifest, reference_sha256)
    N = manifest['N']
    names = Q.case_names(N)
    summary = dict(schema=SCHEMA, classification='reported_only', scientific_verdict='not_assessed',
                   reference_manifest_sha256=reference_sha256, N=N, test_only=N != 128,
                   case_order=names, all_runs_valid=False, case_count=len(names), valid_cases=[],
                   invalid_cases=[], cases={}, batch_input=dict(pass_=False, notes=[]),
                   artifacts=None,
                   definitions=dict(partial_results='only independently valid complete cases have diagnostics',
                                    epsilon_comparison='not assessed', accuracy='not assessed'))
    arrays = {}
    try:
        verified = Q.verify_inputs(runs, reference_manifest, reference_sha256)
        summary['batch_input'] = dict(pass_=True, file_count=len(verified['input_snapshot']),
                                     case_count=len(verified['cases']))
    except (OSError, ValueError, KeyError, TypeError) as err:
        summary['batch_input'] = dict(pass_=False, notes=[str(err)[:240]])
    for name in names:
        run = runs/name
        checked = R.check_run(run, reference_manifest=reference_manifest, reference_sha256=reference_sha256)
        entry = dict(run=checked, metrics=None)
        if checked['pass_']:
            try:
                metrics, values = case_diagnostics(run, checked, reference_manifest=reference_manifest,
                                                   reference_sha256=reference_sha256)
                entry['metrics'] = metrics
                arrays.update({name+'__'+key: value for key, value in values.items()})
                summary['valid_cases'].append(name)
            except (OSError, ValueError, KeyError, TypeError, FloatingPointError, AssertionError) as err:
                checked['pass_'] = False
                checked['notes'].append('diagnostic reduction failed: '+str(err)[:240])
        if not checked['pass_']:
            summary['invalid_cases'].append(name)
        summary['cases'][name] = entry
    summary['all_runs_valid'] = not summary['invalid_cases'] and summary['batch_input'].get('pass_') is True
    summary['diagnostic_case_count'] = len(summary['valid_cases'])
    return V.jf(summary), arrays


def output_paths(runs, summary_out=None, arrays_out=None):
    root = Path(runs)
    if root.is_symlink() or not root.is_dir():
        raise ValueError('run root must be a plain directory')
    root = root.resolve()
    paths = (root/SUMMARY if summary_out is None else Path(summary_out),
             root/ARRAYS if arrays_out is None else Path(arrays_out))
    for path, name in zip(paths, (SUMMARY, ARRAYS)):
        if path.name != name or path.is_symlink() or path.exists() or not path.parent.is_dir() or \
                path.resolve() != root/name:
            raise ValueError('output must be a new dedicated pilot file in the run root')
    return paths


def write_results(summary, arrays, runs, *, summary_out=None, arrays_out=None):
    if summary.get('schema') != SCHEMA or summary.get('scientific_verdict') != 'not_assessed' or \
            summary.get('classification') != 'reported_only':
        raise ValueError('pilot summary schema or scientific classification differs')
    js, npz = output_paths(runs, summary_out, arrays_out)
    n = summary['N']
    shape = (n, 2, n)
    nshell = math.ceil(math.sqrt(2)*n/2)+1
    specs = dict(times=((25, 2), 'float64'), steps=((25,), 'int64'),
                 shell_k=((25, nshell), 'int64'), E_Khat_shell=((25, nshell), 'float64'),
                 E_Bhat_shell=((25, nshell), 'float64'))
    specs.update({key: ((25,), 'float64') for key in ('E_Khat', 'E_Bhat', 'rho_min', 'rho_max', 'W_min', 'W_max')})
    specs.update({'target_'+label+'_'+key: ((3,)+shape if key in ('velocity', 'magnetic') else shape, 'float64')
                  for label in ('3', '6') for key in ('rho', 'W', 'lnrho', 'velocity', 'magnetic')})
    expected = {case+'__'+key for case in summary['valid_cases'] for key in specs}
    if set(arrays) != expected:
        raise ValueError('diagnostic array key set differs from the valid-case contract')
    for key, value in arrays.items():
        if not isinstance(key, str) or not isinstance(value, np.ndarray) or value.dtype.kind not in 'fi' or \
                not np.isfinite(value).all() or key.split('__', 1)[0] not in summary['valid_cases']:
            raise ValueError('arrays must contain only finite numeric diagnostics of valid cases')
        size, dtype = specs[key.split('__', 1)[1]]
        if value.shape != size or value.dtype != np.dtype(dtype):
            raise ValueError('diagnostic array shape or dtype differs: '+key)
    # Validate serializability before reserving output names. The final JSON
    # is formed only after the NPZ is closed and its actual bytes are hashed.
    json.dumps(V.jf(summary), allow_nan=False)
    # Both names are reserved before writing either payload. On a failed second
    # reservation only the empty file created by this call is removed.
    jf = js.open('x')
    try:
        try:
            nf = npz.open('xb')
        except BaseException:
            jf.close()
            js.unlink()
            raise
        try:
            with nf:
                np.savez_compressed(nf, **arrays)
            blob = npz.read_bytes()
            report = dict(summary)
            report['artifacts'] = dict(fields=dict(
                filename=npz.name, md5=hashlib.md5(blob).hexdigest(),
                sha256=hashlib.sha256(blob).hexdigest(), size_bytes=len(blob),
                arrays={key: dict(shape=list(value.shape), dtype=value.dtype.str)
                        for key, value in sorted(arrays.items())}))
            payload = json.dumps(V.jf(report), sort_keys=True, indent=2, allow_nan=False)+'\n'
            jf.write(payload)
        finally:
            jf.close()
    except BaseException:
        raise
    return js, npz


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('runs', type=Path)
    parser.add_argument('--manifest', required=True, type=Path)
    parser.add_argument('--sha256', required=True)
    parser.add_argument('--summary-out', type=Path)
    parser.add_argument('--arrays-out', type=Path)
    args = parser.parse_args(argv)
    try:
        output_paths(args.runs, args.summary_out, args.arrays_out)
        summary, arrays = analyze(args.runs, reference_manifest=args.manifest, reference_sha256=args.sha256)
        write_results(summary, arrays, args.runs, summary_out=args.summary_out, arrays_out=args.arrays_out)
    except (OSError, ValueError) as err:
        parser.error(str(err))
    return 0 if summary['all_runs_valid'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
