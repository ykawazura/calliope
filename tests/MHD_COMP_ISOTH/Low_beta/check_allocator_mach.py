#!/usr/bin/env python3
"""Compare VMM/static-heap calibration probes without changing their outputs.

    python check_allocator_mach.py REFERENCE PROBE --json OUT

A probe passes only after both 50-step measurements cover all diagnostics and
match their IC manifest, physical metadata, initial CFL bounds and final fields.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'stages'))
import analyze_lowbeta as base
from analyze_lowbeta_mach import json_safe


TOL = 1e-12
IPC_ERROR = re.compile(
    r'address already in use|bind\s*(?:\([^)]*\))?\s*(?:failed|error)|'
    r'(?:nvshmem|cufftmp|ipc|socket|bind).*?(?:error|failed|failure)|'
    r'(?:error|failed|failure).*?(?:nvshmem|cufftmp|ipc|socket|bind)', re.I)


def finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def inspect(case):
    case = Path(case)
    result = base.analyze_case(case)
    info = result.get('info', {})
    final = result.get('final', {})
    logs = [path for directory in base.run_dirs(str(case)) for path in Path(directory).glob('*.std')]
    bad_logs = []
    for log in logs:
        count = sum(bool(IPC_ERROR.search(line)) for line in log.read_text(errors='replace').splitlines())
        if count:
            bad_logs.append(dict(log=str(log.relative_to(case)), ipc_error_lines=count))
    nml = base.read_nml(case / 'calliope.in')
    checks = dict(calibration=info.get('batch') == 'calib', measurement=result.get('outcome') == 'measured',
                  exit_zero=result.get('status') == 'exit 0', namelists=not result.get('namelist_errors'),
                  initial=result.get('initial', {}).get('ok', False),
                  finite_tables=result.get('finite_tables', False),
                  final_finite=final.get('finite', False), final_positive=final.get('positive_density', False),
                  diagnostic_coverage=result.get('diagnostic_coverage', False),
                  cfl_coverage=result.get('cfl_coverage', False),
                  input_50_steps=int(nml['nstep']) == 50 and info.get('nrun') == 50,
                  executed_50_steps=result.get('budget', {}).get('completed_steps') == 50,
                  ipc_logs_present=bool(logs), ipc_error_free=not bad_logs)
    cfl = base.read_tables(case, 'cfl.dat', 17)
    initial = dict(adv=None, visc=None)
    if cfl is not None:
        initial = dict(adv=float(cfl[0, 2]), visc=float(cfl[0, 3]))
    checks['positive_initial_limits'] = all(finite(value) and value > 0 for value in initial.values())
    # Require valid diagnostics, not merely finite output, for the equivalence test.
    checks['positive_density_history'] = result.get('conservation', {}).get('rho_min', 0) > 0
    checks['cfl_valid'] = (result.get('cfl', {}).get('positive_limits', False) and
                           finite(result.get('cfl', {}).get('max_dt_over_limit')) and
                           result['cfl']['max_dt_over_limit'] <= 1+1e-10)
    checks['divB'] = (finite(final.get('divB_normalized')) and
                      max(final['divB_normalized'], result.get('conservation', {}).get('divB_max', math.inf)) <= 1e-13)
    checks['budget_identity'] = (finite(result.get('budget', {}).get('identity_residual')) and
                                 result['budget']['identity_residual'] <= 1e-10)
    manifest = (case / 'generated.md5').read_bytes()
    grid = base.grid_of(case)
    state, _ = base.latest_restart(case, grid)
    return dict(ok=all(checks.values()), checks=checks, analysis=result, initial_cfl=initial,
                manifest_sha256=hashlib.sha256(manifest).hexdigest(), ipc_errors=bad_logs), state


def compare(reference, probe):
    result = dict(ok=False, checks={}, fields={})
    try:
        ref, a = inspect(reference)
        got, b = inspect(probe)
        result.update(reference=ref, probe=got)
        ra, rb = ref['analysis'], got['analysis']
        ia, ib = ra['info'], rb['info']
        checks = dict(reference_valid=ref['ok'], probe_valid=got['ok'],
                      ic_manifest=ref['manifest_sha256'] == got['manifest_sha256'])
        for key in ('beta0', 'Ms', 'N'):
            av, bv = ia.get(key), ib.get(key)
            checks[key] = finite(av) and finite(bv) and av == bv
        checks['grid'] = ia.get('nl') == ib.get('nl')
        for key in ('adv', 'visc'):
            av, bv = ref['initial_cfl'][key], got['initial_cfl'][key]
            checks['initial_cfl_' + key] = (finite(av) and finite(bv) and av > 0 and
                                            math.isclose(av, bv, rel_tol=TOL, abs_tol=0))
        ta, tb = ra.get('final', {}).get('t'), rb.get('final', {}).get('t')
        checks['final_time'] = finite(ta) and finite(tb) and abs(ta-tb) <= TOL
        result['final_time_difference'] = abs(ta-tb) if finite(ta) and finite(tb) else None
        if a is not None and b is not None:
            arrays_a = [a[0], *a[1], *a[2]]
            arrays_b = [b[0], *b[1], *b[2]]
            for name, av, bv in zip(('lnrho', 'mx', 'my', 'mz', 'Bx', 'By', 'Bz'), arrays_a, arrays_b):
                same_shape = av.shape == bv.shape
                numerical = same_shape and np.all(np.isfinite(av)) and np.all(np.isfinite(bv))
                error = float(np.max(np.abs(av-bv))/max(1.0, float(np.max(np.abs(av))))) if numerical else None
                passed = error is not None and math.isfinite(error) and error <= TOL
                result['fields'][name] = dict(relative_max_error=error,
                                              array_equal=bool(np.array_equal(av, bv)), ok=passed)
            checks['final_fields'] = all(field['ok'] for field in result['fields'].values())
            result['array_equal'] = all(field['array_equal'] for field in result['fields'].values())
        else:
            checks['final_fields'] = False
            result['array_equal'] = False
        result.update(checks=checks, ok=all(checks.values()), tolerance=TOL)
    except (OSError, ValueError, TypeError, KeyError, IndexError, ArithmeticError) as exc:
        result['error'] = '%s: %s' % (type(exc).__name__, exc)
    return json_safe(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('probe', type=Path)
    parser.add_argument('--json', type=Path, required=True)
    args = parser.parse_args()
    result = compare(args.reference, args.probe)
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.json.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print('allocator calibration:', 'PASS' if result['ok'] else 'FAIL',
          'array_equal=' + str(result.get('array_equal', False)))
    raise SystemExit(0 if result['ok'] else 1)


if __name__ == '__main__':
    main()
