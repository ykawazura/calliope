#!/usr/bin/env python3
"""Analyze isolated low-beta Mach scans using their frozen mach_criteria.json.

    python3 analyze_lowbeta_mach.py ROOT [--case RELATIVE_CASE] [--json summary.json]

A healthy prefix, a cost stop and a completed physical validation are distinct.
Calibration is a measurement only. Resolution comparisons match both beta and
Mach number and are descriptive; they do not impose a new convergence rule.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

import analyze_lowbeta as base


REQUIRED_CRITERIA = ('min_limit_ratio', 'end_turnovers', 'budget_identity', 'divB', 'dt_over_limit')


def finite_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def read_criteria(root):
    """Find the nearest frozen criteria, also when ROOT is a single case."""
    root = Path(root).resolve()
    for directory in (root, *root.parents):
        path = directory / 'mach_criteria.json'
        if path.exists():
            criteria = json.loads(path.read_text())
            if type(criteria.get('version')) is not int or criteria['version'] != 1:
                raise ValueError('mach_criteria.json requires version 1')
            for key in REQUIRED_CRITERIA:
                if not finite_number(criteria.get(key)) or criteria[key] <= 0:
                    raise ValueError('mach_criteria.json requires a positive finite ' + key)
            if criteria['min_limit_ratio'] > 1 or criteria['dt_over_limit'] < 1:
                raise ValueError('invalid Mach-scan limit ratios')
            return criteria, path
    raise FileNotFoundError('mach_criteria.json not found above ' + str(root))


def json_safe(value):
    """Keep failures serializable without emitting invalid NaN/Infinity JSON."""
    if isinstance(value, dict):
        return {str(k): json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(v) for v in value]
    if isinstance(value, np.generic):
        return json_safe(value.item())
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def prefix(case, result, criteria):
    """Judge the diagnostic prefix independently of reaching the target time."""
    checks = dict(initial=result.get('initial', {}).get('ok', False), finite_tables=False,
                  diagnostic_coverage=False, positive_density=False, positive_dt_limits=False,
                  cfl=False, divB=False, budget_identity=False)
    arrays = {name: base.read_tables(case, filename, columns) for name, filename, columns in
              (('conservation', 'conservation.dat', 20), ('cfl', 'cfl.dat', 17), ('budget', 'budget.dat', 30))}
    missing = [name for name, array in arrays.items() if array is None]
    if missing:
        result['missing_diagnostics'] = missing
        return checks
    cons, cfl, budget = (arrays[name] for name in ('conservation', 'cfl', 'budget'))
    checks['finite_tables'] = bool(all(np.all(np.isfinite(a)) for a in arrays.values()))
    if not checks['finite_tables']:
        result['diagnostic_error'] = 'non-finite diagnostic values'
        return checks
    e0 = result.get('initial', {}).get('measured', {}).get('E_fluc', 0)
    g = base.grid_of(case)
    bm = base.budget_metrics(budget, e0*g.Lx*g.Ly*g.Lz)
    result['prefix_budget'] = bm
    endpoint = float(budget[-1, 0]+budget[-1, 1])
    tolerance = 1e-9*max(1.0, abs(endpoint))
    final = result.get('final', {})
    final_time = final.get('t')
    restart_matches = (final.get('finite') and final.get('positive_density') and
                       finite_number(final_time) and abs(final_time-endpoint) <= tolerance)
    checks['diagnostic_coverage'] = bool(
        restart_matches and bm['contiguous'] and abs(bm['t_start']) <= tolerance and
        abs(cons[0, 0]) <= tolerance and abs(cons[-1, 0]-endpoint) <= tolerance and
        np.all(np.diff(cons[:, 0]) >= -tolerance) and
        base.cfl_coverage(cfl, budget, endpoint, tolerance))
    result['prefix_end_time'] = endpoint
    checks['positive_density'] = bool(np.all(cons[:, 11] > 0))
    if 'final' in result:
        checks['positive_density'] &= bool(result['final'].get('finite') and
                                           result['final'].get('positive_density'))
    limit = np.minimum(cfl[:, 2], cfl[:, 3])
    checks['positive_dt_limits'] = bool(np.all(cfl[:, 1:4] > 0))
    ratio = float(np.max(cfl[:, 1]/limit)) if checks['positive_dt_limits'] else None
    checks['cfl'] = bool(ratio is not None and math.isfinite(ratio) and ratio <= criteria['dt_over_limit'])
    div = float(np.max(np.abs(cons[:, 18:20])))
    if 'final' in result:
        final_div = result['final'].get('divB_normalized', math.inf)
        div = max(div, final_div) if finite_number(final_div) else math.inf
    checks['divB'] = bool(math.isfinite(div) and div <= criteria['divB'])
    checks['budget_identity'] = bool(math.isfinite(bm['identity_residual']) and
                                     bm['identity_residual'] <= criteria['budget_identity'])
    result['prefix_cfl'] = dict(positive_limits=checks['positive_dt_limits'],
                                dt_min=float(np.min(cfl[:, 1])), dt_max=float(np.max(cfl[:, 1])),
                                dt_limit_min=float(np.min(limit)), max_dt_over_limit=ratio)
    calibration = Path(case) / 'calibration.json'
    if calibration.exists():
        measured = json.loads(calibration.read_text())
        initial = measured.get('initial_limit')
        if not finite_number(initial) or initial <= 0:
            raise ValueError('calibration.json initial_limit must be positive and finite')
        for key in ('initial_adv', 'initial_visc'):
            if not finite_number(measured.get(key)) or measured[key] <= 0:
                raise ValueError('calibration.json ' + key + ' must be positive and finite')
        if not math.isclose(initial, min(measured['initial_adv'], measured['initial_visc']), rel_tol=1e-12):
            raise ValueError('calibration.json initial_limit differs from min(initial_adv, initial_visc)')
        info = result['info']
        for key in ('beta0', 'Ms'):
            value = measured.get(key)
            if not finite_number(value) or not math.isclose(value, info[key], rel_tol=1e-12):
                raise ValueError('calibration.json ' + key + ' does not match case metadata')
        if (type(measured.get('N')) is not int or measured['N'] != info['nl'][0] or
                measured['N'] != info['N']):
            raise ValueError('calibration.json N does not match case grid')
        if not isinstance(measured.get('source_case'), str) or not measured['source_case']:
            raise ValueError('calibration.json requires a source_case')
        manifest = Path(case) / 'generated.md5'
        expected_hash = hashlib.sha256(manifest.read_bytes()).hexdigest()
        if measured.get('ic_manifest_sha256') != expected_hash:
            raise ValueError('calibration.json IC manifest hash does not match generated.md5')
        result['calibration'] = measured
        result['limit_ratio_min'] = float(np.min(limit)/initial)
        result['actual_dt_ratio_min'] = float(np.min(cfl[:, 1])/initial)
        if not all(finite_number(result[key]) for key in ('limit_ratio_min', 'actual_dt_ratio_min')):
            raise ValueError('non-finite normalized CFL ratios')
        result['cost_limit_crossed'] = result['limit_ratio_min'] < criteria['min_limit_ratio']
    else:
        result['missing_calibration'] = True
    return checks


def analyze_case(case, criteria=None):
    case = Path(case)
    if criteria is None:
        criteria, _ = read_criteria(case)
    result = dict(complete=False, ok=False, outcome='incomplete', prefix_ok=False, prefix_checks={})
    try:
        result.update(base.analyze_case(case))
        stop = case / 'execution_stop.json'
        if stop.exists():
            record = json.loads(stop.read_text())
            if not isinstance(record.get('reason'), str) or not record['reason']:
                raise ValueError('execution_stop.json requires a reason')
            result['execution_stop'] = record
            result['stop_reason'] = record['reason']
        checks = prefix(case, result, criteria)
        result['prefix_checks'] = checks
        result['prefix_ok'] = all(checks.values())
        result['ready_for_control'] = result['prefix_ok'] and 'calibration' in result
        info = result['info']
        if info['batch'] == 'calib':
            invalid = result.get('error') or result.get('namelist_errors') or result.get('diagnostic_error')
            result.update(ok=False, outcome='fail' if invalid else
                          ('measured' if result['prefix_ok'] and
                           result['status'] in ('exit 0', 'dt_changed') else 'incomplete'))
            return json_safe(result)
        target = info.get('t_end')
        tau = info.get('tau0')
        target_ok = bool(finite_number(tau) and tau > 0 and finite_number(target) and
                         math.isclose(target, criteria['end_turnovers']*tau, rel_tol=1e-12))
        result['target_matches_criteria'] = target_ok
        result['complete'] = bool(result['complete'] and target_ok)
        result['checks'] = dict(checks, complete=result['complete'], target=target_ok)
        reason = result.get('stop_reason')
        failed = (result.get('outcome') == 'fail' or result.get('error') or
                  result.get('namelist_errors') or result.get('diagnostic_error') or
                  not checks['initial'] or reason == 'diagnostic_failure')
        # Missing or currently truncated coverage is incomplete, never a pass.
        # Physical violations in any available, finite prefix remain failures.
        if checks['finite_tables']:
            failed = failed or not all(checks[k] for k in
                                      ('positive_density', 'positive_dt_limits', 'cfl', 'divB', 'budget_identity'))
        status = result.get('status', 'not run')
        if status not in ('exit 0', 'incomplete', 'not run'):
            failed = True
        if failed:
            result.update(ok=False, outcome='fail')
        elif reason in ('wall_budget', 'dt_limit') or result.get('cost_limit_crossed'):
            result.update(ok=False, outcome='cost_limit')
        elif reason:
            result.update(ok=False, outcome='checkpoint' if reason == 'checkpoint' and
                          status in ('exit 0', 'incomplete') else 'incomplete')
        elif result['complete'] and result['ready_for_control']:
            result.update(ok=True, outcome='pass')
        elif (not result['complete'] and target_ok and result['prefix_ok'] and
              'final' in result and status in ('exit 0', 'incomplete')):
            result.update(ok=False, outcome='checkpoint')
        else:
            result.update(ok=False, outcome='incomplete')
    except (OSError, ValueError, KeyError, IndexError, ArithmeticError, TypeError) as exc:
        result.update(ok=False, outcome='fail', error='%s: %s' % (type(exc).__name__, exc))
    return json_safe(result)


def resolution_comparisons(cases):
    groups = {}
    for name, result in cases.items():
        info = result.get('info', {})
        if info.get('batch') == 'turb' and result.get('ok'):
            key = (float(info['beta0']), float(info['Ms']))
            groups.setdefault(key, []).append((int(info['nl'][0]), name, result))
    comparisons = []
    for (beta, mach), runs in sorted(groups.items()):
        runs.sort(key=lambda item: (item[0], item[1]))
        for (na, an, a), (nb, bn, b) in zip(runs, runs[1:]):
            if na == nb:
                continue
            values = {}
            for key in ('rho_min', 'rho_max', 'E_K', 'E_M_fluc', 'Ms', 'beta_eff'):
                av, bv = a['final'][key], b['final'][key]
                values[key] = abs(av-bv)/abs(bv) if bv else None
            comparisons.append(dict(beta0=beta, Ms=mach, N=[na, nb], cases=[an, bn],
                                    descriptive_only=True, relative_differences=values))
    return comparisons


def analyze_root(root, only_case=None):
    root = Path(root).resolve()
    criteria, source = read_criteria(root)
    if only_case is not None:
        path = (root / only_case).resolve()
        path.relative_to(root.resolve())
        files = [path / 'case.json']
    else:
        files = [root / 'case.json'] if (root / 'case.json').exists() else sorted(root.rglob('case.json'))
    cases = {str(path.parent.relative_to(root)):
             analyze_case(path.parent, criteria) for path in files}
    judged = [result for result in cases.values() if result.get('info', {}).get('batch') != 'calib']
    return dict(criteria=criteria, criteria_file=str(source), cases=cases,
                turbulence_N_comparisons=resolution_comparisons(cases),
                complete=bool(judged) and all(r['complete'] for r in judged),
                ok=bool(judged) and all(r['ok'] for r in judged))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--case', help='single case directory relative to ROOT')
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    result = analyze_root(args.root, args.case)
    for name, run in result['cases'].items():
        print('%-44s %-11s prefix=%s limit_ratio=%s' %
              (name, run['outcome'], run['prefix_ok'], run.get('limit_ratio_min')))
    print('lowbeta Mach:', 'PASS' if result['ok'] else 'NOT ALL COMPLETION/COST CHECKS PASS')
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
