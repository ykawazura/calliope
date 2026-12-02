#!/usr/bin/env python3
"""Inspect each completed Mach-scan chunk before allowing its continuation.

The solver's exit_status is retained. Deliberate stops are recorded separately
in execution_stop.json, so a budget stop cannot masquerade as a solver failure.
"""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'stages'))
import analyze_lowbeta_mach as analysis


def decision(result, wall_budget=False):
    if (result.get('outcome') == 'fail' or not result.get('prefix_ok') or
            not result.get('ready_for_control')):
        return 'diagnostic_failure'
    if result.get('outcome') == 'cost_limit':
        return 'dt_limit'
    if result.get('outcome') == 'pass':
        return None
    if wall_budget:
        return 'wall_budget'
    if result.get('outcome') != 'checkpoint':
        return 'diagnostic_failure'
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    parser.add_argument('--wall-budget', action='store_true')
    args = parser.parse_args()
    case = args.case.resolve()
    result = analysis.analyze_case(case)
    reason = decision(result, args.wall_budget)
    if reason:
        stop = dict(reason=reason, t=result.get('final', {}).get('t'),
                    limit_ratio_min=result.get('limit_ratio_min'),
                    prefix_ok=result.get('prefix_ok'))
        (case / 'execution_stop.json').write_text(json.dumps(stop, indent=2)+'\n')
        result = analysis.analyze_case(case)
    tmp = case / 'checkpoint_summary.json.tmp'
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    tmp.replace(case / 'checkpoint_summary.json')
    print('%s: %s, t=%s, CFL limit ratio=%s' %
          (case.name, result.get('outcome'), result.get('final', {}).get('t'),
           result.get('limit_ratio_min')))
    raise SystemExit(2 if reason else 0)


if __name__ == '__main__':
    main()
