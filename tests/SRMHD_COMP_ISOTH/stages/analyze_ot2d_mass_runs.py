#!/usr/bin/env python3
"""Check one matched-step mass-sensitivity run against its pinned protocol.

This wrapper changes canonical identity, reference bindings and output schema
only. The shared reader retains all native physical, clock and I/O checks.
No evolution, submission or scientific precision assessment is performed.
Run scientific Python only in the isolated TSUBAME environment.
"""
import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_ot2d_2c_runs as R  # noqa: E402
import gen_ot2d_mass as M  # noqa: E402

POSTCHECK = 'postcheck_mass.json'


def check_run(run, *, reference_manifest, reference_sha256):
    """Use the explicit mass protocol without modifying shared module state."""
    return R.check_run(run, reference_manifest=reference_manifest,
                       reference_sha256=reference_sha256, protocol=M)


def output_path(run, out=None):
    run = Path(run)
    if run.is_symlink() or not run.is_dir():
        raise ValueError('mass run must be a plain directory')
    if run.name not in M.case_names(16)+M.case_names(128):
        raise ValueError('postcheck output is reserved for canonical mass case names')
    run = run.resolve()
    path = run/POSTCHECK if out is None else Path(out)
    if path.name != POSTCHECK or path.is_symlink() or path.exists() or not path.parent.is_dir() \
            or path.resolve() != run/POSTCHECK:
        raise ValueError('postcheck must be a new dedicated postcheck_mass.json in its run')
    return path


def write_postcheck(result, run, out=None):
    if result.get('schema') != M.RUN_SCHEMA or result.get('case') != Path(run).name \
            or result.get('classification') != 'reported_only' or result.get('scientific_verdict') != 'not_assessed':
        raise ValueError('mass postcheck identity, schema or scientific classification differs')
    path = output_path(run, out)
    payload = json.dumps(R.V.jf(result), sort_keys=True, indent=2, allow_nan=False)+'\n'
    with path.open('x') as handle:
        handle.write(payload)
    return path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('run', type=Path)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--sha256', required=True)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args(argv)
    try:
        R.reference_options(args.manifest, args.sha256)
        output_path(args.run, args.out)
        result = check_run(args.run, reference_manifest=args.manifest, reference_sha256=args.sha256)
        write_postcheck(result, args.run, args.out)
    except (OSError, ValueError) as err:
        parser.error(str(err))
    return 0 if result['pass_'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
