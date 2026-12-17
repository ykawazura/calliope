#!/usr/bin/env python3
"""Freeze a completed canonical prefix; verify before resuming its fresh suffix.

No solver or scheduler is called. Run scientific checks on TSUBAME only.
The externally pinned manifest protects both the original failed postcheck and
the separate posthoc fixed-reference recheck. Neither original is rewritten.
"""
import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
SCHEMA = 'ot2d-2b-resume-v1'
POST = 'postcheck_2b_reference.json'
OUTPUTS = ('exit_status', 'calliope_run.in', 'calliope.out.std', 'restart',
           'postcheck_2b.json', POST)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_resume_manifest(path, digest):
    if not isinstance(digest, str) or re.fullmatch(r'[0-9a-f]{64}', digest) is None:
        raise ValueError('externally pinned resume SHA256 is required')
    path = Path(path)
    if path.is_symlink() or not path.is_file() or sha(path) != digest:
        raise ValueError('resume manifest hash/path differs')
    record = json.loads(path.read_text())
    if record.get('schema') != SCHEMA:
        raise ValueError('resume schema differs')
    cases, completed, remaining = (record[k] for k in ('cases', 'completed', 'remaining'))
    if (not isinstance(cases, list) or not isinstance(completed, list) or not isinstance(remaining, list)
            or any(not isinstance(n, str) for n in cases) or len(cases) != 16 or len(set(cases)) != 16
            or not completed or not remaining or cases != completed + remaining
            or any(not isinstance(n, str) or Path(n).name != n or n in ('.', '..') for n in cases)):
        raise ValueError('resume must partition the canonical matrix into a nonempty prefix and suffix')
    if str(record.get('source_job', '')).isdigit() is not True:
        raise ValueError('source job is required')
    if record.get('verification') != 'completed_posthoc_remaining_prospective':
        raise ValueError('verification provenance differs')
    return record


def snapshot(directory):
    """Hash every existing file and reject aliases or unexpected filesystem objects."""
    directory = Path(directory)
    if directory.is_symlink() or not directory.is_dir():
        raise ValueError('completed case is not a plain directory')
    files = {}
    for path in sorted(directory.rglob('*')):
        if path.is_symlink():
            raise ValueError('completed case contains a symlink')
        if path.is_file():
            files[str(path.relative_to(directory))] = sha(path)
        elif not path.is_dir():
            raise ValueError('completed case contains a nonregular object')
    return files


def fresh(run):
    for name in OUTPUTS:
        p = run/name
        if p.exists() or p.is_symlink():
            raise ValueError('remaining case has execution output: ' + str(p))
    if list(run.glob('chunk_*')):
        raise ValueError('remaining case has chunks')
    if any(p.name not in {'case.json', 'calliope.in', 'nproc', 'exe', 'ic'} for p in run.iterdir()):
        raise ValueError('remaining case has unexpected noninput files')


def _bindings(runs, reference_manifest, reference_sha256):
    import gen_ot2d_2b as Q
    import ot2d_2b_reference as REF
    runs = Path(runs)
    if runs.is_symlink():
        raise ValueError('run root is an alias')
    runs = runs.resolve()
    manifest = REF.read_reference_manifest(reference_manifest, reference_sha256)
    REF.verify_input_snapshot(runs, manifest)
    names = Q.case_names()
    if any((runs/n).is_symlink() for n in names):
        raise ValueError('case path is an alias')
    # Check every saved IC/NPY now, so a bad later reference cannot first be
    # discovered after spending solver time on that case.
    for name in names:
        REF.load_reference(runs/name, manifest['cases'][name]['canonical'], reference_manifest, reference_sha256)
    return runs, manifest, names


def verify_completed_snapshot(runs, record):
    """Read-only prefix integrity check, also valid after the suffix completes."""
    for name in record['completed']:
        if snapshot(Path(runs)/name) != record['completed_files'].get(name):
            raise ValueError('completed raw outputs changed: ' + name)
    return True


def prepare_resume(runs, reference_manifest, reference_sha256, out, source_job, completed_count=1):
    import analyze_ot2d_2b_runs as A
    runs, reference, names = _bindings(runs, reference_manifest, reference_sha256)
    if isinstance(completed_count, bool) or not 0 < completed_count < len(names) or not str(source_job).isdigit():
        raise ValueError('nonempty completed prefix and remaining suffix/source job required')
    out = Path(out)
    if out.exists() or out.is_symlink() or runs in out.resolve().parents:
        raise ValueError('resume output must be new and outside the run tree')
    if not out.parent.is_dir() or out.parent.is_symlink():
        raise ValueError('resume output requires an existing nonsymlinked parent directory')
    completed, remaining = names[:completed_count], names[completed_count:]
    for name in remaining:
        fresh(runs/name)
    checks = []
    for name in completed:
        run = runs/name
        before = snapshot(run)
        if POST in before:
            raise ValueError('posthoc reference check already exists')
        if 'postcheck_2b.json' not in before:
            raise ValueError('original postcheck must be retained')
        record = A.check_run(run, reference_manifest=reference_manifest, reference_sha256=reference_sha256)
        if record.get('pass_') is not True:
            raise ValueError('completed prefix fails reference recheck: ' + name + ': ' + repr(record.get('notes')))
        checks.append((run, before, record))
    # All checks precede any output; every new file uses exclusive creation.
    for run, before, record in checks:
        A.write_postcheck(record, run, out=run/POST, reference_manifest=reference_manifest,
                       reference_sha256=reference_sha256)
        if any(sha(run/p) != digest for p, digest in before.items()):
            raise ValueError('original completed output changed while checking')
    record = dict(schema=SCHEMA, cases=names, completed=completed, remaining=remaining,
                  source_job=int(source_job), verification='completed_posthoc_remaining_prospective',
                  reference_manifest=str(Path(reference_manifest).resolve()),
                  reference_manifest_sha256=reference_sha256,
                  protocol_sha256=reference['protocol_sha256'],
                  completed_files={n: snapshot(runs/n) for n in completed})
    with out.open('x') as handle:
        handle.write(json.dumps(record, indent=1, allow_nan=False)+'\n')
    return record, sha(out)


def verify_resume(runs, path, digest, reference_manifest, reference_sha256):
    record = read_resume_manifest(path, digest)
    if (record.get('reference_manifest_sha256') != reference_sha256
            or Path(record.get('reference_manifest', '')).resolve() != Path(reference_manifest).resolve()):
        raise ValueError('resume/reference binding differs')
    runs, reference, names = _bindings(runs, reference_manifest, reference_sha256)
    if record['cases'] != names or record['protocol_sha256'] != reference['protocol_sha256']:
        raise ValueError('resume canonical matrix/protocol differs')
    import analyze_ot2d_2b_runs as A
    verify_completed_snapshot(runs, record)
    for name in record['completed']:
        saved = json.loads((runs/name/POST).read_text())
        if saved.get('pass_') is not True or saved.get('input', {}).get('reference', {}).get('manifest_sha256') != reference_sha256:
            raise ValueError('completed reference verdict/binding differs')
        checked = A.check_run(runs/name, reference_manifest=reference_manifest, reference_sha256=reference_sha256)
        if checked.get('pass_') is not True:
            raise ValueError('completed reference check no longer holds: ' + name)
    for name in record['remaining']:
        fresh(runs/name)
    return [str(runs/name) for name in record['remaining']]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    for command in ('prepare', 'verify'):
        p = sub.add_parser(command)
        p.add_argument('runs', type=Path)
        p.add_argument('--reference-manifest', type=Path, required=True)
        p.add_argument('--reference-sha256', required=True)
        p.add_argument('--manifest', type=Path, required=True)
        if command == 'prepare':
            p.add_argument('--source-job', type=int, required=True)
            p.add_argument('--completed-count', type=int, default=1)
        else:
            p.add_argument('--sha256', required=True)
    args = parser.parse_args(argv)
    if args.command == 'prepare':
        record, digest = prepare_resume(args.runs, args.reference_manifest, args.reference_sha256,
                                        args.manifest, args.source_job, args.completed_count)
        print(json.dumps(dict(sha256=digest, completed=record['completed'], remaining=record['remaining'])))
    else:
        print('\n'.join(verify_resume(args.runs, args.manifest, args.sha256,
                                     args.reference_manifest, args.reference_sha256)))


if __name__ == '__main__':
    main()
