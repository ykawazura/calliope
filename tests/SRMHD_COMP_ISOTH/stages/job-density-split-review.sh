#!/bin/bash
# One separately approved cpu_4 allocation. Reuse immutable outputs; never builds/submits/resumes.
set -euo pipefail
set -C
die() { echo "density-split-review: $*" >&2; exit 1; }
[[ "${JOB_ID:-}" =~ ^[1-9][0-9]*$ ]] && [ "${NSLOTS:-0}" = 4 ] && [ "${NHOSTS:-0}" = 1 ] || die 'allocated4slots/1host required'
[ "$#" = 0 ] || die 'no arguments accepted'
[ "$(pwd -P)" = /gs/bs/tgh-26IDS/ua07691/calliope_srmhd_density_split_review_20261214 ] || die 'dedicated new review root required'
for pin in DSR_SOURCE_SHA256 DSR_AUTH_SHA256 DSR_POLICY_SHA256 DSR_ORIGIN_SHA256; do
    [[ "${!pin:-}" =~ ^[0-9a-f]{64}$ ]] || die 'external control pins required'
done
[[ "${DSR_COMMIT:-}" =~ ^[0-9a-f]{40}$ ]] || die 'approved runtime commit required'
[ -z "${DRYRUN:-}${MPIRUN:-}${CASES:-}${CASEFILE:-}${ORIGIN:-}${EXE:-}${RESOURCE:-}${PAR:-}${H_RT:-}${BUDGET:-}${PY:-}" ] || die 'inherited workflow overrides forbidden'
PY="${HOME}/work/venv-srmhd/bin/python"
[ -x "$PY" ] || die 'scientific interpreter unavailable'
. /etc/profile.d/modules.sh
module purge
module load cuda/12.3.2 openmpi/5.0.2-gcc fftw/3.3.10-gcc hdf5-parallel/1.14.3/gcc11.4.1 netcdf-parallel/4.9.2/gcc11.4.1
ulimit -s unlimited
export OMP_NUM_THREADS=1 OMP_STACKSIZE=512M OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMPY_MADVISE_HUGEPAGE=0

exec "$PY" -I -B - "$DSR_SOURCE_SHA256" "$DSR_AUTH_SHA256" "$DSR_POLICY_SHA256" "$DSR_ORIGIN_SHA256" "$DSR_COMMIT" <<'WORKFLOW'
from pathlib import Path, PurePosixPath
import hashlib
import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import time

def need(ok, message):
    if not ok:
        raise ValueError(message)

def plain(path):
    p = Path(os.path.abspath(path))
    need(not any(q.is_symlink() for q in (p, *p.parents)), 'aliased control/output path')
    return p

def sha(path):
    p = plain(path); need(p.is_file(), 'missing regular authority')
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read_json(path):
    def pairs(items):
        d = {}
        for k, v in items:
            need(k not in d, 'duplicate JSON key'); d[k] = v
        return d
    return json.loads(plain(path).read_text(), object_pairs_hook=pairs,
        parse_constant=lambda x: (_ for _ in ()).throw(ValueError('nonfinite JSON')))

def write_json(path, value):
    text = json.dumps(value, indent=2, sort_keys=True, allow_nan=False)+'\n'
    with plain(path).open('x') as f:
        f.write(text)

root = plain(Path.cwd())
need(root == Path('/gs/bs/tgh-26IDS/ua07691/calliope_srmhd_density_split_review_20261214'), 'new isolated root required')
audit = plain(root/'audit')
stage = root/'tests/SRMHD_COMP_ISOTH/stages'
out = root/'tests/SRMHD_COMP_ISOTH/runs/density_split_review_20261214'
origin = plain(Path('/gs/bs/tgh-26IDS/ua07691/calliope_srmhd_density_split_native_20261213'))
origin_manifest = origin/'audit/results_manifest.json'
binary = origin/'bin/calliope_srmhd_density_split_88304170e869'
binary_pin = 'fb583c94e2d58332cc98c340c9403f7cbc559e7622880db98d9641b656e92169'
source_pin, auth_pin, policy_pin, origin_pin, commit = sys.argv[1:]
source_path = audit/'source_sha256.json'
need(audit.is_dir() and not out.exists(), 'fresh audit/output required')
for p, pin in ((source_path, source_pin), (audit/'authorization.json', auth_pin),
               (audit/'official_policy.json', policy_pin), (origin_manifest, origin_pin)):
    need(sha(p) == pin, 'external authority pin differs')
need(origin_pin == '3f7e5fcbad84866ee945fdd5f3af9ec405782c897cc2928049f7679ad4b304f7', 'unreviewed origin manifest')
origin_payload = read_json(origin_manifest)['files']
need(len(origin_payload) == 1041, 'fixed original payload authority required')
for name in origin_payload:
    n = PurePosixPath(name)
    need(not n.is_absolute() and n.as_posix() == name and '..' not in n.parts and '\\' not in name,
         'unsafe origin payload name')
sources = read_json(source_path)
need(type(sources) is dict and len(sources) == 336, 'fixed336-leaf runtime source pool required')
for name, digest in sources.items():
    n = PurePosixPath(name)
    need(not n.is_absolute() and n.as_posix() == name and '..' not in n.parts and '\\' not in name,
         'unsafe runtime source name')
    need(n.suffix.lower() not in ('.o', '.mod', '.a') and n.name != 'calliope', 'compiled input in source pool')
    need(type(digest) is str and re.fullmatch('[0-9a-f]{64}', digest) and sha(root/name) == digest,
         'committed runtime source changed')
need(sources.get('tests/SRMHD_COMP_ISOTH/stages/job-density-split-review.sh') == sha(stage/'job-density-split-review.sh'), 'workflow source must be bound')
auth = read_json(audit/'authorization.json')
required = dict(approved=True, mode='density_split_review', max_jobs=1, build_attempts_max=0,
    resource='cpu_4', slots=4, hosts=1, h_rt_s=600, workflow_timeout_s=540,
    points_upper=0.002, core_h_upper='2/3', native_solver_runs_max=3, normal_native_runs_max=0,
    retry=False, resume=False, resource_increase=False, source_commit=commit,
    source_manifest_sha256=source_pin, origin_manifest_sha256=origin_pin)
need(all(auth.get(k) == v for k, v in required.items()), 'explicit matching authorization required')
rules = read_json(audit/'official_policy.json')
need(rules.get('single_actor') is True and rules.get('serialized_scheduler') is True
     and rules.get('source_manifest_sha256') == source_pin, 'one serialized scheduler actor required')
checked = rules.get('checked_unix')
need(type(checked) in (int, float) and 0 <= time.time()-checked < 86400, 'official policy check must be within24h')
need(sha(binary) == binary_pin and os.access(binary, os.X_OK), 'pinned existing binary unavailable')
write_json(audit/'job_started.json', dict(job_id=int(os.environ['JOB_ID']), source_commit=commit,
    source_manifest_sha256=source_pin, authorization_sha256=auth_pin, policy_sha256=policy_pin,
    origin_manifest_sha256=origin_pin, native_solver_runs_max=3, build_attempts_max=0, workflow_timeout_s=540))
deadline = time.monotonic()+540
attempted = []

def timed(argv, log, maximum, *, cwd=root, reserve=10):
    remaining = min(maximum, deadline-time.monotonic()-reserve)
    need(remaining > 0, 'shared workflow deadline exhausted')
    started = time.monotonic()
    with plain(log).open('x') as handle:
        child = subprocess.Popen(argv, cwd=cwd, stdout=handle, stderr=subprocess.STDOUT, start_new_session=True)
        timed_out = False
        try:
            status = child.wait(timeout=remaining)
        except subprocess.TimeoutExpired:
            timed_out = True
            try:
                os.killpg(child.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            try:
                child.wait(timeout=5)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(child.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                child.wait()
            status = 124
    return dict(status=status, timed_out=timed_out, elapsed_s=time.monotonic()-started)

def checked(argv, log, maximum):
    result = timed(argv, log, maximum)
    need(result['status'] == 0 and not result['timed_out'], 'phase failed: '+log.name)
    return result

def origin_snapshot():
    changed = []
    for name, wanted in origin_payload.items():
        try:
            p = plain(origin/name); content = p.read_bytes()
            same = (len(content) == wanted['size_bytes'] and hashlib.sha256(content).hexdigest() == wanted['sha256']
                    and hashlib.md5(content).hexdigest() == wanted['md5'])
        except (OSError, ValueError):
            same = False
        if not same:
            changed.append(name)
    try:
        manifest_same = sha(origin_manifest) == origin_pin
    except (OSError, ValueError):
        manifest_same = False
    if not manifest_same:
        changed.append('audit/results_manifest.json')
    return not changed, changed

python = [sys.executable, '-I', '-B']
driver = str(stage/'density_split_review.py')
status, error = 1, None
try:
    # The review-specific count is frozen with its independently reviewed suite.
    for name, count in (('test_density_split_native.py', 17), ('test_density_split_review.py', 17)):
        prefix = 'legacy' if 'native' in name else 'review'
        report = audit/(prefix+'_stdlib_tests.json')
        checked(python+[str(stage/name), '--stdlib-only', '--report', str(report)], audit/(prefix+'_stdlib_tests.log'), 45)
        tests = read_json(report)
        need(tests.get('pass_') is True and tests.get('tests') == count
             and all(tests.get(k) == 0 for k in ('skips', 'errors', 'failures')), 'metadata suite failed')
    origin_before_ok, _ = origin_snapshot()
    need(origin_before_ok, 'original listed bytes differ before scientific imports')
    report = audit/'science_tests.json'
    checked(python+[str(stage/'test_density_split_native.py'), '--science-only', '--report', str(report),
        '--source-manifest', str(source_path), '--source-sha256', source_pin], audit/'science_tests.log', 90)
    tests = read_json(report)
    need(tests.get('pass_') is True and tests.get('tests') == 6
         and all(tests.get(k) == 0 for k in ('skips', 'errors', 'failures')), 'scientific suite failed')
    checked(python+[driver, 'prepare', '--source-manifest', str(source_path), '--source-sha256', source_pin,
        '--origin-manifest', str(origin_manifest), '--origin-sha256', origin_pin,
        '--out-dir', str(out)], audit/'prepare.log', 150)
    context = out/'review_context.json'; context_pin = sha(context)
    authority = ['--context', str(context), '--sha256', context_pin]
    checked(python+[driver, 'verify', '--runs', str(out), '--fresh']+authority, audit/'verify_fresh.log', 60)
    names = (out/'cases_density_split_review.txt').read_text().splitlines()
    need(names == ['reject_unknown', 'reject_filter', 'reject_pruned'], 'fixed three rejection inputs required')
    for name in names:
        need(deadline-time.monotonic() > 130, 'insufficient time for another single attempt')
        run = plain(out/name)
        need(run.parent == out, 'case outside canonical review output')
        case = read_json(run/'case.json')
        need(case['case'] == name and case['binary_kind'] == 'new'
             and case['exe'] == 'bin/calliope_srmhd_density_split_88304170e869'
             and case['exe_sha256'] == binary_pin and (run/'nproc').read_text() == '4\n', 'case/binary binding differs')
        need(sha(binary) == binary_pin, 'original binary changed')
        write_json(run/'attempt.json', dict(ordinal=len(attempted)+1, native_runs=1,
            declared_exe=case['exe'], resolved_origin_exe=str(binary), exe_sha256=binary_pin,
            input_sha256=sha(run/'calliope.in'), retry=False, expected_rejection=True))
        for folder in ('restart', 'out1d', 'out2d', 'out3d'):
            (run/folder).mkdir()
        for seed in (run/'ic').iterdir():
            with plain(seed).open('rb') as src, (run/'restart'/seed.name).open('xb') as dst:
                shutil.copyfileobj(src, dst)
        with (run/'calliope.in').open('rb') as src, (run/'calliope_run.in').open('xb') as dst:
            shutil.copyfileobj(src, dst)
        command = ['mpirun', '-x', 'LD_LIBRARY_PATH', '-x', 'OMP_NUM_THREADS', '-x', 'OMP_STACKSIZE',
            '--mca', 'coll_hcoll_enable', '0', '--map-by', 'core', '--bind-to', 'core',
            '-n', '4', str(binary), 'calliope_run']
        attempted.append(name)
        result = timed(command, run/'calliope.out.std', 60, cwd=run, reserve=125)
        with (run/'calliope.out.std').open('a') as handle:
            handle.write('wall '+str(math.ceil(result['elapsed_s']))+' s\n')
        native_status = result['status'] if result['status'] >= 0 else 128-result['status']
        with (run/'exit_status').open('x') as handle:
            handle.write('exit '+str(native_status)+'\n')
        write_json(run/'process_exit.json', result)
        need(not result['timed_out'], 'native rejection timed out; no retry')
        checked(python+[driver, 'check', str(run)]+authority, audit/('check_'+name+'.log'), 60)
        need(read_json(run/'postcheck_density_split_review.json').get('pass_') is True, 'rejection postcheck failed')
    checked(python+[driver, 'verify', '--runs', str(out)]+authority, audit/'verify_final.log', 60)
    checked(python+[driver, 'analyze', '--runs', str(out)]+authority, audit/'analyze.log', 110)
    summary = read_json(out/'summary_density_split_review.json')
    need(summary.get('pass_') is True and summary.get('original_workflow_pass') is False
         and summary.get('production_adoption') is False and summary.get('scientific_verdict') == 'not_assessed', 'supplement summary scope/gate failed')
    status = 0
except Exception as exc:
    error = dict(type=type(exc).__name__, message=str(exc)[:240])
unchanged = all(sha(root/name) == digest for name, digest in sources.items())
origin_unchanged, origin_changed = origin_snapshot()
status = status if unchanged and origin_unchanged else 1
write_json(audit/'workflow_exit.json', dict(status=status, error=error, runtime_sources_unchanged=unchanged,
    source_manifest_sha256=source_pin, source_commit=commit, origin_manifest_sha256=origin_pin,
    origin_payload_unchanged=origin_unchanged, origin_payload_files_checked=len(origin_payload), origin_changed=origin_changed,
    native_attempted_cases=attempted, native_solver_runs=len(attempted), normal_native_runs=0,
    build_attempts=0, qsub_calls=0, retry=False, resume=False, original_workflow_pass=False, production_adoption=False))
print('density-split-review workflow exit', status)
raise SystemExit(status)
WORKFLOW
