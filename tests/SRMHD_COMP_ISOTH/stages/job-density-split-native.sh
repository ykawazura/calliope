#!/bin/bash
# One separately approved cpu_4 allocation; never submits or resumes a job.
set -euo pipefail
set -C
die() { echo "density-split-native: $*" >&2; exit 1; }
[[ "${JOB_ID:-}" =~ ^[1-9][0-9]*$ ]] && [ "${NSLOTS:-0}" = 4 ] && [ "${NHOSTS:-0}" = 1 ] || die 'allocated4slots/1host required'
[ "$#" = 0 ] || die 'no arguments accepted'
[ "$(basename "$(pwd -P)")" = calliope_srmhd_density_split_native_20261213 ] || die 'dedicated fresh root required'
for pin in DS_SOURCE_SHA256 DS_AUTH_SHA256 DS_POLICY_SHA256 DS_OLD_SHA256; do
    [[ "${!pin:-}" =~ ^[0-9a-f]{64}$ ]] || die 'external control pins required'
done
[[ "${DS_COMMIT:-}" =~ ^[0-9a-f]{40}$ ]] || die 'approved source commit required'
[ -z "${DRYRUN:-}${MPIRUN:-}${CASES:-}${CASEFILE:-}${ORIGIN:-}${EXE:-}${RESOURCE:-}${PAR:-}${H_RT:-}${BUDGET:-}${PY:-}" ] || die 'inherited workflow overrides forbidden'
PY="${HOME}/work/venv-srmhd/bin/python"
[ -x "$PY" ] || die 'scientific interpreter unavailable'
. /etc/profile.d/modules.sh
module purge
module load cuda/12.3.2 openmpi/5.0.2-gcc fftw/3.3.10-gcc hdf5-parallel/1.14.3/gcc11.4.1 netcdf-parallel/4.9.2/gcc11.4.1
ulimit -s unlimited
export OMP_NUM_THREADS=1 OMP_STACKSIZE=512M OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMPY_MADVISE_HUGEPAGE=0

exec "$PY" -I -B - "$DS_SOURCE_SHA256" "$DS_AUTH_SHA256" "$DS_POLICY_SHA256" "$DS_OLD_SHA256" "$DS_COMMIT" <<'WORKFLOW'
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
        result = {}
        for k, v in items:
            need(k not in result, 'duplicate JSON key'); result[k] = v
        return result
    return json.loads(plain(path).read_text(), object_pairs_hook=pairs,
                      parse_constant=lambda x: (_ for _ in ()).throw(ValueError('nonfinite JSON')))

def write_json(path, value):
    text = json.dumps(value, indent=2, sort_keys=True, allow_nan=False)+'\n'
    with plain(path).open('x') as f:
        f.write(text)

root = plain(Path.cwd())
audit = plain(root/'audit')
stage = root/'tests/SRMHD_COMP_ISOTH/stages'
out = root/'tests/SRMHD_COMP_ISOTH/runs/density_split_native_20261213'
ref = Path(str(out)+'_reference')
source_pin, auth_pin, policy_pin, old_pin, commit = sys.argv[1:]
source_path = audit/'source_sha256.json'
old_path = audit/'old_binary_binding.json'
need(root.name == 'calliope_srmhd_density_split_native_20261213' and audit.is_dir(), 'dedicated root/audit required')
need(not out.exists() and not ref.exists(), 'preserve previous outputs')
for p, pin in ((source_path, source_pin), (audit/'authorization.json', auth_pin),
               (audit/'official_policy.json', policy_pin), (old_path, old_pin)):
    need(sha(p) == pin, 'external authority pin differs')
sources = read_json(source_path)
need(type(sources) is dict and len(sources) == 332, 'fixed full build/runtime source pool required')
for name, digest in sources.items():
    n = PurePosixPath(name)
    need(not n.is_absolute() and n.as_posix() == name and '..' not in n.parts and '\\' not in name,
         'unsafe committed source path')
    need(n.suffix.lower() not in ('.o', '.mod', '.a') and n.name != 'calliope', 'source pool contains compiled input')
    need(type(digest) is str and re.fullmatch('[0-9a-f]{64}', digest) and sha(root/name) == digest,
         'committed source bytes differ')
need(sources.get('tests/SRMHD_COMP_ISOTH/stages/job-density-split-native.sh') == sha(stage/'job-density-split-native.sh'),
     'workflow itself must be source bound')
auth = read_json(audit/'authorization.json')
required = dict(approved=True, mode='density_split_native', max_jobs=1, build_attempts_max=1,
    resource='cpu_4', slots=4, hosts=1, h_rt_s=900, workflow_timeout_s=870,
    points_upper=0.003, core_h_upper=1.0, native_solver_runs_max=24,
    retry=False, resume=False, resource_increase=False, source_commit=commit,
    source_manifest_sha256=source_pin, old_binding_sha256=old_pin)
need(all(auth.get(k) == v for k, v in required.items()), 'explicit matching authorization required')
rules = read_json(audit/'official_policy.json')
need(rules.get('single_actor') is True and rules.get('serialized_scheduler') is True
     and rules.get('source_manifest_sha256') == source_pin, 'single serialized scheduler actor required')
checked = rules.get('checked_unix')
need(type(checked) in (int, float) and 0 <= time.time()-checked < 86400, 'official policy check must be within24h')
write_json(audit/'job_started.json', dict(job_id=int(os.environ['JOB_ID']), source_commit=commit,
    source_manifest_sha256=source_pin, authorization_sha256=auth_pin, policy_sha256=policy_pin,
    old_binding_sha256=old_pin, native_solver_runs_max=24, build_attempts_max=1, workflow_timeout_s=870))
deadline = time.monotonic()+870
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

python = [sys.executable, '-I', '-B']
driver = str(stage/'density_split_native.py')
test = str(stage/'test_density_split_native.py')
build_receipt = audit/'build_density_split.json'
status, error = 1, None
try:
    for phase, count, limit in (('stdlib', 17, 45), ('science', 6, 90)):
        report = audit/(phase+'_tests.json')
        command = python+[test, '--'+phase+'-only', '--report', str(report)]
        if phase == 'science':
            command += ['--source-manifest', str(source_path), '--source-sha256', source_pin]
        checked(command, audit/(phase+'_tests.log'), limit)
        tests = read_json(report)
        need(tests.get('pass_') is True and tests.get('tests') == count
             and all(tests.get(k) == 0 for k in ('skips', 'errors', 'failures')), 'test report failed')
    checked(python+[str(stage/'build_density_split.py'), '--source-manifest', str(source_path),
        '--source-sha256', source_pin, '--commit', commit,
        '--arch-source', '/gs/bs/tgh-26IDS/ua07691/calliope_srmhd_stats_a5a095f/arch/tsubame.in',
        '--arch-sha256', '71b2d5b999dbfd29c5c3afa8aaaf76fbe70da04dabdcbc7269658e09cb6db6e4',
        '--library-root', '/gs/bs/tgh-26IDS/ua07691/p3dfft-est',
        '--work', str(root/('build_density_split_'+commit[:12])),
        '--out-build-receipt', str(build_receipt)], audit/'build_driver.log', 270)
    old = read_json(old_path)
    checked(python+[driver, 'prepare', '--source-manifest', str(source_path), '--source-sha256', source_pin,
        '--build-receipt', str(build_receipt), '--build-sha256', sha(build_receipt),
        '--old-context', str(old_path), '--old-context-sha256', old_pin,
        '--old-exe', old['binary']['path'], '--out-dir', str(out)], audit/'prepare.log', 90)
    manifest = ref/'manifest.json'; manifest_pin = sha(manifest)
    authority = ['--manifest', str(manifest), '--sha256', manifest_pin]
    checked(python+[driver, 'verify', '--runs', str(out), '--fresh']+authority, audit/'verify_fresh.log', 90)
    names = (out/'cases_density_split_native.txt').read_text().splitlines()
    need(len(names) == len(set(names)) == 24, 'fixed24case matrix required')
    for name in names:
        need(re.fullmatch('[A-Za-z0-9_]+', name) and deadline-time.monotonic() > 130,
             'unsafe case or insufficient time for another single attempt')
        run = plain(out/name)
        need(run.parent == out, 'case outside canonical run root')
        case = read_json(run/'case.json')
        need(case['case'] == name and (run/'nproc').read_text() == '4\n', 'case/rank identity differs')
        executable = Path(case['exe'])
        if not executable.is_absolute():
            executable = root/executable
        need(sha(executable) == case['exe_sha256'], 'native executable changed')
        write_json(run/'attempt.json', dict(ordinal=len(attempted)+1, native_runs=1,
            exe_sha256=case['exe_sha256'], input_sha256=sha(run/'calliope.in'), retry=False))
        for folder in ('restart', 'out1d', 'out2d', 'out3d'):
            (run/folder).mkdir()
        for seed in (run/'ic').iterdir():
            with plain(seed).open('rb') as src, (run/'restart'/seed.name).open('xb') as dst:
                shutil.copyfileobj(src, dst)
        with (run/'calliope.in').open('rb') as src, (run/'calliope_run.in').open('xb') as dst:
            shutil.copyfileobj(src, dst)
        command = ['mpirun', '-x', 'LD_LIBRARY_PATH', '-x', 'OMP_NUM_THREADS', '-x', 'OMP_STACKSIZE',
                   '--mca', 'coll_hcoll_enable', '0', '--map-by', 'core', '--bind-to', 'core',
                   '-n', '4', str(executable), 'calliope_run']
        attempted.append(name)
        result = timed(command, run/'calliope.out.std', 90, cwd=run, reserve=125)
        with (run/'calliope.out.std').open('a') as handle:
            handle.write('wall '+str(math.ceil(result['elapsed_s']))+' s\n')
        native_status = result['status'] if result['status'] >= 0 else 128-result['status']
        with (run/'exit_status').open('x') as handle:
            handle.write('exit '+str(native_status)+'\n')
        write_json(run/'process_exit.json', result)
        need(not result['timed_out'], 'native attempt timed out; no retry')
        checked(python+[driver, 'check', str(run)]+authority, audit/('check_'+name+'.log'), 60)
        need(read_json(run/'postcheck_density_split_native.json').get('pass_') is True, 'case postcheck failed')
    checked(python+[driver, 'verify', '--runs', str(out)]+authority, audit/'verify_final.log', 90)
    checked(python+[driver, 'analyze', '--runs', str(out)]+authority, audit/'analyze.log', 110)
    summary = read_json(out/'summary_density_split_native.json')
    need(summary.get('pass_') is True and summary.get('production_adoption') is False
         and summary.get('scientific_verdict') == 'not_assessed', 'summary scope/gate failed')
    status = 0
except Exception as exc:
    error = dict(type=type(exc).__name__, message=str(exc)[:240])
unchanged = all(sha(root/name) == digest for name, digest in sources.items())
status = status if unchanged else 1
write_json(audit/'workflow_exit.json', dict(status=status, error=error, sources_unchanged=unchanged,
    source_manifest_sha256=source_pin, source_commit=commit, native_attempted_cases=attempted,
    native_solver_runs=len(attempted), qsub_calls=0, retry=False, resume=False, production_adoption=False))
print('density-split-native workflow exit', status)
raise SystemExit(status)
WORKFLOW
