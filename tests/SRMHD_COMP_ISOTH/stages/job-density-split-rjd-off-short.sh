#!/bin/bash
# One approved cpu_4 allocation; fixed five-case short RJD-off order, no build/submission/retry.
set -euo pipefail
set -C
die() { echo "density-split-rjd-off-short: $*" >&2; exit 1; }
[[ "${JOB_ID:-}" =~ ^[1-9][0-9]*$ ]] && [ "${NSLOTS:-0}" = 4 ] && [ "${NHOSTS:-0}" = 1 ] || die 'allocated4slots/1host required'
[ "$#" = 0 ] || die 'no arguments accepted'
[ "$(pwd -P)" = /gs/bs/tgh-26IDS/ua07691/calliope_srmhd_density_split_rjd_off_short_20261215 ] || die 'dedicated compute root required'
for pin in DSRS_SOURCE_SHA256 DSRS_AUTH_SHA256 DSRS_POLICY_SHA256; do
    [[ "${!pin:-}" =~ ^[0-9a-f]{64}$ ]] || die 'external control pins required'
done
[[ "${DSRS_COMMIT:-}" =~ ^[0-9a-f]{40}$ ]] || die 'approved runtime commit required'
[ -z "${DRYRUN:-}${MPIRUN:-}${CASES:-}${CASEFILE:-}${ORIGIN:-}${EXE:-}${RESOURCE:-}${PAR:-}${H_RT:-}${BUDGET:-}${PY:-}" ] || die 'inherited workflow overrides forbidden'
PY="${HOME}/work/venv-srmhd/bin/python"
[ -x "$PY" ] || die 'scientific interpreter unavailable'
. /etc/profile.d/modules.sh
module purge
module load cuda/12.3.2 openmpi/5.0.2-gcc fftw/3.3.10-gcc hdf5-parallel/1.14.3/gcc11.4.1 netcdf-parallel/4.9.2/gcc11.4.1
ulimit -s unlimited
export OMP_NUM_THREADS=1 OMP_STACKSIZE=512M OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMPY_MADVISE_HUGEPAGE=0

exec "$PY" -I -B - "$DSRS_SOURCE_SHA256" "$DSRS_AUTH_SHA256" "$DSRS_POLICY_SHA256" "$DSRS_COMMIT" <<'WORKFLOW'
from pathlib import Path, PurePosixPath
import hashlib
import importlib.util
import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import time

workflow_started = time.monotonic()
deadline = workflow_started+840

def need(ok, message):
    if not ok:
        raise ValueError(message)

def plain(path):
    p = Path(os.path.abspath(path))
    need(not any(q.is_symlink() for q in (p, *p.parents)), 'aliased control/output path')
    return p

def sha(path):
    p = plain(path); need(p.is_file(), 'regular artifact required')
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
    with plain(path).open('x') as f:
        f.write(json.dumps(value, indent=2, sort_keys=True, allow_nan=False)+'\n')

root = plain(Path.cwd())
need(root == Path('/gs/bs/tgh-26IDS/ua07691/calliope_srmhd_density_split_rjd_off_short_20261215'), 'new isolated root required')
audit = plain(root/'audit')
stage = root/'tests/SRMHD_COMP_ISOTH/stages'
out = root/'tests/SRMHD_COMP_ISOTH/runs/density_split_rjd_off_short_20261215'
binary = plain('/gs/bs/tgh-26IDS/ua07691/calliope_srmhd_density_split_native_20261213/bin/calliope_srmhd_density_split_88304170e869')
binary_pin = 'fb583c94e2d58332cc98c340c9403f7cbc559e7622880db98d9641b656e92169'
source_pin, auth_pin, policy_pin, commit = sys.argv[1:]
source_path = audit/'source_sha256.json'
need(audit.is_dir() and not out.exists(), 'fresh audit/output required')
for p, pin in ((source_path, source_pin), (audit/'authorization.json', auth_pin),
               (audit/'official_policy.json', policy_pin)):
    need(sha(p) == pin, 'external authority pin differs')
sources = read_json(source_path)
need(type(sources) is dict and len(sources) == 356, 'fixed356-leaf runtime source pool required')
for name, digest in sources.items():
    n = PurePosixPath(name)
    need(not n.is_absolute() and n.as_posix() == name and '..' not in n.parts and '\\' not in name,
         'unsafe runtime source name')
    need(n.suffix.lower() not in ('.o', '.mod', '.a') and n.name != 'calliope', 'compiled input in source pool')
    need(type(digest) is str and re.fullmatch('[0-9a-f]{64}', digest) and sha(root/name) == digest,
         'committed runtime source changed')
need(sources.get('tests/SRMHD_COMP_ISOTH/stages/job-density-split-rjd-off-short.sh') == sha(stage/'job-density-split-rjd-off-short.sh'), 'workflow source must be bound')
new_names = ('density_split_rjd_off_short.py', 'density_split_rjd_off_short_spec.json',
             'test_density_split_rjd_off_short.py', 'job-density-split-rjd-off-short.sh')
need(all('tests/SRMHD_COMP_ISOTH/stages/'+n in sources for n in new_names),
     'all four new sources must be bound before import')
auth = read_json(audit/'authorization.json')
required = dict(approved=True, mode='density_split_rjd_off_short', max_jobs=1, build_attempts_max=0,
    resource='cpu_4', slots=4, hosts=1, h_rt_s=900, workflow_timeout_s=840,
    points_upper=0.003, core_h_upper='1', native_solver_runs_max=5, native_advanced_steps_max=992,
    retry=False, resume=False, resource_increase=False, source_commit=commit,
    source_manifest_sha256=source_pin)
need(all(auth.get(k) == v for k, v in required.items()), 'explicit matching authorization required')
rules = read_json(audit/'official_policy.json')
need(rules.get('pass_') is True and rules.get('single_actor') is True and rules.get('serialized_scheduler') is True
     and rules.get('source_manifest_sha256') == source_pin, 'one serialized scheduler actor required')
need(all(rules.get(k) == v for k, v in dict(resource='cpu_4', slots=4, hosts=1,
     h_rt_s=900, core_h_upper='1', points_upper=0.003).items()), 'policy resource/charge scope differs')
checked_unix = rules.get('checked_unix')
need(type(checked_unix) in (int, float) and 0 <= time.time()-checked_unix < 86400, 'official policy check must be within24h')
need(sha(binary) == binary_pin and os.access(binary, os.X_OK), 'pinned existing binary unavailable')
write_json(audit/'job_started.json', dict(job_id=int(os.environ['JOB_ID']), source_commit=commit,
    source_manifest_sha256=source_pin, authorization_sha256=auth_pin, policy_sha256=policy_pin,
    native_solver_runs_max=5, native_advanced_steps_max=992, build_attempts_max=0, workflow_timeout_s=840))
attempted = []
planned_steps = 0

def timed(argv, log, maximum, *, cwd=root, reserve=20):
    remaining = min(maximum, deadline-time.monotonic()-reserve)
    need(remaining > 0, 'shared workflow deadline exhausted')
    started = time.monotonic()
    with plain(log).open('x') as handle:
        child, pending = None, None
        def stop_group():
            try:
                os.killpg(child.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            try:
                child.wait(timeout=2)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(child.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                child.wait()
        def cancel(signum, frame):
            nonlocal pending
            if child is None:
                pending = signum
                return
            stop_group()
            raise SystemExit(128+signum)
        old_term = signal.signal(signal.SIGTERM, cancel)
        old_int = signal.signal(signal.SIGINT, cancel)
        try:
            child = subprocess.Popen(argv, cwd=cwd, stdout=handle, stderr=subprocess.STDOUT, start_new_session=True)
            if pending is not None:
                cancel(pending, None)
            timed_out = False
            try:
                status = child.wait(timeout=remaining)
            except subprocess.TimeoutExpired:
                timed_out = True
                stop_group()
                status = 124
        finally:
            signal.signal(signal.SIGTERM, old_term)
            signal.signal(signal.SIGINT, old_int)
    return dict(status=status, timed_out=timed_out, elapsed_s=time.monotonic()-started)

def checked(argv, log, maximum):
    result = timed(argv, log, maximum)
    write_json(audit/(log.stem+'_phase.json'), result)
    need(result['status'] == 0 and not result['timed_out'], 'phase failed: '+log.name)
    return result

python = [sys.executable, '-I', '-B']
driver = str(stage/'density_split_rjd_off_short.py')
status, error = 1, None
origin_snapshot = None
module = None
try:
    need(deadline-time.monotonic() > 200, 'startup exhausted shared workflow budget')
    module_spec = importlib.util.spec_from_file_location('_density_split_dt_workflow', driver)
    module = importlib.util.module_from_spec(module_spec); module_spec.loader.exec_module(module)
    origin_snapshot = module.authenticate_origins()
    need(deadline-time.monotonic() > 200, 'origin authentication exhausted shared workflow budget')
    write_json(audit/'origin_snapshot.json', origin_snapshot)
    legacy_report = audit/'legacy_stdlib_tests.json'
    checked(python+[str(stage/'test_density_split_native.py'), '--stdlib-only', '--report', str(legacy_report)],
            audit/'legacy_stdlib_tests.log', 45)
    legacy_tests = read_json(legacy_report)
    need(legacy_tests.get('pass_') is True and legacy_tests.get('tests') == 17
         and all(legacy_tests.get(k) == 0 for k in ('skips', 'errors', 'failures')), 'legacy metadata suite failed')
    report = audit/'stdlib_tests.json'
    checked(python+[str(stage/'test_density_split_rjd_off_short.py'), '--stdlib-only', '--report', str(report)],
            audit/'stdlib_tests.log', 45)
    tests = read_json(report)
    need(tests.get('pass_') is True and type(tests.get('tests')) is int and tests['tests'] == 24
         and all(tests.get(k) == 0 for k in ('skips', 'errors', 'failures')), 'metadata suite failed')
    checked(python+[driver, 'prepare', '--source-manifest', str(source_path), '--source-sha256', source_pin,
        '--out-dir', str(out)], audit/'prepare.log', 180)
    context = out/'rjd_off_short_context.json'; context_pin = sha(context)
    authority = ['--context', str(context), '--sha256', context_pin]
    checked(python+[driver, 'verify', '--runs', str(out), '--fresh']+authority, audit/'verify_fresh.log', 60)
    names = (out/'cases_density_split_rjd_off_short.txt').read_text().splitlines()
    need(names == ['short_n32', 'short_n64', 'short_n128', 'short_n256', 'short_n512'], 'fixed five-case short RJD-off order required')
    for name in names:
        checked(python+[driver, 'verify', '--runs', str(out)]+authority,
                audit/('verify_before_'+name+'.log'), 60)
        run = plain(out/name)
        need(run.parent == out, 'case outside canonical output')
        case = read_json(run/'case.json')
        nstep = int(name.rsplit('_n', 1)[1])
        dt_div = nstep*8
        need(case['case'] == name and case['N'] == 64 and case['nstep'] == nstep
             and case['dt_div'] == dt_div and case['dt'] == 0.003960252611094006/dt_div
             and case['t_end'] == nstep*case['dt'] == 0.003960252611094006/8
             and case['forcing'] is False and case['reg_on'] is False and case['budget_columns'] == 22
             and case['density_diffusion_form'] == 'split_D' and (run/'nproc').read_text() == '4\n',
             'case/clock/grid binding differs')
        maximum = {32:60, 64:60, 128:90, 256:150, 512:240}[nstep]
        tail_reserve = 200 if name == names[-1] else 80
        need(deadline-time.monotonic() > maximum+tail_reserve, 'insufficient shared time for another attempt and remaining checks')
        need(sha(binary) == binary_pin, 'original binary changed')
        # Every preceding coarse-to-fine case has already passed its check.
        need(len(attempted) < 5 and planned_steps+nstep <= 992, 'native allocation exceeded')
        write_json(run/'attempt.json', dict(ordinal=len(attempted)+1, native_runs=1,
            resolved_origin_exe=str(binary), exe_sha256=binary_pin, nstep=nstep,
            input_sha256=sha(run/'calliope.in'), retry=False, independent_zero_origin=True))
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
        attempted.append(name); planned_steps += nstep
        result = timed(command, run/'calliope.out.std', maximum, cwd=run, reserve=tail_reserve)
        with (run/'calliope.out.std').open('a') as handle:
            handle.write('wall '+str(math.ceil(result['elapsed_s']))+' s\n')
        native_status = result['status'] if result['status'] >= 0 else 128-result['status']
        with (run/'exit_status').open('x') as handle:
            handle.write('exit '+str(native_status)+'\n')
        write_json(run/'process_exit.json', result)
        # Preserve failed raw output, run a bounded diagnostic, then stop without retry.
        check_result = timed(python+[driver, 'check', str(run)]+authority,
                             audit/('check_'+name+'.log'), 60)
        write_json(audit/('check_'+name+'_phase.json'), check_result)
        postcheck = read_json(run/'postcheck_density_split_rjd_off_short.json')
        need(not result['timed_out'] and native_status == 0 and check_result['status'] == 0
             and not check_result['timed_out'] and postcheck.get('pass_') is True,
             'native/check failed; later cases are not attempted')
    checked(python+[driver, 'verify', '--runs', str(out)]+authority, audit/'verify_final.log', 30)
    checked(python+[driver, 'analyze', '--runs', str(out)]+authority, audit/'analyze.log', 90)
    summary = read_json(out/'summary_density_split_rjd_off_short.json')
    need(summary.get('pass_') is True and summary.get('production_adoption') is False
         and summary.get('native_runs_observed') == 5 and summary.get('build_executions') == 0
         and summary.get('forcing') is False and summary.get('same_common_terminal_time') is True
         and summary.get('RJD_disabled') is True
         and summary.get('secondary_triple') == ['short_n32','short_n64','short_n128'] and summary.get('old_off_reference_reused') is True
         and summary.get('middle_triple') == ['short_n64','short_n128','short_n256']
         and summary.get('primary_triple') == ['short_n128','short_n256','short_n512']
         and summary.get('scientific_verdict') == 'not_assessed', 'summary scope/gate failed')
    status = 0
except (Exception, SystemExit) as exc:
    error = dict(type=type(exc).__name__, message=str(exc)[:240])
changed_sources = []
for name, digest in sources.items():
    try:
        same = sha(root/name) == digest
    except (OSError, ValueError):
        same = False
    if not same:
        changed_sources.append(name)
unchanged = not changed_sources
origin_unchanged = False
try:
    need(origin_snapshot is not None and module is not None, 'origin authentication was not completed')
    origin_result = module.verify_origin_snapshot(origin_snapshot)
    origin_unchanged = origin_result.get('pass_') is True
    write_json(audit/'origin_after.json', origin_result)
    need(origin_unchanged, 'selected origin leaves changed')
except Exception as exc:
    if error is None:
        error = dict(type=type(exc).__name__, message=str(exc)[:240])
try:
    final_binary_unchanged = sha(binary) == binary_pin
except (OSError, ValueError):
    final_binary_unchanged = False
elapsed = time.monotonic()-workflow_started
within_deadline = elapsed <= 840
status = status if unchanged and origin_unchanged and final_binary_unchanged and within_deadline else 1
write_json(audit/'workflow_exit.json', dict(status=status, error=error, runtime_sources_unchanged=unchanged,
    source_manifest_sha256=source_pin, source_commit=commit,
    changed_runtime_sources=changed_sources,
    workflow_elapsed_s=elapsed, within_workflow_deadline=within_deadline,
    original_binary_unchanged=final_binary_unchanged,
    origin_selected_leaves_unchanged=origin_unchanged,
    native_attempted_cases=attempted, native_solver_runs=len(attempted), native_planned_steps=planned_steps,
    unattempted_cases=names[len(attempted):] if 'names' in globals() else None,
    build_attempts=0, qsub_calls=0, retry=False, resume=False, resource_increase=False,
    original_trajectory_continuation=False, production_adoption=False))
print('density-split-rjd-off-short workflow exit', status)
raise SystemExit(status)
WORKFLOW
