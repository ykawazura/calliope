#!/bin/bash
# One bounded native0 analysis allocation; no build, model evolution, submission or retry.
set -euo pipefail
set -C
die() { echo "modal-order: $*" >&2; exit 1; }
[[ "${JOB_ID:-}" =~ ^[1-9][0-9]*$ ]] && [ "${NSLOTS:-0}" = 4 ] && [ "${NHOSTS:-0}" = 1 ] || die 'allocated4slots/1host required'
[ "$#" = 0 ] || die 'no arguments accepted'
[ "$(pwd -P)" = /gs/bs/tgh-26IDS/ua07691/calliope_srmhd_modal_order_20261215 ] || die 'dedicated compute root required'
for pin in MODO_SOURCE_SHA256 MODO_AUTH_SHA256 MODO_POLICY_SHA256; do
    [[ "${!pin:-}" =~ ^[0-9a-f]{64}$ ]] || die 'external control pins required'
done
[[ "${MODO_COMMIT:-}" =~ ^[0-9a-f]{40}$ ]] || die 'approved runtime commit required'
[ -z "${DRYRUN:-}${MPIRUN:-}${CASES:-}${CASEFILE:-}${ORIGIN:-}${EXE:-}${RESOURCE:-}${PAR:-}${H_RT:-}${BUDGET:-}${PY:-}" ] || die 'inherited workflow overrides forbidden'
PY="${HOME}/work/venv-srmhd/bin/python"
[ -x "$PY" ] || die 'scientific interpreter unavailable'
. /etc/profile.d/modules.sh
module purge
module load cuda/12.3.2 openmpi/5.0.2-gcc fftw/3.3.10-gcc hdf5-parallel/1.14.3/gcc11.4.1 netcdf-parallel/4.9.2/gcc11.4.1
ulimit -s unlimited
export OMP_NUM_THREADS=1 OMP_STACKSIZE=512M OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMPY_MADVISE_HUGEPAGE=0
exec "$PY" -I -B - "$MODO_SOURCE_SHA256" "$MODO_AUTH_SHA256" "$MODO_POLICY_SHA256" "$MODO_COMMIT" <<'WORKFLOW'
from pathlib import Path, PurePosixPath
import hashlib
import importlib.util
import json
import math
import os
import re
import signal
import subprocess
import sys
import time
workflow_started=time.monotonic()
deadline=workflow_started+240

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

root=plain(Path.cwd())
need(root==Path('/gs/bs/tgh-26IDS/ua07691/calliope_srmhd_modal_order_20261215'),'new isolated root required')
audit=plain(root/'audit');stage=root/'tests/SRMHD_COMP_ISOTH/stages'
out=root/'tests/SRMHD_COMP_ISOTH/runs/modal_order_20261215'
source_pin,auth_pin,policy_pin,commit=sys.argv[1:]
source_path=audit/'source_sha256.json'
need(audit.is_dir() and not out.exists(),'fresh audit/output required')
for p,pin in ((source_path,source_pin),(audit/'authorization.json',auth_pin),(audit/'official_policy.json',policy_pin)):
    need(sha(p)==pin,'external authority pin differs')
sources=read_json(source_path)
need(type(sources) is dict and len(sources)==360,'fixed360-leaf runtime source pool required')
for name,digest in sources.items():
    n=PurePosixPath(name)
    need(not n.is_absolute() and n.as_posix()==name and '..' not in n.parts and '\\' not in name,'unsafe runtime source name')
    need(n.suffix.lower() not in ('.o','.mod','.a') and n.name!='calliope','compiled input in source pool')
    need(type(digest) is str and re.fullmatch('[0-9a-f]{64}',digest) and sha(root/name)==digest,'committed runtime source changed')
new_names=('modal_order.py','modal_order_spec.json','test_modal_order.py','job-modal-order.sh')
need(all('tests/SRMHD_COMP_ISOTH/stages/'+n in sources for n in new_names),'all new4 must be bound before import')
need(sources.get('tests/SRMHD_COMP_ISOTH/stages/job-modal-order.sh')==sha(stage/'job-modal-order.sh'),'workflow source must be bound')
auth=read_json(audit/'authorization.json')
required=dict(approved=True,mode='modal_order',max_jobs=1,resource='cpu_4',slots=4,hosts=1,h_rt_s=300,
    workflow_timeout_s=240,points_upper=.001,core_h_upper='1/3',native_solver_runs_max=0,
    native_advanced_steps_max=0,build_attempts_max=0,analysis_executions_max=1,selftest_executions_max=1,
    retry=False,resume=False,resource_increase=False,source_commit=commit,source_manifest_sha256=source_pin)
need(all(auth.get(k)==v for k,v in required.items()),'explicit matching authorization required')
rules=read_json(audit/'official_policy.json')
need(rules.get('pass_') is True and rules.get('single_actor') is True and rules.get('serialized_scheduler') is True
    and rules.get('source_manifest_sha256')==source_pin,'one serialized scheduler actor required')
need(all(rules.get(k)==v for k,v in dict(resource='cpu_4',slots=4,hosts=1,h_rt_s=300,core_h_upper='1/3',points_upper=.001).items()),'policy resource/charge scope differs')
stamp=rules.get('checked_unix')
need(type(stamp) in (int,float) and 0<=time.time()-stamp<86400,'official policy check within24h required')
write_json(audit/'job_started.json',dict(job_id=int(os.environ['JOB_ID']),source_commit=commit,
    source_manifest_sha256=source_pin,authorization_sha256=auth_pin,policy_sha256=policy_pin,
    native_solver_runs_max=0,native_advanced_steps_max=0,build_attempts_max=0,
    analysis_executions_max=1,selftest_executions_max=1,workflow_timeout_s=240))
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

def checked(argv, log, maximum, reserve=20):
    result = timed(argv, log, maximum, reserve=reserve)
    write_json(audit/(log.stem+'_phase.json'), result)
    need(result['status'] == 0 and not result['timed_out'], 'phase failed: '+log.name)
    return result

python=[sys.executable,'-I','-B'];driver=str(stage/'modal_order.py')
status,error=1,None
module,origin_snapshot=None,None
analysis_attempts,selftest_attempts=0,0
try:
    need(deadline-time.monotonic()>40,'startup exhausted shared workflow budget')
    sp=importlib.util.spec_from_file_location('_modal_workflow',driver)
    module=importlib.util.module_from_spec(sp);sp.loader.exec_module(module)
    origin_snapshot=module.authenticate_origins()
    write_json(audit/'origin_snapshot.json',origin_snapshot)
    report=audit/'stdlib_tests.json'
    checked(python+[str(stage/'test_modal_order.py'),'--stdlib-only','--report',str(report)],audit/'stdlib_tests.log',30,reserve=40)
    tests=read_json(report)
    need(tests.get('pass_') is True and tests.get('tests')==24 and all(tests.get(k)==0 for k in ('skips','errors','failures')),'metadata suite failed')
    checked(python+[driver,'prepare','--source-manifest',str(source_path),'--source-sha256',source_pin,'--out-dir',str(out)],audit/'prepare.log',30,reserve=40)
    context=out/'modal_order_context.json';context_pin=sha(context)
    authority=['--context',str(context),'--sha256',context_pin]
    checked(python+[driver,'verify','--runs',str(out),'--fresh']+authority,audit/'verify_fresh.log',20,reserve=40)
    need(deadline-time.monotonic()>30+40,'insufficient shared time for selftest and verification reserve')
    selftest_attempts+=1
    checked(python+[driver,'selftest','--runs',str(out)]+authority,audit/'selftest.log',30,reserve=40)
    test=read_json(out/'selftest_modal_order.json')
    need(test.get('pass_') is True and test.get('tests')==8 and test.get('expected_tests')==8
        and test.get('skips')==0 and test.get('native_solver_runs')==0 and test.get('build_executions')==0,
        'complete eight Fourier fixtures required')
    need(deadline-time.monotonic()>120+40,'insufficient shared time for single analysis and final reserve')
    analysis_attempts+=1
    checked(python+[driver,'analyze','--runs',str(out)]+authority,audit/'analyze.log',120,reserve=40)
    summary=read_json(out/'summary_modal_order.json')
    need(summary.get('pass_') is True and summary.get('native_solver_runs')==0 and summary.get('build_executions')==0
        and summary.get('analysis_executions')==1 and summary.get('cases_decoded')==10
        and summary.get('pair_count')==8 and summary.get('triple_count')==6
        and summary.get('scientific_verdict')=='not_assessed' and summary.get('production_adoption') is False,
        'analysis scope/gate differs')
    checked(python+[driver,'verify','--runs',str(out)]+authority,audit/'verify_final.log',20,reserve=20)
    status=0
except (Exception,SystemExit) as exc:
    error=dict(type=type(exc).__name__,message=str(exc)[:240])
changed=[]
for name,digest in sources.items():
    try:same=sha(root/name)==digest
    except (OSError,ValueError):same=False
    if not same:changed.append(name)
origin_unchanged=False
try:
    need(module is not None and origin_snapshot is not None,'origin authentication was not completed')
    result=module.verify_origin_snapshot(origin_snapshot)
    write_json(audit/'origin_after.json',result);origin_unchanged=result.get('pass_') is True
except Exception as exc:
    if error is None:error=dict(type=type(exc).__name__,message=str(exc)[:240])
elapsed=time.monotonic()-workflow_started
within=elapsed<=240
status=status if not changed and origin_unchanged and within else 1
write_json(audit/'workflow_exit.json',dict(status=status,error=error,source_commit=commit,
    source_manifest_sha256=source_pin,changed_runtime_sources=changed,runtime_sources_unchanged=not changed,
    origin_selected_leaves_unchanged=origin_unchanged,workflow_elapsed_s=elapsed,within_workflow_deadline=within,
    native_solver_runs=0,native_planned_steps=0,build_attempts=0,analysis_executions=analysis_attempts,
    selftest_executions=selftest_attempts,qsub_calls=0,retry=False,resume=False,resource_increase=False,
    original_trajectory_continuation=False,production_adoption=False))
print('modal-order workflow exit',status)
raise SystemExit(status)
WORKFLOW
