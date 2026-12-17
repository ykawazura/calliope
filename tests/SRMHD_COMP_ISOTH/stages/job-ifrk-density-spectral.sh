#!/bin/bash
# One approved cpu_4 allocation; one toy build/run, no submission or retry.
set -euo pipefail
set -C
die() { echo "ifrk-density-spectral: $*" >&2; exit 1; }
[[ "${JOB_ID:-}" =~ ^[1-9][0-9]*$ ]] && [ "${NSLOTS:-0}" = 4 ] && [ "${NHOSTS:-0}" = 1 ] || die 'allocated4slots/1host required'
[ "$#" = 0 ] || die 'no arguments accepted'
[ "$(pwd -P)" = /gs/bs/tgh-26IDS/ua07691/calliope_srmhd_ifrk_density_spectral_20261214 ] || die 'dedicated compute root required'
for pin in IFDS_SOURCE_SHA256 IFDS_AUTH_SHA256 IFDS_POLICY_SHA256; do
    [[ "${!pin:-}" =~ ^[0-9a-f]{64}$ ]] || die 'external control pins required'
done
[[ "${IFDS_COMMIT:-}" =~ ^[0-9a-f]{40}$ ]] || die 'approved runtime commit required'
[ -z "${DRYRUN:-}${MPIRUN:-}${CASES:-}${CASEFILE:-}${ORIGIN:-}${EXE:-}${RESOURCE:-}${PAR:-}${H_RT:-}${BUDGET:-}${PY:-}${FC:-}${FFLAGS:-}${OMPI_FC:-}" ] || die 'inherited workflow overrides forbidden'
PY="${HOME}/work/venv-srmhd/bin/python"
[ -x "$PY" ] || die 'scientific interpreter unavailable'
. /etc/profile.d/modules.sh
module purge
module load cuda/12.3.2 openmpi/5.0.2-gcc
ulimit -s unlimited
export OMP_NUM_THREADS=1 OMP_STACKSIZE=512M OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMPY_MADVISE_HUGEPAGE=0

exec "$PY" -I -B - "$IFDS_SOURCE_SHA256" "$IFDS_AUTH_SHA256" "$IFDS_POLICY_SHA256" "$IFDS_COMMIT" <<'WORKFLOW'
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

def timed(argv, log, maximum, *, cwd=None, reserve=20):
    if cwd is None:
        cwd = root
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

root=plain(Path.cwd())
need(root==Path('/gs/bs/tgh-26IDS/ua07691/calliope_srmhd_ifrk_density_spectral_20261214'),'dedicated spectral root required')
audit=plain(root/'audit');stage=root/'tests/SRMHD_COMP_ISOTH/stages'
out=root/'tests/SRMHD_COMP_ISOTH/runs/ifrk_density_spectral_20261214'
source_pin,auth_pin,policy_pin,commit=sys.argv[1:]
source_path=audit/'source_sha256.json'
for path,pin in ((source_path,source_pin),(audit/'authorization.json',auth_pin),(audit/'official_policy.json',policy_pin)):
    need(sha(path)==pin,'external control pin differs')
sources=read_json(source_path)
wanted={'src/advance_common.F90','src/model/SRMHD_COMP_ISOTH/advance.F90'}|{'tests/SRMHD_COMP_ISOTH/stages/'+n for n in (
    'ifrk_density_spectral.F90','ifrk_density_spectral.py','ifrk_density_spectral_spec.json','test_ifrk_density_spectral.py','job-ifrk-density-spectral.sh')}
need(type(sources) is dict and len(sources)==7 and set(sources)==wanted,'exact7 runtime source files required')
for name,pin in sources.items():
    n=PurePosixPath(name)
    need(not n.is_absolute() and n.as_posix()==name and '..' not in n.parts and '\\' not in name,'unsafe source path')
    need(type(pin) is str and re.fullmatch('[0-9a-f]{64}',pin) and sha(root/name)==pin,'runtime source changed')
auth=read_json(audit/'authorization.json')
caps=dict(approved=True,mode='ifrk_density_spectral',max_jobs=1,resource='cpu_4',slots=4,hosts=1,
    h_rt_s=300,workflow_timeout_s=240,points_upper=.001,core_h_upper='1/3',
    compile_attempts_max=1,native_runs_max=1,toy_cases_max=58,toy_steps_max=25312,
    MHD_solver_runs_max=0,retry=False,resume=False,resource_increase=False,
    source_commit=commit,source_manifest_sha256=source_pin)
need(all(auth.get(k)==v for k,v in caps.items()),'explicit matching spectral authorization required')
policy=read_json(audit/'official_policy.json')
need(policy.get('pass_') is True and policy.get('single_actor') is True and policy.get('serialized_scheduler') is True
     and policy.get('source_manifest_sha256')==source_pin,'policy scope differs')
need(all(policy.get(k)==caps[k] for k in ('resource','slots','hosts','h_rt_s','points_upper','core_h_upper')),'policy caps differ')
stamp=policy.get('checked_unix')
need(type(stamp) in (int,float) and 0<=time.time()-stamp<86400,'policy must be checked within24h')
need(audit.is_dir() and not out.exists(),'fresh audit/output required')
write_json(audit/'job_started.json',dict(job_id=int(os.environ['JOB_ID']),source_commit=commit,
    source_manifest_sha256=source_pin,authorization_sha256=auth_pin,policy_sha256=policy_pin,
    workflow_timeout_s=240,compile_attempts_max=1,native_runs_max=1,toy_cases_max=58,
    toy_steps_max=25312,MHD_solver_runs_max=0))
python=[sys.executable,'-I','-B'];driver=str(stage/'ifrk_density_spectral.py')
compiles=0;native_runs=0;status=1;error=None

def phase(argv,log,maximum,*,cwd=root,reserve=10):
    result=timed(argv,log,maximum,cwd=cwd,reserve=reserve)
    write_json(audit/(log.stem+'_phase.json'),result)
    need(result['status']==0 and not result['timed_out'],'phase failed: '+log.name)
    return result

try:
    report=audit/'stdlib_tests.json'
    phase(python+[str(stage/'test_ifrk_density_spectral.py'),'--stdlib-only','--report',str(report)],
          audit/'stdlib_tests.log',30)
    tests=read_json(report)
    need(tests.get('pass_') is True and tests.get('tests')==20
         and all(tests.get(k)==0 for k in ('skips','errors','failures')),'metadata suite failed')
    phase(python+[driver,'prepare','--source-manifest',str(source_path),'--source-sha256',source_pin,
          '--out-dir',str(out)],audit/'prepare.log',30)
    context=out/'spectral_context.json';context_pin=sha(context)
    authority=['--context',str(context),'--sha256',context_pin]
    phase(python+[driver,'verify']+authority,audit/'verify_before_compile.log',20)
    need(deadline-time.monotonic()>205,'insufficient budget for compile/native/analysis')
    compiler=shutil.which('mpif90')
    need(compiler is not None and Path(compiler).is_absolute() and os.access(compiler,os.X_OK),'fixed compiler wrapper unavailable')
    phase([compiler,'--version'],audit/'compiler_version.log',10)
    spec=read_json(stage/'ifrk_density_spectral_spec.json')
    flags=['-O2','-fno-fast-math','-ffp-contract=off','-fcheck=all','-ffpe-trap=invalid,zero,overflow',
           '-ffree-line-length-none','-I.','ifrk_density_spectral.F90','-o','ifrk_density_spectral']
    need(spec['compiler']['command']=='mpif90' and spec['compiler']['flags']==flags,'fixed diagnostic flags differ')
    command=[compiler]+flags
    write_json(out/'build_attempt.json',dict(ordinal=1,compile_attempts=1,argv=command,
        source_sha256=sha(out/'ifrk_density_spectral.F90'),include_sha256=sha(out/'ifrk_source_methods.inc'),density_include_sha256=sha(out/'density_source_methods.inc'),retry=False))
    compiles+=1
    result=timed(command,audit/'compile.log',60,cwd=out,reserve=135)
    exe=out/'ifrk_density_spectral'
    receipt=dict(result,argv=command,source_sha256=sha(out/'ifrk_density_spectral.F90'),
        include_sha256=sha(out/'ifrk_source_methods.inc'),density_include_sha256=sha(out/'density_source_methods.inc'),exe_sha256=sha(exe) if exe.is_file() else None,
        compiler_resolved_sha256=hashlib.sha256(Path(compiler).resolve().read_bytes()).hexdigest())
    write_json(out/'compile.json',receipt)
    need(result['status']==0 and not result['timed_out'] and exe.is_file() and os.access(exe,os.X_OK),'single compile failed')
    phase(python+[driver,'verify']+authority,audit/'verify_before_native.log',20,reserve=115)
    need(deadline-time.monotonic()>115,'insufficient budget for native and analysis')
    input_pin=sha(out/'spectral_cases.dat');exe_pin=sha(exe)
    write_json(out/'attempt.json',dict(compile_attempts=1,native_runs=1,planned_toy_steps=25312,
        input_sha256=input_pin,exe_sha256=exe_pin,retry=False))
    native_runs+=1
    result=timed([str(exe)],out/'native.log',60,cwd=out,reserve=55)
    write_json(out/'process_exit.json',dict(result,exe_sha256=exe_pin,input_sha256=input_pin))
    # A bounded analysis also preserves incomplete/failed native evidence; no second compile/run.
    analysis=timed(python+[driver,'analyze']+authority,audit/'analyze.log',45,reserve=10)
    write_json(audit/'analyze_phase.json',analysis)
    report=read_json(out/'analysis.json')
    need(result['status']==0 and not result['timed_out'] and analysis['status']==0
         and not analysis['timed_out'] and report.get('pass_') is True
         and report.get('production_adoption') is False,'native/diagnostic analysis failed')
    need(sha(exe)==exe_pin and sha(out/'spectral_cases.dat')==input_pin,'native executable/input changed')
    status=0
except (Exception,SystemExit) as exc:
    error=dict(type=type(exc).__name__,message=str(exc)[:240])
changed=[]
for name,pin in sources.items():
    try:same=sha(root/name)==pin
    except (OSError,ValueError):same=False
    if not same:changed.append(name)
elapsed=time.monotonic()-workflow_started
within=elapsed<=240
status=status if not changed and within else 1
write_json(audit/'workflow_exit.json',dict(status=status,error=error,source_commit=commit,
    source_manifest_sha256=source_pin,runtime_sources_unchanged=not changed,changed_sources=changed,
    compile_attempts=compiles,native_runs=native_runs,MHD_solver_runs=0,retry=False,resume=False,
    resource_increase=False,workflow_elapsed_s=elapsed,within_workflow_deadline=within,
    production_adoption=False,scientific_verdict='not_assessed'))
print('ifrk-density-spectral workflow exit',status)
raise SystemExit(status)

WORKFLOW
