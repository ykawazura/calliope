#!/bin/bash
# Inside one separately approved allocation only. No submission, retry or resume.
set -euo pipefail
set -C
die() { echo "driven-common-dt-native: $*" >&2; exit 1; }
[[ "${JOB_ID:-}" =~ ^[1-9][0-9]*$ ]] && [ "${NSLOTS:-0}" = 4 ] && [ "${NHOSTS:-0}" = 1 ] || die 'allocated4slots/1host required'
root=$(pwd -P); audit=$root/audit
workflow=tests/SRMHD_COMP_ISOTH/stages/driven_common_dt_native.py
tests=tests/SRMHD_COMP_ISOTH/stages/test_driven_common_dt_native.py
runner=tests/SRMHD_COMP_ISOTH/stages/job-tsubame-cpu.sh
runs=$root/tests/SRMHD_COMP_ISOTH/runs/driven_dyadic_dt_20261210
casefile=$runs/cases_driven_dyadic_dt.txt
exe=bin/calliope_srmhd_bmean_3f559fe223b5
BASE_MANIFEST=${BASE_MANIFEST:?frozen334 manifest required}
BASE_SHA256=${BASE_SHA256:?external frozen334 pin required}
EXTENSION_MANIFEST=${EXTENSION_MANIFEST:?extension3 manifest required}
EXTENSION_SHA256=${EXTENSION_SHA256:?external extension3 pin required}
PY=${PY:-${HOME}/work/venv-srmhd/bin/python}
[ "$BASE_SHA256" = 7a55fb938cf4cb1905e6ed916b048fdceea5865b8f779082efd443bd566a4f1d ] || die 'fixed successful preflight source required'
[[ "$EXTENSION_SHA256" =~ ^[0-9a-f]{64}$ ]] || die 'invalid extension authority'
[ -d "$audit" ] && [ ! -L "$audit" ] && [ -x "$PY" ] || die 'plain audit and scientific interpreter required'
for value in "$root" "$BASE_MANIFEST" "$EXTENSION_MANIFEST" "$PY"; do
    case "$value" in ''|*[[:space:]]*) die 'plain nonempty paths required' ;; esac
done
[ -z "${DRYRUN:-}${MPIRUN:-}${DRYRUN_CHECKER:-}${JOB_DEADLINE:-}${RESUME_MANIFEST:-}${RESUME_SHA256:-}${CASES:-}${CASEFILE:-}${CONTEXT:-}${CONTEXT_SHA256:-}" ] || die 'inherited runner/context overrides forbidden'
mode=native; context=; context_pin=; stub_mpi=; stub_checker=; event_log=
if [ "$#" != 0 ]; then
    [ "$1" = --test-inside ] || die 'unknown mode'; mode=test; shift
    while [ "$#" -gt 0 ]; do
        [ "$#" -ge 2 ] || die 'test flag value required'
        case "$1" in
            --context) [ -z "$context" ] || die 'duplicate context'; context=$2 ;;
            --context-sha256) [ -z "$context_pin" ] || die 'duplicate context pin'; context_pin=$2 ;;
            --mpirun) [ -z "$stub_mpi" ] || die 'duplicate MPI stub'; stub_mpi=$2 ;;
            --checker) [ -z "$stub_checker" ] || die 'duplicate checker stub'; stub_checker=$2 ;;
            --event-log) [ -z "$event_log" ] || die 'duplicate event log'; event_log=$2 ;;
            *) die 'unknown test flag' ;;
        esac
        shift 2
    done
fi
common=(--base-manifest "$BASE_MANIFEST" --base-sha256 "$BASE_SHA256" --extension-manifest "$EXTENSION_MANIFEST" --extension-sha256 "$EXTENSION_SHA256")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0

# One deadline includes tests, copying, native runs, checks and aggregation.
if [ "$mode" = native ]; then
    [ "$(basename "$root")" = calliope_srmhd_driven_dyadic_dt_native_20261210 ] || die 'dedicated native root required'
    deadline=$(( $(date +%s)+717*60 ))
    native_deadline=$(( deadline-600 ))
else
    deadline=$(( $(date +%s)+600 ))
    native_deadline=$(( deadline-120 ))
fi
timed() {
    local seconds=$1 log=$2; shift 2
    python3 - "$deadline" "$seconds" "$log" "$@" <<'TIMED'
from pathlib import Path
import os,signal,subprocess,sys,time
limit=min(int(sys.argv[2]),int(sys.argv[1])-time.time()-15)
if limit<=0:raise SystemExit('shared deadline exhausted')
with Path(sys.argv[3]).open('x') as log:
 p=subprocess.Popen(sys.argv[4:],stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
 try:code=p.wait(timeout=limit)
 except subprocess.TimeoutExpired:
  try:os.killpg(p.pid,signal.SIGTERM)
  except ProcessLookupError:pass
  try:p.wait(timeout=5)
  except subprocess.TimeoutExpired:
   try:os.killpg(p.pid,signal.SIGKILL)
   except ProcessLookupError:pass
   p.wait()
  code=124
raise SystemExit(code)
TIMED
}
assert_tests() {
    "$PY" -I -B - "$1" "$2" "$3" <<'TEST'
from pathlib import Path
import json,sys
d=json.loads(Path(sys.argv[1]).read_text())
assert d['pass_'] is True and d['phase']==sys.argv[2] and d['tests']==d['expected_tests']==int(sys.argv[3])
assert d['skips']==d['errors']==d['failures']==0 and d.get('sources_unchanged',d.get('source_unchanged')) is True
if sys.argv[2]=='inputs':
 assert d['actual_copy_verifier'] is True and d['sharedrunner_stub_failfast'] is True
 assert d['native_solver_runs']==d['qsub_calls']==0
TEST
}

if [ "$mode" = native ]; then
    "$PY" -I -B - "$root" "$BASE_MANIFEST" "$BASE_SHA256" "$EXTENSION_MANIFEST" "$EXTENSION_SHA256" "$JOB_ID" "$deadline" <<'AUTH'
from pathlib import Path,PurePosixPath
import hashlib,json,sys
root=Path(sys.argv[1]);audit=root/'audit';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert not any(p.is_symlink() for p in (root,*root.parents))
authorities=[]
for name,pin,count in ((sys.argv[2],sys.argv[3],334),(sys.argv[4],sys.argv[5],3)):
 p=Path(name);assert p.parent==audit and p.is_file() and not p.is_symlink() and sha(p)==pin
 data=json.loads(p.read_text());assert isinstance(data,dict) and len(data)==count
 authorities.append(data)
 for rel,h in data.items():
  q=PurePosixPath(rel);f=root/rel
  assert rel and not q.is_absolute() and '..' not in q.parts and q.as_posix()==rel and '\\' not in rel
  assert f.is_file() and not any(v.is_symlink() for v in (f,*f.parents)) and sha(f)==h
base,extension=authorities
assert set(extension)=={'tests/SRMHD_COMP_ISOTH/stages/driven_common_dt_native.py',
 'tests/SRMHD_COMP_ISOTH/stages/test_driven_common_dt_native.py','tests/SRMHD_COMP_ISOTH/stages/job-driven-common-dt-native.sh'}
assert not set(base)&set(extension)
a=json.loads((audit/'authorization.json').read_text())
expected=dict(approved=True,mode='native_dyadic_pair',max_jobs=1,resource='cpu_4',slots=4,h_rt_s=43200,budget_minutes=717,
 points_upper=.144,core_h_upper=48.,native_solver_runs_max=2,retry=False,resume=False,resource_increase=False,
 base_source_manifest_sha256=sys.argv[3],extension_source_manifest_sha256=sys.argv[5])
assert all(a.get(k)==v for k,v in expected.items())
with (audit/'job_started.json').open('x') as f:
 json.dump(dict(job_id=int(sys.argv[6]),mode='native_dyadic_pair',deadline=int(sys.argv[7]),native_deadline=int(sys.argv[7])-600,postcheck_reserve_s=600,
  base_source_manifest_sha256=sys.argv[3],extension_source_manifest_sha256=sys.argv[5],native_solver_runs_max=2),f,indent=2);f.write('\n')
AUTH
    . /etc/profile.d/modules.sh
    module purge
    module load cuda/12.3.2 openmpi/5.0.2-gcc fftw/3.3.10-gcc hdf5-parallel/1.14.3/gcc11.4.1 netcdf-parallel/4.9.2/gcc11.4.1
    ulimit -s unlimited
    export OMP_STACKSIZE=512M
    timed 30 "$audit/native_stdlib.log" "$PY" -I -B "$tests" --stdlib-only --work-dir "$audit/native_stdlib_work" --report "$audit/native_stdlib.json"
    assert_tests "$audit/native_stdlib.json" stdlib 8
    timed 180 "$audit/native_install.log" "$PY" -I -B "$workflow" install "${common[@]}"
    context=$audit/native_context.json
    context_pin=$("$PY" -I -B - "$context" <<'PIN'
from pathlib import Path
import hashlib,sys
print(hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest())
PIN
)
    timed 120 "$audit/native_analytic.log" "$PY" -I -B "$tests" --analytic-only --work-dir "$audit/native_analytic_work" --report "$audit/native_analytic.json"
    assert_tests "$audit/native_analytic.json" analytic 6
    timed 300 "$audit/native_inputs.log" "$PY" -I -B "$tests" --inputs-only "${common[@]}" --context "$context" --context-sha256 "$context_pin" --work-dir "$audit/native_input_work" --report "$audit/native_inputs.json"
    assert_tests "$audit/native_inputs.json" inputs 2
else
    [[ "$context_pin" =~ ^[0-9a-f]{64}$ ]] || die 'test context pin required'
    "$PY" -I -B - "$root" "$context" "$stub_mpi" "$stub_checker" "$event_log" "$context_pin" "$EXTENSION_SHA256" <<'STUB'
from pathlib import Path
import json,os,sys
root=Path(sys.argv[1]);assert Path(sys.argv[2])==root/'audit/native_context.json'
assert root.name=='native_test_copy' and not any(q.is_symlink() for q in (root,*root.parents))
marker=root/'audit/native_test_copy.json';assert marker.is_file() and not marker.is_symlink()
d=json.loads(marker.read_text());origin=Path(d['original_root'])
assert origin.is_absolute() and origin.name=='calliope_srmhd_driven_dyadic_dt_native_20261210' and origin!=root
assert not any(q.is_symlink() for q in (origin,*origin.parents))
assert origin/'audit/native_input_work' in root.parents
assert d['schema']=='srmhd-native-test-copy-v1' and d['copy_root']==str(root)
assert d['context_sha256']==sys.argv[6] and d['extension_sha256']==sys.argv[7]
for value in sys.argv[3:6]:
 p=Path(value);assert p.is_absolute() and root/'audit/stubs' in p.parents and not any(q.is_symlink() for q in (p,*p.parents))
for value in sys.argv[3:5]:assert Path(value).is_file() and os.access(value,os.X_OK)
assert not Path(sys.argv[5]).exists()
STUB
    export NATIVE_TEST_EVENT_LOG=$event_log
fi
ctx=(--context "$context" --context-sha256 "$context_pin")
timed 120 "$audit/native_fresh.log" "$PY" -I -B "$workflow" verify "${common[@]}" "${ctx[@]}" --fresh

cases=(cold_N64_chi0p01_8TA cold_N128_chi0p01_8TA)
status=0
for name in "${cases[@]}"; do
    left=$(( native_deadline-$(date +%s) ))
    # Cost sanity only: ceil(13312*1.9052 early rank-max solve seconds).
    # This reference is not a bound on later RJD, I/O or whole-job time.
    reference=240
    if [ "$name" = cold_N128_chi0p01_8TA ] && [ "$mode" = native ]; then reference=25363; fi
    "$PY" -I -B - "$audit" "$name" "$left" "$reference" "$mode" <<'ATTEMPT'
from pathlib import Path
import json,sys,time
audit=Path(sys.argv[1]);name=sys.argv[2];left=int(sys.argv[3]);reference=int(sys.argv[4])
with (audit/('native_attempt_'+name+'.json')).open('x') as f:
 json.dump(dict(case=name,time_unix=time.time(),remaining_native_s=left,start_reference_s=reference,
  allowed=left>=reference,attempt=1,max_attempts=1,mode=sys.argv[5],reference_scope='cost sanity only; early solve rate is not a whole-job bound'),f,indent=2);f.write('\n')
ATTEMPT
    if [ "$left" -lt "$reference" ]; then status=1; break; fi
    minutes=$(( left/60 ))
    c=$runs/$name
    if ! "$PY" -I -B - "$c" <<'FRESH'
from pathlib import Path
import sys
p=Path(sys.argv[1]);assert p.is_dir() and not p.is_symlink()
assert {v.name for v in p.iterdir()}=={'case.json','calliope.in','nproc','exe','ic'}
FRESH
    then status=1; break; fi
    command=(env CASES="$c" CASEFILE="$casefile" EXE="$exe" RESOURCE=cpu_4 PAR=4 BUDGET="$minutes" SINGLE_ATTEMPT=1 JOB_DEADLINE="$native_deadline")
    if [ "$mode" = test ]; then command+=(DRYRUN=1 MPIRUN="$stub_mpi"); fi
    if ! timed "$left" "$audit/native_runner_$name.log" "${command[@]}" bash "$runner"; then status=1; break; fi
    if [ ! -f "$c/exit_status" ] || [ -L "$c/exit_status" ] || [ "$(cat "$c/exit_status")" != 'exit 0' ]; then status=1; break; fi
    if [ "$mode" = test ]; then
        if ! timed 180 "$audit/native_check_$name.log" "$stub_checker" check "$c" "${common[@]}" "${ctx[@]}"; then status=1; break; fi
    elif ! timed 180 "$audit/native_check_$name.log" "$PY" -I -B "$workflow" check "$c" "${common[@]}" "${ctx[@]}"; then status=1; break
    fi
done
# Preserve both complete and partial outcomes; never overwrite raw failures.
if ! timed 240 "$audit/native_analyze.log" "$PY" -I -B "$workflow" analyze "${common[@]}" "${ctx[@]}"; then status=1; fi
if ! timed 120 "$audit/native_final_verify.log" "$PY" -I -B "$workflow" verify "${common[@]}" "${ctx[@]}"; then status=1; fi
exit "$status"
