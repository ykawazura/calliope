#!/bin/bash
# Inside one separately approved allocation only. No submission, retry or resume.
set -euo pipefail
set -C
die() { echo "driven-extend16_n128: $*" >&2; exit 1; }
[[ "${JOB_ID:-}" =~ ^[1-9][0-9]*$ ]] && [ "${NSLOTS:-0}" = 4 ] && [ "${NHOSTS:-0}" = 1 ] || die 'allocated4slots/1host required'
started=$(date +%s)
root=$(pwd -P); audit=$root/audit
workflow=tests/SRMHD_COMP_ISOTH/stages/driven_extend16_n128.py
tests=tests/SRMHD_COMP_ISOTH/stages/test_driven_extend16_n128.py
unit=tests/SRMHD_COMP_ISOTH/unit/test_driven_extend16_n128_fortran.py
runs=$root/tests/SRMHD_COMP_ISOTH/runs/driven_extend16_n128_20261212
casefile=$runs/cases_driven_extend16_n128.txt
name=cold_N128_chi0p01_16TA
exe=bin/calliope_srmhd_bmean_3f559fe223b5
EXTENSION_MANIFEST=${EXTENSION_MANIFEST:?new6 manifest required}
EXTENSION_SHA256=${EXTENSION_SHA256:?external new6 pin required}
PY=${PY:-${HOME}/work/venv-srmhd/bin/python}
[[ "$EXTENSION_SHA256" =~ ^[0-9a-f]{64}$ ]] || die 'invalid new6 source authority'
[ -d "$audit" ] && [ ! -L "$audit" ] && [ -x "$PY" ] || die 'plain audit and scientific interpreter required'
for value in "$root" "$EXTENSION_MANIFEST" "$PY"; do
    case "$value" in ''|*[[:space:]]*) die 'plain nonempty paths required' ;; esac
done
[ -z "${DRYRUN:-}${MPIRUN:-}${DRYRUN_CHECKER:-}${JOB_DEADLINE:-}${RESUME_MANIFEST:-}${RESUME_SHA256:-}${CASES:-}${CASEFILE:-}${CONTEXT:-}${CONTEXT_SHA256:-}${ORIGIN:-}${EXE:-}${RESOURCE:-}${PAR:-}${H_RT:-}${BUDGET:-}" ] || die 'inherited runner/context/resource overrides forbidden'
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
common=(--extension-manifest "$EXTENSION_MANIFEST" --extension-sha256 "$EXTENSION_SHA256")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0
if [ "$mode" = native ]; then
    [ "$(basename "$root")" = calliope_srmhd_driven_extend16_n128_20261212 ] || die 'dedicated extend16_n128 root required'
    origin=$(dirname "$root")/calliope_srmhd_driven_dyadic_dt_native_20261210
    deadline=$(( started+1437*60 )); native_deadline=$(( deadline-600 ))
else
    deadline=$(( started+600 )); native_deadline=$(( deadline-120 ))
fi

# Both production and disposable-copy modes bind all six new source leaves.
"$PY" -I -B - "$root" "$EXTENSION_MANIFEST" "$EXTENSION_SHA256" <<'SOURCE'
from pathlib import Path,PurePosixPath
import hashlib,json,re,sys
root=Path(sys.argv[1]);manifest=Path(sys.argv[2]);pin=sys.argv[3]
assert manifest.parent==root/'audit' and manifest.is_file()
assert not any(q.is_symlink() for q in (manifest,*manifest.parents))
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(manifest)==pin
d=json.loads(manifest.read_text())
expected={'tests/SRMHD_COMP_ISOTH/stages/'+n for n in ('driven_extend16_n128.py','test_driven_extend16_n128.py','job-driven-extend16-n128.sh')}
expected|={'tests/SRMHD_COMP_ISOTH/unit/'+n for n in ('clock_extend16_n128_driver.F90','forcing_extend16_n128_driver.F90','test_driven_extend16_n128_fortran.py')}
assert isinstance(d,dict) and set(d)==expected and len(d)==6
for name,h in d.items():
 rel=PurePosixPath(name);p=root/rel
 assert name and not rel.is_absolute() and '..' not in rel.parts and rel.as_posix()==name and '\\' not in name
 assert isinstance(h,str) and re.fullmatch('[0-9a-f]{64}',h)
 assert p.is_file() and not any(q.is_symlink() for q in (p,*p.parents)) and sha(p)==h
SOURCE

timed() {
    local seconds=$1 log=$2; shift 2
    python3 -I -B - "$deadline" "$seconds" "$log" "$@" <<'TIMED'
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
assert d['native_solver_runs']==d['qsub_calls']==0
if sys.argv[2]=='inputs':assert d['actual_copy_verifier'] is True and d['sharedrunner_stub_failfast'] is True
TEST
}

if [ "$mode" = native ]; then
    "$PY" -I -B - "$root" "$EXTENSION_SHA256" "$JOB_ID" "$deadline" <<'AUTH'
from pathlib import Path
import json,sys
root=Path(sys.argv[1]);audit=root/'audit'
assert not any(q.is_symlink() for q in (root,*root.parents))
p=audit/'authorization.json';assert p.is_file() and not p.is_symlink()
a=json.loads(p.read_text())
expected=dict(approved=True,mode='driven_extend16_n128',max_jobs=1,resource='cpu_4',slots=4,h_rt_s=86400,budget_minutes=1437,
 points_upper=.288,core_h_upper=96.,native_solver_runs_max=1,retry=False,resume=False,resource_increase=False,
 extension_source_manifest_sha256=sys.argv[2])
assert all(a.get(k)==v for k,v in expected.items())
with (audit/'job_started.json').open('x') as f:
 json.dump(dict(job_id=int(sys.argv[3]),mode='driven_extend16_n128',deadline=int(sys.argv[4]),native_deadline=int(sys.argv[4])-600,
  postcheck_reserve_s=600,extension_source_manifest_sha256=sys.argv[2],new_source_files=6,native_solver_runs_max=1),f,indent=2);f.write('\n')
AUTH
    . /etc/profile.d/modules.sh
    module purge
    module load cuda/12.3.2 openmpi/5.0.2-gcc fftw/3.3.10-gcc hdf5-parallel/1.14.3/gcc11.4.1 netcdf-parallel/4.9.2/gcc11.4.1
    ulimit -s unlimited
    export OMP_STACKSIZE=512M
    timed 30 "$audit/extend16_n128_stdlib.log" "$PY" -I -B "$tests" --stdlib-only --work-dir "$audit/extend16_n128_stdlib_work" --report "$audit/extend16_n128_stdlib.json"
    assert_tests "$audit/extend16_n128_stdlib.json" stdlib 8
    timed 30 "$audit/extend16_n128_unit_stdlib.log" "$PY" -I -B "$unit" --stdlib-only --work-dir "$audit/extend16_n128_unit_stdlib_work" --report "$audit/extend16_n128_unit_stdlib.json"
    assert_tests "$audit/extend16_n128_unit_stdlib.json" stdlib 4
    timed 180 "$audit/extend16_n128_prepare.log" "$PY" -I -B "$workflow" prepare "${common[@]}" --origin "$origin"
    context=$audit/extend16_n128_context.json
    context_pin=$("$PY" -I -B - "$context" <<'PIN'
from pathlib import Path
import hashlib,sys
print(hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest())
PIN
)
    ctx=(--context "$context" --context-sha256 "$context_pin")
    timed 300 "$audit/extend16_n128_unit_science.log" "$PY" -I -B "$unit" --science-only "${common[@]}" "${ctx[@]}" --work-dir "$audit/extend16_n128_unit_science_work" --report "$audit/extend16_n128_unit_science.json"
    assert_tests "$audit/extend16_n128_unit_science.json" science 5
    timed 120 "$audit/extend16_n128_analytic.log" "$PY" -I -B "$tests" --analytic-only --work-dir "$audit/extend16_n128_analytic_work" --report "$audit/extend16_n128_analytic.json"
    assert_tests "$audit/extend16_n128_analytic.json" analytic 6
    timed 300 "$audit/extend16_n128_inputs.log" "$PY" -I -B "$tests" --inputs-only "${common[@]}" "${ctx[@]}" --work-dir "$audit/extend16_n128_input_work" --report "$audit/extend16_n128_inputs.json"
    assert_tests "$audit/extend16_n128_inputs.json" inputs 2
else
    [[ "$context_pin" =~ ^[0-9a-f]{64}$ ]] || die 'test context pin required'
    origin=$("$PY" -I -B - "$root" "$context" "$stub_mpi" "$stub_checker" "$event_log" "$context_pin" "$EXTENSION_SHA256" <<'STUB'
from pathlib import Path
import hashlib,json,os,sys
root=Path(sys.argv[1]);context=Path(sys.argv[2])
assert context==root/'audit/extend16_n128_context.json' and root.name=='extend16_n128_test_copy'
assert not any(q.is_symlink() for q in (root,*root.parents))
marker=root/'audit/extend16_n128_test_copy.json';assert marker.is_file() and not marker.is_symlink()
d=json.loads(marker.read_text());original=Path(d['original_root']);origin=Path(d['origin'])
assert original.is_absolute() and original.name=='calliope_srmhd_driven_extend16_n128_20261212' and original!=root
assert not any(q.is_symlink() for q in (original,*original.parents))
assert original/'audit/extend16_n128_input_work' in root.parents
assert origin.is_absolute() and origin==original.parent/'calliope_srmhd_driven_dyadic_dt_native_20261210'
assert origin.is_dir() and not any(q.is_symlink() for q in (origin,*origin.parents))
assert d['schema']=='srmhd-extend16-n128-test-copy-v1' and d['copy_root']==str(root)
assert d['context_sha256']==sys.argv[6] and d['extension_sha256']==sys.argv[7]
assert context.is_file() and not context.is_symlink() and hashlib.sha256(context.read_bytes()).hexdigest()==sys.argv[6]
assert json.loads(context.read_text())['origin']==str(origin)
for value in sys.argv[3:6]:
 p=Path(value);assert p.is_absolute() and root/'audit/stubs' in p.parents and not any(q.is_symlink() for q in (p,*p.parents))
for value in sys.argv[3:5]:assert Path(value).is_file() and os.access(value,os.X_OK)
assert not Path(sys.argv[5]).exists()
print(origin)
STUB
)
    export NATIVE_TEST_EVENT_LOG=$event_log
fi
ctx=(--context "$context" --context-sha256 "$context_pin")
runner=$origin/tests/SRMHD_COMP_ISOTH/stages/job-tsubame-cpu.sh
"$PY" -I -B - "$runner" <<'RUNNER'
from pathlib import Path
import hashlib,sys
p=Path(sys.argv[1]);assert p.is_file() and not any(q.is_symlink() for q in (p,*p.parents))
assert hashlib.sha256(p.read_bytes()).hexdigest()=='71e500af124a9b467b119afb128f98656c5fef8976253125ac112114d3bde008'
RUNNER
timed 120 "$audit/extend16_n128_fresh.log" "$PY" -I -B "$workflow" verify "${common[@]}" "${ctx[@]}" --fresh

left=$(( native_deadline-$(date +%s) ))
reference=63716
if [ "$mode" = test ]; then reference=240; fi
"$PY" -I -B - "$audit" "$name" "$left" "$reference" "$mode" <<'ATTEMPT'
from pathlib import Path
import json,sys,time
with (Path(sys.argv[1])/('native_attempt_'+sys.argv[2]+'.json')).open('x') as f:
 json.dump(dict(case=sys.argv[2],time_unix=time.time(),remaining_native_s=int(sys.argv[3]),start_reference_s=int(sys.argv[4]),
  allowed=int(sys.argv[3])>=int(sys.argv[4]),attempt=1,max_attempts=1,mode=sys.argv[5],
  reference_scope='Cost sanity only: 2times oldN128 rank-max solve; lateRJD/whole-job upper bound not claimed'),f,indent=2);f.write('\n')
ATTEMPT
status=0
c=$runs/$name
if [ "$left" -lt "$reference" ]; then
    status=1
elif ! "$PY" -I -B - "$root" "$runs" "$c" "$casefile" <<'FRESH'
from pathlib import Path
import sys
root,runs,case,casefile=map(Path,sys.argv[1:])
assert case.is_dir() and not any(p.is_symlink() for p in (case,*case.parents))
assert {p.name for p in case.iterdir()}=={'case.json','calliope.in','nproc','exe','ic'}
assert {p.name for p in runs.iterdir()}=={case.name,casefile.name}
assert casefile.is_file() and not casefile.is_symlink() and casefile.read_text()==case.relative_to(root).as_posix()+'\n'
FRESH
then status=1
else
    minutes=$(( left/60 ))
    command=(env CASES="$c" CASEFILE="$casefile" EXE="$exe" RESOURCE=cpu_4 PAR=4 BUDGET="$minutes" SINGLE_ATTEMPT=1 JOB_DEADLINE="$native_deadline")
    if [ "$mode" = test ]; then command+=(DRYRUN=1 MPIRUN="$stub_mpi"); fi
    if ! timed "$left" "$audit/extend16_n128_runner.log" "${command[@]}" bash "$runner"; then
        status=1
    elif [ ! -f "$c/exit_status" ] || [ -L "$c/exit_status" ] || [ "$(cat "$c/exit_status")" != 'exit 0' ]; then
        status=1
    elif [ "$mode" = test ]; then
        if ! timed 180 "$audit/extend16_n128_check.log" "$stub_checker" check "$c" "${common[@]}" "${ctx[@]}" --out "$c/postcheck_driven_extend16_n128.json"; then status=1; fi
    elif ! timed 180 "$audit/extend16_n128_check.log" "$PY" -I -B "$workflow" check "$c" "${common[@]}" "${ctx[@]}" --out "$c/postcheck_driven_extend16_n128.json"; then
        status=1
    fi
fi
# No continuation or retry. Preserve failed raw output and request partial analysis.
if ! timed 240 "$audit/extend16_n128_analyze.log" "$PY" -I -B "$workflow" analyze "${common[@]}" "${ctx[@]}"; then status=1; fi
if ! timed 120 "$audit/extend16_n128_final_verify.log" "$PY" -I -B "$workflow" verify "${common[@]}" "${ctx[@]}"; then status=1; fi
exit "$status"
