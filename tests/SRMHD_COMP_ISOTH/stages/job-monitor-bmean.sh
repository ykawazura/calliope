#!/bin/bash
# One separately approved compute allocation; never submits or retries itself.
set -euo pipefail
set -C
die() { echo "monitor-bmean: $*" >&2; exit 1; }
[[ "${JOB_ID:-}" =~ ^[0-9]+$ ]] && [ "${NHOSTS:-0}" = 1 ] && [ "${NSLOTS:-0}" = 4 ] || die 'one allocated host/four slots required'
[ "$#" = 0 ] || die 'no positional overrides'
[ -z "${DRYRUN:-}${MPIRUN:-}${RESUME_MANIFEST:-}${EXE:-}${JOB_DEADLINE:-}${CASES:-}${CASEFILE:-}" ] || die 'runtime/case/resume overrides forbidden'
PY=${PY:-${HOME}/work/venv-srmhd/bin/python}
SOURCE_MANIFEST=${SOURCE_MANIFEST:?committed source manifest required}
SOURCE_SHA256=${SOURCE_SHA256:?external committed source SHA required}
SOURCE_COMMIT=${SOURCE_COMMIT:?full committed source identity required}
[[ "$SOURCE_SHA256" =~ ^[0-9a-f]{64}$ ]] && [[ "$SOURCE_COMMIT" =~ ^[0-9a-f]{40}$ ]] || die 'invalid source authority'
[ -x "$PY" ] || die 'scientific interpreter required'
root=$(pwd -P);audit=$root/audit
base=$(dirname "$root");baseline=$base/calliope_srmhd_driven_n128_probe_fix_20261210
[ -d "$audit" ] && [ ! -L "$audit" ] || die 'new audit directory required'
for value in "$root" "$PY" "$SOURCE_MANIFEST"; do case "$value" in *[[:space:]]*) die 'plain paths required' ;; esac; done
started=$(date +%s);deadline=$(( started+27*60 ))
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0
isolated() { "$PY" -I -B "$@"; }
remaining() { [ "$(( (deadline-$(date +%s))/60 ))" -ge 4 ]; }

origin() {
    python3 - "$root" "$SOURCE_MANIFEST" "$SOURCE_SHA256" "$SOURCE_COMMIT" "$1" <<'ORIGIN'
from pathlib import Path,PurePosixPath
import hashlib,json,sys
root=Path(sys.argv[1]);source=Path(sys.argv[2]);pin=sys.argv[3];commit=sys.argv[4];full=sys.argv[5]=='full'
assert root.name=='calliope_srmhd_monitor_bmean_20261210' and source==root/'audit/source_sha256.json'
assert not any(p.is_symlink() for p in (source,*source.parents))
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(source)==pin
records=json.loads(source.read_text());assert len(records)==327
for rel,h in records.items():
 p=PurePosixPath(rel);q=root/rel
 assert not p.is_absolute() and '..' not in p.parts and p.as_posix()==rel and q.is_file() and not any(v.is_symlink() for v in (q,*q.parents)) and sha(q)==h
authority=json.loads((root/'audit/authorization.json').read_text())
assert authority['approved'] and authority['max_jobs']==1 and authority['resource']=='cpu_4' and authority['slots']==4
assert authority['h_rt_s']==1800 and authority['budget_minutes']==27 and authority['points_upper']==.006 and authority['core_h_upper']==2.
assert authority['source_commit']==commit and authority['source_manifest_sha256']==pin and not authority['retry'] and not authority['resume']
old=root.parent/'calliope_srmhd_driven_n128_probe_fix_20261210'
raw=old/'audit/transfer_manifest.json';assert sha(raw)=='66318a2af9d6b8bb1f8f00ebc1534d6fa0f83e8f3a018b96bded5349e32668c1'
frozen=json.loads(raw.read_text());assert frozen['operational_pass'] is False and len(frozen['files'])==405
if full:
 for rel,d in frozen['files'].items():
  p=PurePosixPath(rel);q=old/rel
  assert not p.is_absolute() and '..' not in p.parts and q.is_file() and not any(v.is_symlink() for v in (q,*q.parents))
  assert q.stat().st_size==d['size'] and sha(q)==d['sha256'] and hashlib.md5(q.read_bytes()).hexdigest()==d['md5']
print(json.dumps(dict(pass_=True,source_files=327,source_commit=commit,source_manifest_sha256=pin,original405_verified=full,native_solver_runs=0)))
ORIGIN
}

# Every phase, including compiler subprocesses, shares this allocation/deadline.
timed() {
    local seconds=$1 reserve=$2 log=$3;shift 3
    python3 - "$deadline" "$seconds" "$reserve" "$log" "$@" <<'TIMED'
from pathlib import Path
import os,signal,subprocess,sys,time
limit=min(int(sys.argv[2]),int(sys.argv[1])-time.time()-int(sys.argv[3]))
assert limit>0,'common preparation budget exhausted'
with Path(sys.argv[4]).open('x') as log:
 p=subprocess.Popen(sys.argv[5:],stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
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

origin full > "$audit/source_before.json"
isolated - "$audit" "$deadline" <<'START'
from pathlib import Path
import json,os,sys
p=Path(sys.argv[1])/'job_started.json'
with p.open('x') as f:json.dump(dict(job_id=int(os.environ['JOB_ID']),deadline=int(sys.argv[2]),resource='cpu_4',slots=4,h_rt_s=1800,budget_minutes=27,points_upper=.006,core_h_upper=2.,native_solver_runs=0),f,indent=2);f.write('\n')
START
. /etc/profile.d/modules.sh
module purge
module load cuda/12.3.2 openmpi/5.0.2-gcc fftw/3.3.10-gcc hdf5-parallel/1.14.3/gcc11.4.1 netcdf-parallel/4.9.2/gcc11.4.1
ulimit -s unlimited
export OMP_STACKSIZE=512M
validator=tests/SRMHD_COMP_ISOTH/stages/monitor_bmean_validation.py
tests=tests/SRMHD_COMP_ISOTH/stages/test_monitor_bmean_validation.py
component=tests/SRMHD_COMP_ISOTH/unit/test_get_monitor_sums_fortran.py
timed 30 180 "$audit/validation_stdlib.log" "$PY" -I -B "$tests" --stdlib-only --work-dir "$audit/validation_stdlib_work" --report "$audit/validation_stdlib.json"
timed 30 180 "$audit/component_stdlib.log" "$PY" -I -B "$component" --stdlib-only --work-dir "$audit/component_stdlib_work" --report "$audit/component_stdlib.json"
isolated - "$audit" <<'META'
from pathlib import Path
import json,sys
p=Path(sys.argv[1]);a=json.loads((p/'validation_stdlib.json').read_text());b=json.loads((p/'component_stdlib.json').read_text())
assert a['pass_'] and a['phase']=='stdlib' and a['tests']==8 and a['skips']==a['errors']==a['failures']==0 and a['sources_unchanged']
assert b['pass_'] and b['phase']=='stdlib' and b['tests']==4 and b['skips']==b['errors']==b['failures']==0 and b['source_unchanged']
META
remaining || die 'build budget exhausted'
timed 240 180 "$audit/build_driver.log" "$PY" -I -B tests/SRMHD_COMP_ISOTH/stages/build_monitor_bmean.py \
    --source-manifest "$SOURCE_MANIFEST" --source-sha256 "$SOURCE_SHA256" --commit "$SOURCE_COMMIT" \
    --arch-source "$base/calliope_srmhd_stats_a5a095f/arch/tsubame.in" \
    --arch-sha256 71b2d5b999dbfd29c5c3afa8aaaf76fbe70da04dabdcbc7269658e09cb6db6e4 \
    --library-root "$base/p3dfft-est" --work "$root/build_monitor_bmean_${SOURCE_COMMIT:0:12}" \
    --out-build-receipt "$audit/build_monitor_bmean.json"
buildpin=$(isolated - "$audit/build_monitor_bmean.json" <<'BUILD'
from pathlib import Path
import hashlib,json,sys
p=Path(sys.argv[1]);d=json.loads(p.read_text());assert d['pass_'] and d['source_files']==327 and d['source_unchanged'] and d['dependencies_unchanged']
print(hashlib.sha256(p.read_bytes()).hexdigest())
BUILD
)
remaining || die 'component budget exhausted'
timed 300 180 "$audit/component_science.log" "$PY" -I -B "$component" --science-only \
    --baseline-source "$baseline/src/model/SRMHD_COMP_ISOTH/advance.F90" \
    --baseline-sha256 70ca46abdb78efd7ffb7f0a54915657697659df674f5ece7add00a60fc9d68b6 \
    --fixture-manifest "$baseline/tests/SRMHD_COMP_ISOTH/runs/driven_n128_probe_20261209_reference/manifest.json" \
    --fixture-sha256 df6248f8655f002ea67f338427a7d5a622c03508efdfd81bd7fe3ffee6904c4a \
    --source-manifest "$SOURCE_MANIFEST" --source-sha256 "$SOURCE_SHA256" \
    --build-receipt "$audit/build_monitor_bmean.json" --build-sha256 "$buildpin" \
    --work-dir "$audit/component_science_work" --report "$audit/component_science.json"
isolated - "$audit/component_science.json" <<'TESTS'
from pathlib import Path
import json,sys
d=json.loads(Path(sys.argv[1]).read_text());assert d['pass_'] and d['tests']==5 and d['skips']==d['failures']==d['errors']==0 and d['source_unchanged']
TESTS
remaining || die 'input preparation budget exhausted'
timed 120 180 "$audit/prepare.log" "$PY" -I -B "$validator" prepare --build-receipt "$audit/build_monitor_bmean.json" --build-sha256 "$buildpin" --source-manifest "$SOURCE_MANIFEST" --source-sha256 "$SOURCE_SHA256"
manifest=$root/tests/SRMHD_COMP_ISOTH/runs/monitor_bmean_fix_20261210_reference/manifest.json
newpin=$(isolated - "$manifest" <<'PIN'
from pathlib import Path
import hashlib,sys
print(hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest())
PIN
)
timed 180 180 "$audit/input_tests.log" "$PY" -I -B "$tests" --inputs-only --manifest "$manifest" --sha256 "$newpin" \
    --source-manifest "$SOURCE_MANIFEST" --source-sha256 "$SOURCE_SHA256" --work-dir "$audit/input_test_work" --report "$audit/input_tests.json"
isolated - "$audit/input_tests.json" <<'INPUTS'
from pathlib import Path
import json,sys
d=json.loads(Path(sys.argv[1]).read_text());assert d['pass_'] and d['tests']==2 and d['skips']==d['failures']==d['errors']==0 and d['sources_unchanged'] and d['real_copy_verifier'] and d['copy_sharedrunner_stub'] and d['native_solver_runs']==d['qsub_calls']==0
INPUTS
timed 90 180 "$audit/fresh_verify.log" "$PY" -I -B "$validator" verify --fresh --manifest "$manifest" --sha256 "$newpin" --source-manifest "$SOURCE_MANIFEST" --source-sha256 "$SOURCE_SHA256"
exe=$(isolated - "$audit/build_monitor_bmean.json" <<'EXE'
from pathlib import Path
import json,sys
print(json.loads(Path(sys.argv[1]).read_text())['binary']['path'])
EXE
)
runs=$root/tests/SRMHD_COMP_ISOTH/runs/monitor_bmean_fix_20261210
status=0
for name in cold_N128_n100 cold_N128_n200; do
    remaining || { status=1;break; }
    minutes=$(( (deadline-$(date +%s))/60 ))
    if ! CASES="$runs/$name" CASEFILE="$runs/cases_monitor_bmean.txt" EXE="$exe" RESOURCE=cpu_4 PAR=4 \
        BUDGET="$minutes" SINGLE_ATTEMPT=1 JOB_DEADLINE="$deadline" bash tests/SRMHD_COMP_ISOTH/stages/job-tsubame-cpu.sh; then status=1;break;fi
    if ! timed 90 0 "$audit/check_${name}.log" "$PY" -I -B "$validator" check "$name" --manifest "$manifest" --sha256 "$newpin" --source-manifest "$SOURCE_MANIFEST" --source-sha256 "$SOURCE_SHA256"; then status=1;break;fi
done
if ! timed 120 0 "$audit/analyze.log" "$PY" -I -B "$validator" analyze --manifest "$manifest" --sha256 "$newpin" --source-manifest "$SOURCE_MANIFEST" --source-sha256 "$SOURCE_SHA256";then status=1;fi
origin source > "$audit/source_after.json" || status=1
exit "$status"
