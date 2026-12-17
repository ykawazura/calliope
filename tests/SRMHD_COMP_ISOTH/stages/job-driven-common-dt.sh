#!/bin/bash
# Separately approved zero-native preflight. No submission or solver launch.
set -euo pipefail
set -C
die() { echo "driven-common-dt: $*" >&2; exit 1; }
[[ "${JOB_ID:-}" =~ ^[1-9][0-9]*$ ]] && [ "${NSLOTS:-0}" = 4 ] && [ "${NHOSTS:-0}" = 1 ] || die 'allocated4slots/1host required'
[ "$#" = 0 ] || die 'no command-line overrides'
[ -z "${DRYRUN:-}${MPIRUN:-}${EXE:-}${CASES:-}${CASEFILE:-}${JOB_DEADLINE:-}${RESUME_MANIFEST:-}" ] || die 'runtime/solver/resume overrides forbidden'
SOURCE_MANIFEST=${SOURCE_MANIFEST:?external committed source map required}
SOURCE_SHA256=${SOURCE_SHA256:?external source SHA required}
SOURCE_COMMIT=${SOURCE_COMMIT:?full workflow commit required}
[[ "$SOURCE_SHA256" =~ ^[0-9a-f]{64}$ ]] && [[ "$SOURCE_COMMIT" =~ ^[0-9a-f]{40}$ ]] || die 'invalid source authority'
PY=${PY:-${HOME}/work/venv-srmhd/bin/python}
[ -x "$PY" ] || die 'scientific Python interpreter required'
root=$(pwd -P);audit=$root/audit
[ "$(basename "$root")" = calliope_srmhd_driven_dyadic_dt_preflight_20261210 ] && [ -d "$audit" ] && [ ! -L "$audit" ] || die 'dedicated preflight root/audit required'
for p in "$root" "$PY" "$SOURCE_MANIFEST"; do case "$p" in *[[:space:]]*) die 'plain paths required' ;; esac; done
deadline=$(( $(date +%s)+12*60 ))
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0

timed() {
    local seconds=$1 log=$2;shift 2
    python3 - "$deadline" "$seconds" "$log" "$@" <<'TIMED'
from pathlib import Path
import os,signal,subprocess,sys,time
limit=min(int(sys.argv[2]),int(sys.argv[1])-time.time()-30)
assert limit>0,'shared preflight deadline exhausted'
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

python3 - "$root" "$SOURCE_MANIFEST" "$SOURCE_SHA256" "$SOURCE_COMMIT" <<'AUTH'
from pathlib import Path,PurePosixPath
import hashlib,json,sys
root=Path(sys.argv[1]);manifest=Path(sys.argv[2]);pin=sys.argv[3];commit=sys.argv[4]
assert manifest==root/'audit/source_sha256.json' and not any(p.is_symlink() for p in (manifest,*manifest.parents))
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(manifest)==pin
sources=json.loads(manifest.read_text());assert len(sources)==334
for rel,h in sources.items():
 p=PurePosixPath(rel);q=root/rel
 assert rel and not p.is_absolute() and '..' not in p.parts and p.as_posix()==rel and q.is_file() and not any(v.is_symlink() for v in (q,*q.parents)) and sha(q)==h
a=json.loads((root/'audit/authorization.json').read_text())
assert a['approved'] and a['mode']=='preflight_only' and a['max_jobs']==1 and a['native_solver_runs_max']==0
assert a['resource']=='cpu_4' and a['slots']==4 and a['h_rt_s']==900 and a['budget_minutes']==12 and a['points_upper']==.003 and a['core_h_upper']==1.
assert a['source_commit']==commit and a['source_manifest_sha256']==pin and not a['retry'] and not a['resume']
with (root/'audit/source_before.json').open('x') as f:json.dump(dict(pass_=True,source_files=334,source_manifest_sha256=pin,source_commit=commit,native_solver_runs=0),f,indent=2);f.write('\n')
AUTH
. /etc/profile.d/modules.sh
module purge
module load cuda/12.3.2 openmpi/5.0.2-gcc fftw/3.3.10-gcc hdf5-parallel/1.14.3/gcc11.4.1 netcdf-parallel/4.9.2/gcc11.4.1
ulimit -s unlimited
export OMP_STACKSIZE=512M
workflow=tests/SRMHD_COMP_ISOTH/stages/driven_common_dt.py
tests=tests/SRMHD_COMP_ISOTH/stages/test_driven_common_dt.py
component=tests/SRMHD_COMP_ISOTH/unit/test_forcing_common_dt_fortran.py
clock=tests/SRMHD_COMP_ISOTH/unit/test_clock_fortran.py
assert_report() {
    "$PY" -I -B - "$1" "$2" "$3" <<'REPORT'
from pathlib import Path
import json,sys
d=json.loads(Path(sys.argv[1]).read_text())
assert d['pass_'] and d['phase']==sys.argv[2] and d['tests']==d['expected_tests']==int(sys.argv[3]) and d['skips']==d['errors']==d['failures']==0
assert d.get('sources_unchanged',d.get('source_unchanged')) is True
REPORT
}

timed 30 "$audit/workflow_stdlib.log" "$PY" -I -B "$tests" --stdlib-only --work-dir "$audit/workflow_stdlib_work" --report "$audit/workflow_stdlib.json"
assert_report "$audit/workflow_stdlib.json" stdlib 8
timed 30 "$audit/component_stdlib.log" "$PY" -I -B "$component" --stdlib-only --work-dir "$audit/component_stdlib_work" --report "$audit/component_stdlib.json"
assert_report "$audit/component_stdlib.json" stdlib 4
timed 30 "$audit/clock_stdlib.log" "$PY" -I -B "$clock" --stdlib-only --work-dir "$audit/clock_stdlib_work" --report "$audit/clock_stdlib.json"
assert_report "$audit/clock_stdlib.json" stdlib 4
# Actual extracted tt/tsc additions in debug/production precede all field
# preparation. The original nominal failure remains a required negative control.
timed 90 "$audit/clock.log" "$PY" -I -B "$clock" --science-only --work-dir "$audit/clock_work" --report "$audit/clock.json" \
    --source-manifest "$SOURCE_MANIFEST" --source-sha256 "$SOURCE_SHA256"
assert_report "$audit/clock.json" science 6
# Python independently checks all13313times with the same original clock gate.
timed 90 "$audit/analytic.log" "$PY" -I -B "$tests" --analytic-only --work-dir "$audit/analytic_work" --report "$audit/analytic.json"
assert_report "$audit/analytic.json" analytic 6
timed 120 "$audit/prepare.log" "$PY" -I -B "$workflow" prepare --source-manifest "$SOURCE_MANIFEST" --source-sha256 "$SOURCE_SHA256"
manifest=$root/tests/SRMHD_COMP_ISOTH/runs/driven_dyadic_dt_20261210_reference/manifest.json
pin=$("$PY" -I -B - "$manifest" <<'PIN'
from pathlib import Path
import hashlib,sys
print(hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest())
PIN
)
timed 420 "$audit/forcing_science.log" "$PY" -I -B "$component" --science-only --manifest "$manifest" --sha256 "$pin" \
    --source-manifest "$SOURCE_MANIFEST" --source-sha256 "$SOURCE_SHA256" --work-dir "$audit/forcing_science_work" --report "$audit/forcing_science.json"
assert_report "$audit/forcing_science.json" science 6
timed 120 "$audit/input_tests.log" "$PY" -I -B "$tests" --inputs-only --manifest "$manifest" --sha256 "$pin" \
    --source-manifest "$SOURCE_MANIFEST" --source-sha256 "$SOURCE_SHA256" --work-dir "$audit/input_work" --report "$audit/input_tests.json"
assert_report "$audit/input_tests.json" inputs 2
"$PY" -I -B - "$audit/input_tests.json" <<'INPUTS'
from pathlib import Path
import json,sys
d=json.loads(Path(sys.argv[1]).read_text())
assert d['native_solver_runs']==d['qsub_calls']==0 and d['real_copy_verifier'] and d['copy_sharedrunner_stub']
INPUTS
timed 90 "$audit/fresh_verify.log" "$PY" -I -B "$workflow" verify --fresh --manifest "$manifest" --sha256 "$pin" \
    --source-manifest "$SOURCE_MANIFEST" --source-sha256 "$SOURCE_SHA256"
"$PY" -I -B - "$SOURCE_MANIFEST" "$SOURCE_SHA256" "$manifest" "$pin" <<'FINISH'
from pathlib import Path
import hashlib,json,sys
root=Path.cwd();source=Path(sys.argv[1]);sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(source)==sys.argv[2]
for rel,pin in json.loads(source.read_text()).items():
 p=root/rel;assert p.is_file() and not any(v.is_symlink() for v in (p,*p.parents)) and sha(p)==pin
reference=Path(sys.argv[3]);assert sha(reference)==sys.argv[4]
d=json.loads(reference.read_text());runs=root/'tests/SRMHD_COMP_ISOTH/runs/driven_dyadic_dt_20261210'
for case in d['case_order']:
 p=runs/case;assert {q.name for q in p.iterdir()}=={'case.json','calliope.in','nproc','exe','ic'}
clock=json.loads((root/'audit/clock.json').read_text());analytic=json.loads((root/'audit/analytic.json').read_text())
plan=d['cases'][d['case_order'][0]]['clock_plan']
assert clock['pass_'] and clock['phase']=='science' and clock['tests']==clock['expected_tests']==6 and clock['source_unchanged']
assert clock['threshold_changed'] is False and clock['old_failure_reclassified'] is False and clock['evidence']['clock_plan']==plan
assert all(d['cases'][name]['clock_plan']==plan for name in d['case_order'])
assert analytic['sequential_clock']['clock_plan']==plan and analytic['sequential_clock']['within_original_gate'] is True
assert analytic['sequential_clock']['max_abs_error']==0 and analytic['sequential_clock']['nominal_negative_control']['within_original_gate'] is False
assert analytic['sequential_clock']['original_failure_reclassified'] is False
forcing=json.loads((root/'audit/forcing_science.json').read_text());assert forcing['clock_plan']==plan
assert d['source_manifest_sha256']==sys.argv[2] and d['schema']=='srmhd-driven-common-dt-input-v2'
evidence={name:sha(root/'audit'/(name+'.json')) for name in ('workflow_stdlib','component_stdlib','clock_stdlib','clock','analytic','forcing_science','input_tests')}
receipt=dict(schema='srmhd-driven-common-dt-preflight-v2',pass_=True,mode='preflight_only',source_files=334,source_manifest_sha256=sys.argv[2],
 manifest_sha256=sys.argv[4],protocol_sha256=d['protocol_sha256'],cases=d['case_order'],dt=d['cases'][d['case_order'][0]]['dt'],nstep=13312,
 binary=d['binary'],compiled_build_receipt_sha256=d['compiled_build_receipt_sha256'],native_solver_runs=0,clock_gate='existing1e-9*dt',
 clock_plan=plan,clock_component=clock,nominal_dt=plan['nominal_dt'],nominal_t_end_TA=8,
 actual_t_end=d['cases'][d['case_order'][0]]['t_end'],actual_t_end_TA=d['cases'][d['case_order'][0]]['actual_t_end_TA'],
 evidence_sha256=evidence,
 scope='Prerequisites only; no evolved fields, no approved native allocation; source/protocol/dt/steps/binary/compiler tuple required for future use.')
with (root/'audit/preflight_summary.json').open('x') as f:json.dump(receipt,f,indent=2);f.write('\n')
FINISH
