#!/bin/bash
# One approved cpu4 job: tests -> N128 generation -> input checks -> two probes.
# Outer bootstrap is stdlib/hash only; all scientific work requires --inside.
set -euo pipefail
set -C
RESOURCE=${RESOURCE:-cpu_4}
PAR=${PAR:-4}
H_RT=${H_RT:-0:30:00}
BUDGET=${BUDGET:-27}
PY=${PY:-${HOME}/work/venv-srmhd/bin/python}
SOURCE_MANIFEST=${SOURCE_MANIFEST:-}
SOURCE_SHA256=${SOURCE_SHA256:-}
DONOR_MANIFEST=${DONOR_MANIFEST:-}
DONOR_SHA256=eb54c849506d9b34f206d65c35e8ea55636d686d8d22c48f0265cc1a2c89a026
EXE=bin/calliope_srmhd_driven_8dae206
WORKFLOW=tests/SRMHD_COMP_ISOTH/stages/driven_n128_probe.py
TESTS=tests/SRMHD_COMP_ISOTH/stages/test_driven_n128_probe.py
RUNNER=tests/SRMHD_COMP_ISOTH/stages/job-tsubame-cpu.sh
repo_root=$(pwd -P)
audit=$repo_root/audit
runs=$repo_root/tests/SRMHD_COMP_ISOTH/runs/driven_n128_probe_20261209
reference=${runs}_reference
casefile=$runs/cases_driven_n128_probe.txt
manifest=$reference/manifest.json
die() { echo "driven-n128-probe: $*" >&2; exit 1; }
isolated_python() {
    NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 "$PY" -I -B "$@"
}
[ "$RESOURCE" = cpu_4 ] && [ "$PAR" = 4 ] && [ "$H_RT" = 0:30:00 ] && [ "$BUDGET" = 27 ] \
    || die 'requires cpu_4/PAR4/h_rt0:30:00/BUDGET27'
[ "$#" = 0 ] || { [ "$#" = 1 ] && [ "$1" = --inside ]; } || die 'unknown mode'
mode=${1:-outer}
[ -x "$PY" ] && [ -d "$audit" ] && [ ! -L "$audit" ] || die 'interpreter/new audit directory required'
[ -z "${RESUME_MANIFEST:-}${RESUME_SHA256:-}${JOB_DEADLINE:-}${CASES:-}${CASEFILE:-}${REF_MANIFEST:-}${REF_SHA256:-}" ] \
    || die 'external resume/deadline/case/new-reference overrides are forbidden'
case "${DRYRUN:-}" in ''|1) ;; *) die 'invalid DRYRUN flag' ;; esac
for value in "$repo_root" "$SOURCE_MANIFEST" "$DONOR_MANIFEST" "$PY"; do
    case "$value" in ''|*[[:space:]]*) die 'explicit plain paths without whitespace required' ;; esac
done
[[ "$SOURCE_SHA256" =~ ^[0-9a-f]{64}$ ]] || die 'external committed-source SHA256 required'

origin_check() {
    isolated_python - "$repo_root" "$SOURCE_MANIFEST" "$SOURCE_SHA256" "$DONOR_MANIFEST" "$1" <<'ORIGIN'
from pathlib import Path,PurePosixPath
import hashlib,json,os,sys
root=Path(sys.argv[1]);source=Path(sys.argv[2]);pin=sys.argv[3];donor=Path(sys.argv[4]);absent=sys.argv[5]=='absent'
def plain(p):
 if not p.is_absolute() or any(q.is_symlink() for q in (p,*p.parents)):raise ValueError('aliased/nonabsolute authority path')
 return p
plain(root);plain(source);plain(donor)
if source.parent!=root/'audit' or not source.is_file():raise ValueError('new audit source manifest required')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
if sha(source)!=pin:raise ValueError('committed source-map SHA differs')
records=json.loads(source.read_text())
required={'tests/SRMHD_COMP_ISOTH/stages/job-driven-n128-probe.sh','tests/SRMHD_COMP_ISOTH/stages/driven_n128_probe.py','tests/SRMHD_COMP_ISOTH/stages/test_driven_n128_probe.py','tests/SRMHD_COMP_ISOTH/stages/job-tsubame-cpu.sh','src/model/SRMHD_COMP_ISOTH/advance.F90','src/model/SRMHD_COMP_ISOTH/force.F90'}
if not isinstance(records,dict) or len(records)!=321 or not required<=set(records):raise ValueError('complete321-file committed source map required')
for rel,h in records.items():
 p=PurePosixPath(rel)
 if not rel or p.is_absolute() or p.as_posix()!=rel or '..' in p.parts or '\\' in rel:raise ValueError('unsafe source path')
 q=plain(root/rel)
 if not q.is_file() or sha(q)!=h:raise ValueError('committed source bytes changed')
if sha(donor)!='eb54c849506d9b34f206d65c35e8ea55636d686d8d22c48f0265cc1a2c89a026':raise ValueError('original donor external pin differs')
if json.loads(donor.read_text()).get('schema')!='srmhd-driven-perf-input-v1':raise ValueError('donor authority schema differs')
binary=plain(root/'bin/calliope_srmhd_driven_8dae206')
if not os.access(binary,os.X_OK) or hashlib.md5(binary.read_bytes()).hexdigest()!='8b3e8550ea1653e6d2c5f38b57478ed4':raise ValueError('fixed executable changed')
for name in ('driven_n128_probe_20261209','driven_n128_probe_20261209_reference'):
 p=plain(root/'tests/SRMHD_COMP_ISOTH/runs'/name)
 if absent and (p.exists() or p.is_symlink()):raise ValueError('new outputs must be absent before generation')
print(json.dumps(dict(pass_=True,source_files=321,source_sha256=pin,donor_sha256='eb54c849506d9b34f206d65c35e8ea55636d686d8d22c48f0265cc1a2c89a026',new_outputs_absent=absent,scientific_imports=0)))
ORIGIN
}

if [ "$mode" = outer ]; then
    [ -z "${JOB_ID:-}${DRYRUN:-}${DRYRUN_CHECKER:-}${MPIRUN:-}" ] || die 'outer submission cannot run inside a job or use DRYRUN overrides'
    origin_check absent > "$audit/source_check_before_submit.json" || exit 1
    # The launcher exports only fixed nonsecret values; no -v/-V scheduler option.
    isolated_python - "$repo_root" "$SOURCE_MANIFEST" "$SOURCE_SHA256" "$DONOR_MANIFEST" "$PY" <<'LAUNCH' || exit 1
from pathlib import Path
import hashlib,json,shlex,sys,time
root=Path(sys.argv[1]);audit=root/'audit'
values=dict(SOURCE_MANIFEST=sys.argv[2],SOURCE_SHA256=sys.argv[3],DONOR_MANIFEST=sys.argv[4],PY=sys.argv[5],RESOURCE='cpu_4',PAR='4',H_RT='0:30:00',BUDGET='27')
attempt=dict(attempt=1,max_jobs=1,time_unix=time.time(),resource='cpu_4',slots=4,h_rt_s=1800,budget_minutes=27,points_upper=.006,core_h_upper=2.,source_sha256=values['SOURCE_SHA256'],donor_sha256='eb54c849506d9b34f206d65c35e8ea55636d686d8d22c48f0265cc1a2c89a026',retry=False,resume=False)
with (audit/'submission_attempt.json').open('x') as f:json.dump(attempt,f,indent=2);f.write('\n')
lines=['#!/bin/bash','set -euo pipefail','cd '+shlex.quote(str(root)),
 'unset DRYRUN DRYRUN_CHECKER MPIRUN JOB_DEADLINE RESUME_MANIFEST RESUME_SHA256 CASES CASEFILE REF_MANIFEST REF_SHA256']
lines+=['export '+key+'='+shlex.quote(value) for key,value in values.items()]
lines+=['exec /bin/bash '+shlex.quote(str(root/'tests/SRMHD_COMP_ISOTH/stages/job-driven-n128-probe.sh'))+' --inside']
launcher=audit/'launch_n128_probe.sh';text='\n'.join(lines)+'\n'
with launcher.open('x') as f:f.write(text)
launcher.chmod(0o700)
with (audit/'launcher_receipt.json').open('x') as f:json.dump(dict(sha256=hashlib.sha256(text.encode()).hexdigest(),source_sha256=values['SOURCE_SHA256'],resource='cpu_4',slots=4,h_rt_s=1800,budget_minutes=27),f,indent=2);f.write('\n')
LAUNCH
    if ! qsub -g tgh-26IDS -l cpu_4=1 -l h_rt=0:30:00 -N srmhd_n128_probe -cwd -j y "$audit/launch_n128_probe.sh" > "$audit/submission.log" 2>&1; then
        cat "$audit/submission.log"; exit 1
    fi
    isolated_python - "$audit" <<'ACK' || exit 1
from pathlib import Path
import json,sys
p=Path(sys.argv[1]);text=(p/'submission.log').read_text()
ids=[line.split()[2] for line in text.splitlines() if line.startswith('Your job ')]
if len(ids)!=1 or not ids[0].isdigit():raise ValueError('ACK uncertain; preserve original attempt and never resubmit')
record=dict(json.loads((p/'submission_attempt.json').read_text()),job_id=int(ids[0]),submit_exit=0)
with (p/'submitted_job.json').open('x') as f:json.dump(record,f,indent=2);f.write('\n')
ACK
    cat "$audit/submission.log"
    exit 0
fi

[[ "${JOB_ID:-}" =~ ^[0-9]+$ ]] && [ "${NHOSTS:-0}" = 1 ] && [ "${NSLOTS:-0}" = 4 ] \
    || die 'scientific preflight requires one allocated host/four slots'
if [ "${DRYRUN:-}" = 1 ]; then
    [ -x "${MPIRUN:-}" ] && [ -x "${DRYRUN_CHECKER:-}" ] || die 'DRYRUN needs explicit executable MPI/checker stubs'
else
    [ -z "${MPIRUN:-}${DRYRUN_CHECKER:-}" ] || die 'production MPI/checker overrides forbidden'
fi
# Start once on the allocated compute node; all preparation/checks consume this budget.
started=$(date +%s); deadline=$(( started + 27*60 ))
isolated_python - "$audit" "$SOURCE_SHA256" "$JOB_ID" "$deadline" <<'START' || exit 1
from pathlib import Path
import hashlib,json,sys
p=Path(sys.argv[1]);attempt=json.loads((p/'submission_attempt.json').read_text());launcher=p/'launch_n128_probe.sh';receipt=json.loads((p/'launcher_receipt.json').read_text())
if attempt['source_sha256']!=sys.argv[2] or receipt['source_sha256']!=sys.argv[2] or hashlib.sha256(launcher.read_bytes()).hexdigest()!=receipt['sha256']:raise ValueError('launcher/source authority changed')
expected=dict(attempt=1,max_jobs=1,resource='cpu_4',slots=4,h_rt_s=1800,budget_minutes=27,points_upper=.006,core_h_upper=2.,donor_sha256='eb54c849506d9b34f206d65c35e8ea55636d686d8d22c48f0265cc1a2c89a026',retry=False,resume=False)
if any(attempt.get(k)!=v for k,v in expected.items()) or any(receipt.get(k)!=expected[k] for k in ('resource','slots','h_rt_s','budget_minutes')):raise ValueError('one-shot resource/donor approval envelope changed')
with (p/'job_started.json').open('x') as f:json.dump(dict(job_id=int(sys.argv[3]),source_sha256=sys.argv[2],deadline=int(sys.argv[4]),preflight_on_compute_node=True),f,indent=2);f.write('\n')
START
origin_check absent > "$audit/source_check_inside.json" || exit 1
remaining() { [ "$(( (deadline-$(date +%s))/60 ))" -ge 4 ]; }
remaining || die 'preflight budget exhausted'
isolated_python "$TESTS" --analytic-only --work-dir "$audit/analytic_work" --report "$audit/analytic_tests.json" > "$audit/analytic_tests.log" 2>&1 || exit 1
check_tests() {
    isolated_python - "$1" "$2" "$3" <<'TEST'
from pathlib import Path
import json,sys
r=json.loads(Path(sys.argv[1]).read_text());phase=sys.argv[2];n=int(sys.argv[3])
if r.get('schema')!='srmhd-driven-n128-probe-tests-v1' or r.get('phase')!=phase or r.get('pass_') is not True or r.get('tests')!=n or r.get('expected_tests')!=n or any(r.get(k)!=0 for k in ('skips','errors','failures')) or r.get('sources_unchanged') is not True:raise ValueError('complete zero-skip unchanged-source test receipt required')
if phase=='inputs' and (not r.get('copy_dryrun',{}).get('pass_') or not r['copy_dryrun'].get('real_copied_verifier') or not r['copy_dryrun'].get('original_bytes_unchanged') or r['copy_dryrun'].get('qsub_calls')!=0 or r['copy_dryrun'].get('solver_executions')!=0):raise ValueError('real-verifier copy DRYRUN receipt required')
TEST
}
check_tests "$audit/analytic_tests.json" analytic 6 || exit 1
origin_check absent > "$audit/source_check_after_analytic.json" || exit 1
remaining || die 'generation budget exhausted'
isolated_python "$WORKFLOW" gen --out "$runs" --reference-out "$reference" --donor-manifest "$DONOR_MANIFEST" > "$audit/generated_inputs.json" || exit 1
newpin=$(isolated_python - "$audit/generated_inputs.json" "$manifest" <<'PIN'
from pathlib import Path
import hashlib,json,re,sys
r=json.loads(Path(sys.argv[1]).read_text());p=Path(sys.argv[2]);h=r.get('sha256')
if r.get('manifest')!=str(p) or r.get('native_jobs')!=0 or not isinstance(h,str) or re.fullmatch('[0-9a-f]{64}',h) is None or hashlib.sha256(p.read_bytes()).hexdigest()!=h:raise ValueError('new manifest must be generated and recorded inside this job')
print(h)
PIN
) || exit 1
origin_check generated > "$audit/source_check_after_generation.json" || exit 1
remaining || die 'input-check budget exhausted'
isolated_python "$TESTS" --inputs-only --runs "$runs" --manifest "$manifest" --sha256 "$newpin" --work-dir "$audit/input_work" --report "$audit/input_tests.json" > "$audit/input_tests.log" 2>&1 || exit 1
check_tests "$audit/input_tests.json" inputs 4 || exit 1
origin_check generated > "$audit/source_check_after_inputs.json" || exit 1
isolated_python "$WORKFLOW" verify --runs "$runs" --manifest "$manifest" --sha256 "$newpin" --fresh || exit 1
cases=("$runs/cold_N128_n100" "$runs/cold_N128_n200")
status=0
for c in "${cases[@]}"; do
    minutes=$(( (deadline-$(date +%s))/60 ))
    if [ "$minutes" -lt 4 ]; then status=1; break; fi
    if ! CASES="$c" CASEFILE="$casefile" EXE="$EXE" RESOURCE=cpu_4 PAR=4 \
        BUDGET="$minutes" SINGLE_ATTEMPT=1 JOB_DEADLINE="$deadline" bash "$RUNNER"; then status=1; break; fi
    if [ ! -f "$c/exit_status" ] || [ -L "$c/exit_status" ] || [ "$(cat "$c/exit_status")" != 'exit 0' ]; then status=1; break; fi
    if [ "${DRYRUN:-}" = 1 ]; then
        if ! "$DRYRUN_CHECKER" check "$c" --manifest "$manifest" --sha256 "$newpin"; then status=1; break; fi
    elif ! isolated_python "$WORKFLOW" check "$c" --manifest "$manifest" --sha256 "$newpin"; then status=1; break
    fi
done
# Preserve raw failures and request a separate partial aggregate; the reserve is 3m.
if [ "${DRYRUN:-}" = 1 ]; then
    "$DRYRUN_CHECKER" analyze --runs "$runs" --manifest "$manifest" --sha256 "$newpin" || status=1
else
    isolated_python "$WORKFLOW" analyze --runs "$runs" --manifest "$manifest" --sha256 "$newpin" || status=1
fi
origin_check generated > "$audit/source_check_after_cases.json" || status=1
exit "$status"
