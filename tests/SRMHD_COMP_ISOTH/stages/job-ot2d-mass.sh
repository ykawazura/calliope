#!/bin/bash
# One bounded mixed-grid mass-sensitivity job. Invoke with bash, not qsub.
# DRYRUN=1 is for a fresh copy with explicit MPI/checker stubs only; the
# pinned-reference verifier still runs. No completed or partial case resumes.
set -euo pipefail

RESOURCE=${RESOURCE:-cpu_4}
PAR=${PAR:-4}
H_RT=${H_RT:-1:00:00}
BUDGET=${BUDGET:-57}
EXE=${EXE:-bin/calliope_srmhd_v2e_stats_a5a095f}
CASEFILE=${CASEFILE:-tests/SRMHD_COMP_ISOTH/runs/ot2d/mass_20261208/cases_mass.txt}
PY=${PY:-${HOME}/work/venv-srmhd/bin/python}
REF_MANIFEST=${REF_MANIFEST:-}
REF_SHA256=${REF_SHA256:-}
RUNNER=tests/SRMHD_COMP_ISOTH/stages/job-tsubame-cpu.sh
VERIFIER=tests/SRMHD_COMP_ISOTH/stages/gen_ot2d_mass.py
CHECKER=tests/SRMHD_COMP_ISOTH/stages/analyze_ot2d_mass_runs.py

die() { echo "mass: $*" >&2; exit 1; }
science_python() {
    NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 "$PY" -I "$@"
}

[ "$RESOURCE" = cpu_4 ] && [ "$PAR" = 4 ] && [ "$H_RT" = 1:00:00 ] && [ "$BUDGET" = 57 ] \
    || die 'requires cpu_4/PAR4/h_rt1:00:00/BUDGET57'
case "${DRYRUN:-}" in ''|1) ;; *) die 'DRYRUN must be unset or 1' ;; esac
[ -z "${RESUME_MANIFEST:-}${RESUME_SHA256:-}" ] || die 'resume mode is not supported'
[ -n "$REF_MANIFEST" ] && [[ "$REF_SHA256" =~ ^[0-9a-f]{64}$ ]] \
    || die 'requires a reference manifest and externally pinned SHA256'
[ -f "$REF_MANIFEST" ] && [ ! -L "$REF_MANIFEST" ] || die 'missing or aliased reference manifest'
[ -f "$CASEFILE" ] && [ ! -L "$CASEFILE" ] || die 'missing or aliased case list'
[ "$(basename "$CASEFILE")" = cases_mass.txt ] || die 'requires the canonical cases_mass.txt list'
[ -f "$EXE" ] && [ -x "$EXE" ] && [ -f "$RUNNER" ] && [ -f "$VERIFIER" ] && [ -x "$PY" ] \
    || die 'missing executable, runner, verifier or Python'
if [ "${DRYRUN:-}" = 1 ]; then
    [ -n "${MPIRUN:-}" ] && [ -x "$MPIRUN" ] && [ -x "${DRYRUN_CHECKER:-}" ] \
        || die 'DRYRUN requires executable MPI and checker stubs'
else
    [ -z "${DRYRUN_CHECKER:-}" ] || die 'DRYRUN_CHECKER is only allowed in DRYRUN=1'
    [ -f "$CHECKER" ] || die 'missing production checker'
fi

# The budget includes reference verification in the batch process. An
# optional earlier deadline can shorten it but never extend the 57 minutes.
deadline=$(( $(date +%s) + 57*60 ))
if [ -n "${JOB_DEADLINE:-}" ]; then
    [ "${DRYRUN:-}" = 1 ] || [ -n "${JOB_ID:-}" ] \
        || die 'an external JOB_DEADLINE is only supported within a batch or DRYRUN'
    [[ "$JOB_DEADLINE" =~ ^[0-9]{1,18}$ ]] || die 'JOB_DEADLINE must be Unix seconds'
    deadline_cap=$((10#$JOB_DEADLINE))
    [ "$deadline_cap" -ge "$deadline" ] || deadline=$deadline_cap
fi

[ ! -L "$(dirname "$CASEFILE")" ] || die 'case root is an alias'
CASEFILE=$(readlink -f "$CASEFILE")
EXE=$(readlink -f "$EXE")
REF_MANIFEST=$(readlink -f "$REF_MANIFEST")
case_root=$(dirname "$CASEFILE")
repo_root=$(pwd -P)
for old in calib calib4 parent_calib4 reg_stats_check early2b pilot2c_20261208 pilot2c_20261208_reference; do
    protected="$repo_root/tests/SRMHD_COMP_ISOTH/runs/ot2d/$old"
    case "$case_root" in "$protected"|"$protected/"*) die 'previous stage tree is protected' ;; esac
done
case "$case_root" in "$repo_root"/check_ot2d*) die 'previous OT audit tree is protected' ;; esac
for value in "$CASEFILE" "$EXE" "$REF_MANIFEST" "$PY"; do
    case "$value" in *[[:space:],]*) die 'qsub paths may not contain whitespace or commas' ;; esac
done
cases=()
while IFS= read -r line || [ -n "$line" ]; do cases+=("$line"); done < "$CASEFILE"
[ "${#cases[@]}" = 2 ] || die 'case list must contain exactly two cases'
expected=(sr_e1sqrt5_N128_half sr_e1sqrt5_N256_matched)
for i in 0 1; do
    c=${cases[$i]}
    [ -n "$c" ] && [ -d "$c" ] && [ ! -L "$c" ] \
        && [ "$(readlink -f "$c")" = "$case_root/${expected[$i]}" ] \
        || die 'case order or path differs from the fixed mixed-grid mass matrix'
    for name in case.json calliope.in nproc exe; do
        [ -f "$c/$name" ] && [ ! -L "$c/$name" ] || die 'missing or aliased case input'
    done
    [ -d "$c/ic" ] && [ ! -L "$c/ic" ] && [ "$(cat "$c/nproc")" = 4 ] \
        || die 'invalid IC directory or nproc'
    e=$(cat "$c/exe")
    [ -f "$e" ] && [ -x "$e" ] && [ "$(readlink -f "$e")" = "$EXE" ] \
        || die 'case executable differs'
    # This also rejects dangling output aliases and orphan tables/directories.
    # The reference verifier separately checks every input and IC/NPY byte.
    for entry in "$c"/* "$c"/.[!.]* "$c"/..?*; do
        [ -e "$entry" ] || [ -L "$entry" ] || continue
        case "$(basename "$entry")" in case.json|calliope.in|nproc|exe|ic) ;;
            *) die 'case already contains execution output or a noninput entry' ;;
        esac
    done
done

# Invoked both before qsub and at batch entry, with no regeneration. A failed
# verifier must propagate directly; never hide it in a process substitution.
science_python "$VERIFIER" verify --runs "$case_root" --manifest "$REF_MANIFEST" \
    --sha256 "$REF_SHA256" --fresh --production

if [ "${DRYRUN:-}" != 1 ] && [ -z "${JOB_ID:-}" ]; then
    exec qsub -g tgh-26IDS -l cpu_4=1 -l h_rt=1:00:00 -N "${NAME:-ot2d_mass}" -cwd -j y \
        -v CASEFILE="$CASEFILE",EXE="$EXE",PY="$PY",PAR=4,RESOURCE=cpu_4,BUDGET=57,REF_MANIFEST="$REF_MANIFEST",REF_SHA256="$REF_SHA256" "$0"
fi
if [ "${DRYRUN:-}" != 1 ]; then
    [ "${NHOSTS:-0}" = 1 ] && [ "${NSLOTS:-0}" = 4 ] || die 'requires one host and four slots'
fi

for c in "${cases[@]}"; do
    remaining=$(( deadline - $(date +%s) ))
    minutes=$(( remaining/60 ))
    [ "$minutes" -ge 4 ] || die 'budget exhausted before the next case'
    echo "=== mass one attempt: $(basename "$c") ($remaining s remain)"
    CASES="$c" CASEFILE="$CASEFILE" EXE="$EXE" RESOURCE=cpu_4 PAR=4 \
        BUDGET="$minutes" SINGLE_ATTEMPT=1 JOB_DEADLINE="$deadline" bash "$RUNNER"
    [ -f "$c/exit_status" ] && [ ! -L "$c/exit_status" ] && [ "$(cat "$c/exit_status")" = 'exit 0' ] \
        || die 'stopped after an incomplete or failed native attempt'
    if [ "${DRYRUN:-}" = 1 ]; then
        "$DRYRUN_CHECKER" "$c" --manifest "$REF_MANIFEST" --sha256 "$REF_SHA256" \
            || die 'postcheck failed'
    else
        science_python "$CHECKER" "$c" --manifest "$REF_MANIFEST" --sha256 "$REF_SHA256" \
            || die 'postcheck failed'
    fi
done
echo '=== mass both execution-condition checks passed; scientific verdict not_assessed'
