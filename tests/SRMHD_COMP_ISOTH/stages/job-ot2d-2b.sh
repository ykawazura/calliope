#!/bin/bash
# One NP4 job, with one native attempt and a strict check per case.
# Invoke with bash, not qsub. DRYRUN=1 requires MPIRUN and DRYRUN_CHECKER
# stubs and must only be used on a copy; it does not submit or run a solver.
set -euo pipefail

RESOURCE=${RESOURCE:-cpu_4}
PAR=${PAR:-4}
H_RT=${H_RT:-1:00:00}
BUDGET=${BUDGET:-57}
EXE=${EXE:-bin/calliope_srmhd_v2e_stats_a5a095f}
CASEFILE=${CASEFILE:-tests/SRMHD_COMP_ISOTH/runs/ot2d/early2b/cases_2b.txt}
RUNNER=tests/SRMHD_COMP_ISOTH/stages/job-tsubame-cpu.sh
CHECKER=tests/SRMHD_COMP_ISOTH/stages/analyze_ot2d_2b_runs.py
PY=${PY:-${HOME}/work/venv-srmhd/bin/python}
REF_MANIFEST=${REF_MANIFEST:-}
REF_SHA256=${REF_SHA256:-}
RESUME_MANIFEST=${RESUME_MANIFEST:-}
RESUME_SHA256=${RESUME_SHA256:-}
resume_mode=0
if [ -n "$REF_MANIFEST$REF_SHA256$RESUME_MANIFEST$RESUME_SHA256" ]; then
    [ -n "$REF_MANIFEST" ] && [ -n "$RESUME_MANIFEST" ] \
        && [[ "$REF_SHA256" =~ ^[0-9a-f]{64}$ ]] && [[ "$RESUME_SHA256" =~ ^[0-9a-f]{64}$ ]] \
        || { echo 'resume requires both manifests and externally pinned SHA256 values' >&2; exit 1; }
    [ -f "$REF_MANIFEST" ] && [ ! -L "$REF_MANIFEST" ] \
        && [ -f "$RESUME_MANIFEST" ] && [ ! -L "$RESUME_MANIFEST" ] \
        || { echo 'missing/aliased reference or resume manifest' >&2; exit 1; }
    REF_MANIFEST=$(readlink -f "$REF_MANIFEST")
    RESUME_MANIFEST=$(readlink -f "$RESUME_MANIFEST")
    resume_mode=1
fi
science_python() {
    NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 "$PY" -I "$@"
}

if [ "$RESOURCE" != cpu_4 ] || [ "$PAR" != 4 ] || [ "$H_RT" != 1:00:00 ] || [ "$BUDGET" != 57 ]; then
    echo '2b requires cpu_4/PAR4/h_rt1:00:00/BUDGET57' >&2
    exit 1
fi
[ -f "$CASEFILE" ] && [ -x "$EXE" ] && [ -f "$RUNNER" ] || { echo 'missing case list, executable or runner' >&2; exit 1; }
CASEFILE=$(readlink -f "$CASEFILE")
EXE=$(readlink -f "$EXE")
for value in "$CASEFILE" "$EXE" "$REF_MANIFEST" "$RESUME_MANIFEST"; do
    case "$value" in *','*|*' '*) echo 'qsub paths may not contain commas or spaces' >&2; exit 1 ;; esac
done
mapfile -t cases < "$CASEFILE"
[ "${#cases[@]}" = 16 ] || { echo 'the 2b case list must contain 16 entries' >&2; exit 1; }
case_root=$(dirname "$CASEFILE")
index=0
for n in 256 128; do
    for eps in 005 01; do
        for code in sr parent; do
            for refinement in coarse half; do
                expected=${code}_e${eps}_N${n}_${refinement}
                c=${cases[$index]}
                [ ! -L "$c" ] && [ "$(readlink -f "$c")" = "$case_root/$expected" ] \
                    || { echo "2b case order or path differs: $c" >&2; exit 1; }
                index=$((index+1))
            done
        done
    done
done
if [ "$resume_mode" = 1 ]; then
    # Command substitution propagates verification failure; mapfile alone would
    # lose the status of a process substitution and could silently skip work.
    remaining_paths=$(science_python tests/SRMHD_COMP_ISOTH/stages/prepare_ot2d_2b_resume.py verify \
        "$case_root" --reference-manifest "$REF_MANIFEST" --reference-sha256 "$REF_SHA256" \
        --manifest "$RESUME_MANIFEST" --sha256 "$RESUME_SHA256")
    mapfile -t remaining_cases <<< "$remaining_paths"
    count=${#remaining_cases[@]}
    [ "$count" -gt 0 ] && [ "$count" -lt 16 ] || { echo 'invalid resume suffix length' >&2; exit 1; }
    for ((i=0;i<count;i++)); do
        [ "${remaining_cases[$i]}" = "$(readlink -f "${cases[$((16-count+i))]}")" ] \
            || { echo 'verified resume paths are not the canonical suffix' >&2; exit 1; }
    done
    cases=("${remaining_cases[@]}")
fi
for c in "${cases[@]}"; do
    [ -n "$c" ] && [ -f "$c/calliope.in" ] && [ -f "$c/nproc" ] \
        && [ "$(cat "$c/nproc")" = 4 ] || { echo "bad 2b input: $c" >&2; exit 1; }
    e=$EXE
    [ ! -f "$c/exe" ] || e=$(cat "$c/exe")
    [ -x "$e" ] && [ -f "$e" ] || { echo "missing case executable: $c" >&2; exit 1; }
    for name in exit_status calliope_run.in calliope.out.std restart postcheck_2b.json postcheck_2b_reference.json; do
        [ ! -e "$c/$name" ] && [ ! -L "$c/$name" ] \
            || { echo "case already has execution output: $c/$name" >&2; exit 1; }
    done
    if compgen -G "$c/chunk_*" >/dev/null; then echo "case has chunks: $c" >&2; exit 1; fi
done

if [ "${DRYRUN:-}" != 1 ] && [ -z "${JOB_ID:-}" ]; then
    [ -z "${DRYRUN_CHECKER:-}" ] || { echo 'DRYRUN_CHECKER is only allowed in DRYRUN=1' >&2; exit 1; }
    exec qsub -g tgh-26IDS -l cpu_4=1 -l h_rt=1:00:00 -N "${NAME:-ot2d_2b}" -cwd -j y \
        -v CASEFILE="$CASEFILE",EXE="$EXE",PAR=4,RESOURCE=cpu_4,BUDGET=57,REF_MANIFEST="$REF_MANIFEST",REF_SHA256="$REF_SHA256",RESUME_MANIFEST="$RESUME_MANIFEST",RESUME_SHA256="$RESUME_SHA256" "$0"
fi
if [ "${DRYRUN:-}" = 1 ]; then
    [ -n "${MPIRUN:-}" ] && [ -x "${DRYRUN_CHECKER:-}" ] || { echo 'DRYRUN needs MPI and checker stubs' >&2; exit 1; }
else
    [ "${NHOSTS:-0}" = 1 ] && [ "${NSLOTS:-0}" = 4 ] || { echo '2b requires one host and four slots' >&2; exit 1; }
    [ -z "${DRYRUN_CHECKER:-}" ] && [ -x "$PY" ] || { echo 'invalid production checker' >&2; exit 1; }
fi

deadline=$(( $(date +%s) + 57*60 ))
if [ "$resume_mode" = 1 ] && [ "${DRYRUN:-}" != 1 ]; then
    # Diagnostic only: a future node cannot establish the missing arrays from
    # the original failed postcheck. Raw IC/reference equality is mandatory.
    diagnostic="${RESUME_MANIFEST}.node_${JOB_ID}.json"
    science_python tests/SRMHD_COMP_ISOTH/stages/ot2d_2b_reference.py diagnose "${cases[0]}" \
        --manifest "$REF_MANIFEST" --sha256 "$REF_SHA256" --out "$diagnostic"
fi
for c in "${cases[@]}"; do
    remaining=$(( deadline - $(date +%s) ))
    minutes=$(( remaining/60 ))
    if [ "$minutes" -lt 4 ]; then echo "2b budget exhausted before $c" >&2; exit 1; fi
    echo "=== 2b one attempt: $c ($remaining s remain)"
    CASES="$c" CASEFILE="$CASEFILE" EXE="$EXE" RESOURCE=cpu_4 PAR=4 \
        BUDGET="$minutes" SINGLE_ATTEMPT=1 JOB_DEADLINE="$deadline" bash "$RUNNER"
    [ -f "$c/exit_status" ] && [ "$(cat "$c/exit_status")" = 'exit 0' ] \
        || { echo "2b stopped after an incomplete or failed attempt: $c" >&2; exit 1; }
    if [ "${DRYRUN:-}" = 1 ]; then
        "$DRYRUN_CHECKER" "$c" || { echo "2b postcheck failed: $c" >&2; exit 1; }
    else
        reference_args=()
        if [ "$resume_mode" = 1 ]; then
            reference_args=(--reference-manifest "$REF_MANIFEST" --reference-sha256 "$REF_SHA256")
        fi
        science_python "$CHECKER" "$c" "${reference_args[@]}" || { echo "2b postcheck failed: $c" >&2; exit 1; }
    fi
done
echo '=== 2b all 16 cases passed the comparison-condition checks; scientific verdict not_assessed'
