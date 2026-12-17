#!/bin/bash
# Four fixed amplitude cases in one separately approved job; no retries/resume.
# DRYRUN requires explicit stubs on a copy and the real pinned input verifier.
set -euo pipefail
RESOURCE=${RESOURCE:-cpu_4}
PAR=${PAR:-4}
H_RT=${H_RT:-0:15:00}
BUDGET=${BUDGET:-12}
CASEFILE=${CASEFILE:-tests/SRMHD_COMP_ISOTH/runs/driven_amplitude_20261208/cases_driven_amplitude.txt}
REF_MANIFEST=${REF_MANIFEST:-}
REF_SHA256=${REF_SHA256:-}
PY=${PY:-${HOME}/work/venv-srmhd/bin/python}
EXE=bin/calliope_srmhd_driven_8dae206
WORKFLOW=tests/SRMHD_COMP_ISOTH/stages/driven_amplitude.py
RUNNER=tests/SRMHD_COMP_ISOTH/stages/job-tsubame-cpu.sh
die() { echo "driven-amplitude: $*" >&2; exit 1; }
science_python() {
    NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 "$PY" -I -B "$@"
}
[ "$RESOURCE" = cpu_4 ] && [ "$PAR" = 4 ] && [ "$H_RT" = 0:15:00 ] && [ "$BUDGET" = 12 ] \
    || die 'requires cpu_4/PAR4/h_rt0:15:00/BUDGET12'
case "${DRYRUN:-}" in ''|1) ;; *) die 'invalid DRYRUN flag' ;; esac
[ -z "${RESUME_MANIFEST:-}${RESUME_SHA256:-}${JOB_DEADLINE:-}${CASES:-}" ] \
    || die 'external resume/deadline/case override is not supported'
[ -n "$REF_MANIFEST" ] && [[ "$REF_SHA256" =~ ^[0-9a-f]{64}$ ]] || die 'external reference SHA256 pin required'
[ -f "$REF_MANIFEST" ] && [ ! -L "$REF_MANIFEST" ] && [ -f "$CASEFILE" ] && [ ! -L "$CASEFILE" ] \
    && [ ! -L "$(dirname "$CASEFILE")" ] || die 'missing or aliased input manifest/list/root'
[ "$(basename "$CASEFILE")" = cases_driven_amplitude.txt ] && [ -x "$PY" ] && [ -f "$WORKFLOW" ] \
    && [ -f "$RUNNER" ] && [ -x "$EXE" ] || die 'missing workflow, binary or canonical list'
if [ "${DRYRUN:-}" = 1 ]; then
    [ -x "${MPIRUN:-}" ] && [ -x "${DRYRUN_CHECKER:-}" ] || die 'DRYRUN needs executable MPI/checker stubs'
else
    [ -z "${DRYRUN_CHECKER:-}${MPIRUN:-}" ] || die 'production MPI/checker overrides are forbidden'
fi
deadline=$(( $(date +%s) + 12*60 ))
CASEFILE=$(readlink -f "$CASEFILE") || exit 1
REF_MANIFEST=$(readlink -f "$REF_MANIFEST") || exit 1
case_root=$(dirname "$CASEFILE"); repo_root=$(pwd -P)
for value in "$CASEFILE" "$REF_MANIFEST" "$PY"; do
    case "$value" in *[[:space:],]*) die 'qsub paths may not contain commas or whitespace' ;; esac
done
case "$case_root" in "$repo_root"/check_*|"$repo_root"/tasks/*|"$repo_root"/src/*|"$repo_root"/bin/*)
    die 'previous audit/source tree is protected' ;; esac
runs_prefix="$repo_root/tests/SRMHD_COMP_ISOTH/runs/"
case "$case_root" in "$runs_prefix"*)
    relative=${case_root#"$runs_prefix"}
    case "$relative" in driven_amplitude_*) ;; *) die 'previous run trees are protected' ;; esac ;;
esac
expected=(cold_chi0p01 hot_chi0p01 cold_chi0p03 hot_chi0p03)
cases=(); while IFS= read -r line || [ -n "$line" ]; do cases+=("$line"); done < "$CASEFILE"
[ "${#cases[@]}" = 4 ] || die 'requires exactly four cases'
for i in 0 1 2 3; do
    c=${cases[$i]}
    [ -d "$c" ] && [ ! -L "$c" ] && [ "$(readlink -f "$c")" = "$case_root/${expected[$i]}" ] \
        || die 'case order/path differs'
    for name in case.json calliope.in nproc exe; do
        [ -f "$c/$name" ] && [ ! -L "$c/$name" ] || die 'case input is missing or aliased'
    done
    [ "$(cat "$c/nproc")" = 4 ] && [ -d "$c/ic" ] && [ ! -L "$c/ic" ] || die 'case ranks or IC differ'
    e=$(cat "$c/exe")
    [ "$e" = "$EXE" ] && [ -f "$e" ] && [ -x "$e" ] || die 'case executable is missing'
    for entry in "$c"/* "$c"/.[!.]* "$c"/..?*; do
        [ -e "$entry" ] || [ -L "$entry" ] || continue
        case "$(basename "$entry")" in case.json|calliope.in|nproc|exe|ic) ;; *) die 'case is not fresh' ;; esac
    done
done
[ ! -e "$case_root/summary_driven_amplitude.json" ] && [ ! -L "$case_root/summary_driven_amplitude.json" ] \
    || die 'summary already exists'
# Explicit failure handling also works in Bash 3.2 conditional/case contexts.
science_python "$WORKFLOW" verify --runs "$case_root" --manifest "$REF_MANIFEST" --sha256 "$REF_SHA256" --fresh || exit 1
if [ "${DRYRUN:-}" != 1 ] && [ -z "${JOB_ID:-}" ]; then
    exec qsub -g tgh-26IDS -l cpu_4=1 -l h_rt=0:15:00 -N "${NAME:-driven_amplitude}" -cwd -j y \
        -v CASEFILE="$CASEFILE",REF_MANIFEST="$REF_MANIFEST",REF_SHA256="$REF_SHA256",PY="$PY",RESOURCE=cpu_4,PAR=4,BUDGET=12 "$0"
fi
if [ "${DRYRUN:-}" != 1 ]; then
    [ "${NHOSTS:-0}" = 1 ] && [ "${NSLOTS:-0}" = 4 ] || die 'requires one host/four slots'
fi
status=0
for c in "${cases[@]}"; do
    minutes=$(( (deadline-$(date +%s))/60 ))
    if [ "$minutes" -lt 4 ]; then status=1; break; fi
    if ! CASES="$c" CASEFILE="$CASEFILE" EXE="$EXE" RESOURCE=cpu_4 PAR=4 \
        BUDGET="$minutes" SINGLE_ATTEMPT=1 JOB_DEADLINE="$deadline" bash "$RUNNER"; then status=1; break; fi
    if [ ! -f "$c/exit_status" ] || [ -L "$c/exit_status" ] || [ "$(cat "$c/exit_status")" != 'exit 0' ]; then status=1; break; fi
    if [ "${DRYRUN:-}" = 1 ]; then
        if ! "$DRYRUN_CHECKER" check "$c" --manifest "$REF_MANIFEST" --sha256 "$REF_SHA256"; then status=1; break; fi
    elif ! science_python "$WORKFLOW" check "$c" --manifest "$REF_MANIFEST" --sha256 "$REF_SHA256"; then status=1; break
    fi
done
# Keep failed output and still request a separate partial report.
if [ "${DRYRUN:-}" = 1 ]; then
    "$DRYRUN_CHECKER" analyze --runs "$case_root" --manifest "$REF_MANIFEST" --sha256 "$REF_SHA256" || status=1
else
    science_python "$WORKFLOW" analyze --runs "$case_root" --manifest "$REF_MANIFEST" --sha256 "$REF_SHA256" || status=1
fi
exit "$status"
