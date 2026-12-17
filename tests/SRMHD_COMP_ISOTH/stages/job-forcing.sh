#!/bin/bash
# Seven tiny implementation checks in one separately approved job. No retries.
# DRYRUN uses explicit MPI/checker stubs on a copy and the real pinned verifier.
set -euo pipefail
RESOURCE=${RESOURCE:-cpu_4}
PAR=${PAR:-4}
H_RT=${H_RT:-0:10:00}
BUDGET=${BUDGET:-7}
CASEFILE=${CASEFILE:-tests/SRMHD_COMP_ISOTH/runs/forcing_native_20261208/cases_forcing.txt}
REF_MANIFEST=${REF_MANIFEST:-}
REF_SHA256=${REF_SHA256:-}
PY=${PY:-${HOME}/work/venv-srmhd/bin/python}
EXE=bin/calliope_srmhd_v2e_stats_a5a095f
WORKFLOW=tests/SRMHD_COMP_ISOTH/stages/check_forcing.py
RUNNER=tests/SRMHD_COMP_ISOTH/stages/job-tsubame-cpu.sh
die() { echo "forcing: $*" >&2; exit 1; }
science_python() {
    NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 "$PY" -I -B "$@"
}
[ "$RESOURCE" = cpu_4 ] && [ "$PAR" = 4 ] && [ "$H_RT" = 0:10:00 ] && [ "$BUDGET" = 7 ] \
    || die 'requires cpu_4/PAR4/h_rt0:10:00/BUDGET7'
case "${DRYRUN:-}" in ''|1) ;; *) die 'invalid DRYRUN flag' ;; esac
[ -z "${RESUME_MANIFEST:-}${RESUME_SHA256:-}${JOB_DEADLINE:-}" ] || die 'external resume/deadline is not supported'
[ -n "$REF_MANIFEST" ] && [[ "$REF_SHA256" =~ ^[0-9a-f]{64}$ ]] || die 'external reference SHA256 pin required'
[ -f "$REF_MANIFEST" ] && [ ! -L "$REF_MANIFEST" ] && [ -f "$CASEFILE" ] && [ ! -L "$CASEFILE" ] \
    && [ ! -L "$(dirname "$CASEFILE")" ] || die 'missing or aliased input manifest/list/root'
[ "$(basename "$CASEFILE")" = cases_forcing.txt ] && [ -x "$PY" ] && [ -f "$WORKFLOW" ] \
    && [ -f "$RUNNER" ] && [ -x "$EXE" ] || die 'missing workflow, binary or canonical list'
if [ "${DRYRUN:-}" = 1 ]; then
    [ -x "${MPIRUN:-}" ] && [ -x "${DRYRUN_CHECKER:-}" ] || die 'DRYRUN needs executable MPI/checker stubs'
else
    [ -z "${DRYRUN_CHECKER:-}" ] || die 'stub checker is not allowed in production'
    [ -z "${MPIRUN:-}" ] || die 'production MPIRUN override is forbidden'
fi
deadline=$(( $(date +%s) + 7*60 ))
CASEFILE=$(readlink -f "$CASEFILE"); REF_MANIFEST=$(readlink -f "$REF_MANIFEST")
case_root=$(dirname "$CASEFILE"); repo_root=$(pwd -P)
for value in "$CASEFILE" "$REF_MANIFEST" "$PY"; do
    case "$value" in *[[:space:],]*) die 'qsub paths may not contain commas or whitespace' ;; esac
done
case "$case_root" in "$repo_root"/check_*|"$repo_root"/tasks/*|"$repo_root"/src/*|"$repo_root"/bin/*)
    die 'previous audit/source tree is protected' ;; esac
runs_prefix="$repo_root/tests/SRMHD_COMP_ISOTH/runs/"
case "$case_root" in "$runs_prefix"*)
    relative=${case_root#"$runs_prefix"}
    case "$relative" in forcing_native_*) ;; *) die 'previous run trees are protected' ;; esac ;;
esac
expected=(off_quiet_old_np4 off_quiet_candidate_np4 off_active_old_np4 off_active_candidate_np4
          driven_quiet_candidate_np4 driven_active_candidate_np4 driven_quiet_candidate_np1)
cases=(); while IFS= read -r line || [ -n "$line" ]; do cases+=("$line"); done < "$CASEFILE"
[ "${#cases[@]}" = 7 ] || die 'requires exactly seven cases'
for i in 0 1 2 3 4 5 6; do
    c=${cases[$i]}; np=4; [ "$i" != 6 ] || np=1
    [ -d "$c" ] && [ ! -L "$c" ] && [ "$(readlink -f "$c")" = "$case_root/${expected[$i]}" ] \
        || die 'case order/path differs'
    for name in case.json calliope.in nproc exe; do
        [ -f "$c/$name" ] && [ ! -L "$c/$name" ] || die 'case input is missing or aliased'
    done
    [ "$(cat "$c/nproc")" = "$np" ] && [ -d "$c/ic" ] && [ ! -L "$c/ic" ] || die 'case ranks or IC differ'
    e=$(cat "$c/exe"); [ -f "$e" ] && [ -x "$e" ] || die 'case executable is missing'
    for entry in "$c"/* "$c"/.[!.]* "$c"/..?*; do
        [ -e "$entry" ] || [ -L "$entry" ] || continue
        case "$(basename "$entry")" in case.json|calliope.in|nproc|exe|ic) ;; *) die 'case is not fresh' ;; esac
    done
done
science_python "$WORKFLOW" verify --runs "$case_root" --manifest "$REF_MANIFEST" --sha256 "$REF_SHA256" --fresh
if [ "${DRYRUN:-}" != 1 ] && [ -z "${JOB_ID:-}" ]; then
    exec qsub -g tgh-26IDS -l cpu_4=1 -l h_rt=0:10:00 -N "${NAME:-forcing_check}" -cwd -j y \
        -v CASEFILE="$CASEFILE",REF_MANIFEST="$REF_MANIFEST",REF_SHA256="$REF_SHA256",PY="$PY",RESOURCE=cpu_4,PAR=4,BUDGET=7 "$0"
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
# A failed/unfinished case still gets a separate report; never resume or retry.
if [ "${DRYRUN:-}" = 1 ]; then
    "$DRYRUN_CHECKER" analyze --runs "$case_root" --manifest "$REF_MANIFEST" --sha256 "$REF_SHA256" || status=1
else
    science_python "$WORKFLOW" analyze --runs "$case_root" --manifest "$REF_MANIFEST" --sha256 "$REF_SHA256" || status=1
fi
exit "$status"
