#!/bin/bash
#$ -cwd
#$ -j y
#
# Reduces the out3d records of A6 runs of SRMHD_COMP_ISOTH (reduce_a6.py, or the script SCRIPT of this folder that
# takes run directories as arguments; one process per run) as one Grid Engine job on the CPUs of TSUBAME4.0.
# One 128^3 record takes 31-111 s on a login node, and the notes of
# Gallope (tests/MHD_COMP_ISOTH/README.md, judge-tsubame.sh) record that a login node stops a process after
# 10 minutes (not seen here: ulimit -t is unlimited, and 4 reductions in parallel ran up to 712 s with rc 0).
#
# Run this script in the root of the Calliope tree on TSUBAME, do not qsub it: outside a job it checks the runs
# and submits itself (as job-tsubame-cpu.sh does):
#
#   cd /gs/bs/tgh-26IDS/ua07691/calliope_srmhd
#   CASEFILE=tests/SRMHD_COMP_ISOTH/runs/a6_rerun/cases.txt PYTHON=~/work/venv-isoth/bin/python \
#       bash tests/SRMHD_COMP_ISOTH/stages/job-tsubame-reduce.sh
#
#   CASEFILE       run directories relative to the directory the script is started from  required
#   SCRIPT         script of this folder run on each run (python3 SCRIPT RUN)            [reduce_a6.py]
#   PYTHON         python3 with numpy                                                   [python3]
#   PAR            runs reduced at the same time                                        [8]
#   RESOURCE       CPU resource type of the job                                         [cpu_16]
#   H_RT           wall-time limit of the job, H:MM:SS                                  [2:00:00]
#   TMAX           seconds after which the reduction of one run is stopped              [6600]
#   NAME           job name                                                             [a6_reduce]
#   TSUBAME_GROUP  group charged                                                        [tgh-26IDS]
#   DRYRUN         1: reduce here, without submitting (a small run on the login node)   [0]
#
# Each run must have case.json and out3d/ (in the run directory or in chunk_<k>/). Output: what SCRIPT writes
# (reduce_a6.py: RUN/reduced_a6.npz, written again if it exists; diag_stop_a6.py: RUN/diag_stop_a6.npz),
# RUN/<SCRIPT without .py>.log (the output of SCRIPT) and RUN/<SCRIPT without .py>.rc (its exit status, 124 when
# TMAX stopped it); the log of the job gives the md5 of the .py files of this folder and lists each run with its
# rc, its seconds and the first 200 characters of the last line of its log. The BLAS libraries run on one thread
# (PAR processes share the node; on the login node, OpenBLAS with a thread per core hit the limit on the number of
# processes).
# Exit status: the number of runs with rc /= 0 (0 when SCRIPT ended with 0 on every run).

STAGES=${STAGES:-$(cd "$(dirname "$0")" && pwd)}
SCRIPT=${SCRIPT:-reduce_a6.py}
PAR=${PAR:-8}
RESOURCE=${RESOURCE:-cpu_16}
H_RT=${H_RT:-2:00:00}
TMAX=${TMAX:-6600}
TSUBAME_GROUP=${TSUBAME_GROUP:-tgh-26IDS}
DRYRUN=${DRYRUN:-0}

if [ -z "${JOB_ID}" ]; then     # not under the scheduler: check the setting, then submit (or run, DRYRUN=1)
  bad=0
  [ -n "${CASEFILE}" ] && [ -f "${CASEFILE}" ] || { echo "job-tsubame-reduce.sh: set CASEFILE" >&2; exit 1; }
  n=0
  for r in $(cat "${CASEFILE}"); do
    n=$((n + 1))
    [ -f ${r}/case.json ] || { echo "job-tsubame-reduce.sh: no ${r}/case.json" >&2; bad=1; }
    ls -d ${r}/out3d ${r}/chunk_*/out3d 2> /dev/null | grep -q . || { echo "job-tsubame-reduce.sh: no out3d in ${r}" >&2; bad=1; }
  done
  [ ${n} -gt 0 ] || { echo "job-tsubame-reduce.sh: ${CASEFILE} lists no run" >&2; bad=1; }
  PYTHON=$(command -v "${PYTHON:-python3}")
  [[ "${SCRIPT}" =~ ^[A-Za-z_][A-Za-z0-9_]*\.py$ ]] || {
    echo "job-tsubame-reduce.sh: SCRIPT (${SCRIPT}) is not a file name <module>.py of ${STAGES}" >&2; exit 1; }
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 "${PYTHON}" -c \
    "import sys; sys.path.insert(0, '${STAGES}'); import ${SCRIPT%.py}" 2>/dev/null || {
    echo "job-tsubame-reduce.sh: PYTHON (${PYTHON}) cannot import ${STAGES}/${SCRIPT}" >&2; bad=1; }
  for v in "${CASEFILE}" "${PYTHON}" "${STAGES}"; do
    case "${v}" in *,*|*" "*) echo "job-tsubame-reduce.sh: qsub -v cannot pass ${v} (comma or space)" >&2; bad=1 ;; esac
  done
  [ ${bad} -eq 0 ] || exit 1
  echo "job-tsubame-reduce.sh: ${n} runs of ${CASEFILE}, ${SCRIPT}, PAR ${PAR}"
  if [ "${DRYRUN}" != 1 ]; then
    exec qsub -g ${TSUBAME_GROUP} -l ${RESOURCE}=1 -l h_rt=${H_RT} -N ${NAME:-a6_reduce} -cwd -j y \
         -v CASEFILE=${CASEFILE},PYTHON=${PYTHON},STAGES=${STAGES},SCRIPT=${SCRIPT},PAR=${PAR},TMAX=${TMAX} "$0"
  fi
fi

set -u
BASE=${SCRIPT%.py}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHON STAGES SCRIPT BASE TMAX

# one RUN: SCRIPT on RUN with its log and exit status in RUN
one() {
  local r=$1 t0 rc
  t0=$(date +%s)
  timeout ${TMAX} "${PYTHON}" ${STAGES}/${SCRIPT} ${r} > ${r}/${BASE}.log 2>&1
  rc=$?
  echo ${rc} > ${r}/${BASE}.rc
  echo "$(date '+%T') ${r} rc=${rc} $(( $(date +%s) - t0 )) s: $(tail -1 ${r}/${BASE}.log | cut -c1-200)"
}
export -f one

# nproc without OMP_NUM_THREADS: GNU nproc prints OMP_NUM_THREADS when it is set (job 9674241 logged 1)
echo "=== $(date '+%F %T')  job ${JOB_ID:-none (DRYRUN)} on $(hostname), $(env -u OMP_NUM_THREADS nproc 2>/dev/null) cores, PAR ${PAR}, ${CASEFILE}," \
     "${SCRIPT}, ${PYTHON}"
(cd ${STAGES} && md5sum *.py) | sed 's/^/=== md5 /'
cat "${CASEFILE}" | tr -s ' \t' '\n\n' | grep -v '^$' | xargs -n 1 -P ${PAR} bash -c 'one "$1"' _
nbad=0
for r in $(cat "${CASEFILE}"); do
  [ "$(cat ${r}/${BASE}.rc 2>/dev/null)" = 0 ] || { echo "=== not done (${SCRIPT}): ${r}"; nbad=$((nbad + 1)); }
done
echo "=== $(date '+%F %T') done, ${nbad} runs not done (${SCRIPT})"
exit ${nbad}
