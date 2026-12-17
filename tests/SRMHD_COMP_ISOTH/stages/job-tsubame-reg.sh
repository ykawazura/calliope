#!/bin/bash
#$ -cwd
#$ -j y
#
# Runs phases of stage 0 (README, 正則化の候補: srmhd_reg.py batch, the numpy copy of the map with the
# regularization candidates) as one Grid Engine job on the CPUs of TSUBAME4.0. No Calliope binary is used.
#
# Run this script in the root of the Calliope tree on TSUBAME, do not qsub it: outside a job it checks the setting,
# lists the jobs of the phases and submits itself (as job-tsubame-reduce.sh does):
#
#   cd /gs/bs/tgh-26IDS/ua07691/calliope_srmhd
#   PHASES=01+01r PYTHON=~/work/venv-srmhd/bin/python bash tests/SRMHD_COMP_ISOTH/stages/job-tsubame-reg.sh
#
#   PHASES         phases of srmhd_reg.py batch, joined by '+' (01+01r, 0a+0b1, 0b2, 0b3)      required
#   CANDS          candidates of 0b2 and 0b3, joined by ':' (qsub -v cannot pass commas)       []
#   RUNS           A6 runs (case.json, ic/)                       [tests/SRMHD_COMP_ISOTH/runs/a6]
#   OUT            output directory                     [tests/SRMHD_COMP_ISOTH/runs/reg_20261204]
#   PYTHON         python3 with numpy, scipy and mpmath                                       [python3]
#   PAR            processes of the pool                                                      [16]
#   RESOURCE       CPU resource type of the job                                               [cpu_16]
#   H_RT           wall-time limit of the job, H:MM:SS                                        [1:00:00]
#   NAME           job name                                                                   [reg_<PHASES>]
#   TSUBAME_GROUP  group charged                                                              [tgh-26IDS]
#   DRYRUN         1: check and list the jobs, do not submit                                  [0]
#
# Output: OUT/<phase>/<candidate>/<group>_N<N>_m<m>.{json,npz} (srmhd_reg.py save; a job whose .json exists is
# skipped) and OUT/<PHASES>/log.txt (one line per job with its stop and seconds). The log of the job gives the md5
# of the .py files of this folder and of ../ref, and the exit status of the batch. The BLAS libraries run on one
# thread (PAR processes share the node).

STAGES=${STAGES:-$(cd "$(dirname "$0")" && pwd)}
RUNS=${RUNS:-tests/SRMHD_COMP_ISOTH/runs/a6}
OUT=${OUT:-tests/SRMHD_COMP_ISOTH/runs/reg_20261204}
PAR=${PAR:-16}
RESOURCE=${RESOURCE:-cpu_16}
H_RT=${H_RT:-1:00:00}
TSUBAME_GROUP=${TSUBAME_GROUP:-tgh-26IDS}
DRYRUN=${DRYRUN:-0}
CANDS=${CANDS:-}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0

# srmhd_reg.py batch with the setting; extra arguments are appended (--list)
batch() {
  "${PYTHON}" -I ${STAGES}/srmhd_reg.py batch "${PHASES}" --runs "${RUNS}" --out "${OUT}" --procs ${PAR} \
      ${CANDS:+--cands ${CANDS//:/,}} "$@"
}

if [ -z "${JOB_ID}" ]; then     # not under the scheduler: check the setting, then submit (or only list, DRYRUN=1)
  bad=0
  [[ "${PHASES}" =~ ^(01|01r|0a|0b1|0b2|0b3)(\+(01|01r|0a|0b1|0b2|0b3))*$ ]] || {
    echo "job-tsubame-reg.sh: PHASES (${PHASES}) is not a '+' list of 01, 01r, 0a, 0b1, 0b2, 0b3" >&2; exit 1; }
  [[ -z "${CANDS}" || "${CANDS}" =~ ^[A-Za-z0-9.+:-]+$ ]] || { echo "job-tsubame-reg.sh: CANDS (${CANDS})" >&2; exit 1; }
  [ -d "${RUNS}" ] || { echo "job-tsubame-reg.sh: no ${RUNS}" >&2; exit 1; }
  PYTHON=$(command -v "${PYTHON:-python3}")
  "${PYTHON}" -I -c "import sys; sys.path.insert(0, '${STAGES}'); sys.path.insert(0, '${STAGES}/../ref'); \
import srmhd_reg, srmhd_ref" 2>/dev/null || {
    echo "job-tsubame-reg.sh: PYTHON (${PYTHON}) cannot import srmhd_reg and srmhd_ref" >&2; exit 1; }
  for v in "${RUNS}" "${OUT}" "${PYTHON}" "${STAGES}"; do
    case "${v}" in *,*|*" "*) echo "job-tsubame-reg.sh: qsub -v cannot pass ${v} (comma or space)" >&2; bad=1 ;; esac
  done
  list=$(batch --list) || { echo "job-tsubame-reg.sh: srmhd_reg.py batch --list failed" >&2; exit 1; }
  n=$(echo "${list}" | awk 'NF == 4' | wc -l)
  # every run directory named by the jobs must have case.json and ic/
  for r in $("${PYTHON}" -I -c "
import sys; sys.path.insert(0, '${STAGES}'); import srmhd_reg as RG
c = '${CANDS}'.replace(':', ',').split(',') if '${CANDS}' else None
print('\n'.join(sorted({j['run'] for ph in '${PHASES}'.split('+') for j in RG.jobs(ph, '${RUNS}', '${OUT}', c)})))"); do
    [ -f ${r}/case.json ] && [ -d ${r}/ic ] || { echo "job-tsubame-reg.sh: no ${r}/case.json or ${r}/ic" >&2; bad=1; }
  done
  [ ${n} -gt 0 ] || { echo "job-tsubame-reg.sh: no job in ${PHASES}" >&2; bad=1; }
  [ ${bad} -eq 0 ] || exit 1
  [ "${DRYRUN}" = 1 ] && echo "${list}"
  echo "job-tsubame-reg.sh: ${PHASES}${CANDS:+ (${CANDS})}, ${n} jobs, PAR ${PAR}, ${RESOURCE}, h_rt ${H_RT}"
  if [ "${DRYRUN}" != 1 ]; then
    exec qsub -g ${TSUBAME_GROUP} -l ${RESOURCE}=1 -l h_rt=${H_RT} -N ${NAME:-reg_${PHASES//+/_}} -cwd -j y \
         -v PHASES=${PHASES},CANDS=${CANDS},RUNS=${RUNS},OUT=${OUT},PYTHON=${PYTHON},STAGES=${STAGES},PAR=${PAR} "$0"
  fi
  exit 0
fi

set -u
# nproc without OMP_NUM_THREADS: GNU nproc prints OMP_NUM_THREADS when it is set (job 9674241 logged 1)
echo "=== $(date '+%F %T')  job ${JOB_ID} on $(hostname), $(env -u OMP_NUM_THREADS nproc 2>/dev/null) cores, PAR ${PAR}," \
     "${PHASES}${CANDS:+ (${CANDS})}, ${RUNS} -> ${OUT}, ${PYTHON}"
(cd ${STAGES} && md5sum *.py ../ref/*.py) | sed 's/^/=== md5 /'
"${PYTHON}" -c 'import numpy, scipy, mpmath, sys; print("=== python", sys.version.split()[0], "numpy", numpy.__version__,
"scipy", scipy.__version__, "mpmath", mpmath.__version__)'
batch
rc=$?
echo "=== $(date '+%F %T') done, srmhd_reg.py batch rc ${rc}"
exit ${rc}
