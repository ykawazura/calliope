#!/bin/bash
#$ -cwd
#$ -j y
#
# Runs the cases of SRMHD_COMP_ISOTH (and of the parent MHD_COMP_ISOTH runs of A4b) with Calliope on the
# CPUs of one node of TSUBAME4.0: the port of job.pbs-ps-fes-dev (PBS and Intel MPI on ps1) to Altair Grid
# Engine and OpenMPI.
#
# Runs every case listed in $CASEFILE (run directories relative to the directory the script is started from,
# the root of the Calliope tree on TSUBAME).  Each directory must contain calliope.in and a file "nproc"
# holding the number of MPI ranks.  The binary is $EXE; a file "exe" in a run directory overrides it for that
# case (path relative to the directory the script is started from).
#
# Run this script, do not qsub it: outside a job it checks the cases and submits itself (the group of
# "qsub -g" is accepted only on the command line, and qsub -v cannot pass a list with spaces or commas,
# hence CASEFILE):
#
#   cd /gs/bs/tgh-26IDS/ua07691/calliope_srmhd
#   CASEFILE=tests/SRMHD_COMP_ISOTH/runs/a4a5/cases_1.txt EXE=bin/calliope_srmhd_tsubame \
#       RESOURCE=cpu_40 PAR=40 H_RT=1:00:00 bash tests/SRMHD_COMP_ISOTH/stages/job-tsubame-cpu.sh
#
#   CASEFILE       file with the cases (whitespace separated)                          required
#   EXE            binary of the cases without a file "exe"                            required
#   RESOURCE       cpu_4 ... cpu_160, node_q, node_h or node_f, one unit (one node)     [cpu_40]
#   H_RT           wall-time limit of the job, H:MM:SS                                  [0:30:00]
#   PAR            cores the concurrent cases may use in total                          [NSLOTS of the job]
#   BUDGET         minutes after the start of the job at which the runs stop            [H_RT - 3]
#   NAME           job name                                                             [srmhd]
#   TSUBAME_GROUP  group charged                                                        [tgh-26IDS]
#   SINGLE_ATTEMPT 1 stops after one attempt, including an incomplete one                [0]
#   JOB_DEADLINE   absolute Unix-second upper limit when called inside a job             [unset]
#
# The job runs on one host (it stops when NHOSTS is not 1).  Each case starts, in the order listed
# (gen_a1a3.py and gen_a4a5.py list them by decreasing cost), as soon as its np ranks and the ranks of the
# running cases fit in PAR cores.  Concurrent mpirun instances would pin their ranks to the same cores, so a
# case runs unbound (--bind-to none), except a case with np = PAR, which runs alone and is bound to cores
# (--map-by core --bind-to core; on ps1, 256 unpinned ranks on 256 cores ran 1-50 times slower).
#
# As in job.pbs-ps-fes-dev: a run stops BUDGET minutes after the start of the job: the input calliope_run.in
# is calliope.in with max_wall_time set to the time left, the run saves restart/ when it is reached, and
# exit_status reads "incomplete" (also after a stop by the file "terminate", see &terminate).  Such a case
# continues from restart/ while at least 3 minutes are left, and when the same cases are submitted again: its
# earlier output (including reg.dat of v2, out1d, out2d, out3d, *.out.nc, *.modes.out) goes to chunk_<k>/ (an analysis
# concatenates chunk_1, chunk_2, ... and the case directory), and calliope_run.in has init_type = 'restart'
# and nstep = the steps left.  The steps left are computed from dt of calliope.in, so the chain is valid only
# for a fixed dt: a run whose dt was changed by reset_dt gets exit_status "dt_changed" (or "dt_stop" when
# reset_method = 'stop' stopped it) and is not continued.
# A case with a file "t_end" (one number) runs up to that time with the dt that reset_dt leaves (e.g.
# reset_method = 'decrement'): a continuation takes dt of the last step from the last row of cfl.dat (written
# at every step in full precision; its t + dt must equal t of restart/time.dat) and nstep =
# int((t_end - t)/dt + 0.5), a run that ends without error before t_end - dt/2 (its dt was reduced) is
# "incomplete", and a change of dt does not give "dt_changed".  When calliope.in also sets t_end
# (&time_parameters, e.g. with reset_method = 'track', which raises dt as well), the run stops at t_end
# itself and a continuation keeps nstep of calliope.in (an upper bound) in place of the steps left.
# A case with any other exit_status is skipped; remove exit_status (and chunk_*) to run it from the start.
# A case with a directory ic/ (initial condition in the restart format, e.g. from gen_ic.py) starts
# from it: ic/* is copied to restart/ when the case runs from the start.
#
# Differences from job.pbs-ps-fes-dev besides the scheduler and the MPI:
#   the wall time of a run is measured with date (TSUBAME has no /usr/bin/time) and appended to
#   calliope.out.std as "wall <s> s"; the cases run on one host only; ulimit -s is raised and
#   OMP_STACKSIZE is set, since gfortran with -fopenmp puts the local arrays on the stack.
#
# DRYRUN=1 runs on any machine without submitting or loading modules, with $MPIRUN (required) in place of
# mpirun, e.g. a stub that logs its arguments; it changes the case directories as a job would, so run it on
# a copy:
#   DRYRUN=1 MPIRUN=/path/to/stub CASEFILE=list.txt EXE=bin/x PAR=40 bash job-tsubame-cpu.sh

TSUBAME_GROUP=${TSUBAME_GROUP:-tgh-26IDS}
RESOURCE=${RESOURCE:-cpu_40}
H_RT=${H_RT:-0:30:00}
# minutes of H_RT ([[H:]M:]S)
BUDGET=${BUDGET:-$(( $(echo ${H_RT} | awk -F: '{s = 0; for (i = 1; i <= NF; i++) s = 60*s + $i; printf "%d", s/60}') - 3 ))}
case "${SINGLE_ATTEMPT:-0}" in 0|1) ;; *) echo "SINGLE_ATTEMPT must be 0 or 1" >&2; exit 1 ;; esac

if [ -z "${JOB_ID}" ] && [ -z "${DRYRUN}" ]; then     # not under the scheduler: check the cases and submit
  bad=0
  case "${RESOURCE}" in cpu_4|cpu_8|cpu_16|cpu_40|cpu_80|cpu_160|node_q|node_h|node_f) ;;
    *) echo "job-tsubame-cpu.sh: RESOURCE must be cpu_4 ... cpu_160, node_q, node_h or node_f" >&2; bad=1 ;; esac
  [ -n "${CASEFILE}" ] && [ -f "${CASEFILE}" ] || { echo "job-tsubame-cpu.sh: set CASEFILE to a file with the cases" >&2; exit 1; }
  CASEFILE=$(cd "$(dirname "${CASEFILE}")" && pwd)/$(basename "${CASEFILE}")
  [ -n "${EXE}" ] && [ -x "${EXE}" ] && [ -f "${EXE}" ] || { echo "job-tsubame-cpu.sh: EXE (${EXE}) is not an executable file" >&2; bad=1; }
  [ -n "${EXE}" ] && EXE=$(readlink -f ${EXE})
  [ ${BUDGET} -ge 4 ] || { echo "BUDGET = ${BUDGET} min: no run would start (3 min must be left)" >&2; bad=1; }
  for c in $(cat ${CASEFILE}); do
    if [ ! -f ${c}/calliope.in ]; then echo "no ${c}/calliope.in (the cases are relative to ${PWD})" >&2; bad=1; continue; fi
    [ -f ${c}/nproc ] || { echo "no ${c}/nproc" >&2; bad=1; }
    [ -n "${PAR}" ] && [ -f ${c}/nproc ] && [ $(cat ${c}/nproc) -gt ${PAR} ] && { echo "${c}: nproc > PAR = ${PAR}" >&2; bad=1; }
    if [ -f ${c}/exe ]; then
      e=$(cat ${c}/exe)
      [ -x "${e}" ] && [ -f "${e}" ] || { echo "${c}/exe: ${e} is not an executable file (relative to ${PWD})" >&2; bad=1; }
    fi
  done
  for v in "${CASEFILE}" "${EXE}"; do
    case "${v}" in *,*|*" "*) echo "job-tsubame-cpu.sh: qsub -v cannot pass ${v} (comma or space)" >&2; bad=1 ;; esac
  done
  [ ${bad} -eq 0 ] || exit 1
  exec qsub -g ${TSUBAME_GROUP} -l ${RESOURCE}=1 -l h_rt=${H_RT} -N ${NAME:-srmhd} -cwd -j y \
       -v CASEFILE=${CASEFILE},EXE=${EXE},PAR=${PAR},BUDGET=${BUDGET},RESOURCE=${RESOURCE},SINGLE_ATTEMPT=${SINGLE_ATTEMPT:-0} "$0"
fi

if [ -z "${DRYRUN}" ]; then
  # the modules of batch/env-tsubame.sh, with which the binaries were built
  . /etc/profile.d/modules.sh
  module purge
  module load cuda/12.3.2 openmpi/5.0.2-gcc fftw/3.3.10-gcc hdf5-parallel/1.14.3/gcc11.4.1 \
              netcdf-parallel/4.9.2/gcc11.4.1
  if [ "${NHOSTS}" != 1 ]; then echo "job-tsubame-cpu.sh: NHOSTS = ${NHOSTS}, one host only" >&2; exit 1; fi
  PAR=${PAR:-${NSLOTS}}
  if [ ${PAR} -gt ${NSLOTS} ]; then echo "job-tsubame-cpu.sh: PAR = ${PAR} > NSLOTS = ${NSLOTS}" >&2; exit 1; fi
  ulimit -s unlimited
  export OMP_STACKSIZE=512M
  # --mca coll_hcoll_enable 0: hcoll cannot attach to the sub-communicators of Calliope (batch/job.sh-tsubame)
  MPIRUN="mpirun -x LD_LIBRARY_PATH -x OMP_NUM_THREADS -x OMP_STACKSIZE --mca coll_hcoll_enable 0"
else
  [ -n "${MPIRUN}" ] && [ -n "${PAR}" ] || { echo "job-tsubame-cpu.sh: DRYRUN needs MPIRUN and PAR" >&2; exit 1; }
fi
export OMP_NUM_THREADS=1

EXE=$(readlink -f ${EXE})
T_END=$(( $(date +%s) + ${BUDGET:-27} * 60 ))
if [ -n "${JOB_DEADLINE:-}" ]; then
  case "${JOB_DEADLINE}" in *[!0-9]*|'') echo "JOB_DEADLINE must be Unix seconds" >&2; exit 1 ;; esac
  [ "${JOB_DEADLINE}" -ge "${T_END}" ] || T_END=${JOB_DEADLINE}
fi
CASES=${CASES:-$(cat ${CASEFILE})}
# nproc without OMP_NUM_THREADS: GNU nproc prints OMP_NUM_THREADS when it is set (the jobs of 2026-12-03 logged 1)
echo "=== $(date '+%F %T')  ${RESOURCE}, NHOSTS = ${NHOSTS}, NSLOTS = ${NSLOTS}, cores of the job $(env -u OMP_NUM_THREADS nproc 2>/dev/null)," \
     "PAR = ${PAR}, BUDGET = ${BUDGET} min, ${EXE}${DRYRUN:+ (dry run)}"

# value of "name = value" in calliope.in (Fortran d exponent as e)
nml() { sed -n "s/^ *$1 *= *\([^ ]*\).*/\1/p" $2 | head -1 | sed 's/[dD]/e/'; }

# exit_status of the run in the current directory ($1: exit code of mpirun, $2: t_end or empty)
status_of() {
  if grep -q 'This run is stopped' calliope.out.std; then echo dt_stop
  elif [ -z "$2" ] && grep -q -e 'dt is decreased' -e 'dt is increased' calliope.out.std; then echo dt_changed
  elif grep -q -e 'Wall time has exceeded' -e 'Termination file has been detected' calliope.out.std; then
    echo incomplete
  elif [ $1 -eq 0 ] && [ -n "$2" ] && awk -v t=$(sed -n 2p restart/time.dat | awk '{print $1}') \
         -v d=$(tail -1 cfl.dat | awk '{print $2}') -v e=$2 'BEGIN{exit !(t < e - 0.5*d)}'; then
    echo incomplete
  else echo "exit $1"; fi
}

run_once() {
  c=$1
  bind=$2
  np=$(cat ${c}/nproc 2>/dev/null || echo 1)
  exe=${EXE}
  [ -f ${c}/exe ] && exe=$(readlink -f $(cat ${c}/exe))
  st=$(cat ${c}/exit_status 2>/dev/null)
  tend=$(cat ${c}/t_end 2>/dev/null)
  left=$(( T_END - $(date +%s) ))
  if [ ${left} -lt 180 ]; then
    echo "=== ${c}  not started (${left} s left)"
    return
  fi
  sub="s/^\( *max_wall_time *=\).*/\1 $(awk -v s=${left} 'BEGIN{printf "%.4f", (s - 60)/3600}')d0/"
  if [ "${st}" = "incomplete" ]; then
    k=1; while [ -d ${c}/chunk_${k} ]; do k=$(( k + 1 )); done
    mkdir ${c}/chunk_${k}
    ( cd ${c} && for f in conservation.dat budget.dat density_strang.dat cfl.dat reg.dat calliope.out.std calliope_run.in exit_status \
                          out1d out2d out3d *.out.nc *.modes.out; do [ -e "${f}" ] && mv "${f}" chunk_${k}/; done )
    tt=$(sed -n 2p ${c}/restart/time.dat | awk '{print $1}')
    if [ -n "${tend}" ]; then
      # t and dt of the last step, which ended at tt
      read t1 d1 rest < <(tail -1 ${c}/chunk_${k}/cfl.dat)
      if ! awk -v t=${tt} -v r=${t1} -v d=${d1} 'BEGIN{e = t - (r + d); exit !((e < 0 ? -e : e) <= 1e-12*t)}'; then
        echo "exit t_end: t + dt of the last row of cfl.dat is not t of restart/time.dat" > ${c}/exit_status
        return
      fi
      if [ -n "$(nml t_end ${c}/calliope.in)" ]; then
        nleft=$(nml nstep ${c}/calliope.in)
      else
        nleft=$(awk -v t=${tt} -v d=${d1} -v e=${tend} 'BEGIN{printf "%d", (e - t)/d + 0.5}')
      fi
      sub="${sub};s/^\( *dt *=\).*/\1 ${d1}/"
    else
      nleft=$(awk -v t=${tt} -v d=$(nml dt ${c}/calliope.in) -v n=$(nml nstep ${c}/calliope.in) \
              'BEGIN{printf "%d", n - int(t/d + 0.5)}')
    fi
    sub="${sub};s/^\( *init_type *=\).*/\1 'restart'/;s/^\( *nstep *=\).*/\1 ${nleft}/"
  elif [ -d ${c}/chunk_1 ]; then
    echo "exit chunk_1 exists" > ${c}/exit_status
    return
  elif [ -d ${c}/ic ]; then
    mkdir -p ${c}/restart && cp ${c}/ic/* ${c}/restart/
  fi
  sed -e "${sub}" ${c}/calliope.in > ${c}/calliope_run.in
  t0="$(date '+%F %T')"
  ( cd ${c} && mkdir -p out1d out2d out3d restart && \
    s0=$(date +%s) && \
    { ${MPIRUN} ${bind} -n ${np} ${exe} calliope_run > calliope.out.std 2>&1 ; rc=$? ; } ; \
    echo "wall $(( $(date +%s) - s0 )) s" >> calliope.out.std ; \
    status_of ${rc} "${tend}" > exit_status )
  echo "=== ${c}  (np = ${np}, ${bind}, $(basename ${exe}), $(cat ${c}/exit_status), chunk $(( $(ls -d ${c}/chunk_* 2>/dev/null | wc -l) + 1 )))  ${t0}
$(tail -3 ${c}/calliope.out.std)"
}

run_case() {
  st=$(cat $1/exit_status 2>/dev/null)
  while [ -z "${st}" ] || [ "${st}" = "incomplete" ]; do
    [ $(( T_END - $(date +%s) )) -lt 180 ] && return
    run_once $1 "$2"
    [ "${SINGLE_ATTEMPT:-0}" = 1 ] && return
    st=$(cat $1/exit_status 2>/dev/null)
  done
}

declare -A npof
for c in ${CASES}; do
  np=$(cat ${c}/nproc 2>/dev/null || echo 1)
  while :; do
    used=0
    for p in $(jobs -rp); do used=$(( used + npof[$p] )); done
    [ ${used} -eq 0 ] && break
    [ $(( used + np )) -le ${PAR} ] && break
    # not wait -n, which misses a case that ended before it was called but after jobs -rp listed it
    sleep 2
  done
  # a case with np = PAR runs alone: bind it; concurrent cases run unbound
  if [ ${np} -eq ${PAR} ]; then bind="--map-by core --bind-to core"; else bind="--bind-to none"; fi
  run_case ${c} "${bind}" &
  npof[$!]=${np}
done
wait
echo "=== all done $(date '+%F %T')"
