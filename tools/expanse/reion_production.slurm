#!/bin/bash
# Production run with the AMReX backends on SDSC Expanse, with automatic
# restart: the counterpart of tools/hyak/reion_production.slurm
# (docs/expanse.md). Submit from the repository root:
#
#   export RADRAY_PROJECT=<allocation>
#   sbatch -A $RADRAY_PROJECT --nodes=4 --export=ALL,PROB=/expanse/lustre/projects/$RADRAY_PROJECT/$USER/runs/<run> \
#          tools/expanse/reion_production.slurm
#
# Layout: 16 ranks x 8 threads on each 128-core node (two 64-core EPYC
# 7742; a rank's 8 threads share two 4-core L3 groups). A node has 249 GB,
# i.e. 15.5 GB per rank against 29 GB per rank in klone's 24 x 8 layout on
# 700 GB: a run that fits two klone nodes needs about four here. Rank 0
# holds more than the others (the host mirror, the checkpoint read); if it
# runs out first, give it a node of its own by lowering --ntasks-per-node
# and raising --nodes, or use the large-shared partition (one 2 TB node,
# 128 cores) for runs that fit one node.
#
# Limits (user guide, 2026-12): partition compute 48 h and 32 nodes per job,
# 4096 cores at most; partition preempt 7 days at 0.8 of the charge, jobs
# can be preempted (this script restarts from the last checkpoint; Slurm
# requeues a job at most 5 times). Chain the legs of a long run with
#   sbatch --dependency=afterany:<job> ...
# The run reaches the last zdata1 redshift, writes $RUN/DONE, and later
# legs exit at once.
#
# Environment: PROB (required), RUN (default $PROB/run), EXE (default
# build-amrex/radhydro), THREADS, RANKS, LAUNCH, EXTRA (extra radhydro
# arguments, the same at every restart), MPI_KIND (pmi2 default, or pmix).
#SBATCH --job-name=reion
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --cpus-per-task=8
#SBATCH --mem=249000M
#SBATCH --constraint=lustre
#SBATCH --time=48:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=%x-%j.out
set -u
cd "${SLURM_SUBMIT_DIR}"
source tools/expanse/env.sh || exit 1
radray_ucx_eager
PROB="$(readlink -f "${PROB:?set PROB to the problem directory}")"
RUN="${RUN:-$PROB/run}"
mkdir -p "$RUN" && RUN="$(readlink -f "$RUN")"
EXE="$(readlink -f "${EXE:-build-amrex/radhydro}")"
RANKS="${RANKS:-${SLURM_NTASKS:-1}}"
export OMP_NUM_THREADS="${THREADS:-${SLURM_CPUS_PER_TASK:-8}}"
export OMP_PLACES=cores OMP_PROC_BIND=close
ulimit -s unlimited
if [ -e "$RUN/DONE" ]; then echo "run already finished"; exit 0; fi
CK="$RUN/restart/checkpoint.bin"
[ -e "$CK" ] || CK="$(ls "$RUN"/restart/checkpoint_*.bin 2>/dev/null | sort | tail -1)"
args=("$PROB" "$RUN" --quiet)
layout="$RANKS ranks x $OMP_NUM_THREADS threads on ${SLURM_JOB_NUM_NODES:-1} nodes (${SLURM_JOB_NODELIST:-})"
if [ -n "$CK" ] && [ -e "$CK" ]; then
  echo "$(date) restarting from $CK on $(hostname), $layout"
  args+=(--restart "$CK")
else
  echo "$(date) starting $PROB on $(hostname), $layout"
fi
/usr/bin/time -v srun --mpi="${MPI_KIND:-pmi2}" --ntasks="$RANKS" --cpus-per-task="$OMP_NUM_THREADS" --cpu-bind=cores \
  --kill-on-bad-exit=1 --chdir="$RUN" ${LAUNCH:-} "$EXE" "${args[@]}" ${EXTRA:-} >> "$RUN.log" 2>&1
rc=$?
echo "$(date) radhydro exit $rc"
grep -E "Maximum resident|Elapsed \(wall" "$RUN.log" | tail -2
[ $rc -eq 0 ] && touch "$RUN/DONE"
exit $rc
