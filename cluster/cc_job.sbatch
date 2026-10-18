#!/bin/bash
# Template array job for the campus cluster. Submit from ~/rqc_t2 on the login node:
#   sbatch --job-name=NAME --array=0-N%40 -c CPUS --mem=MEM cluster/cc_job.sbatch TASKFILE
# Each array task runs line $SLURM_ARRAY_TASK_ID+1 of TASKFILE (a shell command,
# run from ~/rqc_t2; use $PY for python). secondary starts soonest; 4 h max.
#SBATCH --account=bkclark
#SBATCH --partition=secondary
#SBATCH --time=04:00:00
#SBATCH --ntasks=1
#SBATCH --requeue
#SBATCH --output=/u/dbelkin2/rqc_t2/logs/%x_%A_%a.out
cd /u/dbelkin2/rqc_t2 || exit 1
export PY=/u/dbelkin2/envs/rqc_t2/bin/python
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} \
       MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} NUMBA_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} \
       NUMBA_CACHE_DIR=/scratch/dbelkin2/numba_cache
cmd=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$1")
echo "[$(date)] $(hostname) task $SLURM_ARRAY_TASK_ID: $cmd"
bash -c "$cmd"
echo "[$(date)] exit $?"
