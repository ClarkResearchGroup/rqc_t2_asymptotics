#!/bin/bash
# Self-resubmitting single job for checkpointed runs (exit code 3 = checkpointed, rerun).
#   sbatch --job-name=NAME -c CPUS --mem=MEM cluster/cc_chain.sbatch TASKFILE LINE
# Runs line LINE (1-based) of TASKFILE from ~/rqc_t2; on exit 3 resubmits itself with the
# same name/cpus/mem. Stop a chain with scancel on its current job id (squeue -u $USER).
#SBATCH --account=bkclark
#SBATCH --partition=secondary
#SBATCH --time=04:00:00
#SBATCH --ntasks=1
#SBATCH --output=/u/dbelkin2/rqc_t2/logs/%x_%j.out
cd /u/dbelkin2/rqc_t2 || exit 1
export PY=/u/dbelkin2/envs/rqc_t2/bin/python
c=${SLURM_CPUS_PER_TASK:-1}
export OMP_NUM_THREADS=$c OPENBLAS_NUM_THREADS=$c MKL_NUM_THREADS=$c NUMBA_NUM_THREADS=$c \
       NUMBA_CACHE_DIR=/scratch/dbelkin2/numba_cache
cmd=$(sed -n "${2}p" "$1")
echo "[$(date)] $(hostname) $SLURM_JOB_NAME line $2: $cmd"
bash -c "$cmd"; rc=$?
echo "[$(date)] exit $rc"
if [ $rc -eq 3 ]; then
    sbatch --job-name="$SLURM_JOB_NAME" -c "$c" --mem="${SLURM_MEM_PER_NODE}M" \
        cluster/cc_chain.sbatch "$1" "$2"
fi
