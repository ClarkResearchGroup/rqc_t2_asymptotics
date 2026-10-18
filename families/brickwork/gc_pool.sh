#!/bin/bash
# Run a task file (one shell command per line) with 2 workers x 8 numba threads = 16 threads, niced.
# Usage (from ~/rqc_t2): bash families/brickwork/gc_pool.sh cluster/tasks_bw/gc_tasks.txt
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=8 \
       NUMBA_CACHE_DIR=$HOME/rqc_t2/numba_cache PY=${PY:-$HOME/miniconda3/envs/qaravan-env/bin/python}
mkdir -p families/brickwork/exact_results/compressed logs
grep -v '^$' "$1" | tr '\n' '\0' | xargs -0 -P 2 -I{} nice -n 10 bash -c '{}'
echo "pool done $(date)"
