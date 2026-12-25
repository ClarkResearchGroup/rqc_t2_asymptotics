#!/bin/bash
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
PY=python
mkdir -p results/leaf_path/logs
for q in "$@"; do for h in 2 3; do
$PY leaf_mc.py run $q $h 2000000 1 200 0.5 8 80 > results/leaf_path/logs/val_q${q}_h${h}.log 2>&1
done; done
