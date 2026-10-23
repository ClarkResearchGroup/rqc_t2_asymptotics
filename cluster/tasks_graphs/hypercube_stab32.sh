#!/bin/bash
# Group computer (bkcgroup2): exact Stab(vertex)-lumped chains for graphs/hypercube at n=32.
# Launch from the laptop repo root:
#   cluster/gc_run.sh . hc_stab32 'bash cluster/tasks_graphs/hypercube_stab32.sh'
# gc_run.sh exports NUMBA_NUM_THREADS=1; the threads are set again below (audit F-hc-27).
# Cases run one after the other (12 threads total, niced by gc_run.sh). Peak RSS ~28 GB
# (mixed spec), under the 75 GB memguard. A spec stage that exits 4 (ARPACK not fully
# converged) is logged and the remaining stages still run; its D fields are then null.
export NUMBA_NUM_THREADS=12 OMP_NUM_THREADS=12 OPENBLAS_NUM_THREADS=12 MKL_NUM_THREADS=12
PY=${PY:-~/miniconda3/envs/qaravan-env/bin/python}
for case in mixed same_odd; do
    for st in enum chain check spec curve crosscheck summary; do
        echo "[$(date)] n=32 case=$case stage=$st start"
        $PY families/graphs/hypercube/lumped_stab.py --n 32 --case $case --stage $st \
            --threads 12 --max-wall 400000
        rc=$?
        echo "[$(date)] n=32 case=$case stage=$st rc=$rc"
        if [ $rc -ne 0 ] && [ $rc -ne 4 ]; then
            case $st in enum|chain|check) echo "abort case=$case"; break ;; esac
        fi
    done
done
echo "[$(date)] all done"
