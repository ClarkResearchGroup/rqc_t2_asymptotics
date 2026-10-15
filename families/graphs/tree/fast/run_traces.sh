#!/bin/bash
# sequential convergence traces (one process; shared machine)
export NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=/opt/miniconda3/envs/rqc-t2/bin/python
D=results
for q in 2 3 4 8; do
  for geo in root canopy; do
    $PY trace.py $geo $q ${TMAX:-240} > $D/trace_${geo}_q$q.jsonl 2> $D/trace_${geo}_q$q.err
  done
done
echo ALLDONE
