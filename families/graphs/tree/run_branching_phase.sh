#!/bin/bash
cd /Users/danielbelkin/vibecoding/rqc_t2_asymptotics/families/graphs/tree
export OMP_NUM_THREADS=3
PY=/opt/miniconda3/envs/rqc-t2/bin/python
mkdir -p results/branching_phase

declare -A R_BY_H=( [11]=100000 [12]=60000 [13]=35000 )

run_one() {
  local q=$1 h=$2
  local R=${R_BY_H[$h]}
  local out=results/branching_phase/q${q}_h${h}.npz
  echo "START q=$q h=$h R=$R $(date)"
  $PY branching_phase.py --q $q --h $h --R $R --seed 0 --out $out
  echo "END q=$q h=$h $(date)"
}

# run pairs concurrently, 2 at a time
for h in 11 12 13; do
  run_one 2 $h &
  run_one 3 $h &
  wait
  run_one 4 $h &
  run_one 8 $h &
  wait
done
echo "ALL DONE $(date)"
