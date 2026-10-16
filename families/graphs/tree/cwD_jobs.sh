#!/bin/bash
# usage: cwD_jobs.sh jobfile nworkers ; each line: q prof tag k0 cnt   (theta grid index range)
cd "$(dirname "$0")"; mkdir -p results/cw
PY=${PY:-/opt/miniconda3/envs/rqc-t2/bin/python}
run() { q=$1; prof=$2; tag=$3; k0=$4; cnt=$5
  if [ $k0 -ge 100 ]; then TH=$(awk -v a=$k0 -v c=$cnt 'BEGIN{for(k=a;k<a+c;k++) printf "%.4f ", 0.02*(k-100)}');
  elif [ $q = 2 ]; then TH=$(awk -v a=$k0 -v c=$cnt 'BEGIN{for(k=a;k<a+c;k++) printf "%.4f ", 0.260+0.008*k}');
  else TH=$(awk -v a=$k0 -v c=$cnt 'BEGIN{for(k=a;k<a+c;k++) printf "%.4f ", 0.400+0.012*k}'); fi
  timeout 1800 $PY cwD_lib.py $q $prof $tag $TH > results/cw/logD_q${q}_${prof//,/}_${tag}.txt 2>&1; }
export -f run; export PY
cat "$1" | xargs -P $2 -L 1 bash -c 'run $0 $1 $2 $3 $4'
