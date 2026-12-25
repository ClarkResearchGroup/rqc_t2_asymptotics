#!/bin/bash
# usage: cw_jobs.sh jobfile nworkers ; each line: q prof tag
cd "$(dirname "$0")"
PY=/opt/miniconda3/envs/rqc-t2/bin/python
TH2="0.250 0.254 0.258 0.262 0.266 0.270 0.274 0.278 0.282 0.286 0.290"
TH2W="0.250 0.256 0.262 0.268 0.274 0.280 0.286 0.292 0.298 0.304 0.310"
TH4="0.490 0.4985 0.507 0.5155 0.524 0.5325 0.541 0.5495 0.558 0.5665 0.575"
run() { q=$1; prof=$2; tag=$3; wide=$4; lo=${5:-0}; cnt=${6:-11}; if [ $q = 2 ]; then TH=$TH2; [ "$wide" = w ] && TH=$TH2W; else TH=$TH4; fi; TH=$(echo $TH | tr " " "\n" | sed -n "$((lo+1)),$((lo+cnt))p" | tr "\n" " ")
  perl -e "alarm 600; exec @ARGV" $PY cw_depth.py $q $prof $tag $TH > results/cw/log_Dp_q${q}_${prof//,/}_${tag}.txt 2>&1; }
export -f run; export PY TH2 TH2W TH4
cat "$1" | xargs -P $2 -L 1 bash -c 'run $0 $1 $2 $3 $4 $5'
