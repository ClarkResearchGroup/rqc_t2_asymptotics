#!/bin/bash
# Pull a results directory back from the campus cluster into the same path here.
# Usage, from the repo root: cluster/cc_fetch.sh families/graphs/star/results/
cd "$(dirname "$0")/.." || exit 1
rsync -a -e "ssh -o BatchMode=yes" "campuscluster:rqc_t2/$1" "$1"
