#!/bin/bash
# job.sh OUTFILE script.py args...   (remote helper: runs python with stdout to results/OUTFILE)
cd "$(dirname "$0")"
out=$1; shift
mkdir -p results
exec ${PY:-python} "$@" > results/$out
