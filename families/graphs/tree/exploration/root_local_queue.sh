#!/bin/bash
# root_local_queue.sh -- run root_local jobs (one command per line of $1) with
# <= 3 concurrent single-threaded processes, launching a 2nd/3rd only while the
# 1-min load is < 6 (project rule: drop to 1 above 7).  BLAS pinned to 1 thread.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cd "$(dirname "$0")"
pids=()
while IFS= read -r cmd; do
  [ -z "$cmd" ] && continue
  while :; do
    alive=()
    for p in "${pids[@]}"; do kill -0 "$p" 2>/dev/null && alive+=("$p"); done
    pids=("${alive[@]}")
    load=$(sysctl -n vm.loadavg | awk '{print $2}')
    n=${#pids[@]}
    if [ "$n" -eq 0 ]; then break; fi
    if [ "$n" -lt 3 ] && awk -v l="$load" 'BEGIN{exit !(l<6)}'; then break; fi
    sleep 15
  done
  echo "$(date +%T) load=$load launch: $cmd"
  bash -c "$cmd" &
  pids+=($!)
  sleep 20
done < "$1"
wait
echo "$(date +%T) queue done"
