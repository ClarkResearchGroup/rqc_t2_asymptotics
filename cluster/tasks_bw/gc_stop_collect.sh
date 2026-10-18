#!/bin/bash
# On the group computer: stop the brickwork pool and its running chunks, list unfinished task lines.
cd ~/rqc_t2 || exit 1
for p in $(pgrep -f "^bash families/brickwork/gc_pool.sh"); do pkill -P "$p"; kill "$p"; done
for p in $(pgrep -f "python families/brickwork/compressed_run.py"); do kill "$p"; done
sleep 2
echo "still running: $(pgrep -fc 'python families/brickwork/compressed_run.py')"
while read -r l; do o=$(echo "$l" | grep -oE "out=[^ ]+" | cut -c5-); [ -f "$o" ] || echo "$l"; done \
    < cluster/tasks_bw/gc_tasks_remaining.txt > cluster/tasks_bw/cc_tasks_rest.txt
wc -l < cluster/tasks_bw/cc_tasks_rest.txt
