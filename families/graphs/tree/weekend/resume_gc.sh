#!/bin/bash
# Laptop-side watcher: wait until the group computer answers ssh, then replace any old pool with the
# current pool.py (which skips finished results and does not duplicate running jobs) and launch it.
cd "$(dirname "$0")/../../../.." || exit 1
until cluster/gc_ssh.sh 'true' >/dev/null 2>&1; do sleep 30; done
echo "[$(date)] group computer reachable"
cluster/gc_sync.sh
cluster/gc_ssh.sh 'mkdir -p ~/rqc_t2/logs ~/rqc_t2/families/graphs/tree/results/weekend
for p in $(pgrep -f "[w]eekend/pool.py"); do kill $p; done
sleep 2
cd ~/rqc_t2
setsid nohup nice -n 10 ~/miniconda3/envs/qaravan-env/bin/python families/graphs/tree/weekend/pool.py families/graphs/tree/weekend/gc_tasks.jsonl >> logs/weekend_pool.log 2>&1 < /dev/null &
disown; sleep 3; uptime; free -g | head -2; pgrep -af "[w]eekend/pool.py|[w]eekend_run.py" | cut -c1-160 | head -40'
echo "[$(date)] pool relaunched"
