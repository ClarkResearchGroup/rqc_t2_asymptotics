#!/bin/zsh
# Wait for the given PIDs to exit, then rerun every ladder once, skipping
# finished points and ladders that already went over the cap.
for p in "$@"; do while kill -0 $p 2>/dev/null; do sleep 120; done; done
cd /Users/danielbelkin/vibecoding/rqc_t2_asymptotics
exec /opt/miniconda3/envs/rqc-t2/bin/python overnight/capped_run.py overnight/2026-10-07/jobs_*.json \
    --cap 1200 --workers 3 --skip-overcap --outdir results/overnight_2026-10-07
