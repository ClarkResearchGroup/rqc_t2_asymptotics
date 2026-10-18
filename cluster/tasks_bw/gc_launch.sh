#!/bin/bash
# Sync + smoke test + launch the compressed brickwork pool on the group computer. Run from repo root.
set -e
cluster/gc_sync.sh shared/ families/brickwork/ cluster/tasks_bw/
cluster/gc_ssh.sh 'uptime; free -g | head -2; mkdir -p ~/rqc_t2/logs ~/rqc_t2/families/brickwork/exact_results/compressed'
cluster/gc_ssh.sh 'cd ~/rqc_t2 && export PY=~/miniconda3/envs/qaravan-env/bin/python NUMBA_NUM_THREADS=4 NUMBA_CACHE_DIR=~/rqc_t2/numba_cache && $PY families/brickwork/compressed_run.py classes cell=open n=18 sector=mixed chunk=0 nchunks=8 T=40 out=families/brickwork/exact_results/smoke/s.npz | tail -1'
cluster/gc_run.sh . bw_comp 'bash families/brickwork/gc_pool.sh cluster/tasks_bw/gc_tasks.txt'
