#!/bin/bash
# Launch a detached, niced, single-threaded job on the group computer.
# Usage: cluster/gc_run.sh <workdir relative to ~/rqc_t2> <logname> <command...>
# Log goes to ~/rqc_t2/logs/<logname>.log.  Python: $PY (qaravan-env).
wd=$1; name=$2; shift 2
"$(dirname "$0")/gc_ssh.sh" "cd ~/rqc_t2/$wd; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMBA_CACHE_DIR=~/rqc_t2/numba_cache PY=~/miniconda3/envs/qaravan-env/bin/python; setsid nohup nice -n 10 bash -c '$*' > ~/rqc_t2/logs/$name.log 2>&1 < /dev/null & disown; echo launched $name"
