#!/bin/bash
# Push code (no results/figures) to ~/rqc_t2 on the campus cluster.
# Usage, from the repo root: cluster/cc_sync.sh [paths...]   (default: shared/ families/)
cd "$(dirname "$0")/.." || exit 1
paths=("$@"); [ ${#paths[@]} -eq 0 ] && paths=(shared/ families/)
rsync -a --relative --exclude __pycache__ --exclude results --exclude '*.png' --exclude '*.pdf' \
    -e "ssh -o BatchMode=yes" "${paths[@]}" campuscluster:rqc_t2/
