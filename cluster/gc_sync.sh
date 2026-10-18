#!/bin/bash
# Push code (no results/figures) to ~/rqc_t2 on the group computer.
# Usage, from the repo root: cluster/gc_sync.sh [paths...]   (default: shared/ families/graphs/tree/)
cd "$(dirname "$0")/.." || exit 1
paths=("$@"); [ ${#paths[@]} -eq 0 ] && paths=(shared/ families/graphs/tree/)
rsync -a --relative --exclude __pycache__ --exclude results --exclude '*.png' --exclude '*.pdf' \
    -e "ssh -o BatchMode=yes -o IdentitiesOnly=yes -i $HOME/.ssh/group_computer ${GC_VIA:+-o ProxyCommand=\"ssh -o BatchMode=yes $GC_VIA -W %h:%p\"}" \
    "${paths[@]}" dbelkin2@128.174.248.255:rqc_t2/
