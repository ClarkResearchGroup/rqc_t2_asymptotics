#!/bin/bash
# Pull a results directory back. Usage: cluster/gc_fetch.sh families/graphs/tree/results/foo
cd "$(dirname "$0")/.." || exit 1
mkdir -p "$1"
rsync -a -e "ssh -o BatchMode=yes -o IdentitiesOnly=yes -i $HOME/.ssh/group_computer ${GC_VIA:+-o ProxyCommand=\"ssh -o BatchMode=yes $GC_VIA -W %h:%p\"}" \
    "dbelkin2@128.174.248.255:rqc_t2/$1/" "$1/"
