#!/bin/bash
# pull ttnlev_*.jsonl logs from the group computer into fast/results/
cd "$(dirname "$0")/../../../.." || exit 1
mkdir -p families/graphs/tree/fast/results
rsync -a --include='ttnlev_*.jsonl' --exclude='*' -e "ssh -o BatchMode=yes -o IdentitiesOnly=yes -i $HOME/.ssh/group_computer" \
  dbelkin2@128.174.248.255:rqc_t2/families/graphs/tree/fast/results/ families/graphs/tree/fast/results/
