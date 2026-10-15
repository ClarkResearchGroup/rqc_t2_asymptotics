#!/bin/bash
# Run a command on the group computer (bkcgroup2). Usage: cluster/gc_ssh.sh 'cmd ...'
exec ssh -o BatchMode=yes -o IdentitiesOnly=yes -o ConnectTimeout=10 \
    -i "$HOME/.ssh/group_computer" dbelkin2@128.174.248.255 "$@"
