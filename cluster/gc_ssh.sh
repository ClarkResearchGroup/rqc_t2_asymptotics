#!/bin/bash
# Run a command on the group computer (bkcgroup2). Usage: cluster/gc_ssh.sh 'cmd ...'
exec ssh -o BatchMode=yes -o IdentitiesOnly=yes -o ConnectTimeout=10 \
    -i "$HOME/.ssh/group_computer" ${GC_VIA:+-o "ProxyCommand=ssh -o BatchMode=yes $GC_VIA -W %h:%p"} dbelkin2@128.174.248.255 "$@"
