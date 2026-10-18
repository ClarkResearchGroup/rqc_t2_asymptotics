#!/bin/bash
# Run a command on the UIUC Campus Cluster login node. Rides on the user's open
# ControlMaster connection (they run `ssh campuscluster` + Duo themselves first).
exec ssh -o BatchMode=yes campuscluster "$@"
