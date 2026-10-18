#!/bin/bash
# Needs the user's open `ssh campuscluster` (ControlMaster). Syncs code and submits the campus task array
# (22 tasks, longest first, 10 at a time, 4 h limit each, 12 GB).
cd "$(dirname "$0")/../../../.." || exit 1
cluster/cc_sync.sh && cluster/cc_ssh.sh 'cd ~/rqc_t2 && mkdir -p logs families/graphs/tree/results/weekend && \
  N=$(wc -l < families/graphs/tree/weekend/cc_tasks.txt) && \
  sbatch --job-name=wkend --array=0-$((N-1))%10 -c 1 --mem=12G cluster/cc_job.sbatch families/graphs/tree/weekend/cc_tasks.txt'
