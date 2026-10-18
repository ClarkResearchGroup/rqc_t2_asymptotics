# Running on the group computer (bkcgroup2)

Shared machine (40 logical cores, 376 GB). During the work week: `nice -n 10`,
at most ~16-24 threads total across all our jobs, stop large jobs before the
work day. Full notes: ~/vibecoding/GROUP_COMPUTER_NOTES.md.

- `cluster/gc_sync.sh [paths]` pushes code (default `shared/ families/graphs/tree/`) to `~/rqc_t2/`.
- `cluster/gc_run.sh <workdir> <name> '<cmd>'` launches a detached, niced, single-threaded job;
  use `$PY` for python (qaravan-env: numpy, scipy, numba; no sympy). Log: `~/rqc_t2/logs/<name>.log`.
- `cluster/gc_ssh.sh '<cmd>'` runs a command (check `uptime`, `tail` logs).
- `cluster/gc_fetch.sh <results dir>` pulls results back.

Never `pkill -f` a pattern that also appears in your own ssh command line.

# Running on the UIUC Campus Cluster

Needs the user's open ControlMaster connection (`ssh campuscluster` + Duo, lasts 8 h); see
~/vibecoding/GROUP_COMPUTER_NOTES.md. Code at `~/rqc_t2`, venv `~/envs/rqc_t2` (uv, python 3.12,
numpy/scipy/numba 0.67/networkx/mpmath), logs `~/rqc_t2/logs/`. SLURM only, never compute on the login node.

- `cluster/cc_sync.sh [paths]` pushes code (default `shared/ families/`).
- `cluster/cc_job.sbatch TASKFILE` runs one line of TASKFILE per array task (`secondary`, 4 h max;
  as of 2026-10-16 4 h jobs start within hours, multi-day partitions wait ~2 days). Jobs over 4 h must checkpoint and requeue.
- `cluster/cc_ssh.sh '<cmd>'`, `cluster/cc_fetch.sh <results dir>`.
