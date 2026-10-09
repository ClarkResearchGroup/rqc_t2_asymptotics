#!/usr/bin/env python3
"""Job runner: reads results/logcorr/queue.txt (one shell command per line, re-read each cycle so lines can be appended),
runs at most NPAR (default 2; file results/logcorr/npar.txt overrides) jobs at once, and only launches when the 1-min load <= 9."""
import subprocess, time, os, sys
Q = 'results/logcorr/queue.txt'; NP = 'results/logcorr/npar.txt'
def npar():
    try: return int(open(NP).read().strip())
    except Exception: return 2
procs = []; i = 0
while True:
    procs = [p for p in procs if p.poll() is None]
    lines = [l.strip() for l in open(Q) if l.strip() and not l.startswith('#')]
    if i >= len(lines) and not procs and os.path.exists('results/logcorr/STOP'): break
    if i < len(lines) and len(procs) < npar():
        if os.getloadavg()[0] > 9.0:
            print(time.strftime('%H:%M:%S'), 'load', os.getloadavg()[0], 'waiting', flush=True); time.sleep(120); continue
        lg = open(f'results/logcorr/logs/job_{i:03d}.log', 'w')
        procs.append(subprocess.Popen(['sh', '-c', lines[i]], stdout=lg, stderr=subprocess.STDOUT))
        print(time.strftime('%H:%M:%S'), 'launched', i, lines[i], flush=True); i += 1
        time.sleep(20); continue
    time.sleep(10)
