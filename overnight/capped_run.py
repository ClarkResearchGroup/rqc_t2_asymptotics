#!/usr/bin/env python3
"""
Run job ladders with a per-datapoint wall cap.

A job file is JSON: a list of {"ladder", "label", "cwd", "cmd"} objects, `cmd`
a shell string run from `cwd` (relative to the repo root).  Jobs in one ladder
run in file order (ascending n); if a point goes over the cap or fails, the
rest of that ladder is skipped.  Different ladders run concurrently, up to
--workers at once.  BLAS/numba threads are pinned to 1 per job.

Each job's stdout+stderr goes to <outdir>/logs/<ladder>__<label>.log; one line
per finished job is appended to <outdir>/ledger.jsonl.  Jobs already marked
"ok" in the ledger are skipped on a rerun, so the launcher is restartable.

    python overnight/capped_run.py overnight/2026-10-07/jobs_*.json \
        --cap 1200 --workers 4 --outdir results/overnight_2026-10-07
"""

import argparse
import concurrent.futures as cf
import json
import os
import signal
import subprocess
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIN = {k: '1' for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
                        'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS',
                        'NUMEXPR_NUM_THREADS', 'NUMBA_NUM_THREADS')}


def load_jobs(paths):
    ladders = {}
    for p in paths:
        with open(p) as f:
            for j in json.load(f):
                ladders.setdefault(j['ladder'], []).append(j)
    return ladders


def done_ok(ledger):
    ok, overcap = set(), set()
    if os.path.exists(ledger):
        with open(ledger) as f:
            for line in f:
                r = json.loads(line)
                if r['status'] == 'ok':
                    ok.add((r['ladder'], r['label']))
                elif r['status'] == 'over-cap':
                    overcap.add(r['ladder'])
    return ok, overcap


def run_one(job, cap, outdir):
    log = os.path.join(outdir, 'logs', f"{job['ladder']}__{job['label']}.log")
    env = dict(os.environ, **PIN, PYTHONPATH=REPO,
               NUMBA_CACHE_DIR=os.path.join(outdir, 'numba_cache'))
    t0 = time.time()
    with open(log, 'w') as fh:
        fh.write(f"# cwd={job['cwd']}\n# cmd={job['cmd']}\n# cap={cap}s\n")
        fh.flush()
        p = subprocess.Popen(job['cmd'], shell=True, cwd=os.path.join(REPO, job['cwd']),
                             stdout=fh, stderr=subprocess.STDOUT, env=env,
                             start_new_session=True)
        try:
            rc = p.wait(timeout=cap)
            status = 'ok' if rc == 0 else f'failed rc={rc}'
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)
            p.wait()
            status = 'over-cap'
    return dict(ladder=job['ladder'], label=job['label'], status=status,
                wall=round(time.time() - t0, 1), log=os.path.relpath(log, REPO),
                finished=time.strftime('%Y-%m-%d %H:%M:%S'))


def run_ladder(jobs, cap, outdir, ok, ledger):
    out = []
    for j in jobs:
        if (j['ladder'], j['label']) in ok:
            continue
        r = run_one(j, cap, outdir)
        with open(ledger, 'a') as f:
            f.write(json.dumps(r) + '\n')
        print(f"[{r['finished']}] {r['ladder']} {r['label']}: {r['status']} "
              f"({r['wall']} s)", flush=True)
        out.append(r)
        if r['status'] != 'ok':
            break
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('jobfiles', nargs='+')
    ap.add_argument('--cap', type=float, default=1200)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--only', nargs='*', help='run only these ladders')
    ap.add_argument('--skip-overcap', action='store_true',
                    help='skip ladders that already have an over-cap point')
    a = ap.parse_args()
    outdir = os.path.join(REPO, a.outdir)
    os.makedirs(os.path.join(outdir, 'logs'), exist_ok=True)
    ledger = os.path.join(outdir, 'ledger.jsonl')
    ladders = load_jobs(a.jobfiles)
    if a.only:
        ladders = {k: v for k, v in ladders.items() if k in a.only}
    ok, overcap = done_ok(ledger)
    if a.skip_overcap:              # retry pass: don't re-spend the cap
        ladders = {k: v for k, v in ladders.items() if k not in overcap}
    print(f'{len(ladders)} ladders, {sum(map(len, ladders.values()))} jobs, '
          f'cap {a.cap:.0f} s, {a.workers} workers', flush=True)
    with cf.ThreadPoolExecutor(a.workers) as ex:
        futs = [ex.submit(run_ladder, v, a.cap, outdir, ok, ledger)
                for v in ladders.values()]
        for f in cf.as_completed(futs):
            f.result()
    return 0


if __name__ == '__main__':
    sys.exit(main())
