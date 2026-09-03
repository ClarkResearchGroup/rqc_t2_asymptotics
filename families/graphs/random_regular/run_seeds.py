#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Parallel driver over `(n, seed)` jobs for `graphs/random_regular`
`additive_strong` max-over-sites campaigns.

Launches each `(n, seed)` job as a SEPARATE OS PROCESS (per
`optimizations.md`'s F-rr-speed-2: the chain is single-threaded, so a
process-per-seed parallel map costs zero numerical change and gives close
to linear speedup on up to 6 concurrent workers), each itself wrapped in
`timeout 600` (the project's per-run wall cap). Two routes:

  - `exact_maxsite`: `exact_addstrong.py --maxsite-job --n <n> --seed <seed>`
    -- writes its OWN file, `results/exact_maxsite/n<n>_seed<seed>.json`
    (both sectors inside one job), so concurrent processes never share a
    read-modify-write (unlike `exact_addstrong.py --maxsite`'s
    `_save_maxsite`, which is NOT safe run concurrently against the same
    output file). `run_seeds.py --merge` then folds every per-job file back
    into `results/exact_addstrong_maxsite.json`, rebuilding it from scratch
    each time (idempotent, not an incremental append).

  - `rank8_maxsite`: `rank8_maxsite.py <n> <seed> [--k 8]` -- already writes
    its own `results/rank8_maxsite_n<n>_seed<seed>.json` per job (both
    sectors inside one job, unchanged), so no merge step is needed for this
    route; `--merge` only touches the exact-route files.

A timeout (process killed by `timeout 600`, exit code 124) is recorded as
OVER-CAP and the job is skipped from the merge, not retried.

Usage:
    python run_seeds.py --route exact_maxsite --n 6 8 10 --seed 4 5 6 \
        [--workers 6] [--timeout 600]
    python run_seeds.py --route rank8_maxsite --n 18 20 --seed 3 4 5 \
        [--k 8] [--workers 6]
    python run_seeds.py --merge          # rebuild exact_addstrong_maxsite.json
    python run_seeds.py --log-only       # just print the last run's log table
"""

import argparse
import concurrent.futures as cf
import glob
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')
EXACT_JOB_DIR = os.path.join(RESULTS_DIR, 'exact_maxsite')
MAXSITE_PATH = os.path.join(RESULTS_DIR, 'exact_addstrong_maxsite.json')
LOG_PATH = os.path.join(RESULTS_DIR, 'run_seeds_log.json')
PY = sys.executable
EXACT_SCRIPT = os.path.join(HERE, 'exact_addstrong.py')
RANK8_SCRIPT = os.path.join(HERE, 'rank8_maxsite.py')


def _run_one(cmd, timeout_s):
    """ Per-job wall cap enforced in Python (`subprocess.run(timeout=...)`,
    which SIGKILLs the child on expiry), not via a `timeout` binary -- this
    macOS box has neither GNU `timeout` nor `gtimeout` on PATH (checked;
    absent), so relying on the shell command would silently no-op. A
    `TimeoutExpired` is recorded exactly like the shell convention's exit
    code 124 (`over_cap=True`, `rc=124`) so downstream log/merge code does
    not need to know which mechanism enforced the cap. """
    t0 = time.perf_counter()
    # Force every BLAS/threading layer numpy might reach for (Accelerate/
    # VECLIB on this macOS box, plus OpenMP/MKL/OpenBLAS/numexpr as a catch-
    # all) down to 1 thread per child. `K._spread`'s kernel itself is a
    # Python loop (no BLAS), but `instance_info`'s `eigvalsh` and other numpy
    # calls DO dispatch to a threaded BLAS -- with `workers` children each
    # free to spawn their own thread pool, `workers` python processes can
    # legitimately oversubscribe far past `workers` OS threads on an 8-core
    # box. Measured: 6-way concurrent n=16 jobs without this blew past the
    # 600s cap (6/8 over-cap); the fix is this env, not fewer workers.
    env = dict(os.environ)
    for var in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
               'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
        env[var] = '1'
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True,
                              timeout=timeout_s, env=env)
        rc = proc.returncode
        tail = (proc.stdout or '')[-2000:] + (proc.stderr or '')[-2000:]
    except subprocess.TimeoutExpired as e:
        rc = 124
        tail = ((e.stdout or b'')[-2000:] if isinstance(e.stdout, bytes)
                else (e.stdout or ''))[-2000:]
    except Exception as e:                      # pragma: no cover - defensive
        rc = -1
        tail = repr(e)
    wall = time.perf_counter() - t0
    return dict(cmd=cmd, rc=rc, wall_s=wall, over_cap=(rc == 124), tail=tail)


def jobs_exact(ns, seeds, d=None):
    cmd_d = [] if d is None else ['--d', str(d)]
    return [(n, seed, [PY, EXACT_SCRIPT, '--maxsite-job',
                       '--n', str(n), '--seed', str(seed)] + cmd_d)
           for n in ns for seed in seeds]


def jobs_rank8(ns, seeds, k):
    return [(n, seed, [PY, RANK8_SCRIPT, str(n), str(seed), '--k', str(k)])
           for n in ns for seed in seeds]


def run_jobs(job_specs, workers, timeout_s):
    results = []
    t0 = time.perf_counter()
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(_run_one, cmd, timeout_s): (n, seed)
               for n, seed, cmd in job_specs}
        for fut in cf.as_completed(futs):
            n, seed = futs[fut]
            r = fut.result()
            r['n'], r['seed'] = n, seed
            results.append(r)
            status = ('OVER-CAP' if r['over_cap']
                      else ('OK' if r['rc'] == 0 else f'FAIL(rc={r["rc"]})'))
            print(f'[{status}] n={n:3d} seed={seed} wall={r["wall_s"]:.1f}s')
            if status != 'OK':
                print(r['tail'][-500:])
    total_wall = time.perf_counter() - t0
    return results, total_wall


def merge_exact_maxsite(d=None):
    """ Rebuild `results/exact_addstrong_maxsite.json` from EVERY file under
    `results/exact_maxsite/`, from scratch (idempotent) -- same schema
    `exact_addstrong._save_maxsite` writes (`rows` list, one dict per
    `(n, seed, sector)`), so existing consumers of that file see no schema
    change.

    `d != None` and `d != 3`: merges the SEPARATE per-degree job directory
    `results/exact_maxsite_d<d>/` (written by `exact_addstrong.py
    --maxsite-job --d <d>`, per its own docstring) into a SEPARATE output
    file `results/summary_maxsite_d<d>.json`, never touching
    `EXACT_JOB_DIR`/`MAXSITE_PATH` (the d=3 files another agent owns) --
    same schema, same dedup-by-`(n, seed, sector)` rule, just a different
    job dir in and a different summary file out. """
    if d is None or d == 3:
        job_dir, out_path, d_val = EXACT_JOB_DIR, MAXSITE_PATH, 3
    else:
        job_dir = os.path.join(RESULTS_DIR, f'exact_maxsite_d{d}')
        out_path = os.path.join(RESULTS_DIR, f'summary_maxsite_d{d}.json')
        d_val = d
    files = sorted(glob.glob(os.path.join(job_dir, '*.json')))
    rows = []
    for fp in files:
        with open(fp) as f:
            payload = json.load(f)
        rows.extend(payload['rows'])
    key = lambda r: (r['n'], r['seed'], r['sector'])
    have = {}
    dedup = []
    for r in rows:
        k = key(r)
        if k in have:
            dedup[have[k]] = r          # last file wins on a repeat (n,seed)
        else:
            have[k] = len(dedup)
            dedup.append(r)
    dedup.sort(key=key)
    out = dict(
        generated_by='families/graphs/random_regular/run_seeds.py --merge',
        route='dense_2n_maxsite', eps=1e-3, q=2, d=d_val,
        n_files_merged=len(files), rows=dedup)
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'merged {len(files)} files, {len(dedup)} rows -> {out_path}')
    return out_path


def _parse_args():
    ap = argparse.ArgumentParser()
    ap.add_argument('--route', choices=['exact_maxsite', 'rank8_maxsite'])
    ap.add_argument('--n', type=int, nargs='*', default=[])
    ap.add_argument('--seed', type=int, nargs='*', default=[])
    ap.add_argument('--k', type=int, default=8, help='rank8_maxsite only')
    ap.add_argument('--d', type=int, default=None,
                    help='graph degree, passed through to '
                         'exact_addstrong.py --d (default 3). d != 3 '
                         'routes jobs and --merge to the separate '
                         'exact_maxsite_d<d>/ dir and summary_maxsite_d<d>'
                         '.json, never the shared d=3 files.')
    ap.add_argument('--workers', type=int, default=6)
    ap.add_argument('--timeout', type=int, default=600)
    ap.add_argument('--merge', action='store_true',
                    help='rebuild exact_addstrong_maxsite.json (or, with '
                         '--d, summary_maxsite_d<d>.json) from the '
                         'matching per-job dir and exit')
    return ap.parse_args()


if __name__ == '__main__':
    args = _parse_args()
    if args.merge:
        raise SystemExit(0 if merge_exact_maxsite(args.d) else 1)

    assert args.route, '--route is required unless --merge'
    assert args.workers <= 6, 'house cap: at most 6 concurrent workers'
    os.makedirs(RESULTS_DIR, exist_ok=True)
    if args.route == 'exact_maxsite':
        job_dir = (EXACT_JOB_DIR if args.d is None or args.d == 3
                  else os.path.join(RESULTS_DIR, f'exact_maxsite_d{args.d}'))
        os.makedirs(job_dir, exist_ok=True)
        specs = jobs_exact(args.n, args.seed, args.d)
    else:
        specs = jobs_rank8(args.n, args.seed, args.k)

    print(f'launching {len(specs)} jobs, route={args.route}, '
          f'workers={args.workers}, timeout={args.timeout}s')
    results, total_wall = run_jobs(specs, args.workers, args.timeout)

    n_ok = sum(1 for r in results if r['rc'] == 0)
    n_over = sum(1 for r in results if r['over_cap'])
    n_fail = len(results) - n_ok - n_over
    print(f'done: {n_ok} ok, {n_over} over-cap, {n_fail} other-fail, '
          f'total wall {total_wall:.1f}s')

    log = (json.load(open(LOG_PATH)) if os.path.exists(LOG_PATH)
          else dict(runs=[]))
    log.setdefault('runs', [])
    log['runs'].append(dict(
        route=args.route, workers=args.workers, timeout_s=args.timeout,
        n_jobs=len(specs), n_ok=n_ok, n_over_cap=n_over, n_fail=n_fail,
        total_wall_s=total_wall,
        per_job=[dict(n=r['n'], seed=r['seed'], rc=r['rc'],
                      over_cap=r['over_cap'], wall_s=r['wall_s'])
                for r in results]))
    with open(LOG_PATH, 'w') as f:
        json.dump(log, f, indent=1)
    print(f'log -> {LOG_PATH}')
