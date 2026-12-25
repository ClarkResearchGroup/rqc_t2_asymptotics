#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Parallel driver over `n` jobs for `graphs/tree` `additive_strong`
max-over-sites exact campaigns. Mirrors
`families/graphs/random_regular/run_seeds.py` minus the seed axis (this
family has no seed -- one canonical graph per `n`): each `n` is launched as
a separate OS process, `subprocess.run(..., timeout=600)` (Python-level
cap, no `timeout`/`gtimeout` binary on this box), with every BLAS thread env
pinned to 1 per child (same oversubscription fix `run_seeds.py` needed).

Usage:
    python families/graphs/tree/run_ns.py --n 4 6 8 10 12 14 16 [--workers 6]
    python families/graphs/tree/run_ns.py --merge
"""

import argparse
import concurrent.futures as cf
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')
PY = sys.executable
SCRIPT = os.path.join(HERE, 'exact_addstrong.py')
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)


def _run_one(n, timeout_s):
    t0 = time.perf_counter()
    env = dict(os.environ)
    for var in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
               'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
        env[var] = '1'
    cmd = [PY, SCRIPT, '--maxsite-job', '--n', str(n)]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True,
                              timeout=timeout_s, env=env)
        rc = proc.returncode
        tail = (proc.stdout or '')[-2000:] + (proc.stderr or '')[-2000:]
    except subprocess.TimeoutExpired:
        rc = 124
        tail = 'TIMEOUT'
    except Exception as e:                      # pragma: no cover - defensive
        rc = -1
        tail = repr(e)
    wall = time.perf_counter() - t0
    return dict(n=n, cmd=cmd, rc=rc, wall_s=wall, over_cap=(rc == 124),
               tail=tail)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, nargs='*', default=[])
    ap.add_argument('--workers', type=int, default=6)
    ap.add_argument('--timeout', type=int, default=600)
    ap.add_argument('--merge', action='store_true')
    args = ap.parse_args()

    if args.merge:
        from families.graphs.tree import exact_addstrong as EA
        raise SystemExit(0 if EA.merge() else 1)

    assert args.n, '--n is required unless --merge'
    assert args.workers <= 6, 'house cap: at most 6 concurrent workers'
    os.makedirs(os.path.join(RESULTS_DIR, 'exact_maxsite'), exist_ok=True)

    print(f'launching {len(args.n)} jobs, workers={args.workers}, '
          f'timeout={args.timeout}s')
    results = []
    t0 = time.perf_counter()
    with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(_run_one, n, args.timeout): n for n in args.n}
        for fut in cf.as_completed(futs):
            r = fut.result()
            results.append(r)
            status = ('OVER-CAP' if r['over_cap']
                      else ('OK' if r['rc'] == 0 else f'FAIL(rc={r["rc"]})'))
            print(f'[{status}] n={r["n"]:3d} wall={r["wall_s"]:.1f}s')
            if status != 'OK':
                print(r['tail'][-500:])
    total_wall = time.perf_counter() - t0
    n_ok = sum(1 for r in results if r['rc'] == 0)
    n_over = sum(1 for r in results if r['over_cap'])
    n_fail = len(results) - n_ok - n_over
    print(f'done: {n_ok} ok, {n_over} over-cap, {n_fail} other-fail, '
          f'total wall {total_wall:.1f}s')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
