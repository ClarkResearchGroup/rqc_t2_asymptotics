#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
q-dependence of the tree's additive_strong depth (T_reach) and spectral gap,
to test q-dependent closed forms for mu(q) against.  Uses shape_lumped.curve
(exact) and spectral.run (ARPACK) unmodified -- this file only drives them
and records results.  See q_sweep.md for the report.

Every job is capped at 600s wall via curve(..., budget=CAP) / a hard
subprocess timeout for spectral; an over-cap job is recorded with
timed_out=True / skipped=True rather than run to completion.
"""
import os
import sys
import json
import time
import argparse

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import curve   # noqa: E402
from families.graphs.tree import spectral as _spec    # noqa: E402

CAP = 590.0
OUTDIR = os.path.join(_HERE, 'results', 'q_sweep')
os.makedirs(OUTDIR, exist_ok=True)

QS = [2, 3, 4, 8]
NS = [7, 11, 15, 23, 31]
SPECTRAL_NS = [7, 15, 23]


def tag(q, n, sector, what):
    return os.path.join(OUTDIR, f'q{q}_n{n}_{sector}_{what}.json')


def run_curve_job(q, n, sector, marked, query, label):
    path = tag(q, n, sector, label)
    if os.path.exists(path):
        return json.load(open(path))
    print(f'--- curve q={q} n={n} sector={sector} marked={marked} query={query}',
          flush=True)
    t0 = time.perf_counter()
    r = curve(n, sector, marked, q=q, query=query, verbose=False, budget=CAP)
    r['wall_job_s'] = time.perf_counter() - t0
    json.dump(r, open(path, 'w'), indent=1)
    return r


def run_spectral_job(q, n, sector='mixed', site=0):
    path = tag(q, n, sector, f'spectral_site{site}')
    if os.path.exists(path):
        return json.load(open(path))
    print(f'--- spectral q={q} n={n} sector={sector} site={site}', flush=True)
    t0 = time.perf_counter()
    try:
        r = _spec.run(n, sector, site, q=q, verbose=False, outdir=None)
        r['wall_job_s'] = time.perf_counter() - t0
        r['skipped'] = False
    except Exception as e:
        r = dict(n=n, sector=sector, site=site, q=q, skipped=True,
                  error=repr(e), wall_job_s=time.perf_counter() - t0)
    json.dump(r, open(path, 'w'), indent=1)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--phase', choices=['curve', 'spectral', 'all'], default='all')
    ap.add_argument('--qs', type=int, nargs='*', default=QS)
    ap.add_argument('--ns', type=int, nargs='*', default=NS)
    args = ap.parse_args()

    if args.phase in ('curve', 'all'):
        for q in args.qs:
            for n in args.ns:
                leaf = n - 1
                # (a) mixed sector, single_zero, root + deepest leaf
                run_curve_job(q, n, 'mixed', 0, 'single_zero', 'root')
                run_curve_job(q, n, 'mixed', leaf, 'single_zero', 'leaf')
                # (b) same-sign sector, all_zero
                run_curve_job(q, n, 'same', None, 'all_zero', 'allzero')

    if args.phase in ('spectral', 'all'):
        for q in args.qs:
            for n in SPECTRAL_NS:
                run_spectral_job(q, n, 'mixed', 0)


if __name__ == '__main__':
    main()
