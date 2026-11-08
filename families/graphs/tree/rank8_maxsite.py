#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Rank-8 route, site-selected, for `graphs/tree` (`d=2`, no seed -- one
canonical graph per `n`): solve `shared.solvers.eigen_model` ONCE per sector
(`k=8`, matching `random_regular.rank8_maxsite`/`lps.rank_r_sweep_local`'s
`K_PAIRS`), pick the argmax site among the `n` single-zero labels via the
closed-form eigenvector readout (`families/graphs/argmax_check.py`'s
Method B), and evaluate `T_reach(1e-3)` for that site's `RankK` model.

Adapted from `families/graphs/random_regular/rank8_maxsite.py` -- see that
file's docstring for the full derivation of why one `eigen_model` solve
suffices for every site (`c_r(b) = W[b,r]/pi[b] - s_r` in closed form, no
re-solve) and of the amplitude-proxy argmax selection (Method B). The only
substantive change here: no seed axis, and the argmax/fixed site's ROLE
(root / internal / leaf) and DEPTH are recorded from `ensemble.site_roles`
instead of `local_girth`/eccentricity (tree sites have no interesting local
girth -- a tree has none -- so role/depth are the natural per-site
diagnostics on this family).

Usage:
    python families/graphs/tree/rank8_maxsite.py <n> [--k 8]

Writes `results/rank8_maxsite_n<n>.json`.
"""

import argparse
import json
import os
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                          # noqa: E402
from shared import registry as R                          # noqa: E402
from shared import solvers as SV                          # noqa: E402
from families.graphs.tree.exact_addstrong import (        # noqa: E402
    single_zero_label, probe_row)

Q = 2
D = 2
K_PAIRS = 8
EPS = 1e-3
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')
CELL = ('tree', 'edge_averaged')


def _build_rankk(base, c_new, b_new):
    return SV.RankK(base.lam, base.W, c_new, base.resid, base.pi, b_new,
                    base.k, base.gauge)


def coeffs_for_all(base, b_list):
    W, pi = base.W, base.pi
    s_r = W.sum(axis=0)
    b_arr = np.asarray(b_list, dtype=np.int64)
    return W[b_arr, :]/pi[b_arr, None] - s_r[None, :]


def argmax_amplitude_site(base, b_list, cluster_rtol=1e-6):
    lam = base.lam
    lam1 = float(lam[0])
    cluster = np.flatnonzero(
        np.abs(lam - lam1) <= cluster_rtol*max(abs(lam1), 1e-300))
    norm_r = np.maximum(base.W, 0.0).sum(axis=0)
    c_all = coeffs_for_all(base, b_list)
    amp = np.abs(c_all[:, cluster] @ norm_r[cluster])
    return int(np.argmax(amp)), amp


def rank8_maxsite(n, sector, k=K_PAIRS, ncv=None):
    mod = R.load(CELL)
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    spec = mod.layers(n, d=D)
    got_n = SV.spec_sites(spec, kind)
    assert got_n == n, f'tree: layers(n={n}) names {got_n} sites'
    matvec, steps = SV.layer_matvec(spec, kind, n, Q, sector)
    assert steps == 1

    fixed_b = (1 << n) - 2                    # single_zero_label(n, site=0)
    if sector == 'same':
        pi = K.stationary(n, Q, 'same', (n - 1) & 1)
        solve_b = fixed_b
    else:
        pi = K.stationary(n, Q, 'mixed')
        solve_b = fixed_b if pi[fixed_b] > 0 else (1 << n) - 1

    t0 = time.perf_counter()
    base = SV.eigen_model(matvec, pi, solve_b, k, ncv=ncv)
    t_solve = time.perf_counter() - t0

    b_list = [single_zero_label(n, site) for site in range(n)]
    assert all(pi[b] > 0 for b in b_list), (
        f'tree n={n} {sector}: a single-zero label is not live')

    idx_argmax, amp = argmax_amplitude_site(base, b_list)
    argmax_site = idx_argmax
    argmax_b = b_list[argmax_site]

    c_all = coeffs_for_all(base, b_list)
    model_argmax = _build_rankk(base, c_all[argmax_site], argmax_b)
    model_fixed = _build_rankk(base, c_all[0], b_list[0])

    T_argmax = SV.depth_to_reach_model(model_argmax, EPS)
    T_fixed = SV.depth_to_reach_model(model_fixed, EPS)

    wall = time.perf_counter() - t0
    return dict(
        n=n, d=D, sector=sector, k=k, eps=EPS,
        route='rank8_maxsite', t_solve_s=t_solve, wall_s=wall,
        lam=[float(x) for x in base.lam],
        max_resid=float(base.resid.max()),
        argmax_site=int(argmax_site), argmax_b_int=int(argmax_b),
        argmax_b=probe_row(int(argmax_b), n),
        # `*_site` is a bit index k; the graph vertex is n-1-k (F-tree-3).
        argmax_vertex=int(n - 1 - argmax_site),
        fixed_site=0, fixed_vertex=int(n - 1), fixed_b_int=int(b_list[0]),
        T_reach_argmax_site=T_argmax,
        T_reach_fixed_site=T_fixed,
        spread=(None if T_argmax is None or T_fixed is None
               else T_argmax - T_fixed),
        amp_by_site=[float(x) for x in amp],
        amp_argmax=float(amp[argmax_site]), amp_fixed=float(amp[0]),
        amp_ratio_argmax_over_fixed=(
            float(amp[argmax_site]/amp[0]) if amp[0] > 0 else None))


def site_diagnostics(n, site):
    """ `site` is a graph VERTEX (vertex v = bit n-1-v), not a bit index.
    Records ROLE (root/internal/leaf) and depth from `ensemble.site_roles` --
    the tree-specific analogue of `random_regular.rank8_maxsite`'s
    eccentricity/local-girth diagnostics (a tree has no interior cycles, so
    local girth is undefined; role and depth are the natural per-site
    invariants here). """
    from families.graphs.tree import ensemble
    roles = ensemble.site_roles(n, d=D)
    return dict(site=site, role=roles[site]['role'],
               depth=roles[site]['depth'])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('n', type=int)
    ap.add_argument('--k', type=int, default=K_PAIRS)
    args = ap.parse_args()

    os.makedirs(RESULTS_DIR, exist_ok=True)
    rows = {}
    for sector in ('same', 'mixed'):
        row = rank8_maxsite(args.n, sector, k=args.k)
        row['argmax_diagnostics'] = site_diagnostics(args.n,
                                                      row['argmax_vertex'])
        row['fixed_diagnostics'] = site_diagnostics(args.n,
                                                     row['fixed_vertex'])
        rows[sector] = row
        print(f'n={args.n:3d} {sector:5s} '
              f'argmax_site={row["argmax_site"]:3d} '
              f'({row["argmax_diagnostics"]["role"]}, '
              f'depth={row["argmax_diagnostics"]["depth"]}) '
              f'T_reach(argmax)={row["T_reach_argmax_site"]!r} '
              f'T_reach(fixed)={row["T_reach_fixed_site"]!r} '
              f'wall={row["wall_s"]:.1f}s')

    out = dict(
        generated_by='families/graphs/tree/rank8_maxsite.py',
        n=args.n, d=D, q=Q, k=args.k, eps=EPS,
        route='rank8_maxsite', rows=rows)
    out_path = os.path.join(RESULTS_DIR, f'rank8_maxsite_n{args.n}.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'wrote {out_path}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
