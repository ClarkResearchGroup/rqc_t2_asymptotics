#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Rank-8 route, site-selected: for `graphs/random_regular` at one `(n, seed)`,
solve `shared.solvers.eigen_model` ONCE per sector (`k=8`, mirroring
`families/graphs/lps/rank_r_sweep_local.py`'s `K_PAIRS`), pick the argmax
site among the `n` single-zero labels via the closed-form eigenvector readout
(`families/graphs/argmax_check.py`'s Method B), and evaluate `T_reach(1e-3)`
for that site's `RankK` model.

WHY ONE SOLVE SUFFICES FOR ALL n SITES.  `shared.solvers.eigen_model` builds
a basis (`lam`, `W`) that depends only on the operator and `pi`, not on the
query label `b` -- `b` only enters through `c = V.T @ y0`, i.e. through one
column-sum-free linear read of `W`. `argmax_check.py`'s docstring derives

    c_r(b) = W[b, r]/pi[b] - s_r,      s_r := column-sum of W[:, r] (live rows)

directly from `eigen_model`'s own construction (`w0 = e_b - pi`, `y0 =
w0[live]/sqrt(pi[live])`, `c = V.T @ y0`), so a `RankK` model for ANY live `b`
can be built from the ALREADY-SOLVED `(lam, W, resid, pi)` by computing this
`c` in closed form -- `O(k)` per label, not a re-solve. `rank8_maxsite`
below does exactly this: one `eigen_model` call at a throwaway probe label,
then `RankK(lam, W, c_new, resid, pi, b_new, k, gauge)` built directly (same
class `shared.solvers.RankK`, no second copy of it) for every candidate site,
and for the argmax site's own `T_reach` via `shared.solvers.
depth_to_reach_model` -- the SAME truncate/l1 machinery
`families/graphs/lps/rank_r_sweep_local.py`'s `run_one` uses.

ARGMAX SELECTION (Method B's amplitude proxy, not full T_reach per site):
`amp(b) = |sum_{r in top cluster} c_r(b) * norm_r|` where `norm_r` is the
positive-part L1 norm of `W[:, r]` and "top cluster" is every Ritz value
within `cluster_rtol` of `lam[0]` -- the SAME formula `argmax_check.py`'s
`method_b` uses, dropping the shared `lam_1^T` factor since only the argmax
over `b` is wanted. This is `O(n*k)` for all `n` sites at once (one matrix
multiply), a lot cheaper than `n` separate `depth_to_reach_model` calls, and
is the reason this route can reach `n = 18, 20` where the exact maxsite route
(`exact_addstrong.py --maxsite`, `O(2^n)` per site) cannot.

SAFETY: `T_reach` is evaluated exactly (via `depth_to_reach_model`, not the
amplitude proxy) for BOTH the argmax site AND the fixed site `n-1`-clear-bit
convention (`b = (1<<n) - 2`, i.e. `single_zero_label(n, 0)`), so a case
where the amplitude proxy picks the wrong site is visible as `T_reach(argmax
site) < T_reach(fixed site)` rather than trusted blindly.

Usage:
    python families/graphs/random_regular/rank8_maxsite.py <n> <seed> [--k 8]

Writes `results/rank8_maxsite_n<n>_seed<seed>.json` (both sectors); with
`--sector same|mixed` writes `..._seed<seed>_<sector>.json`; `--outdir DIR`
redirects the file.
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
from families.graphs.random_regular.exact_addstrong import (  # noqa: E402
    single_zero_label, probe_row)

Q = 2
D = 3
K_PAIRS = 8                       # matches rank_r_sweep_local.py's K_PAIRS
EPS = 1e-3
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')
CELL = ('random_regular', 'edge_averaged')


def _build_rankk(base, c_new, b_new):
    """ A fresh `shared.solvers.RankK` for label `b_new`, reusing `base`'s
    already-solved `(lam, W, resid, pi)` -- no re-solve. """
    return SV.RankK(base.lam, base.W, c_new, base.resid, base.pi, b_new,
                    base.k, base.gauge)


def coeffs_for_all(base, b_list):
    """ `c_r(b)` for every `b` in `b_list`, all `k` ranks at once, via the
    closed form derived in this file's and `argmax_check.py`'s docstrings.
    Returns array shape `(len(b_list), k)`. """
    W, pi = base.W, base.pi
    s_r = W.sum(axis=0)                          # (k,) column sums, live rows
    b_arr = np.asarray(b_list, dtype=np.int64)
    return W[b_arr, :]/pi[b_arr, None] - s_r[None, :]


def argmax_amplitude_site(base, b_list, cluster_rtol=1e-6):
    """ Method B's amplitude proxy (`argmax_check.py`), evaluated at the `n`
    single-zero labels only (not all `2^n`), returns `(argmax_index_into_
    b_list, amp_array)`. """
    lam = base.lam
    lam1 = float(lam[0])
    cluster = np.flatnonzero(
        np.abs(lam - lam1) <= cluster_rtol*max(abs(lam1), 1e-300))
    norm_r = np.maximum(base.W, 0.0).sum(axis=0)      # (k,)
    c_all = coeffs_for_all(base, b_list)              # (L, k)
    amp = np.abs(c_all[:, cluster] @ norm_r[cluster])
    return int(np.argmax(amp)), amp


def rank8_maxsite(n, seed, sector, k=K_PAIRS, ncv=None):
    mod = R.load(CELL)
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    spec = mod.layers(n, d=D, seed=seed)
    got_n = SV.spec_sites(spec, kind)
    assert got_n == n, f'random_regular: layers(n={n}) names {got_n} sites'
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
        f'random_regular n={n} {sector}: a single-zero label is not live')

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
        n=n, d=D, seed=seed, sector=sector, k=k, eps=EPS,
        route='rank8_maxsite', t_solve_s=t_solve, wall_s=wall,
        lam=[float(x) for x in base.lam],
        max_resid=float(base.resid.max()),
        # `*_site` is the BIT index k of the cleared bit; the graph vertex is
        # n-1-k (site i = bit n-1-i, `shared/orbits.py` BIT CONVENTION).
        argmax_site=int(argmax_site), argmax_vertex=int(n - 1 - argmax_site),
        argmax_b_int=int(argmax_b),
        argmax_b=probe_row(int(argmax_b), n),
        fixed_site=0, fixed_vertex=int(n - 1), fixed_b_int=int(b_list[0]),
        T_reach_argmax_site=T_argmax,
        T_reach_fixed_site=T_fixed,
        spread=(None if T_argmax is None or T_fixed is None
               else T_argmax - T_fixed),
        amp_by_site=[float(x) for x in amp],
        amp_argmax=float(amp[argmax_site]), amp_fixed=float(amp[0]),
        amp_ratio_argmax_over_fixed=(
            float(amp[argmax_site]/amp[0]) if amp[0] > 0 else None))


def local_girth(G, v):
    """ Shortest cycle THROUGH vertex `v`: `min` over edges `(v, u)` incident
    to `v` of `1 + dist_{G - (v,u)}(v, u)` -- the girth restricted to cycles
    that actually pass through `v`, since this family is not vertex-
    transitive and the global girth (`ensemble.instance_info`'s `girth`) need
    not be attained at every vertex. `inf` if no cycle through `v` exists
    (a bridge-only neighbourhood). """
    import networkx as nx
    best = float('inf')
    for u in G.neighbors(v):
        H = G.copy()
        H.remove_edge(v, u)
        if nx.has_path(H, v, u):
            best = min(best, 1 + nx.shortest_path_length(H, v, u))
    return best


def instance_graph(n, seed):
    """ Rebuild the instance's `networkx.Graph` from `ensemble.edges` (cached,
    deterministic -- see `ensemble.py`'s module docstring), for site-local
    diagnostics (`local_girth`, eccentricity) that `instance_info()` does not
    report per-vertex. """
    import networkx as nx
    from families.graphs.random_regular import ensemble
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(ensemble.edges(n, d=D, seed=seed))
    return G


def site_diagnostics(n, seed, site):
    """ `site` is a graph VERTEX, not a bit index (vertex i = bit n-1-i; this
    was passed the bit index until 2026-11-07, F-tree-3). Degree is always `D=3` (regular), so record eccentricity and local
    girth of `site` instead -- the two per-vertex quantities that CAN vary on
    a non-vertex-transitive instance. """
    G = instance_graph(n, seed)
    import networkx as nx
    ecc = nx.eccentricity(G, v=site)
    lg = local_girth(G, site)
    return dict(site=site, degree=int(G.degree(site)), eccentricity=int(ecc),
               local_girth=(None if lg == float('inf') else int(lg)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('n', type=int)
    ap.add_argument('seed', type=int)
    ap.add_argument('--k', type=int, default=K_PAIRS)
    ap.add_argument('--sector', choices=('same', 'mixed', 'both'),
                    default='both',
                    help='one sector only: output gets a `_<sector>` suffix')
    ap.add_argument('--outdir', default=None,
                    help='directory for the output file (default results/); '
                         'use it to rerun a stored point without overwriting')
    args = ap.parse_args()

    outdir = RESULTS_DIR if args.outdir is None else os.path.abspath(args.outdir)
    os.makedirs(outdir, exist_ok=True)
    rows = {}
    sectors = ('same', 'mixed') if args.sector == 'both' else (args.sector,)
    for sector in sectors:
        row = rank8_maxsite(args.n, args.seed, sector, k=args.k)
        row['argmax_diagnostics'] = site_diagnostics(
            args.n, args.seed, row['argmax_vertex'])
        row['fixed_diagnostics'] = site_diagnostics(
            args.n, args.seed, row['fixed_vertex'])
        rows[sector] = row
        print(f'n={args.n:3d} seed={args.seed} {sector:5s} '
              f'argmax_site={row["argmax_site"]:3d} (vertex {row["argmax_vertex"]}) '
              f'(ecc={row["argmax_diagnostics"]["eccentricity"]}, '
              f'local_girth={row["argmax_diagnostics"]["local_girth"]}) '
              f'T_reach(argmax)={row["T_reach_argmax_site"]!r} '
              f'T_reach(fixed)={row["T_reach_fixed_site"]!r} '
              f'wall={row["wall_s"]:.1f}s')

    out = dict(
        generated_by='families/graphs/random_regular/rank8_maxsite.py',
        n=args.n, seed=args.seed, d=D, q=Q, k=args.k, eps=EPS,
        route='rank8_maxsite', rows=rows)
    suffix = '' if args.sector == 'both' else f'_{args.sector}'
    out_path = os.path.join(
        outdir, f'rank8_maxsite_n{args.n}_seed{args.seed}{suffix}.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'wrote {out_path}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
