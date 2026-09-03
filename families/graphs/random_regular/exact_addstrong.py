#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact (no eigen-truncation) `additive_strong` depth-to-reach for
`graphs/random_regular`, `d=3`, seeds `0, 1, 2, 3`, `n = 6, 8, 10, 12, 14, 16`.

Mirrors `families/graphs/hypercube/exact_addstrong.py`: propagate the
deviation row `w_T = (K^T)^T (delta_b - pi)` layer by layer with
`shared.kernels.apply_layer` (via `shared.solvers.layer_matvec`, built from
this family's DECLARED `LAYER_RULE` and layer spec -- no second copy of a
layer rule), and read `eps(T) = sum_a |w_T(a)|` (`= 2*TVD`) at every `T` via
`shared.solvers.exact_l1_curve`, with `T_reach(eps=1e-3)` off the curve via
`shared.solvers.depth_to_reach` -- the SAME interpolation the rank-r route
uses, so a difference between the two numbers is not an artefact of two
interpolation rules.

WHY THIS FAMILY NEEDS ITS OWN DRIVER, NOT A GENERIC ONE.  Every other
`graphs/*` cell names one canonical graph at each `n`; `layers(n)` alone
selects it.  `graphs/random_regular` names an INSTANCE, keyed by `(d, seed)`
(`families/graphs/random_regular/ensemble.py`'s module docstring), so this
driver loops seeds explicitly and every row records its own `seed` -- a
number from this family is not reproducible without it.

QUERY ROW.  `b = (1<<n) - 2`, the rank-r driver's fixed probe
(`families/graphs/lps/rank_r_sweep_local.py`'s `run_one`) -- the single-zero
label with bit 0 clear. Also swept: EVERY single-zero label `b_site(k) =
((1<<n)-1) ^ (1<<k)` for `k = 0, ..., n-1` (`b_site(0)` is exactly the default
probe), but only at `n <= 12` -- this family is NOT vertex-transitive
(unlike every other `graphs/*` cell but `lps`'s general instances), so
different bit positions are genuinely inequivalent and the choice of site
matters; the site-sweep records how much.

COST.  `O(T_reach * n * 2^n)` per `(n, seed, sector)` -- the wall is `2^n`
memory/time, not the mixture (linear in `n*d/2` edges), matching
`hypercube`/`cayley`. `n=16` is ~5s per `(seed, sector)`, per the hypercube
script's own note; `n=6..16` x 4 seeds x 2 sectors is the bulk of the wall
here. Not attempted past `n=16` for the same reason `hypercube` stops there.
"""

import json
import os
import sys
import time

import networkx as nx
import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                         # noqa: E402
from shared import registry as R                        # noqa: E402
from shared import solvers as SV                        # noqa: E402

Q = 2
D = 3
SEEDS = (0, 1, 2, 3)
NS = (6, 8, 10, 12, 14, 16)
SITE_SWEEP_NS = (6, 8, 10, 12)                # "at n <= 12 only" per handover
EPS = 1e-3
STOP = 1e-4
TMAX = 4096
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')

CELL = ('random_regular', 'edge_averaged')


def probe_row(b, n):
    return format(b, f'0{n}b')


def single_zero_label(n, site):
    """ `b_site(k) = ((1<<n)-1) ^ (1<<k)`, the label with exactly bit `k`
    clear. `site=0` reproduces the fixed probe `(1<<n)-2` exactly. """
    return ((1 << n) - 1) ^ (1 << site)


def _matvec_and_pi(mod, n, seed, sector, b):
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    spec = mod.layers(n, d=D, seed=seed)
    got_n = SV.spec_sites(spec, kind)
    assert got_n == n, f'random_regular: layers(n={n}) names {got_n} sites'
    matvec, steps = SV.layer_matvec(spec, kind, n, Q, sector)
    assert steps == 1, f'random_regular: expected one layer per call, got {steps}'
    if sector == 'same':
        pi = K.stationary(n, Q, 'same', int(bin(b).count('1')) & 1)
    else:
        pi = K.stationary(n, Q, 'mixed')
        if pi[b] <= 0:
            b = (1 << n) - 1
    assert pi[b] > 0, f'random_regular n={n} {sector}: query row b={b} is not live'
    return matvec, pi, b


def exact_row(mod, n, seed, sector, b, tag):
    matvec, pi, b_live = _matvec_and_pi(mod, n, seed, sector, b)
    t0 = time.perf_counter()
    T, E = SV.exact_l1_curve(matvec, pi, b_live, TMAX, stop=STOP)
    wall = time.perf_counter() - t0
    reached = float(E[-1]) < EPS
    T_reach = SV.depth_to_reach(T, E, EPS) if reached else None

    sparse = {}
    for i in range(0, len(T), 10):
        sparse[str(int(T[i]))] = float(E[i])
    cross = np.flatnonzero(E <= EPS)
    if cross.size:
        i = int(cross[0])
        for j in (i - 1, i):
            if 0 <= j < len(T):
                sparse[str(int(T[j]))] = float(E[j])

    return dict(
        family='graphs/random_regular', n=n, d=D, seed=seed, sector=sector,
        b=probe_row(b_live, n), b_int=int(b_live), tag=tag,
        T_reach_0_001=T_reach,
        eps_curve=dict(sorted(sparse.items(), key=lambda kv: int(kv[0]))),
        eps_final=float(E[-1]), T_final=int(T[-1]), reached_eps=reached,
        route='dense_2n_deviation', wall_s=wall)


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)
    mod = R.load(CELL)

    rows = []
    for n in NS:
        for seed in SEEDS:
            info = mod.instance_info(n, d=D, seed=seed)
            for sector in ('same', 'mixed'):
                b = (1 << n) - 2
                row = exact_row(mod, n, seed, sector, b, tag='fixed_probe_site0')
                row['instance_info'] = info
                rows.append(row)
                print(f'n={n:3d} seed={seed} {sector:5s} '
                      f'T_reach(1e-3)={row["T_reach_0_001"]} '
                      f'wall={row["wall_s"]:.3f}s  girth={info["girth"]} '
                      f'gap={D - info["second_largest_abs_eigenvalue"]:.3f}')

    site_rows = []
    for n in SITE_SWEEP_NS:
        for seed in SEEDS:
            info = mod.instance_info(n, d=D, seed=seed)
            for sector in ('same', 'mixed'):
                per_site = []
                for site in range(n):
                    b = single_zero_label(n, site)
                    row = exact_row(mod, n, seed, sector, b,
                                    tag=f'site_sweep_site{site}')
                    per_site.append(row)
                site0 = per_site[0]['T_reach_0_001']
                vals = [r['T_reach_0_001'] for r in per_site
                        if r['T_reach_0_001'] is not None]
                max_over_sites = max(vals) if vals else None
                site_rows.append(dict(
                    n=n, d=D, seed=seed, sector=sector,
                    T_reach_site0=site0,
                    T_reach_max_over_sites=max_over_sites,
                    spread=(None if site0 is None or max_over_sites is None
                            else max_over_sites - site0),
                    per_site=per_site, instance_info=info))
                print(f'site-sweep n={n:3d} seed={seed} {sector:5s} '
                      f'site0={site0} max_over_sites={max_over_sites}')

    out = dict(
        generated_by='families/graphs/random_regular/exact_addstrong.py',
        networkx_version=nx.__version__,
        q=Q, d=D, seeds=list(SEEDS), eps=EPS, route='dense_2n_deviation',
        eps_unit='sum_a |w_T(a)| = 2*TVD (same convention as '
                 'families/graphs/lps/rank_r_sweep_local.py)',
        b_rule='(1<<n) - 2, the rank-r driver\'s fixed probe row = '
               'single_zero_label(n, site=0)',
        rows=rows,
        site_sweep_note='at n <= 12 only: the single-zero label at every '
                        'site, both sectors, comparing max over sites to '
                        'the site-0 (fixed-probe) value, since this family '
                        'is not vertex-transitive and different sites are '
                        'genuinely inequivalent',
        site_sweep=site_rows)
    out_path = os.path.join(RESULTS_DIR, 'exact_addstrong.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'wrote {out_path}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
