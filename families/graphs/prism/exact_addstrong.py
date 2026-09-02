#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact (no eigen-truncation) additive_strong depth-to-reach for `graphs/prism`
(n = 6, 8, 10, 12, 14, 16).

Same pattern as `families/graphs/hypercube/exact_addstrong.py`: propagate the
deviation row `w_T = (K^T)^T (delta_b - pi)` layer by layer via
`shared.solvers.layer_matvec` (built from the family's DECLARED `LAYER_RULE`
and layer spec, no second copy of a layer rule), read `eps(T) = sum_a
|w_T(a)|` (= `2*TVD`) with `shared.solvers.exact_l1_curve`, and take
`T_reach(eps=1e-3)` off the curve with `shared.solvers.depth_to_reach` -- the
same interpolation the rank-r route (`families/graphs/lps/rank_r_sweep_local.py`)
uses, so a difference between the two numbers cannot be an artefact of two
different interpolation rules.

QUERY ROW: `b = (1<<n) - 2`, the rank-r driver's fixed probe (see
`hypercube/exact_addstrong.py`'s docstring for why this is never the mixed
sector's absorbing all-ones label).

COST.  `O(T_reach * 3m * 2^n)` per sector -- linear in depth. n=16 took ~5s
for hypercube (`m*2^(m-1)` edges there); prism has `3m = 1.5n` edges, so a
similar or slightly larger constant per depth step at matched n.
"""

import json
import os
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                         # noqa: E402
from shared import registry as R                         # noqa: E402
from shared import solvers as SV                         # noqa: E402

Q = 2
EPS = 1e-3
STOP = 1e-4                       # propagate until eps(T) < STOP (< EPS)
TMAX = 4096                       # comfortably above every rank-8 T_reach seen
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')

NS = (6, 8, 10, 12, 14, 16)


def probe_row(b, n):
    return format(b, f'0{n}b')


def exact_row(cell, n, sector, q=Q):
    """ One `(family, n, sector)`: exact deviation propagation, no truncation.

    Mirrors `hypercube/exact_addstrong.py::exact_row` and
    `rank_r_sweep_local.run_one`'s matvec/query-row construction exactly. """
    mod = R.load(cell)
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    spec = mod.layers(n)
    got_n = SV.spec_sites(spec, kind)
    assert got_n == n, f'{cell}: layers({n}) names {got_n} sites, not {n}'
    matvec, steps = SV.layer_matvec(spec, kind, n, q, sector)
    assert steps == 1, f'{cell}: expected one layer per call, got {steps}'

    b = (1 << n) - 2
    if sector == 'same':
        pi = K.stationary(n, q, 'same', int(bin(b).count('1')) & 1)
    else:
        pi = K.stationary(n, q, 'mixed')
        if pi[b] <= 0:
            b = (1 << n) - 1
    assert pi[b] > 0, f'{cell} n={n} {sector}: query row b={b} is not live'

    t0 = time.perf_counter()
    T, E = SV.exact_l1_curve(matvec, pi, b, TMAX, stop=STOP)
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
        family=R.folder(cell), n=n, sector=sector, b=probe_row(b, n),
        T_reach_0_001=T_reach,
        eps_curve=dict(sorted(sparse.items(), key=lambda kv: int(kv[0]))),
        eps_final=float(E[-1]), T_final=int(T[-1]), reached_eps=reached,
        route='dense_2n_deviation', wall_s=wall)


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)
    cell = R.translate('prism')

    rows = []
    for n in NS:
        for sector in ('same', 'mixed'):
            row = exact_row(cell, n, sector)
            rows.append(row)
            print(f'prism n={n:3d} {sector:5s} '
                  f'T_reach(1e-3)={row["T_reach_0_001"]} '
                  f'T/n={(row["T_reach_0_001"] or float("nan"))/n:.4f} '
                  f'wall={row["wall_s"]:.3f}s')

    out = dict(
        generated_by='families/graphs/prism/exact_addstrong.py',
        q=Q, eps=EPS, route='dense_2n_deviation',
        eps_unit='sum_a |w_T(a)| = 2*TVD (same convention as '
                 'families/graphs/lps/rank_r_sweep_local.py)',
        b_rule='(1<<n) - 2, the rank-r driver\'s fixed probe row',
        rows=rows)
    out_path = os.path.join(RESULTS_DIR, 'exact_addstrong.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'wrote {out_path}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
