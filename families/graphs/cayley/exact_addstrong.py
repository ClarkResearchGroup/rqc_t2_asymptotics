#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact (no eigen-truncation) additive_strong depth-to-reach for `graphs/cayley`,
default instance `sym_tc`, at `n = 6` (`m = 3`) and, budget permitting,
`n = 24` (`m = 4`).

Mirrors `families/graphs/hypercube/exact_addstrong.py` exactly: same query row
`b = (1<<n) - 2`, same `eps = 1e-3`, same both-sectors propagation via
`shared.solvers.exact_l1_curve` over a matvec built by `shared.solvers.
layer_matvec` from THIS family's own declared `LAYER_RULE` and `layers(n)` --
no second copy of a layer rule. See that file's docstring for the full
derivation of why this is the exact reference route and what `eps_unit` means.

COST AND BUDGET.  `O(T_reach * n * 2^n)` per sector, linear in depth. n=16
took ~5s in hypercube's own run; n=24 is 2^8 = 256x the state space, so
budgeted at up to ~20 minutes per sector here -- if either sector's `same` run
(run first, since it is the cheaper of the two on other families) exceeds
that budget the script stops there and reports what it has rather than
running unbounded.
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
from shared import solvers as SV                        # noqa: E402
from families.graphs.cayley import ensemble as E         # noqa: E402

Q = 2
EPS = 1e-3
STOP = 1e-4
TMAX = 4096
PER_SECTOR_BUDGET_S = 20 * 60
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')


def probe_row(b, n):
    return format(b, f'0{n}b')


def exact_row(instance, n, sector, q=Q):
    """ One `(instance, n, sector)`: exact deviation propagation, no
    truncation. Mirrors hypercube's `exact_row` (same matvec/query-row
    construction, same `b`, same sector convention). """
    kind = SV.LAYER_KIND[E.LAYER_RULE]
    spec = E.layers(n, instance)
    got_n = SV.spec_sites(spec, kind)
    assert got_n == n, f'cayley/{instance}: layers({n}) names {got_n} sites'
    matvec, steps = SV.layer_matvec(spec, kind, n, q, sector)
    assert steps == 1, f'cayley/{instance}: expected one layer per call'

    b = (1 << n) - 2
    if sector == 'same':
        pi = K.stationary(n, q, 'same', int(bin(b).count('1')) & 1)
    else:
        pi = K.stationary(n, q, 'mixed')
        if pi[b] <= 0:
            b = (1 << n) - 1
    assert pi[b] > 0, f'cayley/{instance} n={n} {sector}: query row b={b} dead'

    t0 = time.perf_counter()
    T, Ecurve = SV.exact_l1_curve(matvec, pi, b, TMAX, stop=STOP)
    wall = time.perf_counter() - t0

    reached = float(Ecurve[-1]) < EPS
    T_reach = SV.depth_to_reach(T, Ecurve, EPS) if reached else None

    sparse = {}
    for i in range(0, len(T), 10):
        sparse[str(int(T[i]))] = float(Ecurve[i])
    cross = np.flatnonzero(Ecurve <= EPS)
    if cross.size:
        i = int(cross[0])
        for j in (i - 1, i):
            if 0 <= j < len(T):
                sparse[str(int(T[j]))] = float(Ecurve[j])

    return dict(
        family='graphs/cayley', instance=instance, n=n, sector=sector,
        b=probe_row(b, n), T_reach_0_001=T_reach,
        eps_curve=dict(sorted(sparse.items(), key=lambda kv: int(kv[0]))),
        eps_final=float(Ecurve[-1]), T_final=int(T[-1]), reached_eps=reached,
        route='dense_2n_deviation', wall_s=wall)


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)
    rows = []

    for sector in ('same', 'mixed'):
        row = exact_row('sym_tc', 6, sector)
        rows.append(row)
        print(f'cayley/sym_tc n=6  {sector:5s} '
              f'T_reach(1e-3)={row["T_reach_0_001"]} wall={row["wall_s"]:.3f}s')

    n24_status = 'not attempted'
    for sector in ('same', 'mixed'):
        t0 = time.perf_counter()
        row = exact_row('sym_tc', 24, sector)
        wall = time.perf_counter() - t0
        if wall > PER_SECTOR_BUDGET_S:
            print(f'cayley/sym_tc n=24 {sector:5s} exceeded the '
                  f'{PER_SECTOR_BUDGET_S}s budget (took {wall:.1f}s) -- '
                  f'reporting what was computed and stopping n=24 here.')
            rows.append(row)
            n24_status = f'{sector} exceeded budget after {wall:.1f}s'
            break
        rows.append(row)
        print(f'cayley/sym_tc n=24 {sector:5s} '
              f'T_reach(1e-3)={row["T_reach_0_001"]} wall={wall:.3f}s')
        n24_status = f'{sector} completed within budget'

    out = dict(
        generated_by='families/graphs/cayley/exact_addstrong.py',
        q=Q, eps=EPS, route='dense_2n_deviation',
        eps_unit='sum_a |w_T(a)| = 2*TVD (same convention as '
                 'families/graphs/hypercube/exact_addstrong.py)',
        b_rule='(1<<n) - 2, the rank-r driver\'s fixed probe row',
        n24_status=n24_status,
        rows=rows)
    out_path = os.path.join(RESULTS_DIR, 'exact_addstrong.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'wrote {out_path}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
