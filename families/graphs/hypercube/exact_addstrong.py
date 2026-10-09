#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact (no eigen-truncation) additive_strong depth-to-reach for `graphs/hypercube`
(n = 4, 8, 16) and, as a cross-family check, `graphs/cycle` (n = 8, 12, 16).

WHY THIS EXISTS.  `families/graphs/lps/rank_r_sweep_local.py` reports
`T_reach_by_r["8"]` from a rank-8 Krylov truncation of the deviation
propagator.  This script computes the SAME quantity -- same query row, same
eps, same units -- with no truncation at all: it propagates the deviation row
`w_T = (K^T)^T (delta_b - pi)` layer by layer with `shared.kernels.apply_layer`
(via `shared.solvers.layer_matvec`, so the matvec is built from the SAME
declared `LAYER_RULE` and layer spec the rank-r driver uses -- no second copy
of a layer rule) and reads `eps(T) = sum_a |w_T(a)|` at every T, which is
already `2*TVD` (see `shared.solvers.RankK.l1_curve`'s docstring: the rank-r
driver's `eps_unit` is literally this sum, not a further factor of two).

`shared.solvers.exact_l1_curve` is exactly this propagation (the module's own
"reference" implementation, the thing every rank-k number in the repo is
already gated against), so this script is a thin driver over it: build the
matvec and the query row the same way `rank_r_sweep_local.run_one` does,
call `exact_l1_curve`, and read `T_reach(eps=1e-3)` off the curve with
`shared.solvers.depth_to_reach` (log-linear interpolation between the two
integer depths bracketing the crossing -- the same function the rank-r route
uses for its own bisection, so a difference between the two numbers cannot be
an artefact of two different interpolation rules).

QUERY ROW: `b = (1<<n) - 2`, the rank-r driver's fixed probe (see
`rank_r_sweep_local.run_one`'s docstring: "deliberately NOT each family's own
argmax"). In `shared.kernels.apply_layer`'s bit convention site `i` is bit
`n-1-i`, so `b`'s only zero bit is site `n-1`; this is never the mixed
sector's absorbing all-ones label, so no adjustment is needed (the driver's
own adjustment clause is dead code on this particular `b`, checked below).

COST.  `O(T_reach * n * 2^n)` per sector -- linear in depth, unlike the rank-r
route, which is why this only reaches n=16, not n=24.

MEMORY vs n=32.  One `2^n`-double array is 8 bytes * 2^n: 512 KiB at n=16,
32 GiB at n=32 for ONE vector, and this route holds several (`w`, the matvec's
`out`, plus `apply_layer`'s own scratch pair for a multi-edge gate set -- here
a single edge, so no extra scratch). n=32 is refused by `shared.kernels`'s own
`_refuse_if_too_large` before this script would even build `pi`; it is not
attempted here.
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
from shared import registry as R                        # noqa: E402
from shared import solvers as SV                        # noqa: E402

Q = 2
EPS = 1e-3
STOP = 1e-4                       # propagate until eps(T) < STOP (< EPS)
TMAX = 4096                       # comfortably above every rank-8 T_reach seen
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')
CYCLE_RESULTS_DIR = os.path.join(
    _ROOT, 'families', 'graphs', 'cycle', 'results')


def probe_row(b, n):
    return format(b, f'0{n}b')


def exact_row(cell, n, sector, q=Q):
    """ One `(family, n, sector)`: exact deviation propagation, no truncation.

    Mirrors `rank_r_sweep_local.run_one`'s matvec/query-row construction
    exactly (same `layers(n)`, same `layer_matvec`, same `b`, same sector
    convention), but calls `shared.solvers.exact_l1_curve` in place of
    `eigen_model` + `RankK.l1_curve`.
    """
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
    if T_reach is None and E[-1] >= EPS:
        # ran the full TMAX budget without dropping below EPS: report what we
        # have rather than silently returning None with no context.
        pass

    # sparse curve: every 10th T, plus every T adjacent to the EPS crossing.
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


def main_single(family, n, outdir):
    """ One `(family, n)`, both sectors, written to its own file under
    `outdir` -- never to the standard `results/` files, so a ladder point can
    be added without re-running or overwriting the fixed-`n` records. """
    cell = R.translate(family)
    rows = []
    for sector in ('same', 'mixed'):
        row = exact_row(cell, n, sector)
        rows.append(row)
        print(f'{family} n={n:3d} {sector:5s} '
              f'T_reach(1e-3)={row["T_reach_0_001"]} '
              f'wall={row["wall_s"]:.3f}s')
    out = dict(
        generated_by='families/graphs/hypercube/exact_addstrong.py --family '
                     f'{family} --n {n}',
        q=Q, eps=EPS, route='dense_2n_deviation',
        eps_unit='sum_a |w_T(a)| = 2*TVD (same convention as '
                 'families/graphs/lps/rank_r_sweep_local.py)',
        b_rule='(1<<n) - 2, the rank-r driver\'s fixed probe row',
        rows=rows)
    os.makedirs(outdir, exist_ok=True)
    p = os.path.join(outdir, f'exact_addstrong_{family}_n{n}.json')
    with open(p, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'wrote {p}')
    return 0


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--family', choices=('cycle', 'hypercube'))
    ap.add_argument('--n', type=int)
    ap.add_argument('--outdir', help='required with --n/--family')
    a = ap.parse_args()
    if a.n is not None or a.family is not None or a.outdir is not None:
        if a.n is None or a.family is None or a.outdir is None:
            ap.error('--family, --n and --outdir go together')
        return main_single(a.family, a.n, os.path.abspath(a.outdir))
    os.makedirs(RESULTS_DIR, exist_ok=True)
    os.makedirs(CYCLE_RESULTS_DIR, exist_ok=True)

    hyper_cell = R.translate('hypercube')
    cycle_cell = R.translate('cycle')

    hyper_rows = []
    for n in (4, 8, 16):
        for sector in ('same', 'mixed'):
            row = exact_row(hyper_cell, n, sector)
            hyper_rows.append(row)
            print(f'hypercube n={n:3d} {sector:5s} '
                  f'T_reach(1e-3)={row["T_reach_0_001"]} '
                  f'wall={row["wall_s"]:.3f}s')

    cycle_rows = []
    for n in (8, 12, 16):
        for sector in ('same', 'mixed'):
            row = exact_row(cycle_cell, n, sector)
            cycle_rows.append(row)
            print(f'cycle     n={n:3d} {sector:5s} '
                  f'T_reach(1e-3)={row["T_reach_0_001"]} '
                  f'wall={row["wall_s"]:.3f}s')

    hyper_out = dict(
        generated_by='families/graphs/hypercube/exact_addstrong.py',
        q=Q, eps=EPS, route='dense_2n_deviation',
        eps_unit='sum_a |w_T(a)| = 2*TVD (same convention as '
                 'families/graphs/lps/rank_r_sweep_local.py)',
        b_rule='(1<<n) - 2, the rank-r driver\'s fixed probe row',
        rows=hyper_rows)
    with open(os.path.join(RESULTS_DIR, 'exact_addstrong.json'), 'w') as f:
        json.dump(hyper_out, f, indent=1)

    cycle_out = dict(
        generated_by='families/graphs/hypercube/exact_addstrong.py',
        purpose='cross-family check of the exact dense route against '
                'families/graphs/lps/results/rank_r_sweep_n*__graphs_cycle.json',
        q=Q, eps=EPS, route='dense_2n_deviation',
        eps_unit='sum_a |w_T(a)| = 2*TVD (same convention as '
                 'families/graphs/lps/rank_r_sweep_local.py)',
        b_rule='(1<<n) - 2, the rank-r driver\'s fixed probe row',
        rows=cycle_rows)
    with open(os.path.join(CYCLE_RESULTS_DIR, 'exact_addstrong_check.json'),
             'w') as f:
        json.dump(cycle_out, f, indent=1)

    print(f'wrote {os.path.join(RESULTS_DIR, "exact_addstrong.json")}')
    print(f'wrote '
          f'{os.path.join(CYCLE_RESULTS_DIR, "exact_addstrong_check.json")}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
