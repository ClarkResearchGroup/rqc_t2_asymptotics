#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Dense (no lumping) additive_strong depth-to-reach for `graphs/clique_path`,
`n <= 20` -- the reference `lumped.py`'s direct tensor-contraction route is
gated against (`tests/test_clique_path_ensemble.py`), not a production route
in its own right: the whole point of this family's lumping is that the
orbit-coordinate cost is `(k+1)^m`, polynomial, where the dense cost here is
`2^n`.

Same pattern as `families/graphs/prism/exact_addstrong.py`: propagate the
deviation row `w_T = (K^T)^T (delta_b - pi)` layer by layer via
`shared.solvers.layer_matvec`, read `eps(T) = sum_a |w_T(a)| = 2*TVD` with
`shared.solvers.exact_l1_curve`, and take `T_reach(eps=1e-3)` off the curve
with `shared.solvers.depth_to_reach`.

QUERY LABELS: `b=0` (all-zeros) and, for every clique `j`, the single-zero
label with the zero at clique `j`'s first site.
"""

import json
import os
import sys
import time

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                          # noqa: E402
from shared import registry as R                          # noqa: E402
from shared import solvers as SV                          # noqa: E402
from families.graphs.clique_path import ensemble as E      # noqa: E402

Q = 2
EPS = 1e-3
STOP = 1e-4
TMAX = 4096
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')

#: (m, k) instances small enough for the dense 2^n reference (n <= 20).
NS = [(2, 2), (3, 3), (2, 4), (4, 2)]


def single_zero_label(n, site):
    return ((1 << n) - 1) ^ (1 << (n - 1 - site))


def exact_row(m, k, sector, b, label_desc, q=Q):
    n = E.n_qubits(m, k)
    spec = E.layers(n, m, k)
    kind = SV.LAYER_KIND[E.LAYER_RULE]
    matvec, steps = SV.layer_matvec(spec, kind, n, q, sector)
    assert steps == 1

    if sector == 'same':
        pi = K.stationary(n, q, 'same', int(bin(b).count('1')) & 1)
    else:
        pi = K.stationary(n, q, 'mixed')
        if pi[b] <= 0:
            raise AssertionError(f'b={b} is not live in the mixed sector')
    assert pi[b] > 0, (m, k, sector, b)

    t0 = time.perf_counter()
    T, Ecurve = SV.exact_l1_curve(matvec, pi, b, TMAX, stop=STOP)
    wall = time.perf_counter() - t0

    reached = float(Ecurve[-1]) < EPS
    T_reach = SV.depth_to_reach(T, Ecurve, EPS) if reached else None
    return dict(family='graphs/clique_path', m=m, k=k, n=n, sector=sector,
                b=int(b), label=label_desc, T_reach_0_001=T_reach,
                eps_final=float(Ecurve[-1]), T_final=int(T[-1]),
                reached_eps=reached, route='dense_2n_deviation', wall_s=wall)


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)
    rows = []
    for m, k in NS:
        n = E.n_qubits(m, k)
        for sector in ('same', 'mixed'):
            row0 = exact_row(m, k, sector, 0, 'all-zero')
            rows.append(row0)
            print(f'clique_path m={m} k={k} n={n:3d} {sector:5s} b=0 '
                  f'T_reach(1e-3)={row0["T_reach_0_001"]} wall='
                  f'{row0["wall_s"]:.3f}s')
            for j in range(m):
                site = j * k
                b = single_zero_label(n, site)
                row = exact_row(m, k, sector, b,
                                f'single-zero clique {j} (site {site})')
                rows.append(row)
                print(f'clique_path m={m} k={k} n={n:3d} {sector:5s} '
                      f'single-zero(clique={j}) '
                      f'T_reach(1e-3)={row["T_reach_0_001"]} '
                      f'wall={row["wall_s"]:.3f}s')

    out = dict(generated_by='families/graphs/clique_path/exact_addstrong.py',
               q=Q, eps=EPS, route='dense_2n_deviation',
               eps_unit='sum_a |w_T(a)| = 2*TVD', rows=rows)
    out_path = os.path.join(RESULTS_DIR, 'exact_addstrong.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'wrote {out_path}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
