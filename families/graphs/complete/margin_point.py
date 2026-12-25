#!/usr/bin/env python3
"""
One point of the same-sign dominance-margin ladder (`notes/larger_n_survey.md` item 3).

    python families/graphs/complete/margin_point.py N [Q [OUTDIR]]

Runs `reach.certificate(N, Q, 'same', 0)` and writes
`{OUTDIR}/margin_same_q{Q}_n{N}.json`, OUTDIR defaulting to
`families/graphs/complete/results` (existing files are never overwritten).  The margin is field `exclusion_margin_nats`
= beta_r - max_{h != 0} alpha[h]; `runner_up_h` says which row attains it.

FLOAT64 GUARD.  The weight-`h` chain's home state has stationary mass
`Pi_home`; the runner-up row `h = N` has `Pi_home = Q^(-2N)`.  `row_readouts`
propagates masses in linear floats, so once `Pi_home` reaches the denormal
range (`N >= 511` at `Q = 2`) the row loses digits, and at `N >= 538` its
`w[home]` is exactly 0 and `g` is silently `-inf` -- the runner-up would drop
out of the max and the margin would come out too large.  This script refuses
to run when `Pi_home < 2^-1000` for any row.  The route has no log-domain
propagation.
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

from families.graphs.complete import chains, reach          # noqa: E402

LOG2_FLOOR = -1000.0


def guard(n, q):
    """ Smallest `log2 Pi_home` over rows `h = 0..n` of the same-sign chain.
    The extreme is at `h = n` (and `n-1`); the middle rows are checked too. """
    worst = 0.0
    for h in sorted({0, 1, n//2, n - 1, n}):
        lp = chains.log_reference_masses(n, h, q, 'same')
        worst = min(worst, float(lp[reach.home_index(n, h)])/np.log(2))
    return worst


def main():
    n = int(sys.argv[1])
    q = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    outdir = (sys.argv[3] if len(sys.argv) > 3 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), 'results'))
    path = os.path.join(outdir, f'margin_same_q{q}_n{n}.json')
    if os.path.exists(path):
        sys.exit(f'refusing to overwrite {path}')
    w = guard(n, q)
    if w < LOG2_FLOOR:
        sys.exit(f'float64 guard: log2 Pi_home = {w:.1f} < {LOG2_FLOOR} at '
                 f'n={n}, q={q}; the h=n row would underflow')
    t0 = time.time()
    c = reach.certificate(n, q, 'same', 0)
    c['seconds'] = round(time.time() - t0, 2)
    c['log2_pi_home_min'] = w
    c['generated_by'] = 'families/graphs/complete/margin_point.py'
    os.makedirs(outdir, exist_ok=True)
    with open(path, 'w') as f:
        json.dump(c, f, indent=1)
    print(f"n={n} q={q} same: margin {c['exclusion_margin_nats']:.6f} nats "
          f"(runner-up h={c['runner_up_h']}), closes={c['closes_relative']}, "
          f"{c['seconds']} s -> {path}")


if __name__ == '__main__':
    main()
