#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact depth curves and spectra for `brickwork/open_boundary`, far enough out.

No approximation is introduced anywhere in this file.  Three stages: depth
curves, slopes, and the local-rate diagnostic.

THE PARITY SAWTOOTH.  A depth curve usually has a local rate
`rho(T) = eps(T+1)/eps(T)` that settles to a constant.  Here it does not: the
two half-layers are different operators, so the exact curve is a **two-phase
geometric** whose per-layer ratio alternates between two values with product
`lambda_1^{period}`.  Measured at `n = 4, q = 2`, same-sign: the ratios
alternate `0.864, 0.370, 0.864, 0.370, ...` while the per-period ratio is a
clean `0.320` at every depth.

Two consequences, and they reach reported numbers:

  * **Take the local rate per PERIOD, `rho(T) = eps(T+2)/eps(T)`.**  Per layer
    it oscillates with period 2 even though the dominant mode is isolated, and
    is easy to misread as an unresolved cluster.  Per period it is constant, and
    this file measures how constant.
  * **Depth-to-reach must be interpolated with the sawtooth in view.**  A
    linear interpolation in `ln eps` across a parity boundary is biased by
    half the sawtooth amplitude.  Both are recorded: the straight
    interpolation, and the same quantity from the even-depth subsequence
    alone, so the size of the bias is visible rather than assumed small.

One layer here is `floor(n/2)` gates (even) or `floor((n-1)/2)` (odd),
averaging `(n-1)/2` over a period.  **Every depth in this file is in LAYERS.**
Multiply by `(n-1)/2` for the paper's circuit-size variable `s`.

`ensemble.predicted_period_lam1` gives `lambda_1` of one period in closed form;
the spectral stage compares it against the dense in-class eigensolve at every
`n` and reports the difference.  Nothing downstream substitutes it.

LIMITS.  The ratio gauge needs `A6`, which FAILS here at even depth.  This file
reads `eps_r` only down to `1e-5`, seven orders of magnitude above the measured
roundoff floor (`stage_floor`), so it neither carries the deviation nor
reprojects.  The deep tail needs a route in the ADDITIVE deviation gauge
(see `tn.py`).
"""

import json
import os
import sys

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.brickwork import _phase1_driver as driver          # noqa: E402
from families.brickwork.open_boundary import ensemble            # noqa: E402


FAMILY = 'brickwork/open_boundary'

#: `n = 12` is where TIME binds on the all-label route -- 32 s for the 51 layers
#: needed to reach `1e-5`, against 6 s at `n = 11`.  `n = 13` is reachable
#: (~2 min) and is deliberately left off the default: stages run
#: cheapest-first with checkpoints, and the marginal `n` buys one point
#: on a curve that already has nine.  Pass it on the command line to get it.
DEFAULT_NS = (4, 5, 6, 7, 8, 9, 10, 11, 12)


def run(ns=DEFAULT_NS, verbose=True):
    return driver.run(ensemble, FAMILY, ns, verbose=verbose, floor_n=6)


if __name__ == '__main__':
    ns = tuple(int(a) for a in sys.argv[1:]) or DEFAULT_NS
    res = run(ns)
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference')
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, 'phase1.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\nPhase 1 done in {res["cost_seconds"]:.1f}s -> {p}')
