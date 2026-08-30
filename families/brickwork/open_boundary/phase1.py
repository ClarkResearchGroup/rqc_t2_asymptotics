#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 1 for `brickwork/open_boundary`: exact data, far enough out.

No approximation is introduced anywhere in this file.  Three stages, in the
order 1.1 / 1.2 / 2.4-diagnostic, because for this family the spectral stage
turns out to decide whether 1.2's straight line means anything.

**THE PARITY SAWTOOTH, WHICH IS A `PATTERN.md` GAP AND IS THE FIRST THING TO
KNOW.**  Every depth-curve tool in the playbook is written for a curve whose
local rate `rho(T) = eps(T+1)/eps(T)` settles to a constant.  Here it does not,
and not because anything is wrong: the two half-layers are different operators,
so the exact curve is a **two-phase geometric** whose per-layer ratio alternates
between two values with product `lambda_1^{period}`.  Measured at `n = 4, q = 2`,
same-sign: the ratios alternate `0.864, 0.370, 0.864, 0.370, ...` while the
per-period ratio is a clean `0.320` at every depth.

Two consequences, and they reach reported numbers:

  * **`PATTERN.md` §2.4's local-rate diagnostic is unusable as written on this
    family.**  It says an isolated dominant mode gives a constant `rho` and an
    unresolved cluster gives a rate elevated above `lambda_1` and descending
    like `1/T`.  Applied per LAYER here it gives a period-2 oscillation with a
    perfectly isolated mode, which is neither branch, and the elevated-then-
    descending reading is the available misdiagnosis.  **The fix is one word:
    take the local rate per PERIOD, `rho(T) = eps(T+2)/eps(T)`.**  That is
    constant, and this file measures how constant.
  * **Depth-to-reach must be interpolated with the sawtooth in view.**  A
    linear interpolation in `ln eps` across a parity boundary is biased by
    half the sawtooth amplitude.  Both are recorded: the straight
    interpolation, and the same quantity from the even-depth subsequence
    alone, so the size of the bias is visible rather than assumed small.

`s` VERSUS `T` (§0.7).  One layer here is `floor(n/2)` gates (even) or
`floor((n-1)/2)` (odd), averaging `(n-1)/2` over a period.  **Every depth in
this file is in LAYERS.**  Multiply by `(n-1)/2` for the paper's circuit-size
variable `s`.

THE CLOSED FORM ARRIVED IN PHASE 1, WHICH IS EARLY, AND IT IS CHECKED RATHER
THAN USED.  `ensemble.predicted_period_lam1` gives `lambda_1` of one period in
closed form; this file's spectral stage compares it against the dense in-class
eigensolve at every `n` and reports the difference.  Nothing downstream
substitutes it -- `PATTERN.md` section 2.6's "do the slope before the amplitude"
is satisfied by having the slope, not by using it.

EXEMPTION, written down rather than skipped (§0.8 rule 5).  *§0.6 item 6 says to
carry the deviation and reproject every step.  The ratio gauge it recommends
needs `A6`, which FAILS here at even depth -- so the conditional half of that
item is unavailable to this family at half its depths, and the additive gauge is
what remains.*  This file uses neither: it reads `eps_r` down to `1e-5`, which
is seven orders of magnitude above the measured roundoff floor, and it MEASURES
the floor rather than assuming it (`stage_floor`).  A deviation-gauge route is
what Phase 2 will need for the deep tail, and it must be the ADDITIVE gauge
here, not the ratio one.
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
#: (~2 min) and is deliberately left off the default: `PATTERN.md` section 4
#: wants cheapest-first with checkpoints, and the marginal `n` buys one point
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
