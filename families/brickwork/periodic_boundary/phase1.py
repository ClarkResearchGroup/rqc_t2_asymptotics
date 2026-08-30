#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 1 for `brickwork/periodic_boundary`: exact data, far enough out.

The machinery is `families/brickwork/curves.py` and
`families/brickwork/_phase1_driver.py`, shared with the open cell, and the
open cell's `phase1.py` docstring carries the reasoning that applies to both --
the parity sawtooth, the `PATTERN.md` gaps it exposes, the exemptions, and why
the closed form is checked rather than used.  **Only the differences are here.**

**EVEN `n` ONLY**, so the sweep is `4, 6, 8, 10, 12` and the `n` grid is half as
dense as the open cell's.  That halves the resolution of 1.2's `dT/d ln n` fit
over the same span, and it is a real cost of the boundary condition, not of the
method.  `ensemble.layers` raises on odd `n` rather than silently returning the
open-boundary layers the way upstream does.

**THE PARITY SAWTOOTH IS SMALLER HERE, AND FOR A STRUCTURAL REASON.**  On the
open chain the two half-layers differ in gate count (`n/2` against `n/2 - 1`),
so the per-layer decay alternates.  On the ring both layers are perfect
matchings with `n/2` gates each and are related by the one-site shift, so the
two half-steps are *conjugate* -- the alternation survives only in how the
initial condition sits relative to each layer.  The measured per-layer local-rate
spread is the number to compare between the two cells.

**THE DOMINANT LABEL IS A DIFFERENT ONE, AND THIS CELL EXISTS TO SHOW THAT.**
The paper's entangled-boundaries experiment `[1 0 ... 0 1]` leads on the open
chain; here it is beaten by the all-symmetric wall class, and the margin GROWS
with `n`.  `curves.curve` carries `eb_over_max` and `zeros_over_max` at every
depth for exactly this comparison, so the contrast is a measured column rather
than an argument.
"""

import json
import os
import sys

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.brickwork import _phase1_driver as driver          # noqa: E402
from families.brickwork.periodic_boundary import ensemble        # noqa: E402


FAMILY = 'brickwork/periodic_boundary'

#: Even `n` only.  `n = 14` is the next rung and is outside the cap on the
#: all-label route (~101 s for eight layers alone); there is no `n = 13`.
DEFAULT_NS = (4, 6, 8, 10, 12)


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
