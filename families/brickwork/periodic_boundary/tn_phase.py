#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The matrix-product route for `brickwork/periodic_boundary`.

**There is no published formula for this cell and no figure of it anywhere.**
The paper writes that the periodic case follows "by a similar strategy" and does
not carry it out, so unlike the open cell there is nothing here to reproduce --
only something to measure.  Stage 2 is therefore SKIPPED rather than run against
the open cell's `f`: that `beta` is derived from the chain's one-wall
eigenspace, and the ring's minimal domain-wall configuration has two walls,
which is the same fact as the `4` against `2` in the two cells'
`predicted_period_lam1`.  Substituting it would be the
same-connectivity-wrong-object error one level up from the layer rule.

THE RING IS THE EXPENSIVE CELL, AND FOR A STRUCTURAL REASON.  An MPS cut of a
ring is TWO cuts of the physical system, so its bond is the chain's squared in
the worst case.  Measured it is far better than that but it still GROWS with `n`
where the chain's saturates: bond 32 at `n = 16`, 209 at `n = 48`, against a
flat 33 for the chain at any `n`.  That is why this sweep stops around `n = 40`
and the open one goes to 128, and it is the same open/periodic asymmetry as the
`2^(n/2)` reduction, the isospectrality of the parity blocks, and the leader
label -- all four are the wrap bond.

**Stage 2b still runs at `q = 3`**, and it is worth having even without a model
to compare against: it checks the cell's own `predicted_period_lam1` --
`[(p-r)cos(pi/n)]^4`, recorded `[V]` at `q = 3` only for `n = 4, 6, 8` -- against
a measured decay rate at sizes several times larger, by a route that shares no
code with the eigensolve that established it.

`n` is EVEN ONLY, refused rather than degenerated: `ensemble.layers` raises at
odd `n` because a periodic brickwork layer pair is a proper 2-edge-colouring of
`C_n`, which exists iff `n` is even.  Upstream silently returns the OPEN layers
there.
"""

import json
import os
import sys

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.brickwork import _tn_driver as driver               # noqa: E402
from families.brickwork.periodic_boundary import ensemble         # noqa: E402


FAMILY = 'brickwork/periodic_boundary'

#: Even only, and stopping short of the open cell's reach on purpose -- see the
#: module docstring.  `n = 40` (17 s) and `n = 48` (~40 s) are both reachable
#: and are left off the default so the whole file stays inside the 120 s cap;
#: pass them on the command line.  The default with `n = 40` in it measured
#: 176 s, which is the cap being exceeded by a single point.
DEFAULT_NS = (4, 6, 8, 10, 12, 14, 16, 20, 24, 32, 40)

#: Measured, `rtol=1e-11`: 0.21 s at n=16, 0.54 at 20, 1.22 at 24, 5.82 at 32,
#: 17.2 at 40 -- **NOT linear in `n`**, because the ring's bond keeps growing
#: (32 at n=16, 239 at n=40) where the chain's saturates. Cost is roughly
#: `chi^3`, so this is the cubic term made visible.
def curve_cost(n):
    return 0.025*n*(1.0 + (n/22.0)**3)


#: The tolerance-convergence check runs HERE and not at the largest `n`.  It is
#: two curves, one of them three decades tighter, and on the ring that is the
#: most expensive single thing in the file: at `n = 40` the whole script came to
#: 190 s, of which the tight run was most of a minute.  `n = 24` still has a
#: bond of 109, i.e. the truncation is thoroughly engaged, which is what the
#: check needs.  The chain has no such problem and checks at its largest `n`.
ACCURACY_N = 24


def run(ns=DEFAULT_NS, verbose=True):
    return driver.run(ensemble, FAMILY, ns, model_mode=None, verbose=verbose,
                      curve_cost=curve_cost, accuracy_n=ACCURACY_N)


if __name__ == '__main__':
    ns = tuple(int(a) for a in sys.argv[1:]) or DEFAULT_NS
    res = run(ns)
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, 'tn.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\ntensor-network route done in {res["cost_seconds"]:.1f}s -> {p}')
