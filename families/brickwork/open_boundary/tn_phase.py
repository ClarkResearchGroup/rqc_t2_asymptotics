#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The matrix-product route for `brickwork/open_boundary`: the paper's own
experiment, at the paper's own sizes.

**THIS IS THE FIGURE.**  `plots/brickwork_nscaling.png` is one fixed label --
the entangled-boundaries experiment `a = [1 0 ... 0 1]` -- evolved to 50 qubits.
The Archivist established that the code that made it does not exist anywhere,
here or upstream: it came off a tensor-network codebase deleted before that
repo's first commit (`_agents/archivist/brickwork-upstream-2026-08-30.md`
section 2).  This file is that route, rebuilt, in this repo's basis and its
conventions, and it does not stop at 50.

WHAT IS NEW HERE RELATIVE TO `phase1.py`, in one line each:

  * `n` goes to 128 rather than 12, and the cost is LINEAR in `n` rather than
    `4^n` -- the whole all-label route's reach is one point of this sweep.
  * `eps` goes to `1e-8` rather than `1e-5`, because the deviation gauge moves
    the floor off `2^n eps_mach`.  `phase1.py`'s written-down exemption from
    `PATTERN.md` 0.6 item 6 is discharged here rather than carried further.
  * the paper's `f(n, q, eps)` is checked against the data -- the open question
    in `theory_working_notes.tex` asking whether the paper's semi-empirical
    `f` has been checked against this data.

WHAT IS NOT NEW, AND MUST NOT BE READ AS NEW.  This route reports `eps_diag` at
ONE label.  It is `relative_weak` only under the diagonal collapse and the
dominant-label claim, both `[V]` and neither proved.  **Which label is the right
one is not tested here** -- that is `tn_leader.py`, a separate entry point,
because it costs `2^n` curves and because it is a different question.  `A1` is false at even depth here, so the four STRONG
notions are not available from this or any other route at even depth, and this
one does not compute them at all -- it is same-sector only.
"""

import json
import os
import sys

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.brickwork import _tn_driver as driver           # noqa: E402
from families.brickwork.open_boundary import ensemble         # noqa: E402


FAMILY = 'brickwork/open_boundary'

#: Odd `n` is included deliberately -- this cell accepts it and the ring does
#: not, so the odd points are the only place the two cells' `n` grids differ for
#: a reason rather than by accident.  `n = 50` is in the list because it is the
#: paper's figure's endpoint and a sweep that goes past it should still contain
#: it.
DEFAULT_NS = (4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 20, 24, 32, 50, 64, 96,
              128, 192, 256)

#: Measured on this box, `rtol=1e-11`: 0.15 s at n=16, 0.48 at 32, 1.35 at 64,
#: 3.13 at 128 -- **linear in `n`**, because the bond saturates at 37 and the
#: depth grows only like `ln n`. The ring's is not linear; see its own file.
def curve_cost(n):
    return 0.025*n


def run(ns=DEFAULT_NS, verbose=True):
    return driver.run(ensemble, FAMILY, ns, model_mode='entangled_boundaries',
                      verbose=verbose, curve_cost=curve_cost)


if __name__ == '__main__':
    ns = tuple(int(a) for a in sys.argv[1:]) or DEFAULT_NS
    res = run(ns)
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, 'tn.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\ntensor-network route done in {res["cost_seconds"]:.1f}s -> {p}')
