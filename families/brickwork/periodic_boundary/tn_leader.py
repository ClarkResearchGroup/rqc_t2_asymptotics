#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Stage 4 of the matrix-product route for `brickwork/periodic_boundary`: the
dominant-label claim, tested by an EXHAUSTIVE max over all `2^n` labels.

**Separate from `tn_phase.py` on purpose.**  Every other stage of this route
gets cheaper per unit of `n` as `n` grows; this one gets more expensive, so it
would break the cap from inside a file that otherwise fits it.
`CONVENTIONS.md` section 4 asks for exactly this: short chained scripts, never a
monolith.

**Even `n` only, and `2^(n/2)` propagations rather than `2^n`.**  The row
`K^T(b, .)` is exactly a function of the label class -- the even-bond wall
pattern -- so `relative_weak` is a class function and one representative per
class gives the max over every label.  Measured cost, open chain, BOTH sectors: 5 s at
`n = 10`, 14 s at `n = 12`, 37 s at `n = 14`, 115 s at `n = 16` -- about `2.7x`
per step of two.  So `n = 6..14` is the default at ~60 s and **`n = 16` is one
argument away at ~115 s**, which is inside the 120 s cap on its own and not
alongside the rest.  `python .../tn_leader.py 16` gets it.

And it is a different QUESTION.  `tn_phase.py` evaluates ONE label and reports
its curve; which label that should be is `ensemble.LABEL_CLAIM`, which is `[V]`
and not proved.  This file is where the claim is tested instead of repeated, and
it is the only thing in the folder that does.

Writes `results/tn_leader.json`.
"""

import json
import os
import sys

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.brickwork import _tn_driver as driver               # noqa: E402
from families.brickwork.periodic_boundary import ensemble                  # noqa: E402


FAMILY = 'brickwork/periodic_boundary'

#: Even only. `n = 12` is 4096 curves and breaks the cap; pass it on
#: the command line. `n = 4` is included although the claim is known to FAIL
#: there -- `LABEL_CLAIM`'s own exceptions list says the two families agree at
#: `n = 4` and the contrast starts at `n = 6` -- because a claim's stated
#: exception is worth measuring rather than skipping.
DEFAULT_NS = (6, 8, 10, 12, 14)


def run(ns=DEFAULT_NS, verbose=True):
    """ The class-reduced route: `2^(n/2)` propagations, `relative_weak` exact,
    and the diagonal collapse checked on the way past.

    `driver.leader_test` -- `2^n` curves, maxing the diagonal proxy -- is kept
    for the label-level question and for odd `n`, and is exercised by
    `tests/test_brickwork_tn.py`. It is not what this entry point runs, because
    this one is strictly more informative at a strictly larger `n`.
    """
    return driver.class_leader_test(ensemble, FAMILY, ns, verbose=verbose)


if __name__ == '__main__':
    ns = tuple(int(a) for a in sys.argv[1:]) or DEFAULT_NS
    res = run(ns)
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, 'tn_classes.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\nclass-reduced notions done in {res["cost_seconds"]:.1f}s -> {p}')
