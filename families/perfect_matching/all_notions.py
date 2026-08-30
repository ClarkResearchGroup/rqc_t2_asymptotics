#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
All nine convergence notions for `perfect_matching`, exactly, at small `n`.

    python -m families.perfect_matching.all_notions sweep

BREADTH BEFORE DEPTH, and deliberately UNOPTIMISED.  `phase1.py` and
`phase13.py` drive ONE notion (weak relative error) as far in `n` as this
family will go; this file does the opposite -- every notion, both sectors,
depth-resolved, on the dense `2^n` route with no reduction of any kind.  The
point is to find out which notions are worth optimising before any of them is
optimised.  If a notion dies at `n = 6`, that is recorded as a result rather
than worked around.

WHAT IT COSTS AND WHAT IS FREE.  Every number here comes from the same object:
the depth-`T` label kernel in both sectors.  Once those exist, eight of the
nine notions are `O(4^n)` reductions on them and are free relative to building
them; `spectral_gap_*` is the exception and needs an eigensolve of the ONE-
PERIOD kernel, which is a different object and is priced separately below.  So
the honest cost model is per-KERNEL, not per-notion, and `sweep` reports it
that way -- `cost_kernels`, `cost_notions`, `cost_gap`.

THE LICENCE, and why it is an argument.  The four STRONG notions collapse the
sixteen orientation words onto two sectors, which needs `A1` (transposition
invariance) as well as `A4`.  `A1` is TRUE here because PM's layers are i.i.d.
across depth, so the reversed layer word is equal in distribution to the
forward one; it is measured FALSE at even brickwork depth.  It is therefore
declared per call (`sector_collapse_licensed`), with no default, and the
`False` path is exercised below so the withheld-notions branch is not dead
code -- a licence gate that has only ever run on its `True` branch has not been
shown to withhold anything.

READOUTS DIFFER, and the numbers must not be compared across them without
saying so (`PATTERN.md` section 0.8 rule 1).  `anticoncentration` and
`relative_*` are ratio readouts; `additive_*` and `measurable_*` are `l1`
readouts on the same rows; `spectral_gap_*` has no readout at all and is a
property of the one-period operator.  A depth-to-reach taken on one says
nothing about another.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np

from shared import kernels as K_
from shared import notions as NO

from . import cap
from . import dense, ensemble as E
from . import recursion, rows as RW, spectral as SPEC

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'all_notions.json'
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/all_notions.py'

#: `A1` holds for this family: PM layers are i.i.d. across depth, so the
#: reversed word is equal in distribution to the forward one (`README.md`).
A1_LICENSED = True

DEPTHS = tuple(range(1, 13))
SIZES = (2, 4, 6, 8)


def _dfact(k):
    """ `k!!` for odd `k`; the number of perfect matchings of `K_(k+1)`. """
    out = 1
    for i in range(k, 0, -2):
        out *= i
    return out


def write(blob):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    old.update(blob)
    OUT.write_text(json.dumps(old, indent=1, sort_keys=True,
                              default=float) + '\n')


def stage_sweep(sizes=SIZES, depths=DEPTHS, q=2):
    """ The exact depth-resolved table: nine notions, both sectors, per `n`.

    Cheapest-first and written to disk after every `n`, so a 120 s window
    always yields rows (`CONVENTIONS.md` section 4).  The reach is whatever
    finished, and the first `n` that does not finish is recorded as the reach
    boundary rather than silently absent.
    """
    rows, reach = [], {}
    for n in sizes:
        gs = E.layers(n)
        # Predict BEFORE running (`PATTERN.md` Phase 0), and compare after.
        # The cost model is the one the reach table is built on: one layer is
        # a mixture over (n-1)!! matchings, each n/2 simultaneous edge
        # applications on a 2^n x 2^n array, times depths times sectors.  It
        # is the (n-1)!! that binds, not 2^n, and it is why one size step is
        # 145x rather than 2x -- the exact shape of growth where an off-by-one
        # in `sizes` turns a 30 s job into an hour.
        # `C` is calibrated on the n=8 measurement, not fitted.
        C = 1.7e-9
        pred = C*_dfact(n - 1)*(n//2)*(4.0**n)*len(depths)*len(K_.SECTORS)
        tok = cap.predict(f'all nine notions, n={n}', max(pred, 0.01), ns=n)
        t0 = time.time()
        Ks = {s: dense.kernel_at_depths(n, q, s, gs, depths)
              for s in K_.SECTORS}
        P = {s: dense.layer_matrix(n, q, s, gs) for s in K_.SECTORS}
        t1 = time.time()
        # THE GAP IS HOISTED, and `cost_gap` is now every eigensolve performed
        # for this `n` rather than 1/13 of them (SF2).  `notions_at_depth`
        # recomputes `subdominant_modulus(P[s])` on every call it is given
        # `period_kernels` for, which inside a depth loop is 26 dense
        # nonsymmetric eigensolves per `n` where 2 are needed -- profiled at
        # 3.145 s of 3.476 s (90%) at n=10.  The gap is a property of ONE
        # PERIOD and does not depend on T, which is exactly why
        # `period_kernels` is a separate argument in the first place; passing
        # it per depth is the convenience that costs the run.  Do not re-add
        # it.  The recorded `cost_gap` naming 1/13 of its own cost is the same
        # class of defect as the reach that said n=40 and meant n=72: a cost
        # record naming the wrong resource.
        gaps = {s: NO.subdominant_modulus(P[s]) for s in K_.SECTORS}
        gapv = RW.gap_notions(gaps, A1_LICENSED)
        t2 = time.time()
        per_depth = {}
        for T in depths:
            v = NO.notions_at_depth({s: Ks[s][T] for s in K_.SECTORS}, n, q,
                                    sector_collapse_licensed=A1_LICENSED)
            v.update(gapv)
            per_depth[T] = v
        t3 = time.time()

        # the withheld branch, run once per n so it is not dead code
        wv = NO.notions_at_depth({s: Ks[s][depths[0]] for s in K_.SECTORS},
                                 n, q, sector_collapse_licensed=False)
        wv.update(RW.gap_notions(gaps, False))
        withheld = sorted(set(NO.NOTIONS) - set(wv))

        budget = cap.check(tok)
        cost = dict(cost_kernels=round(t1 - t0, 3),
                    cost_gap=round(t2 - t1, 3),
                    cost_notions=round(t3 - t2, 3))
        reach[n] = dict(cost, n=n, depths=len(depths),
                        withheld_without_A1=withheld, budget=budget)
        for T in depths:
            v = per_depth[T]
            for name in NO.NOTIONS:
                if name not in v:
                    continue
                rows.append(dict(
                    family='perfect_matching', notion=name, sector=(
                        'same' if name.endswith('weak')
                        or name == 'anticoncentration' else 'both'),
                    q=q, n=n, T=T, value=v[name], route='dense_2n',
                    status='[V]', tolerance=v['floor'],
                    cost_seconds=cost['cost_kernels'],
                    generated_by=GENERATED_BY, code_version=CODE_VERSION))
            for k in ('arg_relative_same', 'ties_relative_same',
                      'arg_additive_same', 'ties_additive_same',
                      'arg_relative_mixed', 'ties_relative_mixed',
                      'arg_additive_mixed', 'ties_additive_mixed',
                      'strong_sector_additive', 'strong_sector_relative'):
                if k in v:
                    rows.append(dict(
                        family='perfect_matching', notion=k, sector='both',
                        q=q, n=n, T=T, value=v[k], route='dense_2n',
                        status='[V]', tolerance=None, cost_seconds=None,
                        generated_by=GENERATED_BY, code_version=CODE_VERSION))
        write({'sweep': rows, 'reach': reach})

        print(f'\nn={n}  kernels {cost["cost_kernels"]:6.2f}s | gap '
              f'{cost["cost_gap"]:5.2f}s | nine notions x {len(depths)} '
              f'depths {cost["cost_notions"]:5.2f}s | floor '
              f'{per_depth[depths[0]]["floor"]:.1e}')
        print(f'  lambda_2 (one period): same {gaps["same"]:.9f}  '
              f'mixed {gaps["mixed"]:.9f}')
        print(f'  withheld if A1 were false: {withheld}')
        hdr = ('    T ' + ' '.join(f'{x:>11}' for x in
               ('anticonc', 'rel_weak', 'rel_strong', 'add_weak',
                'add_strong', 'meas_weak', 'meas_strong')))
        print(hdr)
        for T in depths:
            v = per_depth[T]
            print(f'  {T:3d} ' + ' '.join(
                f'{v[k]:11.4e}' for k in
                ('anticoncentration', 'relative_weak', 'relative_strong',
                 'additive_weak', 'additive_strong', 'measurable_weak',
                 'measurable_strong')))
        w = per_depth[depths[-1]]
        print(f'  at T={depths[-1]}: strong sector wins -- additive '
              f'{w.get("strong_sector_additive")}, relative '
              f'{w.get("strong_sector_relative")}; '
              f'arg/ties rel same {w["arg_relative_same"]}/'
              f'{w["ties_relative_same"]}, mixed {w["arg_relative_mixed"]}/'
              f'{w["ties_relative_mixed"]}')
    print(f'\nwrote {len(rows)} rows to {OUT}')


STAGES = {'sweep': stage_sweep}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: all_notions.py <{"|".join(STAGES)}>')
    # The 120s cap, enforced by the machine (`cap.py`).  There is no
    # `timeout` binary on this machine, so the shell wrapper the rule
    # implies does not exist and the cap has to be installed in-process.
    cap.hard_cap()
    STAGES[sys.argv[1]]()
