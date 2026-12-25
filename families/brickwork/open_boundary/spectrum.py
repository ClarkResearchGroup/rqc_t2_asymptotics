#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The free-fermion product spectrum, and the discriminating test for the exponent.

Two stages, and the second exists because of a specific methodological
objection: *"a rule fitted to two points, predicting those same two points, is
not yet a mechanism."*  The wall-crossing story was originally supported by two
measurements -- the open chain's exponent 2 and the periodic chain's exponent 4 --
and that is not enough to prefer it over a reading that just counts layers.

**`stage_multiset` is the answer to that objection and it is the strong result
here.**  It checks the WHOLE nonzero spectrum of one parity block, not the top
eigenvalue, against

    { prod_{j in S} mu_j^2  :  S subset {1, ..., floor(n/2)} },
    mu_j = (p - r) cos(j pi / n) = 2c cos(j pi / n),

each with multiplicity one.  Every subset `S` is a wall number `|S|`, so the
exponent rule `E = 2 |S|` is being tested at `|S| = 0, 1, 2, ..., floor(n/2)`
simultaneously -- **five or six wall numbers per instance, not two** -- and a
product structure is hard to produce by accident.  A reading that counts layers
per period predicts every eigenvalue is a single `mu_j^2` and no products at
all; the match falsifies it directly rather than by appeal to the other family.

**Both `q = 2` and `q = 3` are run, and that is not decoration.**  At `q = 2`
several different expressions in the gate weights collide numerically --
`p - r = 2q/(q^2+1)` is `4/5` there -- and this project has already published a
wrong exponent off exactly that coincidence.  A structure verified only at
`q = 2` is not verified.

*What this does NOT settle, stated so it is not over-read:* the readings "twice
the wall number" and "layers per period" agree on the LEADING eigenvalue of this
family, so the open chain's `lambda_1` alone does not separate them.  What separates
them is the product structure here, plus `brickwork/periodic_boundary`'s
`lambda_1 = mu^4`.  And the periodic chain's full spectrum is **not** of this
form -- see `stage_multiset`'s note and that family's `working_notes.md`.
"""

import itertools
import json
import os
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                                    # noqa: E402
from shared import budget as cap                                   # noqa: E402
from families.brickwork import curves as C                         # noqa: E402
from families.brickwork.open_boundary import ensemble              # noqa: E402


FAMILY = 'brickwork/open_boundary'
TOL = 1e-11


def block_spectrum(n, q, parity):
    """ The PERIOD operator restricted to one parity block of `|b|`, sorted by
    decreasing modulus.  `A7`: index after you restrict. """
    P = C._read(C.drv.apply_cycle(C._delta(n), ensemble.layers(n), q, 'same',
                                  ensemble.PERIOD), n)
    par = C._parity(n)
    idx = np.where(par == parity)[0]
    return np.sort(np.abs(np.linalg.eigvals(P[np.ix_(idx, idx)])))[::-1]


def distinct(ev, tol=1e-9):
    """ `[(value, multiplicity)]` over the entries above `tol`.

    Multiplicity is carried as a field, never as an index position
    (`PATTERN.md` section 0.6 item 7): three live errors in this project have
    been multiplicity claims in index clothing, and the prediction below claims
    multiplicity ONE for every value, which is a hypothesis and not notation.
    """
    out = []
    for v in ev:
        if v <= tol:
            continue
        if out and abs(out[-1][0] - v) <= tol:
            out[-1][1] += 1
        else:
            out.append([float(v), 1])
    return out


def band(n, q, power=2):
    """ The predicted nonzero multiset: products of `mu_j^power` over subsets.

    **The momentum range is `j = 1..floor(n/2)`, not `1..n-1`.**  That is the
    halved Brillouin zone of a two-site unit cell, and it is the one place this
    differs in shape from `graphs/path`'s free-fermion band, which runs to
    `n-1`.  Getting it wrong gives a multiset of the right cardinality and the
    wrong contents -- the first form tried here had exactly that failure, and it
    is why the check below is a whole-multiset comparison rather than a
    top-few one.
    """
    c = K.gate_coefficient(q)
    mus = [2*c*np.cos(j*np.pi/n) for j in range(1, n//2 + 1)]
    vals = {round(float(np.prod([mus[j - 1]**power for j in S])), 12)
            for r in range(len(mus) + 1)
            for S in itertools.combinations(range(1, len(mus) + 1), r)}
    return sorted((v for v in vals if v > 1e-9), reverse=True)


def stage_multiset(ns=(4, 5, 6, 7, 8, 9, 10, 11, 12), qs=(2, 3), verbose=True):
    """ Whole-nonzero-multiset match, both parity blocks, both `q`. """
    out = []
    for q in qs:
        for n in ns:
            for parity in (0, 1):
                ev = block_spectrum(n, q, parity)
                d = distinct(ev)
                meas = [v for v, _ in d]
                mults = sorted({m for _, m in d})
                pred2 = band(n, q, 2)
                pred1 = band(n, q, 1)

                def worst(p):
                    return (max((abs(a - b) for a, b in zip(meas, p)),
                                default=np.inf)
                            if len(p) == len(meas) else np.inf)
                w2, w1 = worst(pred2), worst(pred1)
                rec = dict(n=n, q=q, parity=parity, block_dim=int(ev.size),
                           nonzero_distinct=len(meas),
                           predicted_distinct=len(pred2),
                           multiplicities=mults,
                           all_multiplicity_one=bool(mults == [1]),
                           maxdiff_E2=float(w2), maxdiff_E1=float(w1),
                           match_E2=bool(w2 < TOL and mults == [1]),
                           match_E1=bool(w1 < TOL))
                out.append(rec)
                if verbose:
                    print(f'  q={q} n={n:2d} parity={parity}: block dim '
                          f'{ev.size:5d}, {len(meas):3d} nonzero distinct '
                          f'(predicted {len(pred2):3d}), multiplicities '
                          f'{mults}, |d| = {w2:.1e} -> '
                          f'{"MATCH" if rec["match_E2"] else "NO MATCH"}   '
                          f'[E=1 reading: '
                          f'{"match" if rec["match_E1"] else "REJECTED"}]')
                assert rec['match_E2'], \
                    'the free-fermion product form failed; this is the claim ' \
                    'theory.tex rests on and it is asserted rather than printed'
    return out


def stage_exponent(ns=(8, 10, 12), qs=(2, 3), verbose=True):
    """ The discriminating table: every competing reading of the layer word,
    against the measured `lambda_1`, at once.

    Each reading is a rule for the exponent `E` in
    `lambda_1(one period) = mu^E` with `mu = (p-r) cos(pi/n)`.  Reported with
    the residual, so a reading is rejected by a number rather than by an
    argument.  Two readings survive on `lambda_1` alone; `stage_multiset` is
    what separates those two.
    """
    out = []
    for q in qs:
        c = K.gate_coefficient(q)
        for n in ns:
            lam = float(block_spectrum(n, q, 0)[1])
            mu = 2*c*np.cos(np.pi/n)
            readings = {
                'twice_the_wall_number': 2,          # 1 wall, 2 gates crossed
                'layers_per_period': 2,              # agrees on lambda_1 only
                'the_wall_number': 1,
                'covering_layers_per_period': 1,
                'gates_per_period': n - 1,
                'gates_per_layer': n//2,
            }
            rec = dict(n=n, q=q, measured_lam1=lam, mu=float(mu),
                       readings={k: dict(E=int(E), predicted=float(mu**E),
                                         absdiff=float(abs(mu**E - lam)),
                                         rejected=bool(abs(mu**E - lam) > TOL))
                                 for k, E in readings.items()})
            out.append(rec)
            if verbose:
                surv = [k for k, v in rec['readings'].items()
                        if not v['rejected']]
                print(f'  q={q} n={n:2d}: lambda_1 = {lam:.9f}, mu = '
                      f'{mu:.9f}; surviving readings {surv}')
                for k, v in sorted(rec['readings'].items()):
                    print(f'      E={v["E"]:2d}  {k:<28} mu^E = '
                          f'{v["predicted"]:.9f}  |d| = {v["absdiff"]:.1e}  '
                          f'{"rejected" if v["rejected"] else "SURVIVES"}')
    return out


def run(verbose=True):
    cap.hard_cap()
    # Cost: one 2^n x 2^n period build plus two eigensolves on 2^(n-1) blocks
    # per (n, q).  Dominated by n=12.  CALIBRATED, not guessed: the whole file
    # measured 35.6 s on this interpreter, so 45 s is the estimate with margin.
    token = cap.predict(f'{FAMILY} spectrum', 45.0, ns=[12])
    t0 = time.time()
    if verbose:
        print('== the discriminating table: which reading of the layer word '
              'survives on lambda_1 ==')
    exps = stage_exponent(verbose=verbose)
    if verbose:
        print('== the whole nonzero multiset: products of mu_j^2 over subsets '
              '(this is the strong test) ==')
    multi = stage_multiset(verbose=verbose)
    budget = cap.check(token)
    surviving = sorted({k for r in exps for k, v in r['readings'].items()
                        if not v['rejected']})
    return dict(family=FAMILY, generated_by=f'families/{FAMILY}/spectrum.py',
                code_version=1, status='[V]', interpreter=sys.executable,
                cost_seconds=round(time.time() - t0, 3), budget=budget,
                tolerance=TOL,
                readings_surviving_lambda1_alone=surviving,
                exponent_table=exps, multiset=multi,
                note='The multiset stage tests the exponent rule at wall '
                     'numbers |S| = 0..floor(n/2) simultaneously and rejects '
                     'the "layers per period" reading, which survives the '
                     'lambda_1 table. The periodic cell is NOT of this form.',
                passed=bool(all(r['match_E2'] for r in multi)))


if __name__ == '__main__':
    res = run()
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference')
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, 'spectrum.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\nSpectrum {"PASSED" if res["passed"] else "FAILED"} in '
          f'{res["cost_seconds"]:.1f}s -> {p}')
    sys.exit(0 if res['passed'] else 1)
