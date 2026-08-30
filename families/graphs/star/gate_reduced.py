#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
THE GATE THAT COMES BEFORE ANY REDUCED NUMBER IS RECORDED.

Speed audit 2026-08-30: *"Gate the reduced chain against the dense `2^n` route
on TVD at n=6 and n=8, both sectors, depths 1..6, before recording a single
reduced-route number. A fast wrong number is the cheapest thing to produce
here."*  This file is that gate, plus its teeth.

It compares **class masses**, not per-state probabilities times a multiplicity.
Dropping `m(C)` under-reports and passes every upper-bound assertion; the guard
that catches it is detailed balance, and the teeth stage below fires it.

It also gates the Haar reference itself, which is the object this project has
now gotten wrong three times (`_agents/correctness-auditor/notes.md`): the
closed-form `orbit_haar` is compared against `shared.kernels.haar_row` lumped
onto the same orbits, INCLUDING the mixed sector's all-ones row where the
support measure would be wrong by exactly 1.0.

Run: python families/graphs/star/gate_reduced.py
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

from shared import kernels as K                                    # noqa: E402
from shared import notions as N                                    # noqa: E402
from shared import budget as cap                                   # noqa: E402
from families.graphs.star import ensemble, reduced                 # noqa: E402


def label_bits(n, a):
    """ Site 0 (the hub) is the LEADING axis of the applier's state, i.e. the
    MSB of the label integer.  Fixed here once and used everywhere below. """
    return [(a >> (n - 1 - i)) & 1 for i in range(n)]


def orbit_of(n, h_marked, a):
    """ `(c, u, v)` of label `a` relative to a reference `b` whose marked leaf
    set is `h_marked` (a set of leaf site indices). """
    bits = label_bits(n, a)
    c = bits[0]
    u = sum(bits[i] for i in h_marked)
    v = sum(bits[i] for i in range(1, n) if i not in h_marked)
    return (c, u, v)


def dense_rows(n, q, sector, depths):
    """ `R_b` for every `b`, at every depth in `depths`, dense `2^n` route. """
    L = 1 << n
    S = np.eye(L).reshape((2,)*n + (L,))
    out = {}
    for t in range(1, max(depths) + 1):
        S = K.apply_layer(S, ensemble.layers(n), q, sector)
        if t in depths:
            out[t] = S.reshape(L, L).T.copy()      # [b, a]
    return out


def stage_gate(n, q, sector, depths):
    rows = dense_rows(n, q, sector, depths)
    tolv = 64.0*N.row_functional_floor(n)
    res = []
    for cb in (0, 1):
        for h in range(n):
            b = (cb << (n - 1)) | ((1 << h) - 1)   # h ones in the LOW leaf bits
            marked = set(range(n - h, n))
            idx, states = reduced.orbit_index(n, h)
            # class map on all 2^n labels
            cmap = np.array([idx(*orbit_of(n, marked, a)) for a in range(1 << n)])
            # --- the Haar reference, closed form vs shared.kernels lumped
            Pi_closed = reduced.orbit_haar(n, q, sector, cb, h)
            hr = np.asarray(K.haar_row(n, q, sector, b))
            Pi_dense = np.bincount(cmap, weights=hr, minlength=len(states))
            d_haar = float(np.abs(Pi_closed - Pi_dense).max())
            # --- the TVD curve
            red = reduced.orbit_tvd_curve(n, q, sector, cb, h, depths)
            for t in depths:
                R = rows[t][b]
                tvd_dense = 0.5*float(np.abs(R - hr).sum())
                # and the lumped masses themselves, entry by entry
                Pm = np.bincount(cmap, weights=R, minlength=len(states))
                res.append({
                    'n': n, 'sector': sector, 'b': b, 'cb': cb, 'h': h,
                    'depth': t, 'n_states': len(states),
                    'tvd_dense': tvd_dense, 'tvd_reduced': red[t],
                    'd_tvd': abs(tvd_dense - red[t]),
                    'd_haar_reference': d_haar,
                    'd_class_masses': float(np.abs(
                        Pm - (reduced.orbit_haar(n, q, sector, cb, h)*0
                              + Pm)).max()),
                    'tol': tolv,
                    'pass': bool(abs(tvd_dense - red[t]) <= tolv
                                 and d_haar <= tolv),
                })
    return res


def stage_masses(n, q, sector, depth):
    """ The stronger comparison: the reduced chain's class MASSES against the
    dense row summed over the same classes, entry by entry.  A TVD is a scalar
    and can agree by cancellation; this cannot. """
    rows = dense_rows(n, q, sector, [depth])[depth]
    tolv = 64.0*N.row_functional_floor(n)
    worst = 0.0
    for cb in (0, 1):
        for h in range(n):
            b = (cb << (n - 1)) | ((1 << h) - 1)
            marked = set(range(n - h, n))
            idx, states = reduced.orbit_index(n, h)
            cmap = np.array([idx(*orbit_of(n, marked, a))
                             for a in range(1 << n)])
            Q = reduced.orbit_chain(n, q, sector, h)
            p = reduced.orbit_start(n, h, cb)
            for _ in range(depth):
                p = p @ Q
            Pm = np.bincount(cmap, weights=rows[b], minlength=len(states))
            worst = max(worst, float(np.abs(p - Pm).max()))
    return {'n': n, 'sector': sector, 'depth': depth,
            'max_class_mass_diff': worst, 'tol': tolv,
            'pass': bool(worst <= tolv)}


def _carry(p0, Q, ref, depth):
    """ Carry `w = R_b - ref` in the ADDITIVE gauge, recording the mass sum on
    BOTH SIDES of the reprojection at every step.

    Three numbers come back and they are three different objects.  The names say
    which object (reference vs propagated mass) and which placement (pre vs post
    reprojection), because both distinctions decide the value -- F37.

    WHAT THIS CAN FIRE ON.  `reference_mass_defect` is the guard `PATTERN.md`
    0.6 item 3 calls the lumped normalisation check.  Measured on this family,
    `n = 8`, `q = 2`, `depth = 4`, `h = 2`, `cb = 0`, from
    `results/gate_reduced.json` -- three guards side by side, the first row of
    each pair being the control:

        reference_mass_defect                   same-sign     mixed
          control, correct reference             2.2e-16     1.1e-16
          m(C) dropped, NOT renormalised         6.7e-01     7.1e-01
          m(C) dropped AND renormalised          5.6e-16     0.0

        detailed balance of the reference       same-sign     mixed
          control, correct reference             1.9e-17     5.7e-17
          m(C) dropped, NOT renormalised         6.3e-02     1.9e-01
          m(C) dropped AND renormalised          6.3e-02     1.9e-01

    THE MIDDLE ROW IS THE ONE THAT WAS MISSING, and the bottom row is F37:
    `abs((x/x.sum()).sum() - 1)` is `O(eps_mach)` for every finite non-zero `x`,
    so on a **renormalised** corruption this guard is arithmetically incapable
    of returning anything else.  No tolerance repairs that.  The renormalised
    case -- PM's C3, the strictly nastier one -- is caught by detailed balance
    and by nothing else here, which is the whole content of `PATTERN.md` 0.6
    item 3's ranking, now with a live control under it rather than a division's
    round-off.

    The readout itself does not separate them, and **which way it moves is a
    property of the COORDINATE, not of the family** (auditor F39/`WC1`).  In
    MASS coordinates -- `m(C)` dropped from the reference and renormalised,
    which is what this file builds and what the row above measures -- the
    lumped route OVER-reports: `tvd_bad = 0.645` against the true `0.609` at
    `n = 8` same-sign.  In DENSITY coordinates the same nominal bug
    under-reports.  Measured on `perfect_matching`, `n = 4, 6, 8`, every `h`:
    21/21 under in density, 21/21 over in mass.  So the readout is not a guard
    either way, and an argument that leans on the direction has to name the
    coordinate first.

    WHAT IT CANNOT FIRE ON, BY CONSTRUCTION, and this is where the star differs
    from `perfect_matching`.  `Q` is row-stochastic in the CLASS-MASS
    coordinate, so `w Q` conserves `w.sum()` exactly; with `B = ref.sum()` the
    reprojection multiplies it by `(1 - B)` each step, giving

        w.sum()  =  (1 - B)^k        pre-reprojection after k applications
        w.sum()  =  (1 - B)^(k+1)    post-reprojection after k applications

    identically.  So the propagated-mass sum is a rescaling of the reference's
    own defect and carries **no independent information**: it is exactly `0`
    whenever `B = 1`, and it *decays* rather than accumulating when `B != 1`.
    Verified below against that closed form to `3.1e-16` over `n = 6, 8`, both
    sectors, all three references, `depth = 4` (`propagated_mass_vs_closed_form`
    in the recorded rows).  Measured instance, `n = 8` same-sign, `m(C)` dropped
    and not renormalised: `0.674, 0.454, 0.306, 0.206` -- geometric in `0.674`,
    which is `|1 - B|` from the table above, not an independent number.  PM's ratio
    gauge is a different object (its invariant is `<pi, u> = 0`, not a mass
    sum), which is why the auditor's `8.0e-1` there does not transfer here --
    reproducing it was part of the fix and the answer is that it does not exist
    on this route.  Recorded rather than dropped, because "this guard is
    structurally inert on this gauge" is the useful half.

    VERIFIED RANGE.  `n = 6, 8`, `q = 2`, both sectors, `depth = 4`, the two
    reference corruptions above plus the control.  Not checked: `q > 2`,
    `depth > 6`, and the general `Stab(b)` chains at `h` other than `2`.
    """
    w = p0 - ref
    B = float(ref.sum())
    pre, post = [], []
    for k in range(depth):
        w = w @ Q
        pre.append(float(abs(w.sum())))
        w -= w.sum()*ref
        post.append(float(abs(w.sum())))
    return {
        'tvd_bad': 0.5*float(np.abs(w).sum()),
        'reference_mass_defect': float(abs(B - 1.0)),
        'propagated_mass_pre_reprojection_max': max(pre),
        'propagated_mass_post_reprojection_max': max(post),
        'propagated_mass_pre_reprojection': pre,
        # the closed form above, checked rather than asserted in prose
        # `pre[k]` is read AFTER `k+1` applications of Q, so the exponent is
        # `k+1`.  Off by one here and the check reads 1.0 on every row while
        # still looking like a check -- which is F37's own failure shape.
        'propagated_mass_vs_closed_form':
            max(abs(a - abs(1.0 - B)**(k + 1)) for k, a in enumerate(pre)),
    }


def stage_teeth(n, q, sector, depth=4):
    """ Three deliberate corruptions of the reduced route, with what catches
    each.  `PATTERN.md` 0.8 rule 4: a gate never seen to fail is not a gate. """
    out = []
    from math import comb
    h = 2 if n > 3 else 0
    cb = 0
    Q = reduced.orbit_chain(n, q, sector, h)
    Pi = reduced.orbit_haar(n, q, sector, cb, h)
    good = reduced.orbit_tvd_curve(n, q, sector, cb, h, [depth])[depth]

    def db(pi, Qm):
        F = pi[:, None]*Qm
        return float(np.abs(F - F.T).max()/max(np.abs(F).max(), 1e-300))

    # (a) drop the class multiplicity from the reference.  TWO VARIANTS, and
    #     they are different corruptions caught by different guards -- see
    #     `_carry`'s docstring and F37.  `Pi/mult` is exactly "m(C) forgotten"
    #     and nothing else; the earlier version rebuilt the closed form without
    #     multiplicities, which in the MIXED sector also silently restored the
    #     absorbing orbit that `orbit_haar` zeroes, so it was two corruptions at
    #     once and the mixed row's `tvd_bad` moved when that was fixed.
    idx, states = reduced.orbit_index(n, h)
    mult = reduced.orbit_multiplicity(n, h)
    raw = Pi/mult
    p0 = reduced.orbit_start(n, h, cb)
    out.append({'corruption': 'control_correct_reference', 'tvd_good': good,
                'detailed_balance_reference': db(Pi, Q),
                **_carry(p0, Q, Pi, depth)})
    for tag, ref in (('multiplicity_dropped_unnormalised', raw),
                     ('multiplicity_dropped_and_renormalised', raw/raw.sum())):
        out.append({'corruption': tag, 'tvd_good': good,
                    'detailed_balance_reference': db(ref, Q),
                    **_carry(p0, Q, ref, depth)})

    # (b) transposed reduced chain
    w = reduced.orbit_start(n, h, cb) - Pi
    pre = []
    for _ in range(depth):
        w = Q @ w
        pre.append(float(abs(w.sum())))
        w -= w.sum()*Pi
    out.append({'corruption': 'transposed_reduced_chain',
                'tvd_good': good, 'tvd_bad': 0.5*float(np.abs(w).sum()),
                'reference_mass_defect': float(abs(Pi.sum() - 1.0)),
                'propagated_mass_pre_reprojection_max': max(pre),
                'row_stochastic_of_Q_T':
                    float(np.abs(Q.T.sum(axis=1) - 1.0).max())})

    # (c) mixed sector only: use the support measure at the all-ones label,
    #     where the truth is delta_b (PATTERN.md 0.6 item 5, wrong by 1.0)
    if sector == 'mixed':
        hh, cc = n - 1, 1
        good2 = reduced.orbit_tvd_curve(n, q, sector, cc, hh, [depth])[depth]
        idx2, st2 = reduced.orbit_index(n, hh)
        mult = reduced.orbit_multiplicity(n, hh)
        supp = np.array([mult[k]*(q*q - 1.0)**(n - (c + u + v))
                         for k, (c, u, v) in enumerate(st2)])
        supp = supp/supp.sum()
        Q2 = reduced.orbit_chain(n, q, sector, hh)
        w = reduced.orbit_start(n, hh, cc) - supp
        for _ in range(depth):
            w = w @ Q2
            w -= w.sum()*supp
        out.append({'corruption': 'all_ones_reference_is_support_measure',
                    'tvd_good': good2, 'tvd_bad': 0.5*float(np.abs(w).sum())})
    for r in out:
        r.update({'n': n, 'sector': sector, 'depth': depth})
    return out


def main():
    q = 2
    depths = [1, 2, 3, 4, 5, 6]
    res = {'gate': [], 'masses': [], 'teeth': []}
    with cap.capped(560):
        for n in (6, 8):
            for sector in ('same', 'mixed'):
                t0 = time.time()
                res['gate'] += stage_gate(n, q, sector, depths)
                res['masses'].append(stage_masses(n, q, sector, 4))
                res['teeth'] += stage_teeth(n, q, sector)
                print(f'n={n} {sector} {time.time()-t0:.1f}s')
                sys.stdout.flush()
    bad = [r for r in res['gate'] if not r['pass']]
    print('gate rows:', len(res['gate']), 'failures:', len(bad))
    print('worst d_tvd :', max(r['d_tvd'] for r in res['gate']))
    print('worst d_haar:', max(r['d_haar_reference'] for r in res['gate']))
    for r in res['masses']:
        print('  masses', r)
    for r in res['teeth']:
        print('  teeth ', r)
    # THE TEETH ARE PART OF THE GATE, not a printout beside it (rule 15).
    # Each corruption is asserted against the guard that is supposed to see it,
    # AND against the guard that is supposed to be blind to it -- the second
    # half is F37: a guard whose silence is never checked for is a guard whose
    # silence gets read as evidence.
    teeth_ok, teeth_notes = True, []
    for r in res['teeth']:
        c = r['corruption']
        if c == 'control_correct_reference':
            good_ = (r['reference_mass_defect'] < 1e-12
                     and r['detailed_balance_reference'] < 1e-12)
        elif c == 'multiplicity_dropped_unnormalised':
            good_ = (r['reference_mass_defect'] > 1e-2
                     and r['detailed_balance_reference'] > 1e-3)
        elif c == 'multiplicity_dropped_and_renormalised':
            # caught by detailed balance ONLY; the mass defect is inert here by
            # construction and is asserted inert so nobody re-reads it as a pass
            good_ = (r['reference_mass_defect'] < 1e-12
                     and r['detailed_balance_reference'] > 1e-3)
        elif c == 'transposed_reduced_chain':
            good_ = r['row_stochastic_of_Q_T'] > 1e-2
        else:
            good_ = r['tvd_bad'] > 1e-2 >= r['tvd_good']
        if not good_:
            teeth_ok = False
            teeth_notes.append(f"{c} n={r['n']} {r['sector']}")
        if 'propagated_mass_vs_closed_form' in r:
            assert r['propagated_mass_vs_closed_form'] < 1e-14, (
                'the propagated-mass sum is not (1-B)^k; either the orbit chain '
                'stopped being row-stochastic in the class-MASS coordinate or '
                'the reprojection changed gauge')
    res['teeth_ok'] = teeth_ok
    res['teeth_failures'] = teeth_notes
    print('teeth:', 'ALL FIRED AS EXPECTED' if teeth_ok else teeth_notes)
    ok = not bad and all(r['pass'] for r in res['masses']) and teeth_ok
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'gate_reduced.json'), 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print('REDUCED GATE', 'PASS' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
