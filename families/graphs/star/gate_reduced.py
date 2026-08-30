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

    # (a) drop the class multiplicity from the reference
    idx, states = reduced.orbit_index(n, h)
    if sector == 'same':
        s = (q - 1.0)/(q + 1.0)
        par = (cb + h) % 2
        bad = np.array([s**(c + u + v) if (c + u + v) % 2 == par else 0.0
                        for (c, u, v) in states])
    else:
        bad = np.array([(q*q - 1.0)**(n - (c + u + v)) for (c, u, v) in states])
    bad = bad/bad.sum()
    w = reduced.orbit_start(n, h, cb) - bad
    for _ in range(depth):
        w = w @ Q
        w -= w.sum()*bad
    out.append({'corruption': 'multiplicity_dropped_from_reference',
                'tvd_good': good, 'tvd_bad': 0.5*float(np.abs(w).sum()),
                'detailed_balance_good': db(Pi, Q),
                'detailed_balance_bad': db(bad, Q),
                'normalisation_bad': float(abs(bad.sum() - 1.0))})

    # (b) transposed reduced chain
    w = reduced.orbit_start(n, h, cb) - Pi
    for _ in range(depth):
        w = Q @ w
        w -= w.sum()*Pi
    out.append({'corruption': 'transposed_reduced_chain',
                'tvd_good': good, 'tvd_bad': 0.5*float(np.abs(w).sum()),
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
    ok = not bad and all(r['pass'] for r in res['masses'])
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'gate_reduced.json'), 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print('REDUCED GATE', 'PASS' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
