#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The `q` dependence of the star's two closed forms.

Both were first fitted at `q = 2`, where every constant `3` is `(q+1)/(q-1)`
and `q^2-1` at once.  That ambiguity is not resolvable at one `q`, and it is
the reason this file exists rather than a note saying "presumably".

Two measurements, and the second depends on an assumption the first does not:

  1. `n(1 - lambda_1)` from the `2n`-state lumped chain -- no label, no depth
     curve, no assumption beyond the lumping (which `reduced.assert_lumped`
     re-checks at each `q` here).  Richardson-extrapolated in `1/n`.
  2. `gap/n` from two depth curves, `h = 0` and `h = n-1`.  **The leader label
     `(0, n-1)` is ASSUMED at `q != 2`** -- it was measured only at `q = 2` --
     so the second result is conditional and every record says so.

Run: python families/graphs/star/qdep.py
"""

import json
import os
import sys

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import budget as cap                                   # noqa: E402
from families.graphs.star import reduced, phase1                   # noqa: E402


def lam_top(n, q, parity=0, k=3):
    Q = reduced.lumped_chain(n, q, 'same')
    idx = np.flatnonzero(reduced.parity_mask(n) == parity)
    ev = np.sort(np.linalg.eigvals(Q[np.ix_(idx, idx)]).real)[::-1]
    assert abs(ev[0] - 1.0) < 1e-10, f'q={q} n={n}: no unit mode, got {ev[0]}'
    return ev[:k]


def richardson(n1, v1, n2, v2):
    """ Kill an `O(1/n)` term: `f = f_inf + c/n`. """
    return (n2*v2 - n1*v1)/(n2 - n1)


def cross(curve, i, eps, depths):
    for t in depths:
        if curve[t][i] <= eps:
            a, b = np.log(curve[t - 1][i]), np.log(curve[t][i])
            return t - 1 + float((np.log(eps) - a)/(b - a))
    return None


def main():
    out = {'gap_constant': [], 'depth_gap': []}
    with cap.capped(560):
        for q in (2, 3, 4, 5):
            reduced.assert_lumped(7, q, 'same')
            vals = {}
            for n in (16, 64, 256, 1024):
                l0, l1, l2 = lam_top(n, q)
                vals[n] = (l1, l2)
            rec = {'q': q,
                   'n_times_gap': {n: n*(1 - v[0]) for n, v in vals.items()},
                   'ladder_ratio': {n: (v[0] - v[1])/(1 - v[0])
                                    for n, v in vals.items()},
                   'richardson': richardson(256, 256*(1 - vals[256][0]),
                                            1024, 1024*(1 - vals[1024][0])),
                   'closed_form_1_minus_q^-2': 1.0 - q**-2.0}
            rec['rel_err'] = abs(rec['richardson']
                                 - rec['closed_form_1_minus_q^-2'])/rec[
                                     'closed_form_1_minus_q^-2']
            out['gap_constant'].append(rec)
            print(f"q={q} n(1-lam1) -> {rec['richardson']:.6f} vs "
                  f"{rec['closed_form_1_minus_q^-2']:.6f} "
                  f"(rel {rec['rel_err']:.1e})", flush=True)

        for q in (2, 3, 4):
            g = {}
            for n in (128, 256):
                Tmax = int(20*n) + 80
                d = list(range(1, Tmax + 1))
                anti = phase1.row_curve(n, q, 'same', 0, 0, d)
                lead = phase1.row_curve(n, q, 'same', 0, n - 1, d)
                g[n] = (cross(lead, 0, 1e-2, d) - cross(anti, 1, 1e-2, d))/n
            r = richardson(128, g[128], 256, g[256])
            cf = 2.0*np.log((q + 1.0)/(q - 1.0))
            out['depth_gap'].append({
                'q': q, 'gap_over_n': g, 'richardson': r,
                'closed_form_2ln((q+1)/(q-1))': cf,
                'rel_err': abs(r - cf)/cf,
                'leader_label_assumed': q != 2,
                'note': 'leader (0, n-1) MEASURED at q=2 only; ASSUMED here'
                        if q != 2 else 'leader measured'})
            print(f"q={q} gap/n -> {r:.6f} vs {cf:.6f} "
                  f"(rel {abs(r-cf)/cf:.1e})"
                  f"{'  [leader assumed]' if q != 2 else ''}", flush=True)

    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'qdep.json'), 'w') as f:
        json.dump(out, f, indent=1, sort_keys=True, default=str)
    return 0


if __name__ == '__main__':
    sys.exit(main())
