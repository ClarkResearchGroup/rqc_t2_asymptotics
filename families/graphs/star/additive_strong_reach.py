#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`additive_strong` EXACT crossing depths out to large `n` -- the size series, as
opposed to `additive_strong.py`'s asymptotic form.

WHY IT IS A SEPARATE FILE.  `notions_all.py` computes all nine notions with the
max taken over EVERY row in both sectors, and that costs `O(n^3)` per depth, so
it stops at `n = 40`.  Every notion but this one already has a series past
`n = 400` (`phase1_xl.json`) because the same-sign sector's max is cheap.  This
file gets `additive_strong` past `n = 40` by using the label claim -- the
additive argmax in the mixed sector is `b* = (hub 1, leaf weight n-2)` -- and
propagating that ONE row, which is `4(n-1)` states.

THE CLAIM IS CARRIED, NOT ASSUMED SILENTLY.  Every record says which max it is:

  `full`    the max over all `2n` rows.  `n <= 40`, and it is the same number
            `notions_all.json` already records (asserted).
  `subset`  the max over the documented `h` subset `phase1.leaf_weights` uses
            above `n = 60`, which is where the leader has been at every `n`
            measured.  `n <= 128`.
  `bstar`   the `b*` row alone.  Above that.  A LOWER bound on the max, exact
            for the row, and equal to the full max wherever both were computed.

`h_set` and `max_over` are fields on every row, so a `bstar` number can never be
read as a full max.  `PATTERN` 14's exceptions list is the point: the label
claim is verified `q = 2,3,4`, `n = 6..40`, all three `eps`, no exceptions, and
re-checked here against the subset to `n = 128`.

UNITS.  `eps_a = 2 max_b TVD` -- the diamond-norm distance, twice the TVD --
maximised over both sectors, with the mixed sector attaining it.  Depth is in
LAYERS of `edge_averaged`, and this family's layer is exactly one two-site gate,
so layers = circuit size with no gates-per-layer conversion.

Run: python families/graphs/star/additive_strong_reach.py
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

from shared import budget as cap                                   # noqa: E402
from families.graphs.star import phase1                            # noqa: E402
from families.graphs.star import additive_strong as AS             # noqa: E402

EPS_TARGETS = (1e-1, 1e-2, 1e-3)

#: Up to here the max is over every row (matches `notions_all.json`).
N_FULL = 40
#: Up to here it is over `phase1.leaf_weights`'s documented subset.
N_SUBSET = 128


def bstar_curve_depths(n, q):
    """ Crossing depths of `2 TVD` for the `b*` row alone. """
    Q, p, home = AS._row(n, q, 1, n - 2)
    depths = list(range(1, int(20*n) + 1))
    cur = AS._curve(Q, p, home, depths)
    if min(cur.values()) < AS.CURVE_FLOOR:
        raise FloatingPointError(f'n={n} q={q}: curve reached the floor')
    return {eps: AS._cross(cur, eps) for eps in EPS_TARGETS}


def family_depths(n, q, subset):
    """ Crossing depths of the mixed-sector max over `subset` rows, with the
    argmax recorded at each crossing. """
    depths = list(range(1, int(20*n) + 1))
    fam = phase1.family_curve(n, q, 'mixed', depths, subset=subset)
    out = {}
    for eps in EPS_TARGETS:
        prev = None
        for t in depths:
            v = fam[t]['additive_weak']
            if v < eps:
                tp, vp = (t, v) if prev is None else prev
                T = t if prev is None else (
                    tp + (np.log(vp) - np.log(eps))
                    / (np.log(vp) - np.log(v))*(t - tp))
                out[eps] = (float(T), list(fam[t]['argmax_additive']),
                            fam[t]['runner_up_ratio_additive'])
                break
            prev = (t, v)
    return out


def main():
    t0 = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    outdir = os.path.join(here, 'results')
    os.makedirs(outdir, exist_ok=True)
    q = 2
    ref = json.load(open(os.path.join(outdir, 'notions_all.json')))
    rec = {r['n']: r for r in ref['curves'] if r['q'] == q}

    ns_full = [6, 8, 10, 12, 16, 20, 24, 32, 40]
    ns_subset = [48, 64, 80, 96, 112, 128]
    ns_bstar = [144, 160, 192, 224, 256, 288, 320]

    rows = []
    with cap.capped(115):
        for n in ns_full:
            d = family_depths(n, q, subset=None)
            r = {'n': n, 'q': q, 'max_over': 'full', 'h_set': 'all',
                 'seconds': round(time.time() - t0, 2)}
            for eps, (T, am, ru) in d.items():
                r[f'T@{eps:g}'] = T
                r[f'argmax@{eps:g}'] = am
                r[f'runner_up_ratio@{eps:g}'] = ru
                if n in rec:
                    r[f'd_notions_all@{eps:g}'] = abs(
                        T - rec[n][f'additive_strong@{eps:g}'])
            rows.append(r)
        print('[full]   %.1fs' % (time.time() - t0))
        for n in ns_subset:
            d = family_depths(n, q, subset=True)
            r = {'n': n, 'q': q, 'max_over': 'subset',
                 'h_set': str(phase1.leaf_weights(n, subset=True)),
                 'seconds': round(time.time() - t0, 2)}
            for eps, (T, am, ru) in d.items():
                r[f'T@{eps:g}'] = T
                r[f'argmax@{eps:g}'] = am
                r[f'runner_up_ratio@{eps:g}'] = ru
            rows.append(r)
        print('[subset] %.1fs' % (time.time() - t0))
        for n in ns_bstar:
            d = bstar_curve_depths(n, q)
            r = {'n': n, 'q': q, 'max_over': 'bstar', 'h_set': '[n-2]',
                 'seconds': round(time.time() - t0, 2)}
            for eps, T in d.items():
                r[f'T@{eps:g}'] = T
            rows.append(r)
        print('[bstar]  %.1fs' % (time.time() - t0))

    for r in rows:
        if r['max_over'] == 'full':
            for eps in EPS_TARGETS:
                k = f'd_notions_all@{eps:g}'
                assert k not in r or r[k] <= 1e-8, r
        if r['max_over'] in ('full', 'subset'):
            for eps in EPS_TARGETS:
                assert tuple(r[f'argmax@{eps:g}']) == (1, r['n'] - 2), r

    # the shape, read off the series itself rather than off the form:
    # ln T vs ln n has slope 1 for n ln n and 2 for n^2.
    lo = [r for r in rows if r['n'] >= 64]
    ln_n = np.log([r['n'] for r in lo])
    ln_T = np.log([r['T@0.01'] for r in lo])
    slope = float(np.polyfit(ln_n, ln_T, 1)[0])
    # and the n ln n normalisation, which should be flat-ish and falling to 1
    over = [(r['n'], r['T@0.01']/(r['n']*np.log(r['n']))) for r in rows]

    out = {'family': 'graphs/star', 'notion': 'additive_strong',
           'sector': 'mixed', 'route': 'stab_orbit_chain', 'q': q,
           'unit': 'layers of edge_averaged (1 layer = 1 gate, so layers = '
                   'circuit size)',
           'eps_unit': 'diamond-norm distance = 2 max_b TVD, max over sectors',
           'generated_by': 'families/graphs/star/additive_strong_reach.py',
           'code_version': 1, 'status': '[V] exact',
           'label_claim': 'argmax = (hub 1, leaf weight n-2); verified full max '
                          'to n=40 (q=2,3,4, all eps, no exceptions) and on the '
                          'documented h subset to n=128',
           'log_log_slope_n_ge_64': slope,
           'T_over_n_ln_n': [[int(a), float(b)] for a, b in over],
           'rows': rows, 'seconds': time.time() - t0}
    with open(os.path.join(outdir, 'additive_strong_reach.json'), 'w') as f:
        json.dump(out, f, indent=1, sort_keys=True, default=float)

    print('\n n      T(1e-2)     max_over   T/(n ln n)')
    for r in rows:
        n = r['n']
        print(f"{n:4d} {r['T@0.01']:11.2f}   {r['max_over']:7s} "
              f"{r['T@0.01']/(n*np.log(n)):10.4f}")
    print(f'\n log-log slope over n>=64: {slope:.4f} '
          f'(1 = n ln n up to logs, 2 = n^2)')
    print(f'seconds {out["seconds"]:.1f}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
