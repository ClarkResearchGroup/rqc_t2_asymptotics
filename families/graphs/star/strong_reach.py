#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`relative_strong` and `additive_strong` (= `measurable_strong`) crossing depths
for ONE `n`, mixed sector, one output file per point.  Built for the capped
overnight runner; nothing here is new method -- it calls `phase1.family_curve` /
`phase1.row_curve` (the routes `notions_all.py` and `additive_strong_reach.py`
use) with a longer depth budget and a per-point CLI.

WHY `notions_all.py` STOPPED AT n=40: time, under the old 120 s project cap.
Its max is over all `2n` rows x both sectors, `~n^5` for the relative notion
(depth ~ 1.85 n^2, `2(h+1)(n-h)` states per row); 12 s at n=40.  Not memory,
not float64 (that wall is n~500), and not a non-reducible query max: the orbit
chain already reduces the max over `4^n` label pairs exactly.

MODES -- the record says which max was taken (`max_over`, `h_set`):
  full    every row `(cb, h)`, `h = 0..n-1`: the exact mixed-sector max.
  subset  `phase1.leaf_weights(n, True)` = {0,1,2,n//2,n-3,n-2,n-1} x cb.  A lower
          bound on the max; exact if the argmax is in the subset (recorded).
  bstar   the single row `(1, n-2)`.  A lower bound on the max; it IS the argmax
          at every `n <= 40` (both notions, all three eps, `notions_all.json`).
SECTOR: mixed only.  The strong notions are max(same, mixed); the same sector's
crossing is 6-15x shallower at every `n <= 40`, so mixed attains the max there.

Compare against the prediction with `rel_ratio@eps` (= exact/derived leading
form `n[2n ln q - ln(q^2-1) + ln(1/eps)]/(1-q^-2)`) and `add_form_over_exact@eps`
(`additive_strong.T_form` with the b* row's measured lambda_1, as in its
stage G).

Run: python families/graphs/star/strong_reach.py N {full,subset,bstar} [q]
Output: families/graphs/star/results/strong_reach/n{N}_{mode}_q{q}.json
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

from families.graphs.star import phase1                            # noqa: E402
from families.graphs.star import additive_strong as AS             # noqa: E402

EPS = (1e-1, 1e-2, 1e-3)


def rel_pred(n, q, eps):
    return n*(2*n*np.log(q) - np.log(q*q - 1.0) + np.log(1.0/eps))/(1 - q**-2.0)


def main(n, mode, q):
    t0 = time.time()
    # measured/derived relative depth is 0.85-0.92 of 1.848 n^2 up to n=40, so
    # 2 n^2 + 30 n + 200 clears the eps=1e-3 crossing with margin.
    Tmax = int(2.0*n*n + 30*n + 200)
    depths = range(1, Tmax + 1)             # range: O(1) membership in row_curve
    rec = {'n': n, 'q': q, 'mode': mode, 'sector': 'mixed', 'Tmax': Tmax,
           'generated_by': 'families/graphs/star/strong_reach.py',
           'route': 'stab_orbit_chain'}
    if mode == 'bstar':
        rows = {(1, n - 2): phase1.row_curve(n, q, 'mixed', 1, n - 2, depths)}
        rec.update(max_over='bstar', h_set='[n-2]')
        pair = {t: rows[(1, n - 2)][t][0] for t in depths}
        add = {t: 2.0*rows[(1, n - 2)][t][2] for t in depths}
        info = {}
    elif mode in ('full', 'subset'):
        subset = True if mode == 'subset' else None
        fam = phase1.family_curve(n, q, 'mixed', depths, subset=subset)
        rec.update(max_over=mode, h_set='all' if subset is None
                   else str(phase1.leaf_weights(n, True)))
        pair = {t: fam[t]['relative_weak'] for t in depths}
        add = {t: fam[t]['additive_weak'] for t in depths}
        info = fam
    else:
        raise SystemExit(f'unknown mode {mode}')

    Q, p, home = AS._row(n, q, 1, n - 2)
    lam1 = float(AS._top_spectrum(Q, p, k=3)[1])
    rec['lam1_bstar'] = lam1
    for e in EPS:
        Tr = phase1.depth_to_reach({t: {'v': pair[t]} for t in depths}, 'v', e)
        Ta = phase1.depth_to_reach({t: {'v': add[t]} for t in depths}, 'v', e)
        rec[f'relative_strong@{e:g}'] = Tr
        rec[f'additive_strong@{e:g}'] = Ta
        if Tr is not None:
            rec[f'rel_pred@{e:g}'] = float(rel_pred(n, q, e))
            rec[f'rel_ratio@{e:g}'] = Tr/rec[f'rel_pred@{e:g}']
        if Ta is not None:
            f = AS.T_form(n, q, e, lam1=lam1)
            rec[f'add_form@{e:g}'] = f
            rec[f'add_form_over_exact@{e:g}'] = f/Ta
        if info:                              # argmax + runner-up at crossing
            for key, T, tag in (('pair', Tr, 'relative'),
                                ('additive', Ta, 'additive')):
                if T is None:
                    continue
                tk = int(round(T))
                rec[f'argmax_{tag}@{e:g}'] = info[tk][f'argmax_{key}']
                rec[f'runner_up_ratio_{tag}@{e:g}'] = \
                    info[tk][f'runner_up_ratio_{key}']
    rec['seconds'] = round(time.time() - t0, 2)

    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          'results', 'strong_reach')
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, f'n{n}_{mode}_q{q}.json')
    with open(path, 'w') as f:
        json.dump(rec, f, indent=1, sort_keys=True, default=float)
    print(json.dumps({k: v for k, v in rec.items()
                      if k.startswith(('n', 'mode', 'relative', 'additive',
                                       'rel_ratio', 'add_form_over', 'seconds',
                                       'argmax', 'runner'))}, default=float))
    print('->', path)
    missing = [k for k in (f'relative_strong@{e:g}' for e in EPS)
               if rec[k] is None]
    return 1 if missing else 0


if __name__ == '__main__':
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    sys.exit(main(int(sys.argv[1]), sys.argv[2],
                  int(sys.argv[3]) if len(sys.argv) > 3 else 2))
