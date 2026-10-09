#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ONE (n, q) point of the open-chain matrix-product route, written to its own file.

`tn_phase.py` runs the whole sweep (gate, corruptions, every n) and overwrites
`results/tn.json`; this is the per-point entry for ladders of large n, so that
points are independent, restartable, and never touch the stored sweep.

Two single-label curves at the same n, q, rtol:
  * leader label `a = [1 0 .. 0 1]`  -> `eps_diag`, lower bound on relative_weak;
    residual against the paper's 'entangled_boundaries' form.
  * label 0 (all zeros)              -> anticoncentration; residual against the
    paper's 'collision' form and against the constant-coefficient form
    T = 4.4814 ln(0.30396 n / eps)  (q=2 only).
Then (unless --no-check) both curves again at rtol*10 (LOOSER on purpose: rtol*1e-2 hits the float64
floor and gave 6e-3 layers of noise at n=256), and the largest change
in any reach T_eps is reported as `rtol_check_max_dT_*`.  THAT is the accuracy
statement: `err_bar` is a conservative bound (about 100x pessimistic) and
`amplification` = ||d||/|d(b)| grows ~1.05^n, so past n ~ 500 float64 roundoff
(amplification * 1e-16) is the limit, not rtol.

    python families/brickwork/open_boundary/tn_point.py N [--q 2] [--rtol 1e-13]
        [--out PATH] [--no-check]
Default PATH: results/tn_points/q{q}_n{n}.json next to this file.
"""

import argparse
import json
import math
import os
import sys
import time

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.brickwork import tn                               # noqa: E402
from families.brickwork import tn_curves as TC                 # noqa: E402
from families.brickwork.open_boundary import ensemble          # noqa: E402

#: Imported anticoncentration form at q=2: T = ALPHA ln(GAMMA n / eps).
ALPHA_Q2, GAMMA_Q2 = 4.4814, 0.30396


def _curve(n, b, q, rtol, chi_max):
    trunc = tn.Truncation(chi_max=chi_max, rtol=rtol)
    rows, meta = TC.diagonal_curve(ensemble, n, b, q, trunc=trunc)
    reach = {f'{e:g}': TC.depth_to_reach(rows, e) for e in TC.EPS_TARGETS}
    last = rows[-1]
    return reach, dict(
        bond=meta['truncation']['max_bond'],
        max_discarded=meta['truncation']['max_discarded_weight'],
        depths=meta['depths'], cost_seconds=meta['cost_seconds'],
        eps_at_last_depth=last['eps'], amplification=last['amplification'],
        err_bar=last['err_bar'],
        max_leak_over_signal=max((x['leak_over_signal'] for x in rows
                                  if x['leak_over_signal'] is not None),
                                 default=None),
        rtol=rtol)


def run(n, q=2, rtol=1e-13, chi_max=512, check_factor=10.0, check=True):
    t0 = time.time()
    lead = int(ensemble.dominant_label(n))
    out = dict(n=n, q=q, rtol=rtol, chi_max=chi_max,
               family='brickwork/open_boundary', route='tn_single_label',
               depth_unit='layers', notion_leader='eps_diag@[1 0..0 1]',
               notion_anti='eps_diag@0')
    for tag, b, mode in (('leader', lead, 'entangled_boundaries'),
                         ('anti', 0, 'collision')):
        reach, info = _curve(n, b, q, rtol, chi_max)
        out[f'T_{tag}'] = reach
        out[f'info_{tag}'] = info
        out[f'resid_{tag}_vs_paper_{mode}'] = {
            e: (None if t is None else
                float(t - TC.paper_depth(n, float(e), q, mode)))
            for e, t in reach.items()}
        if tag == 'anti' and q == 2:
            out['resid_anti_vs_constant_form'] = {
                e: (None if t is None else
                    float(t - ALPHA_Q2*math.log(GAMMA_Q2*n/float(e))))
                for e, t in reach.items()}
        if check:
            reach2, info2 = _curve(n, b, q, rtol*check_factor, chi_max)
            out[f'check_{tag}'] = dict(rtol=rtol*check_factor, bond=info2['bond'],
                                       T=reach2,
                                       cost_seconds=info2['cost_seconds'])
            d = [abs(reach[e] - reach2[e]) for e in reach
                 if reach[e] is not None and reach2[e] is not None]
            out[f'rtol_check_max_dT_{tag}'] = max(d) if d else None
    out['wall_seconds'] = round(time.time() - t0, 2)
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('n', type=int)
    ap.add_argument('--q', type=int, default=2)
    ap.add_argument('--rtol', type=float, default=1e-13)
    ap.add_argument('--chi-max', type=int, default=512)
    ap.add_argument('--out')
    ap.add_argument('--no-check', action='store_true')
    a = ap.parse_args()
    res = run(a.n, a.q, a.rtol, a.chi_max, check=not a.no_check)
    p = a.out or os.path.join(os.path.dirname(os.path.abspath(__file__)),
                              'results', 'tn_points', f'q{a.q}_n{a.n}.json')
    os.makedirs(os.path.dirname(os.path.abspath(p)), exist_ok=True)
    tmp = p + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    os.replace(tmp, p)
    print(f'n={a.n} q={a.q} rtol={a.rtol:g}: wall {res["wall_seconds"]} s -> {p}')
    for tag in ('leader', 'anti'):
        i = res[f'info_{tag}']
        print(f'  {tag}: bond {i["bond"]} T(1e-2)={res[f"T_{tag}"]["0.01"]:.4f} '
              f'amp {i["amplification"]:.2e} err_bar {i["err_bar"]:.1e} '
              f'rtol-check dT {res.get(f"rtol_check_max_dT_{tag}")}')
