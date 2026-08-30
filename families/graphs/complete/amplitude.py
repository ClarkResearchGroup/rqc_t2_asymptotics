#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` 2.5 and 2.7 for `graphs/complete`: the amplitude from the dominant
eigenvector, and the check that the **amplitude** argmax and the **curve**
argmax are the same label.

THE TWO CLAIMS ARE DIFFERENT CLAIMS (`PATTERN.md` 2.2) and this file is where
they meet.  `phase1.py` measured the *curve* argmax --- which `b` maximises
`eps_r` at depth `T` --- exhaustively.  The composed formula rests on the
*amplitude* argmax, `argmax_b c_1(b)`, which is depth-independent and is a
statement about one eigenvector.  A verified range for one does not transfer to
the other, so the agreement is measured here rather than assumed.

WHY IT IS CHEAP HERE, AND WHY THAT IS NOT LUCK.  Under `A6` + `A7` the
reversible expansion on classes reads

    P_T[O]/Pi[O] - 1  =  sum_{i>=1} lambda_i^T phi_i(O_b) phi_i(O)
                         / sqrt(Pi[O_b] Pi[O]),

with `phi_i` the orthonormal eigenvectors of the symmetrised chain.  The
dominant mode lies in the **trivial `S_n`-isotypic** (`spectral.py` checks this
at `n = 6..80`), so `u_1` is a function of the Hamming weight alone and the
whole label-space eigenvector is the `n+1`-vector

    v(h) = phi_1(h) / sqrt(Pi[h])          (stochastic gauge)

read off the tridiagonal weight chain.  Hence for a query row `b` with `|b| = h`

    c_1(b) = v(h)^2 ,        A_b = |v(h)| * max_h' |v(h')| ,

and both argmaxes are `argmax_h |v(h)|`.  One `O(n^2)` tridiagonal solve.

THE CONDITIONING RULE THAT APPLIES, STATED BECAUSE IT IS THE ONE THAT BITES.
`PATTERN.md` 0.3: an `L2`-accurate eigenvector does not give an accurate
amplitude, because the extremal label sits in the tail of `pi` carrying an
exponentially small share of the norm.  Here `Pi[0] ~ 2 (3/4)^n`, so
`1/sqrt(Pi[0])` is exponentially large and `v(0)` is exactly such a tail value.
**So the check that matters is not a norm distance; it is the residual against
the Phase 1 curve** --- `A_predicted` against the `A(n)` measured by
`phase1.stage_amplitude` on a plateau of relative spread `6e-7`.  That
comparison is what this file reports, and it is the only thing here that
certifies the amplitude.
"""

import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sla

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import budget as cap                                   # noqa: E402
from families.graphs.complete import chains                        # noqa: E402
from families.graphs.complete import phase1                        # noqa: E402
from families.graphs.complete import spectral                      # noqa: E402


def dominant_mode(n, q=2, parity=0):
    """ `(lambda_1, v)` for the same-sign parity block, `v` in the STOCHASTIC
    gauge on Hamming weights.  `v` is normalised so `sum_h Pi[h] v(h)^2 = 1`,
    which is the normalisation the reversible expansion above assumes. """
    W = chains.orbit_transition(n, 0, q, 'same')
    Pi = chains.reference_masses(n, 0, q, 'same')
    ks, ls = chains.orbit_states(n, 0)
    w = ks + ls
    m = (w & 1) == parity
    M = W[np.ix_(m, m)]
    S = spectral.symmetrised(M)
    vals, vecs = sla.eigh(S)
    order = np.argsort(vals)[::-1]
    lam1 = float(vals[order[1]])
    phi = vecs[:, order[1]]
    P = Pi[m]
    v = phi/np.sqrt(P)
    return lam1, v, P, w[m]


def stage_amplitude(ns, verbose=True):
    out = []
    for n in ns:
        lam1, v, P, ws = dominant_mode(n, 2, 0)
        j = int(np.argmax(np.abs(v)))
        A_pred = float(abs(v[0])*np.abs(v).max())
        c1 = v**2
        rec = dict(n=n, q=2, sector='same', lambda_1=lam1,
                   amplitude_argmax_weight=int(ws[j]),
                   amplitude_argmax_ties=int((np.abs(v)
                                              >= (1 - 1e-9)*np.abs(v).max()
                                              ).sum()),
                   c1_at_all_zeros=float(c1[0]),
                   c1_max=float(c1.max()),
                   A_predicted=A_pred,
                   A_fitted_form=0.75*(n + 2),
                   pi_at_all_zeros=float(P[0]))
        out.append(rec)
        if verbose:
            print(f'  n={n:>4}: argmax_h |v| at weight '
                  f'{rec["amplitude_argmax_weight"]} (ties '
                  f'{rec["amplitude_argmax_ties"]}), c_1(0) = '
                  f'{rec["c1_at_all_zeros"]:.4f}, A_pred = {A_pred:.4f}, '
                  f'3(n+2)/4 = {rec["A_fitted_form"]:.4f}, ratio '
                  f'{A_pred/rec["A_fitted_form"]:.6f}')
        assert rec['amplitude_argmax_weight'] == 0, \
            ('the amplitude argmax is NOT the all-zeros label: the amplitude '
             'claim and the curve claim disagree at this n')
    return out


def stage_residual(ns, verbose=True):
    """ The only certification available: `A_predicted` against the amplitude
    read off the exact Phase 1 curve, stated **in layers of depth**
    (`PATTERN.md` 2.3's currency) and checked for being flat or shrinking in
    `n`.  A residual that grows in `n` is structural, not fittable. """
    out = []
    for n in ns:
        lam1, v, P, ws = dominant_mode(n, 2, 0)
        A_pred = float(abs(v[0])*np.abs(v).max())
        T, er, _ = phase1.row_curve(n, 0, 2, 'same', eps_stop=1e-9)
        win = np.flatnonzero((er < 1e-6) & (er > 1e-9))
        if win.size < 5:
            continue
        A_exact = float((er[win]/lam1**T[win]).mean())
        layers = float(np.log(A_pred/A_exact)/np.log(lam1))
        rec = dict(n=n, q=2, A_predicted=A_pred, A_exact=A_exact,
                   ratio=A_pred/A_exact, residual_layers=layers,
                   fitted_form=0.75*(n + 2),
                   fitted_form_residual_layers=float(
                       np.log(0.75*(n + 2)/A_exact)/np.log(lam1)))
        out.append(rec)
        if verbose:
            print(f'  n={n:>4}: A from the eigenvector {A_pred:.6f}, from the '
                  f'exact curve {A_exact:.6f}, ratio {rec["ratio"]:.9f} '
                  f'-> residual {layers:+.4f} layers; the fitted form '
                  f'3(n+2)/4 is {rec["fitted_form_residual_layers"]:+.4f} '
                  f'layers')
    return out


def lambda_1_semi(n):
    """ The semi-empirical eigenvalue (`PATTERN.md` 2.6), two terms, fitted on
    `n = 32..8192` in `spectral.stage_gap_scaling`:
    `n(1-lambda_1) = 6/5 - (4/5)/n + O(n^-2)`. """
    return 1.0 - 1.2/n + 0.8/n**2


def stage_composed(ns, targets=(1e-3, 1e-8), verbose=True):
    """ 2.6 then 2.9: the fully semi-empirical depth to reach `eps`, against the
    exact curve, **in layers** -- and reported at TWO `eps`.

    The two targets are not redundant.  `1e-3` is the deliverable's band and it
    sits INSIDE the elbow for this family (the handover depth is ~2.2x the depth
    to reach it, at every `n` from 32 to 256), so the single-exponential form is
    a lower bound there by 0.4's sign rule and the residual is dominated by the
    subleading modes, not by either fitted constant.  `1e-8` is above the
    handover, where the residual is what the two fits are actually worth.
    Quoting only the first would blame the fits for the elbow; quoting only the
    second would quote an accuracy nobody can use.
    """
    out = []
    for n in ns:
        lam_exact, v, _, _ = dominant_mode(n, 2, 0)
        lam_semi = lambda_1_semi(n)
        A_semi = 0.75*(n + 2)
        T, er, _ = phase1.row_curve(n, 0, 2, 'same', eps_stop=1e-10)
        rec = dict(n=n, q=2, lambda_1_exact=lam_exact,
                   lambda_1_semi=lam_semi,
                   lambda_relative_error=lam_semi/lam_exact - 1.0,
                   A_semi=A_semi)
        for tgt in targets:
            Texact = phase1.depth_to_reach(T, er, tgt)
            if Texact is None:
                continue
            Tsemi = float(np.log(A_semi/tgt)/np.log(1.0/lam_semi))
            Tmixed = float(np.log(A_semi/tgt)/np.log(1.0/lam_exact))
            rec[f'T_exact_{tgt:g}'] = Texact
            rec[f'T_semi_{tgt:g}'] = Tsemi
            rec[f'residual_layers_{tgt:g}'] = Tsemi - Texact
            rec[f'residual_layers_exact_lambda_{tgt:g}'] = Tmixed - Texact
        out.append(rec)
        if verbose:
            print(f'  n={n:>4}: lam_semi/lam_exact - 1 = '
                  f'{rec["lambda_relative_error"]:+.2e};  residual at 1e-3 '
                  f'{rec.get("residual_layers_0.001", float("nan")):+8.3f} '
                  f'layers (of which the eigenvalue fit contributes '
                  f'{rec.get("residual_layers_0.001", 0) - rec.get("residual_layers_exact_lambda_0.001", 0):+.3f});'
                  f'  at 1e-8 '
                  f'{rec.get("residual_layers_1e-08", float("nan")):+8.3f}')
    return out


def main():
    t0 = time.time()
    ns = [int(x) for x in (sys.argv[1:] or
                           ['8', '12', '16', '24', '32', '48', '64', '96',
                            '128', '192', '256'])]
    print(f'PREDICT: one dense eigh on ~n/2 states per n (largest '
          f'{max(ns)//2}, ~{(max(ns)//2/1000)**3*0.12:.3f} s) plus one exact '
          f'depth curve per n on the same n+1-state chain. Seconds. Cap '
          f'{cap.CAP_SECONDS:.0f} s.')
    with cap.capped():
        print('\n2.5 -- the amplitude argmax, and A from the eigenvector')
        amp = stage_amplitude(ns)
        print('\n2.7 -- residual against the exact Phase 1 curve, in layers')
        res = stage_residual(ns)
        print('\n2.6 + 2.9 -- the fully semi-empirical formula, in layers')
        comp = stage_composed(ns)
    rec = dict(family='graphs/complete', q=2,
               generated_by='families/graphs/complete/amplitude.py',
               cost_seconds=round(time.time() - t0, 2),
               amplitude=amp, residual=res, composed=comp)
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, 'reference', 'amplitude.json')
    with open(path, 'w') as f:
        json.dump(rec, f, indent=1)
    print(f'\nwrote {path}  ({rec["cost_seconds"]} s)')


if __name__ == '__main__':
    main()
