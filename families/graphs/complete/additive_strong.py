#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`additive_strong`'s DEPTH LAW, general `q` -- landing as code the closed form
derived in `working_notes.md` (2026-09-02, "additive_strong's leading
gates/site coefficient, confirmed against exact data to n=4096") so the
number is EMITTED rather than remembered, and sweeping it over `q` for the
first time. This closes this family's last two yellow form cells:
`additive_strong` itself, and `measurable_strong` with it by `prop:meas` at
`k = 2` (`additive.py`'s header docstring names the reduction; not re-derived
here).

THE ROW THIS SOLVES. `README.md` item 6 (`additive.py`'s `stage_mixed`):

    eps_a^mixed(T) = lambda_1(n)^T * b(n) * (T - T_0(n))      [T << Theta(q^n)]

`b(n) -> c_q sqrt(n)` is `[D]` (`mixed_eigenvector.c_additive`, no fitted
constant); `T_0(n)` is `[F]` -- fitted, not derived, and stays that way here.
Solving `eps_a = eps` for `T` and taking logs:

    T ln(1/lambda_1) = ln(1/eps) + ln b(n) + ln(T - T_0(n))
                      ~ ln(1/eps) + [(1/2) ln n + ln c_q] + [ln n + O(1)]

The `ln(T - T_0)` step needs only `T_0 = Theta(n log n)` -- the SAME order as
`T` itself, not its constant: `ln(T-T_0) = ln T + ln(1 - T_0/T)`, and the
second term is a bounded `O(1)` for any `T_0/T -> f in [0,1)`, so it shifts
the additive constant and never the `ln n` coefficient of `ln T`. See
`predict_gates_per_site`'s docstring for the one place this project's own
gate (rule 4, "flatness not closeness") bears on that claim.

With `r(n,q) = n ln(1/lambda_1) -> theta_1(q) = 2(q^2-1)/(q^2+1)` (exact at
every `q`, `README.md` item 4b -- the trap's escape rate equalling the bulk
relaxation rate identically, NOT re-derived here, only used):

    gates/site(n,q,eps)  ->  K(q) ln(n)  +  O1(q, eps)  +  ln(1/eps)/theta_1(q)
    K(q) = 1.5 / theta_1(q) = 0.75 (q^2+1)/(q^2-1)                        [D]

`K(q)` is `q`-INDEPENDENT IN ITS DERIVATION: the `1.5` is `(1/2)` from `ln b`
plus `1` from `ln(T-T_0)`, both powers of `n` and neither a power of `q` --
so the whole `q`-dependence of the leading coefficient sits in `theta_1(q)`,
which this family already has in closed form. `1.25 / 0.9375 / 0.85 /
0.8125` at `q = 2,3,4,5`.

WHY `O1` CARRIES BOTH `q` AND `eps` HERE, WHEN THE `q=2` NOTE DID NOT SAY SO.
`stage_depth_law` below finds that the residual `(C - K) ln n`, `C` the
`ln n`-coefficient implied by the exact curve (defined there), does NOT
converge to one number across the three `eps` on the grid at the `n` this
family reaches -- it is still spread `5-10%` relative at `n = 4096`, every
`q`. The mechanism is the same finite-`T_0/T` effect the `q=2` note already
named ("still creeping"): `T_0/T` is bounded away from both `0` and `1` at
reachable `n`, and its limit as `n -> infinity` is `eps`-independent (the
`ln(1/eps)` term in `T` is subdominant to the `1.5 ln n` term there) but the
RATE of approach to that limit is not, so at finite `n` the `eps`-piece
removal leaves a residual `eps`-dependence in what this file measures as
`O1`. Reported per `eps` rather than averaged over it, honestly.

THE AMPLITUDE USED HERE IS THE ASYMPTOTE, NOT THE NUMERIC `b_tunnelling`
ROUTE. `mixed_eigenvector.b_tunnelling` reads `log Pi` off the trap shell and
underflows float64 at `n ~ 644` (`q=2`) and earlier at larger `q`
(`pi(shell) ~ q^-2n`) -- far short of the `n = 4096` this module reaches. The
task is explicit that only the AMPLITUDE is to be expanded, so `b(n,q) =
c_q sqrt(n)` (`mixed_eigenvector.c_additive`, no fitted constant) stands in
for it throughout, exactly as it does in the derivation that produced the
`1.5` in the first place, and already checked against `b_tunnelling` at
`n <= 256`, every `q` (`README.md` item 6: `b_derived/b_fit = 1 + O(1/n)`).
`lambda_1` alone is EXACT at every `n` here (`spectral.weight_chain_gap`, a
tridiagonal solve) -- that is the "only the amplitude expanded" half of the
task, and it is why `r_exact` below takes no asymptotic shortcut.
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

from shared import budget as cap                                    # noqa: E402
from families.graphs.complete import additive                       # noqa: E402
from families.graphs.complete import phase1 as p1                   # noqa: E402
from families.graphs.complete import spectral                       # noqa: E402
from families.graphs.complete import mixed_eigenvector as mev       # noqa: E402


# --------------------------------------------------------------- the form
def theta_1(q):
    """ `lim_n n(1-lambda_1) = lim_n n ln(1/lambda_1)`, mixed sector -- exact
    at every `q` (`README.md` item 4b). Used, not re-derived. """
    return 2.0*(q*q - 1.0)/(q*q + 1.0)


def gates_per_site_coefficient(q):
    """ `K(q) = 1.5/theta_1(q) = 0.75 (q^2+1)/(q^2-1)` -- the DERIVED
    coefficient of `ln n` in `additive_strong`'s gates/site. No fitted
    constant: both the `1.5` and `theta_1(q)` are established elsewhere in
    this family and only combined here. """
    return 1.5/theta_1(q)


def r_exact(n, q):
    """ `(r, lambda_1) = (n ln(1/lambda_1(n,q)), lambda_1(n,q))`, EXACT
    `lambda_1` (`spectral.weight_chain_gap`, mixed = same-sign-even by
    `README.md` item 3), not the `n -> infinity` limit `theta_1(q)`. This is
    the "lambda_1 exact" half of the task -- `r -> theta_1(q)` is a check
    (`stage_depth_law`'s `r` column), not an input. """
    lam = spectral.weight_chain_gap(n, q, 0)
    return n*np.log(1.0/lam), lam


def predict_gates_per_site(n, q, eps, o1=0.0):
    """ The closed-form gates/site: `K(q) ln(n) + o1 + ln(1/eps)/theta_1(q)`.
    `o1` defaults to `0.0` -- the pure derived asymptote with no measured
    correction; pass the value `stage_depth_law` measures at your `(q, eps)`
    for the calibrated prediction (still not exact: see the module docstring
    on why `O1` itself is `eps`-dependent at reachable `n`).

    Uses the EXACT finite-`n` rate `r_exact` for the `ln(1/eps)` term (cheap,
    and removes one source of finite-`n` error the derivation does not need
    to carry) and the ASYMPTOTIC amplitude coefficient `K(q)` for the `ln n`
    term (already an `n -> infinity` object). """
    r, _ = r_exact(n, q)
    return gates_per_site_coefficient(q)*np.log(n) + o1 + np.log(1.0/eps)/r


def predict_T(n, q, eps, o1=0.0):
    """ `n * predict_gates_per_site(...)` -- `T(n,q,eps)`, the deliverable
    (layer = gate on this family's `edge_averaged` rule, so `s = T`). """
    return n*predict_gates_per_site(n, q, eps, o1)


def implied_C(T_exact, n, q, eps, r=None):
    """ Read the depth law BACKWARDS off one exact `(n,q,eps,T)` point: the
    coefficient of `ln n` the exact curve implies, after removing the
    `ln(1/eps)` piece with the SAME exact `r(n,q)` the forward form uses.
    `-> K(q)` as `n -> infinity`, by the flatness test on `(C-K) ln n`
    (`stage_depth_law`), not by closeness at any one `n`. """
    if r is None:
        r, _ = r_exact(n, q)
    return (T_exact/n - np.log(1.0/eps)/r)/np.log(n)


# --------------------------------------------------------- the verification
EPS_LIST = (1e-1, 1e-2, 1e-3)
N_GRID = (64, 128, 256, 512, 1024, 2048, 4096)
Q_LIST = (2, 3, 4, 5)


def stage_depth_law(ns=N_GRID, qs=Q_LIST, eps_list=EPS_LIST, verbose=True):
    """ The general-`q` version of `working_notes.md`'s `q=2` table: for each
    `q`, run the exact mixed-sector curve (`additive.mixed_curve`) once per
    `n` and read off `T_exact` at every `eps` on the grid from the SAME
    curve (`phase1.depth_to_reach`), so the `eps` sweep costs nothing extra.

    Reports, per `q`:
      * `rows`: `n`, exact `lambda_1`/`r`, and per-`eps` `T_exact`, `C`,
        `residual = (C-K) ln n`;
      * `C_eps_spread`: `(max C - min C)/mean C` across `eps_list` at fixed
        `n` -- the diagnostic that finds `O1` is not yet `eps`-independent
        at reachable `n` (module docstring);
      * `successive_doubling_slopes`: at the PRIMARY `eps` (the middle of
        `eps_list`, matching `working_notes.md`'s `q=2` choice), the slope of
        `C(n) ln(n)` between consecutive doublings -- reads the asymptote off
        the data without assuming it (rule: flatness, not closeness). Should
        converge to `K(q)`.
    """
    prim_eps = eps_list[len(eps_list)//2]
    out = []
    curves = {}   # (q, n) -> (Ts, ea, lam), reused by stage_forward_check so
                  # the exact mixed-sector curve is never computed twice --
                  # the first version of this file did, and paid for it
                  # (119s against the 120s cap, measured, not modelled).
    for q in qs:
        K = gates_per_site_coefficient(q)
        rows = []
        C_primary = []
        for n in ns:
            Ts, ea = additive.mixed_curve(n, q)
            r, lam = r_exact(n, q)
            curves[(q, n)] = (Ts, ea, lam)
            eps_rows = []
            for eps in eps_list:
                T_exact = p1.depth_to_reach(Ts, ea, eps)
                C = implied_C(T_exact, n, q, eps, r=r)
                eps_rows.append(dict(eps=eps, T_exact=T_exact, C=C,
                                     residual=(C - K)*np.log(n)))
                if eps == prim_eps:
                    C_primary.append(C)
            Cs = [e['C'] for e in eps_rows]
            spread = (max(Cs) - min(Cs))/np.mean(Cs)
            rows.append(dict(n=n, lambda_1=lam, r=r, eps_rows=eps_rows,
                             C_eps_spread=spread))
            if verbose:
                s = '  '.join(f'eps={e["eps"]:.0e}:C={e["C"]:.4f}'
                              f'(res{e["residual"]:+.3f})' for e in eps_rows)
                print(f'  q={q} n={n:5d} K={K:.4f} r={r:.5f}  {s}  '
                      f'spread={spread:.2e}')
        slopes = []
        for i in range(len(ns) - 1):
            n0, n1 = ns[i], ns[i + 1]
            c0, c1 = C_primary[i]*np.log(n0), C_primary[i + 1]*np.log(n1)
            slopes.append((c1 - c0)/(np.log(n1) - np.log(n0)))
        final_residual = {e['eps']: e['residual']
                          for e in rows[-1]['eps_rows']}
        rec = dict(q=q, K=K, theta_1=theta_1(q), primary_eps=prim_eps,
                   rows=rows, successive_doubling_slopes=slopes,
                   slope_vs_K_reldiff=float(abs(slopes[-1] - K)/K),
                   measured_o1_at_max_n=final_residual,
                   o1_status='[F] -- fitted/measured, not derived; still '
                             'creeping in n and spread across eps at the '
                             'n this family reaches (module docstring)')
        out.append(rec)
        if verbose:
            print(f'  q={q}: successive-doubling slopes '
                  + ' '.join(f'{s:.4f}' for s in slopes)
                  + f'  vs K={K:.4f} (last slope {rec["slope_vs_K_reldiff"]:.2%}'
                    f' off)')
        assert rec['slope_vs_K_reldiff'] < 0.02, (
            f'q={q}: the successive-doubling slope has not converged to K(q) '
            f'within 2% by n={ns[-1]} -- the leading coefficient is either '
            f'wrong or needs a larger n to see (measured '
            f'{slopes[-1]:.4f} vs K={K:.4f})')
    return out, curves


def stage_forward_check(rows_by_q, curves, ns=N_GRID, eps=None, verbose=True):
    """ End-to-end: use the `O1` measured at the LARGEST `n` for this `q,eps`
    (`stage_depth_law`'s own output -- not re-fitted, not re-derived) and
    check `predict_T` against the exact depth at every smaller `n` on the
    grid. Residual reported in LAYERS (`ln(T_pred/T_exact)/ln(1/lambda_1)`,
    this deliverable's currency, `README.md`'s convention) and as relative
    `T`. Expected to be good at large `n` (where `O1` was measured) and worse
    at small `n` (finite-size, not yet in the regime `O1` was calibrated
    for) -- checking the DIRECTION of the residual is the point, not driving
    it to zero. """
    out = []
    for rec in rows_by_q:
        q = rec['q']
        prim_eps = eps or rec['primary_eps']
        o1 = rec['measured_o1_at_max_n'][prim_eps]
        q_rows = []
        for n in ns:
            Ts, ea, lam = curves[(q, n)]
            T_exact = p1.depth_to_reach(Ts, ea, prim_eps)
            T_pred = predict_T(n, q, prim_eps, o1=o1)
            layers = float(np.log(T_pred/T_exact)/np.log(1.0/lam))
            q_rows.append(dict(n=n, T_exact=T_exact, T_pred=T_pred,
                               rel_diff=float(T_pred/T_exact - 1),
                               layers=layers))
            if verbose:
                print(f'  q={q} n={n:5d} eps={prim_eps:.0e}: T_exact='
                      f'{T_exact:10.1f}  T_pred={T_pred:10.1f}  rel='
                      f'{T_pred/T_exact - 1:+.2%}  ({layers:+.2f}L)')
        out.append(dict(q=q, eps=prim_eps, o1_used=o1, rows=q_rows))
    return out


def main():
    t0 = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, 'reference'), exist_ok=True)
    path = os.path.join(here, 'reference', 'additive_strong.json')
    # PREDICT (rule 16). Cost is dominated by `additive.mixed_curve`, one
    # sparse-matvec chain of ~40n depth steps per (n,q); measured directly
    # rather than modelled, because the rate this family's own additive.py
    # measured (~3e7 state-depths/s) is for a DIFFERENT loop (the full
    # (n+1)-row sweep, not this single-row chain). Timed once here instead.
    t_probe = time.time()
    additive.mixed_curve(256, 2)
    per_unit = (time.time() - t_probe)/(256*40*2)  # ~ seconds / (n * steps)
    predicted = sum(per_unit*n*40*2 for n in N_GRID for _ in Q_LIST)
    print(f'PREDICT: ~{predicted:.0f}s for stage_depth_law over '
          f'{len(Q_LIST)} q values x {len(N_GRID)} n values (probed on '
          f'n=256,q=2: {time.time()-t_probe:.3f}s); stage_forward_check '
          f'reuses those curves and costs no extra matvecs -- the first '
          f'version of this file recomputed them and paid 119s against the '
          f'120s cap. Project cap is 120s; shared.budget.CAP_SECONDS reads '
          f'{cap.CAP_SECONDS:.0f}.')
    res = {}
    deadline = cap.hard_cap()
    try:
        print('\nstage_depth_law -- the general-q closed form against the '
              'exact mixed-sector curve')
        res['depth_law'], curves = stage_depth_law()
        print('\nstage_forward_check -- predict_T calibrated at the largest '
              'n, checked back down the grid (curves reused, no recompute)')
        res['forward_check'] = stage_forward_check(res['depth_law'], curves)
    finally:
        cap.clear_cap()
        with open(path, 'w') as f:
            json.dump(dict(
                family='graphs/complete', notion='additive_strong',
                sector='mixed',
                cross_sector='mixed wins the additive_strong max from '
                             'T=1/1/1/2/8/6 at n=16/24/32/48/64/80 '
                             '(additive.stage_strong_max, q=2, corrected '
                             'F-C1.5/F-C1.9); below that T the same-sign '
                             'sector attains it instead. This file\'s own '
                             'depths (N_GRID) are far past that handover, so '
                             'nothing here reads the wrong sector, but the '
                             'series is a mixed-sector curve, not the '
                             'strong-notion max, at small T.',
                generated_by='families/graphs/complete/additive_strong.py',
                unit='eps_a = 2 max_b TVD_b (diamond-norm distance); NOT '
                     'the TVD (additive.py header)',
                eps_unit='eps_a',
                form='gates/site -> K(q) ln(n) + O1(q,eps) + '
                     'ln(1/eps)/theta_1(q), K(q) = 0.75(q^2+1)/(q^2-1) [D]; '
                     'O1 measured per (q,eps), still creeping in n [F]; '
                     'T_0(n) itself stays [F]',
                verified_range=dict(q=list(Q_LIST), n=list(N_GRID),
                                    eps=list(EPS_LIST), sector='mixed'),
                cost_seconds=round(time.time() - t0, 2),
                **res), f, indent=1)
    print(f'\nwrote {path}  ({time.time() - t0:.1f} s)')


if __name__ == '__main__':
    main()
