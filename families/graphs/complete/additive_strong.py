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
constant). That line is the small-`g` tail of the whole curve,
`theory/gap_lower_bound.tex` `prop:glwalker` (`[formal]`, all `q`, no fitted
constant), read at the weight-one label:

    eps_a(T) = W(g_0 lambda_1^T),    g_0 = sqrt((q^2-1)/n) S
    W(g) -> sqrt(2/pi) g [ln(1/g) + C],    C = 1 - (3/2)gamma + (1/2)ln 2

`S ~ (1-q^-2) n^2` is the sweep functional (`prop:glknpair`, `[formal]` in the
remainder at `q=2`, `[V]` at `q=3,4,5,7`). So `b = sqrt(2/pi) r g_0`, the same
`c_q`; `T_0 = (ln g_0 - C)/r` with `r = ln(1/lambda_1)`, `[formal]`, no longer
`[F]`; and the depth is `T = ln(g_0/g_eps)/r` with `W(g_eps) = eps`.

With `r(n,q) = n ln(1/lambda_1) -> theta_1(q) = 2(q^2-1)/(q^2+1)` (exact at
every `q`, `README.md` item 4b -- the trap's escape rate equalling the bulk
relaxation rate identically, NOT re-derived here, only used):

    gates/site(n,q,eps)  ->  K(q) ln(n)  +  O1(q, eps)  +  ln(1/eps)/theta_1(q)
    K(q) = 1.5 / theta_1(q) = 0.75 (q^2+1)/(q^2-1)                   [formal]
    O1(q,eps) = [ln((q^2-1)^(3/2)/q^2) + ln(eps/g_eps)] / theta_1(q)  [formal]

`K(q)` is `q`-INDEPENDENT IN ITS DERIVATION: the `1.5` is the power of `n` in
`g_0`, `(1/2)` from `b` and `1` from `T - T_0`, and neither is a power of `q` --
so the whole `q`-dependence of the leading coefficient sits in `theta_1(q)`,
which this family already has in closed form. `1.25 / 0.9375 / 0.85 /
0.8125` at `q = 2,3,4,5`. Its tag is `[formal]` because `prop:glwalker` is the
only derivation left; the value is `[V]` to `0.3%-0.5%` at `n = 4096`.

`T_0/T -> 1`, NOT `f < 1`. `T - T_0 = Theta(n)` at fixed `eps` while `T =
Theta(n ln n)`, so `1 - T_0/T = Theta(1/ln n)` -- slow: `T_0/T` is only
`0.42-0.74` at `n = 4096`, which is how a bounded `f` got assumed here. So
`ln(T - T_0) = ln n + O(1)` and the depth has NO `ln ln n` term. `f < 1` would
have given `ln(T - T_0) = ln T + O(1)`, hence `ln ln(n)/theta_1(q)` in gates/site;
`stage_walker` measures that coefficient directly (`lnln_slope`).

`O1` DEPENDS ON `eps` IN THE LIMIT, through `ln(eps/g_eps)` -- the `ln ln(1/eps)`
of the `L1` tail. That is why `(C - K) ln n` in `stage_depth_law` spreads across
`eps`: it is not a finite-`n` effect, and it does not close as `n` grows.

THE `L1` FUNCTIONAL, WHERE THIS FILE GOES PAST `prop:glwalker`. Given `W ~
Exp(1)` the weight is a unit Gaussian shifted by `-g/W`. `prop:glwalker` reads
the `L1` distance at `x = 0`, `W(g) = 2 E_W[Phi(g/W) - 1/2]`. The distance is
the max over `x`, at `x_c -> -sqrt(pi/2)/ln(1/g)`:

    W_max(g) = 2 max_x E_W[Phi(x + g/W) - Phi(x)]
             = W(g) [1 + (pi/4)/ln^2(1/g) + ...]                     [formal]

`C` and `T_0`'s limit do not move, because the factor tends to `1`, but it
decays only as a power of `ln(1/eps)`, so it stays in `O1`: at `eps = 1e-2`,
`1.62 / 1.63 / 1.69 / 1.75` from `W` and `1.643 / 1.645 / 1.700 / 1.765` from
`W_max`, against exact `1.638 / 1.641 / 1.695 / 1.760` at `n = 4096`. `W` runs
off by a fixed amount per site at large `n`; `W_max` is approached from below.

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
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ndtr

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
    """ `K(q) = 1.5/theta_1(q) = 0.75 (q^2+1)/(q^2-1)` -- the coefficient of
    `ln n` in `additive_strong`'s gates/site, `[formal]` (module docstring).
    No fitted constant: both the `1.5` and `theta_1(q)` are established
    elsewhere and only combined here. """
    return 1.5/theta_1(q)


# t = ln W, weight e^(t - e^t) dt: W ~ Exp(1) on a grid wide enough for g^-1
_LNW = np.linspace(-45.0, 6.0, 20001)
_WT = np.exp(_LNW - np.exp(_LNW))*(_LNW[1] - _LNW[0])
_INVW = np.exp(-_LNW)
C_TAIL = 1.0 - 1.5*np.euler_gamma + 0.5*np.log(2.0)


def mixture_gap(x, g):
    """ `E_W[Phi(x + g/W) - Phi(x)]`, `W ~ Exp(1)`: the mixture of shifted unit
    Gaussians against `N(0,1)`, as a distribution-function difference at `x`. """
    return float(np.sum(_WT*(ndtr(x + g*_INVW) - ndtr(x))))


def walker_l1(g, sharp=True):
    """ `L1` of the mixture. `sharp=False` is `prop:glwalker`'s `W(g)`, read at
    `x = 0`; `sharp=True` is `W_max(g)`, the max over `x` (module docstring). """
    if not sharp:
        return 2.0*mixture_gap(0.0, g)
    res = minimize_scalar(lambda x: -mixture_gap(x, g), bounds=(-2.0, 1.0),
                          method='bounded', options=dict(xatol=1e-7))
    return -2.0*res.fun


def g_of_eps(eps, sharp=True):
    """ `g_eps`: `walker_l1(g_eps) = eps`. """
    return float(np.exp(brentq(lambda lg: walker_l1(np.exp(lg), sharp) - eps,
                               -40.0, 3.0, xtol=1e-10)))


def o1_walker(q, eps, sharp=True):
    """ The no-fit `O1(q,eps)`, `[formal]`: `n -> infinity` of `gates/site - K(q)
    ln n - ln(1/eps)/theta_1(q)`, from `S ~ (1-q^-2) n^2` in `g_0`. """
    return float((np.log((q*q - 1.0)**1.5/(q*q))
                  + np.log(eps/g_of_eps(eps, sharp)))/theta_1(q))


def t_gap_walker(q, eps, sharp=True):
    """ The no-fit `lim (T - T_0)/n`, `[formal]`: `T_0` read off the tangent of
    `eps_a/lambda_1^T` at depth `eps`, which is `(ln(1/g_eps) + C +
    (pi/2)/ln(1/g_eps) + ...)/theta_1` for `W_max`. Theta(1): this is `T_0/T -> 1`. """
    g, h = g_of_eps(eps, sharp), 1e-2
    a = [walker_l1(g*np.exp(s), sharp)/(g*np.exp(s)) for s in (-h, 0.0, h)]
    return float(a[1]/((a[0] - a[2])/(2.0*h))/theta_1(q))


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
    `o1` defaults to `0.0`, the bare asymptote; pass `o1_walker(q, eps)` for the
    no-fit value, or the value `stage_depth_law` measures at your `(q, eps)` for
    the calibrated prediction.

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
        `n` -- `O1`'s `eps`-dependence, which is real (module docstring);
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
                   o1_status='measured at the largest n; the limit is '
                             'o1_walker(q, eps) [formal], which depends on '
                             'eps (module docstring, stage_walker)')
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


def stage_walker(curves, ns=N_GRID, qs=Q_LIST, eps_list=EPS_LIST + (1e-6,),
                 verbose=True):
    """ `prop:glwalker` against the exact curves `stage_depth_law` already holds,
    no fitted constant. Per `(q, eps)`:
      * `rows`, per `n`: exact `T`, `T_sharp` and `T_x0` (`ln(g_0/g_eps)/r`, from
        `W_max` and `W`, with `S = (1-q^-2) n^2`, so finite-`n` terms in `S` show
        as `O(1)` gates), the local `T_0` and `(T-T_0)/n`, `T_0/T`, measured `O1`;
      * `o1_sharp`, `o1_x0`, `t_gap`: the three `n -> infinity` values;
      * `lnln_slope`: the change in measured `O1` per unit `ln ln n` over the last
        two doublings, against the `1/theta_1` a `T_0/T -> f < 1` would give.
    Asserts the limits this file now states, at the largest `n`. """
    out = []
    for q in qs:
        K, th = gates_per_site_coefficient(q), theta_1(q)
        pre = np.sqrt(q*q - 1.0)*(1.0 - 1.0/q**2)
        for eps in eps_list:
            g_sharp, g_x0 = g_of_eps(eps), g_of_eps(eps, sharp=False)
            o1_sharp, o1_x0 = o1_walker(q, eps), o1_walker(q, eps, sharp=False)
            t_gap = t_gap_walker(q, eps)
            rows = []
            for n in ns:
                Ts, ea, lam = curves[(q, n)]
                r = np.log(1.0/lam)
                T = p1.depth_to_reach(Ts, ea, eps)
                i = int(np.flatnonzero(ea <= eps)[0])
                bloc = (ea[i + 3]/lam**Ts[i + 3] - ea[i - 3]/lam**Ts[i - 3])/6.0
                T0 = float(Ts[i] - ea[i]/lam**Ts[i]/bloc)
                g0 = pre*n**1.5
                o1 = (implied_C(T, n, q, eps, r=n*r) - K)*np.log(n)
                rows.append(dict(n=n, T_exact=T, T_sharp=float(np.log(g0/g_sharp)/r),
                                 T_x0=float(np.log(g0/g_x0)/r), T0_local=T0,
                                 t_gap=(T - T0)/n, T0_over_T=T0/T, o1=float(o1)))
            lnln = ((rows[-1]['o1'] - rows[-3]['o1'])
                    / (np.log(np.log(ns[-1])) - np.log(np.log(ns[-3]))))
            rec = dict(q=q, eps=eps, o1_sharp=o1_sharp, o1_x0=o1_x0, t_gap=t_gap,
                       lnln_slope=float(lnln), lnln_if_f_below_1=1.0/th, rows=rows)
            out.append(rec)
            last = rows[-1]
            if verbose:
                print(f'  q={q} eps={eps:.0e} n={last["n"]}: O1 {last["o1"]:.4f}'
                      f' vs {o1_sharp:.4f} (W_max) {o1_x0:.4f} (W); (T-T0)/n '
                      f'{last["t_gap"]:.3f} vs {t_gap:.3f}; T0/T '
                      f'{last["T0_over_T"]:.3f}; lnln slope {lnln:+.3f} vs '
                      f'{1.0/th:.3f}')
            assert abs(last['o1'] - o1_sharp) < 0.01, (q, eps, last['o1'], o1_sharp)
            assert abs(last['t_gap']/t_gap - 1.0) < 0.02, (q, eps, last['t_gap'], t_gap)
            assert abs(lnln) < 0.15/th, (q, eps, lnln)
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
        print('\nstage_walker -- prop:glwalker, no fitted constant, same curves')
        walker = stage_walker(curves)
        os.makedirs(os.path.join(here, 'results'), exist_ok=True)
        with open(os.path.join(here, 'results',
                               'additive_strong_walker.json'), 'w') as f:
            json.dump(dict(status='T_exact exact chain; every other column '
                                  '[formal], no fitted constant',
                           rows=walker), f, indent=1)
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
                     'ln(1/eps)/theta_1(q), K(q) = 0.75(q^2+1)/(q^2-1) [formal]; '
                     'O1 = o1_walker(q,eps) [formal], measured here per '
                     '(q,eps); T_0(n) = (ln g_0 - C)/r [formal]',
                verified_range=dict(q=list(Q_LIST), n=list(N_GRID),
                                    eps=list(EPS_LIST), sector='mixed'),
                cost_seconds=round(time.time() - t0, 2),
                **res), f, indent=1)
    print(f'\nwrote {path}  ({time.time() - t0:.1f} s)')


if __name__ == '__main__':
    main()
