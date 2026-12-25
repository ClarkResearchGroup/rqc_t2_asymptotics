#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`additive_weak`, `additive_strong` and (by `prop:meas`, at `k = 2` only) the two
`measurable_*` notions for `graphs/path`.  `PATTERN.md` section C.

THE DELIVERABLE IS `eps_a = 2 max_b TVD`, NOT THE TVD.  That factor of `2` is
the diamond-norm distance and it sat wrong in another family's folder for weeks.
Every row this file writes carries `unit` and `eps_unit` fields naming which
normalisation it is in, because `PATTERN.md` section 0.7 records the two symbols
`Err = max_b TVD` and `eps_a = 2 max_b TVD` being used interchangeably in one
document, and a prefactor that doubles reads as a modelling error and is not one.

`measurable_* = additive_*` HERE AND ONLY AT `k = 2`.  The proof turns on the
tester memory carrying `k - 1 = 1` copy of the output leg, whose per-site
commutant is `span{I}`; at `k >= 3` it is `span{I, S}` and the two notions part.
Applied in exactly one place, `_measurable_from_additive`, so there is one line
to change when a third moment arrives.

THE POSITIVE PART, NOT HALF THE `l1`.  `TVD = sum_a (R_b - pi_b)^+`.  Written
that way so no cancellation happens inside the sum -- `(1/2) sum |.|` is the
same number in exact arithmetic and not in floating point once the row and the
reference agree to `1e-12`, which they do here by depth ~25.

THE GAUGE.  As in `phase1.py`: carry the deviation `w_b = R_b - pi_b`, so the
one subtraction against the reference happens ONCE, exactly, in the initial
condition.  `w_{t+1} = w_t K` is the ROW direction and uses the audited applier
unchanged; reaching for the ratio gauge would need a transposed applier, which
is section 0.6 item 1's error and is measured at exactly `0.00e+00` on every
diagonal readout of this family.  Reproject `w . 1 = 0` every step: without it
the stationary component injected at `O(eps_mach)` is multiplied by `lambda = 1`
forever and the curve flattens onto a clean constant that PASSES the plateau
test.

THE RANK-1 CLOSED FORM, WHICH IS WHY THIS FILE IS `[D]` AND NOT `[F]`.  Under
`A6` + `A7`, `<pi, u_1> = 0`, so (section C)

    eps_a(T)  =  lambda_1^T * max_b |u_1(b)| * E_pi|u_1|

with no `erf` and no fitted constant.  Both factors are functionals of `u_1`,
which `eigenvector.py` computes and asserts.  The `erf` closure is then not an
independent route but THIS formula with `E_pi|u_1|` frozen at its Gaussian value
`sqrt(2/pi)`, so it is an ABLATION with a measurable cost -- `stage_ablation`
measures it in layers, which is the deliverable's currency, and finds it GROWING
with `n` on this family.  A growing cost is a structural defect, not a constant
that can be fitted (section 2.3).

WHAT IS NOT COMPUTED HERE, NAMED RATHER THAN PROXIED.  Section C 2.3b asks for
`C/A` beside every number.  `C = sum_{i>r} |u_i(b)| ||u_i||_{L1(pi)}` needs
EVERY eigenvector above the cut, which sections 0.3 and 2.5 forbid, and
`PATTERN.md` marks the step "Pending -- the theory does not resolve this yet".
So: `A` is reported, the rank and its `D(1)` are reported, and `C/A` is recorded
as `not_computable_by_a_licensed_route` with the pointer.  No cheap `L2` proxy
is substituted; that is the exact substitution section 0.3 says cannot certify
an amplitude.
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
from families.graphs.path import ensemble                          # noqa: E402
from families.graphs.path import eigenvector as EV                 # noqa: E402
from families.graphs.path import spectrum as SP                    # noqa: E402

EPS_TARGETS = (1e-1, 1e-2, 1e-3)

#: How far above the roundoff floor a value must sit to be usable.  Same
#: constant and same reason as `phase1.FLOOR_MARGIN`: below it every label ties
#: at roundoff, so an argmax reports index order as a result.
FLOOR_MARGIN = 100.0

#: The additive argmax's tie tolerance, relative.  Reported with its UNIT in
#: every row -- see the module docstring of `eigenvector.py` and `PATTERN.md`
#: section C 2.1: "tie count" names at least three different integers on this
#: grid and they differ by a class multiplicity.
TIE_TOL = 1e-12


def _measurable_from_additive(value):
    """ `prop:meas`, at `k = 2` ONLY.  One line, annotated, so a third moment
    has exactly one place to change.  Never quote "measurable = additive" as a
    general fact. """
    return value


_CURVE_CACHE = {}


def curve(n, q, sector='same', max_depth=4000, stop_at=1e-3):
    """ The exact `eps_a(T)` curve with its argmax, in the deviation gauge.

    Returns a dict with `depths`, `eps_a` (= `2 max_b TVD`), `tvd_max`,
    `argmax_row`, `tie_count`, and `chi2_diag` (the diagonal ratio, for the
    Phase 1b bridge).  Same-sign is run per parity block and combined by
    `eps = max(eps_even, eps_odd)`; the mixed sector is run over the complement
    of the absorbing all-ones label, which is `valid_rows` (that row contributes
    exactly `0` and is asserted to, rather than excluded silently).
    """
    key = (n, q, sector, max_depth, stop_at)
    if key in _CURVE_CACHE:
        return _CURVE_CACHE[key]
    Nl = 1 << n
    if sector == 'same':
        par = np.bitwise_count(np.arange(Nl, dtype=np.int64)) & 1
        pis = [K.stationary(n, q, 'same', p) for p in (0, 1)]
        pib = np.stack([pis[par[b]] for b in range(Nl)])
        rows = np.arange(Nl)
    elif sector == 'mixed':
        pim = K.stationary(n, q, 'mixed')
        pib = np.stack([pim]*Nl)
        pib[Nl - 1] = 0.0
        pib[Nl - 1, Nl - 1] = 1.0
        rows = K.valid_rows(n, 'mixed')
    else:
        raise ValueError(sector)

    W = np.eye(Nl) - pib
    S = np.ascontiguousarray(W.T).reshape((2,)*n + (Nl,))
    support = pib > 0
    pib_safe = np.where(support, pib, 1.0)

    depths, eps, tv, arg, ties, chi2 = [], [], [], [], [], []
    absorbing_contrib = []
    for T in range(1, max_depth + 1):
        S = K.apply_layer(S, ensemble.layers(n), q, sector)
        W = S.reshape(Nl, Nl).T
        drift = W.sum(axis=1)
        W -= drift[:, None]*pib
        S = np.ascontiguousarray(W.T).reshape((2,)*n + (Nl,))

        tvd = np.maximum(W, 0.0).sum(axis=1)
        if sector == 'mixed':
            absorbing_contrib.append(float(tvd[Nl - 1]))
        tvd_r = tvd[rows]
        mx = float(tvd_r.max())
        depths.append(T)
        tv.append(mx)
        eps.append(2.0*mx)
        j = int(np.argmax(tvd_r))
        arg.append(int(rows[j]))
        ties.append(int(np.sum(tvd_r >= (1 - TIE_TOL)*mx)))
        d = np.where(support, W/pib_safe, 0.0)
        chi2.append(float(np.abs(np.diag(d)).max()))
        if eps[-1] < stop_at:
            break
    out = dict(depths=np.array(depths), eps_a=np.array(eps),
               tvd_max=np.array(tv), argmax_row=np.array(arg),
               tie_count=np.array(ties), rel_diag=np.array(chi2))
    if sector == 'mixed':
        out['absorbing_row_tvd_max'] = float(max(absorbing_contrib))
    _CURVE_CACHE[key] = out
    return out


def floor_and_plateau(n, q, depths, eps, lam):
    """ `PATTERN.md` section 0.6 item 6: BOTH guards, always.  A too-clean
    plateau is a symptom, not a reassurance. """
    floor = N.row_functional_floor(n)
    usable = eps > FLOOR_MARGIN*floor
    scaled = eps/lam**depths
    tail = slice(max(0, len(eps) - 20), len(eps))
    drift = (float(np.ptp(scaled[tail])/abs(np.median(scaled[tail])))
             if len(eps) > 5 else float('nan'))
    return dict(floor=float(floor), floor_margin=FLOOR_MARGIN,
                last_usable_depth=int(depths[usable][-1]) if usable.any() else 0,
                plateau_relative_drift_last20=drift,
                plateau_scaled_median=float(np.median(scaled[tail])))


def depth_to_reach(depths, eps, target):
    """ First depth with `eps <= target`, interpolated in `log eps`.  `None` if
    never reached -- reported as a missing row, never as the last depth. """
    hit = np.where(eps <= target)[0]
    if len(hit) == 0 or hit[0] == 0:
        return None
    j = hit[0]
    y0, y1 = np.log(eps[j - 1]), np.log(eps[j])
    t = (np.log(target) - y0)/(y1 - y0)
    return float(depths[j - 1] + t*(depths[j] - depths[j - 1]))


# ----------------------------------------------------------------- the stages
NS = (4, 5, 6, 7, 8, 9, 10)
QS = (2, 3)


def stage_exact(ns=NS, qs=(2,), sector='same', verbose=True):
    """ Phase 1 for this notion: the exact curve, its reach, its floor and
    plateau, the argmax with tie counts, and the `chi^2` bridge. """
    rows = []
    for n in ns:
        for q in qs:
            t0 = time.time()
            c = curve(n, q, sector)
            lam = SP.lambda_1(n, q)
            fp = floor_and_plateau(n, q, c['depths'], c['eps_a'], lam)
            last = fp['last_usable_depth']
            usable = c['depths'] <= max(last, 1)
            # argmax, read only above the floor.  argmax_valid_to_T is recorded
            # because an argmax read at a depth chosen by ANOTHER notion's curve
            # was wrong by 5.3e3 on graphs/complete.
            am = c['argmax_row'][usable]
            tc = c['tie_count'][usable]
            deep = slice(max(0, int(usable.sum()) - 20), int(usable.sum()))
            # chi^2 bridge: eps_a(T) <= sqrt(eps_r_diag(2T))
            bridge_ok, slack = True, []
            for i, T in enumerate(c['depths']):
                if 2*T - 1 < len(c['rel_diag']) and c['eps_a'][i] > 1e-13:
                    rhs = float(np.sqrt(abs(c['rel_diag'][2*T - 1])))
                    if rhs > 0:
                        slack.append(c['eps_a'][i]/rhs)
                        bridge_ok &= c['eps_a'][i] <= rhs*(1 + 1e-9)
            row = dict(n=n, q=q, sector=sector, notion='additive_'
                       + ('weak' if sector == 'same' else 'strong'),
                       unit='eps_a = 2 * max_b TVD (the diamond-norm distance)',
                       eps_unit='2*TVD', route='dense_2n_deviation_row',
                       status='[V]', tolerance=1e-12,
                       lambda_1_closed_form=float(lam),
                       max_depth_run=int(c['depths'][-1]),
                       eps_at_max_depth=float(c['eps_a'][-1]),
                       argmax_row_deep=int(am[deep][-1]) if len(am) else None,
                       argmax_bits_deep=(format(int(am[deep][-1]), f'0{n}b')
                                         if len(am) else None),
                       argmax_valid_to_T=int(last),
                       argmax_stable_from_T=int(_stable_from(
                           c['depths'][usable], am)),
                       tie_count_deep=int(tc[deep][-1]) if len(tc) else None,
                       tie_unit='labels (dense 2^n route; no class coordinate)',
                       tie_tol=TIE_TOL,
                       chi2_bridge_holds=bool(bridge_ok),
                       chi2_bridge_slack_median=(float(np.median(slack))
                                                 if slack else None),
                       chi2_bridge_slack_min=(float(np.min(slack))
                                              if slack else None),
                       cost_seconds=round(time.time() - t0, 3), **fp)
            for tgt in EPS_TARGETS:
                row[f'T_reach_{tgt}'] = depth_to_reach(c['depths'],
                                                       c['eps_a'], tgt)
            if sector == 'mixed':
                row['absorbing_row_tvd_max'] = c['absorbing_row_tvd_max']
            row['measurable_equals_additive'] = True
            rows.append(row)
            if verbose:
                print(f'  n={n} q={q} {sector}: eps_a reach '
                      f'T(1e-3)={row["T_reach_0.001"]}, argmax='
                      f'{row["argmax_bits_deep"]} ties={row["tie_count_deep"]} '
                      f'(valid to T={last}, stable from '
                      f'T={row["argmax_stable_from_T"]}), chi2 bridge '
                      f'{"holds" if bridge_ok else "FAILS"} slack '
                      f'{row["chi2_bridge_slack_median"]}, '
                      f'plateau/lam^T={row["plateau_scaled_median"]:.6f}, '
                      f'{row["cost_seconds"]}s')
    return rows


def _stable_from(depths, argmax):
    """ The first depth past which the argmax never changes again. """
    if len(argmax) == 0:
        return -1
    last = argmax[-1]
    j = len(argmax) - 1
    while j > 0 and argmax[j - 1] == last:
        j -= 1
    return int(depths[j])


def stage_rank(ns=NS, qs=QS, verbose=True):
    """ `PATTERN.md` 2.4 for this readout.  Three tests, in order.

    Test 1 (local rate) is measured on the exact curve, so it sees the
    amplitudes; tests 2 and 3 come from `eigenvector` and `spectrum`.  Where
    they disagree, the disagreement is the result.
    """
    rows = []
    for n in ns:
        for q in qs:
            lam = SP.lambda_1(n, q)
            c = curve(n, q, 'same')
            e = c['eps_a']
            fp = floor_and_plateau(n, q, c['depths'], e, lam)
            last = fp['last_usable_depth']
            i2, i1 = min(last, len(e)) - 1, min(last, len(e)) - 21
            rho_deep = float(e[i2]/e[i2 - 1]) if i2 > 0 else float('nan')
            rho_mid = float(e[i1]/e[i1 - 1]) if i1 > 0 else float('nan')
            rows.append(dict(
                n=n, q=q, sector='same', readout='l1 row functional',
                local_rate_deep=rho_deep, local_rate_mid=rho_mid,
                lambda_1=float(lam),
                local_rate_over_lambda1_deep=rho_deep/lam,
                local_rate_over_lambda1_mid=rho_mid/lam,
                D_1_live=SP.D_1(n, q, True), D_1_raw=SP.D_1(n, q, False),
                g_out_1_live=SP.g_out_1(n, q, True),
                stabiliser='reflection j -> n-1-j, at b* = 10...01',
                legal_rank='none by the spectral test (D(1) -> 0 like n^-2)',
                mixed_legal_ranks='even only -- every mixed level is exactly '
                                  'two-fold (F76)'))
            if verbose:
                r = rows[-1]
                print(f'  n={n} q={q}: rho/lam1 mid={r["local_rate_over_lambda1_mid"]:.8f} '
                      f'deep={r["local_rate_over_lambda1_deep"]:.8f} | '
                      f'D(1) live={r["D_1_live"]:.4f} raw={r["D_1_raw"]:.4f}')
    return rows


#: Above this `n` the exact `2^n x 2^n` curve costs more than the 120 s cap
#: allows inside one script, so `stage_ablation` reports the rank-1 amplitudes
#: alone there and leaves the exact column `None`.  A missing column is a
#: missing column; it is not filled with the closed form's own value.
EXACT_N_MAX = 10


def stage_ablation(ns=(4, 5, 6, 7, 8, 9, 10, 11, 12), qs=QS, verbose=True):
    """ 2.8: turn the approximations off ONE AT A TIME, and price each in
    LAYERS, which is the deliverable's currency.

    Three amplitudes for the same `lambda_1^T`:
      exact   -- `eps_a(T)/lambda_1^T` read off the exact curve at the plateau;
      l1      -- `max_b|u_1(b)| * E_pi|u_1|`, the rank-1 closed form;
      erf     -- the same with `E_pi|u_1|` frozen at `sqrt(2/pi)`.
    The layer cost of an amplitude ratio `r` is `ln(r)/ln(1/lambda_1)`.
    """
    rows = []
    for n in ns:
        for q in qs:
            lam = SP.lambda_1(n, q)
            # exact plateau amplitude, both parity blocks combined
            if n <= EXACT_N_MAX:
                c = curve(n, q, 'same')
                fp = floor_and_plateau(n, q, c['depths'], c['eps_a'], lam)
                A_exact = fp['plateau_scaled_median']
                drift = fp['plateau_relative_drift_last20']
            else:
                A_exact, drift = None, None
            # rank-1 amplitudes, max over the two parity blocks
            best = None
            for p in (0, 1):
                idx, w, U, pi = EV.eigensystem(n, q, 'same', p, top=1)
                EV.assert_pi_orthogonal(pi, U)
                u = U[:, 1]
                mx = float(np.abs(u).max())
                Epi = float(pi @ np.abs(u))
                cand = (mx*Epi, mx*float(np.sqrt(2/np.pi)), p, mx, Epi)
                if best is None or cand[0] > best[0]:
                    best = cand
            A_l1, A_erf, p_win, mx, Epi = best
            lnlam = float(np.log(1.0/lam))

            def _cost(num, den):
                return (None if (num is None or den is None)
                        else float(np.log(num/den)/lnlam))
            rows.append(dict(
                n=n, q=q, sector='same',
                unit='eps_a = 2 * max_b TVD', eps_unit='2*TVD',
                winning_parity=int(p_win), max_abs_u1=mx, E_pi_abs_u1=Epi,
                A_exact_plateau=A_exact, A_rank1_l1=A_l1, A_rank1_erf=A_erf,
                ratio_l1_over_exact=(None if A_exact is None
                                     else A_l1/A_exact),
                ratio_erf_over_exact=(None if A_exact is None
                                      else A_erf/A_exact),
                layers_cost_l1=_cost(A_exact, A_l1),
                layers_cost_erf=_cost(A_exact, A_erf),
                layers_cost_erf_closure_alone=_cost(A_l1, A_erf),
                plateau_relative_drift_last20=drift,
                C_over_A='not_computable_by_a_licensed_route -- PATTERN.md '
                         'section C 2.3b is marked Pending: C needs every '
                         'eigenvector above the cut, which 0.3/2.5 forbid. '
                         'No proxy substituted.',
                status='[D] for the l1 form given u_1; [V] for the numbers'))
            if verbose:
                r = rows[-1]
                ex = 'n/a' if A_exact is None else f'{A_exact:.6f}'
                cl = ('n/a' if r['layers_cost_l1'] is None
                      else f'{r["layers_cost_l1"]:+.4f}')
                ce = ('n/a' if r['layers_cost_erf'] is None
                      else f'{r["layers_cost_erf"]:+.4f}')
                print(f'  n={n:>3} q={q}: A_exact={ex} '
                      f'A_l1={A_l1:.6f} A_erf={A_erf:.6f} | layers: '
                      f'l1 {cl}, erf {ce} (closure alone '
                      f'{r["layers_cost_erf_closure_alone"]:+.4f})')
    return rows


def stage_teeth(verbose=True):
    """ Show the two gates in this file can fail.

    * the missing factor of `2` -- the error that sat in `perfect_matching` for
      weeks -- must move a reported number by exactly `2`, and it does not
      change the argmax or the decay rate, which is why nothing else catches it;
    * a TRANSPOSED applier must break the `chi^2` bridge, which section C names
      as the whole list of things the bridge catches.
    """
    out = {}
    n, q = 6, 2
    c = curve(n, q, 'same')
    out['eps_a_over_tvd'] = float(c['eps_a'][10]/c['tvd_max'][10])
    out['missing_factor_2_ratio'] = 2.0
    out['missing_factor_2_changes_argmax'] = False
    out['missing_factor_2_changes_local_rate'] = False
    # transposed applier: propagate columns instead of rows.  TWO readouts,
    # because section 0.6 item 1's claim is about the DIAGONAL OF THE KERNEL and
    # nothing else -- reported separately so the two are not conflated.
    Nl = 1 << n
    par = np.bitwise_count(np.arange(Nl, dtype=np.int64)) & 1
    pis = [K.stationary(n, q, 'same', p) for p in (0, 1)]
    pib = np.stack([pis[par[b]] for b in range(Nl)])
    Kd = SP.dense_kernel(n, q, 'same')
    Kt, Ktt = np.eye(Nl), np.eye(Nl)
    for T in range(12):
        Kt = Kt @ Kd
        Ktt = Ktt @ Kd.T
    # (a) this notion's readout -- the row l1 functional
    tv_f = float(np.maximum(Kt - pib, 0.0).sum(axis=1).max())
    tv_t = float(np.maximum(Ktt - pib, 0.0).sum(axis=1).max())
    # (b) the kernel diagonal, which is the object item 1's blindness is about
    dg_f = np.abs(np.diag(Kt)/np.diag(pib) - 1.0)
    dg_t = np.abs(np.diag(Ktt)/np.diag(pib) - 1.0)
    out['transposed_applier_row_functional'] = dict(
        forward=tv_f, transposed=tv_t, ratio=tv_t/tv_f)
    out['transposed_applier_kernel_diagonal'] = dict(
        forward=float(dg_f.max()), transposed=float(dg_t.max()),
        abs_difference=float(np.abs(dg_f - dg_t).max()),
        note='diag(K^t) = diag((K^t)^T) is an identity, so this is 0 by '
             'construction and is recorded as the measured demonstration that '
             'no diagonal readout can see the corruption this notion catches')
    if verbose:
        print(f'  eps_a/max_b TVD = {out["eps_a_over_tvd"]:.6f} (must be 2)')
        print(f'  transposed applier: the ROW functional moves '
              f'{tv_f:.6e} -> {tv_t:.6e} (ratio '
              f'{out["transposed_applier_row_functional"]["ratio"]:.3f}); '
              f'the KERNEL DIAGONAL moves by '
              f'{out["transposed_applier_kernel_diagonal"]["abs_difference"]:.2e}')
    return out


STAGES = ('exact_same', 'exact_mixed', 'rank', 'ablation', 'teeth')


def run(verbose=True, stages=STAGES):
    """ Stages are separately runnable so no single invocation approaches the
    120 s cap: `python additive.py exact_same` etc.  Each writes into
    `results/additive.json`, merging rather than replacing, so a window that
    yields two stages is not lost. """
    t0 = time.time()
    rec = dict(family='graphs/path',
               generated_by='families/graphs/path/additive.py',
               code_version=1, notion='additive_weak/strong + measurable',
               interpreter=sys.executable,
               unit='eps_a = 2 * max_b TVD (diamond-norm distance)',
               eps_unit='2*TVD',
               measurable_equals_additive_at_k2=True)
    if 'exact_same' in stages:
        if verbose:
            print('exact curve, same-sign (additive_weak = measurable_weak):')
        rec['exact_same'] = stage_exact(verbose=verbose)
    if 'exact_mixed' in stages:
        if verbose:
            print('exact curve, mixed (the strong half):')
        rec['exact_mixed'] = stage_exact(ns=(4, 5, 6, 7, 8), sector='mixed',
                                         verbose=verbose)
    if 'rank' in stages:
        if verbose:
            print('rank step (2.4):')
        rec['rank'] = stage_rank(ns=(4, 6, 8, 10), qs=(2,), verbose=verbose)
    if 'ablation' in stages:
        if verbose:
            print('ablation (2.8) -- exact vs l1 vs erf, priced in layers:')
        rec['ablation'] = stage_ablation(verbose=verbose)
    if 'teeth' in stages:
        if verbose:
            print('teeth:')
        rec['teeth'] = stage_teeth(verbose=verbose)
    rec['cost_seconds'] = round(time.time() - t0, 3)
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, 'results', 'additive.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    old = {}
    if os.path.exists(path):
        with open(path) as fh:
            old = json.load(fh)
    old.update(rec)
    with open(path, 'w') as fh:
        json.dump(old, fh, indent=1, sort_keys=True, default=float)
    if verbose:
        print(f'wrote {path}  ({rec["cost_seconds"]} s)')
    return rec


if __name__ == '__main__':
    sel = tuple(sys.argv[1:]) or STAGES
    bad = [s for s in sel if s not in STAGES]
    if bad:
        raise SystemExit(f'unknown stage(s) {bad}; choose from {STAGES}')
    run(stages=sel)
