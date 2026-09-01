#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 1 (1.1, 1.2) and 2.1 for `graphs/complete`: the exact depth
curves, how far in `n` they reach, and the **measured** dominant label.

No approximation is introduced anywhere in this file.

WHAT IS EXACT AND WHY.  The route is `chains.py`'s orbit chain, gated against
the dense `2^n` route by `gate.py` (n = 6, 8, both sectors, depths 1..6, every
`h`, worst disagreement 2.1e-15).  The whole family's label-resolved data is
`n+1` rows of `O(n^2)` states, so an all-label sweep -- which `PATTERN.md` 2.1
calls "nearly free" and most families cannot actually afford -- is the default
here rather than a luxury.

THE DEVIATION GAUGE, AND ITS REPROJECTION (`PATTERN.md` 0.6 item 6).  `chains.
propagate` carries `w = P - Pi` in the ADDITIVE gauge and reprojects
`w -= w.sum()*Pi` every step.  The additive gauge is the unconditional one
(`w_{t+1} = w_t W` follows from `Pi W = Pi` alone), and the reprojection is not
a micro-optimisation to delete: `Pi` is itself known only to `eps_mach`, so each
step injects an `O(eps_mach)` component along the stationary direction, that
component is multiplied by `lambda = 1` for ever, and the resulting floor is a
CLEAN CONSTANT rather than noise -- so it passes a plateau test.  `stage_floor`
runs the route with the reprojection removed and records the difference, which
is how the guard is shown to be a guard rather than assumed to be one.

TWO CURVES, TWO LICENCES.  `h = 0` is the anticoncentration/single-label curve;
`max over h` is the relative/additive error.  They are reported separately and
their crossover is measured, because "the all-zeros label is the dominant one"
is a claim with a verified range (upstream: `N <= 24`, unproven generally) and
not a definition.

DEPTH UNIT.  One layer is ONE gate here.  `gates_per_site = T/n`, and that is the
variable the Archivist's warning is stated in: the gates-per-site local slope is
0.2-0.4 over `N <= 20` and roughly quadruples by `N = 256`, so **the published
`N <= 20` window is a plateau, not the asymptotics**.  This file therefore
reports the local slope per `n` rather than a single fitted slope, and refuses to
fit anything on `n <= 20`.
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
from families.graphs.complete import chains                        # noqa: E402

EPS_TARGETS = (1e-1, 1e-2, 1e-3)
TIE_RTOL = 1e-9


def row_curve(n, h, q, sector, eps_stop=1e-5, tmax=None, reproject=True):
    """ `eps_r` and `TVD` for one query row `b` (`|b| = h`), at every depth,
    carrying the deviation and reprojecting each step.

    Returns `(T array, eps_r array, tvd array)`, stopping once `eps_r` drops
    below `eps_stop` -- `PATTERN.md` rule 10: large `T` is pure `lambda_*^T` and
    the informative depths sit near the crossing.

    SUPPORT IS STRUCTURAL AND THE RATIO IS FORMED IN LOGS (SP2-a).  This used to
    mask with `sup = Pi > 1e-300`, an absolute floor.  The all-zeros row's own
    reference mass is `~10^(-0.125 n)`, so **the home state left its own support
    set at n = 2404** and the max was then taken over a set excluding the label
    the row starts at: reported `eps_r(T=1) = 1.000e+00` against a truth of
    `~1e312`, silently.  The three masks that all have this shape, and where
    each one's wall is, are in `chains.py`'s module docstring; the convention
    here is `chains.structural_support` plus `chains.relative_error_row`, which
    RAISES `DynamicRangeExceeded` above `n ~ 2470` instead of returning `1.0`.

    Note what the guard is protecting.  Not "no underflow" -- `Pi` underflows in
    the tail from `n = 538` and the propagation is unharmed, because the omitted
    reprojection there is `O(eps_mach)` times an already-negligible mass.  What
    it protects is that **the argmax and its neighbourhood are representable**.
    On this family the argmax sits at the HOME class `(k,l) = (0,0)`, whose
    reference mass is `~10^(-0.125 n)` -- well above the row's lightest class
    (`10^-2.266` against `10^-13.717` at `n = 24`) but far enough down that
    every mask on the linear `Pi` reaches it eventually, at `n = 105` for the
    relative mask.  *This sentence used to read "the SMALLEST reference mass in
    the row", which is finding F38: false, and false in the direction that
    inverts the mechanism -- were it the smallest it would be the first class a
    mask deletes and the two walls would coincide.  Third copy of that sentence,
    after `chains.py:76-78` and `PATTERN.md` 0.6 item 2.*
    """
    W = chains.orbit_transition_sparse(n, h, q, sector)
    log_pi = chains.log_reference_masses(n, h, q, sector)
    Pi = np.exp(log_pi)
    sup = chains.structural_support(log_pi)
    lc, le, d = chains.support_gate(n, h, sector, log_pi)
    if d > 1e-9:
        raise AssertionError(
            f'support gate failed at n={n} h={h} {sector}: the reference is '
            f'supported on exp({lc:.6f}) labels, the class has exp({le:.6f})')
    w = chains.initial_masses(n, h) - Pi
    tmax = tmax if tmax is not None else 200*max(n, 4)
    Ts, ers, tvds = [], [], []
    for T in range(1, tmax + 1):
        w = W.T @ w                       # mass-carrying: w_{t+1} = w_t W
        if reproject:
            w -= w.sum()*Pi
        er = chains.relative_error_row(w, log_pi, sup, n=n)
        Ts.append(T)
        ers.append(er)
        tvds.append(0.5*float(np.abs(w).sum()))
        if er < eps_stop:
            break
    return np.array(Ts), np.array(ers), np.array(tvds)


def depth_to_reach(T, y, target):
    """ First depth at which `y <= target`, linearly interpolated in `log y`.
    `None` if the curve never gets there. """
    below = np.flatnonzero(y <= target)
    if below.size == 0 or below[0] == 0:
        return None
    i = below[0]
    y0, y1 = np.log(y[i - 1]), np.log(y[i])
    if y0 == y1:
        return float(T[i])
    f = (np.log(target) - y0)/(y1 - y0)
    return float(T[i - 1] + f*(T[i] - T[i - 1]))


def sweep_n(n, q, sector, verbose=True):
    """ Every query row, then the max over rows.  Returns one record.

    **READ `argmax_valid_to_T` BEFORE READING ANY ARGMAX OUT OF THIS RECORD.**
    Each row stops at `eps_r < 1e-5` and `padded` then holds it at its last
    value; past the shallowest row's stopping depth a FROZEN row overtakes a
    LIVE one and the argmax is an artefact of the padding rather than a
    measurement.  `argmax_valid_to_T` is the depth to which every row is still
    live, and it is the only window in which `argmax_h` and
    `argmax_h_additive` mean anything.

    This is not hypothetical: reading `argmax_h_additive` at the mixed-sector
    depth where `eps_r = 1e-2` -- which is `T ~ n^2` there, well past
    `argmax_valid_to_T` -- produced this family's retracted `h = n/4 + 1`
    additive-argmax claim, wrong by `5.3e3` to `2.5e4` (registry `WC8`,
    `working_notes.md` 2026-08-31).  `additive.tvd_rows` is the route that does
    not pad; use it when the reading is past this window.
    """
    curves = {}
    for h in range(n + 1):
        curves[h] = row_curve(n, h, q, sector)
    tmax = max(len(c[0]) for c in curves.values())
    grid = np.arange(1, tmax + 1)

    def padded(idx):
        # a curve that stopped early has fallen BELOW eps_stop and stays there;
        # padding with its last value is an over-estimate of the tail, which is
        # the safe direction for a max.  The argmax is only ever read above the
        # floor, where no curve has stopped.
        out = np.full((n + 1, tmax), np.nan)
        for h, (T, er, tv) in curves.items():
            v = (er, tv)[idx]
            out[h, :len(v)] = v
            out[h, len(v):] = v[-1]
        return out

    E = padded(0)
    V = padded(1)
    # The depth to which every row that CAN move is still live -- see the
    # docstring.  A row whose curve is identically zero is excluded: that is
    # the mixed sector's all-ones row, whose Haar reference is `delta_b` so its
    # deviation is exactly zero at every depth (`PATTERN.md` 0.6 item 5, and
    # `stage_allones` asserts it).  Padding an exact zero with an exact zero is
    # exact, and counting it would collapse the window to `T = 1` in every
    # mixed record and hide the real one.
    valid_to = int(min(len(c[0]) for c in curves.values()
                       if float(np.abs(c[1]).max()) > 0.0))
    eps_r = E.max(axis=0)
    eps_a = 2*V.max(axis=0)
    argmax_h = E.argmax(axis=0)
    ties = ((E >= (1 - TIE_RTOL)*eps_r[None, :]).sum(axis=0))
    argmax_h_a = V.argmax(axis=0)
    ties_a = ((V >= (1 - TIE_RTOL)*V.max(axis=0)[None, :]).sum(axis=0))
    anticon = E[0]

    rec = dict(n=n, q=q, sector=sector, T=[int(t) for t in grid],
               eps_r=[float(x) for x in eps_r],
               eps_a=[float(x) for x in eps_a],
               anticon_eps_r=[float(x) for x in anticon],
               argmax_h=[int(x) for x in argmax_h],
               tie_count=[int(x) for x in ties],
               argmax_valid_to_T=valid_to,
               argmax_h_additive=[int(x) for x in argmax_h_a],
               tie_count_additive=[int(x) for x in ties_a],
               states_max=int(max((h + 1)*(n - h + 1) for h in range(n + 1))))
    for tgt in EPS_TARGETS:
        rec[f'depth_to_{tgt:g}_relative'] = depth_to_reach(grid, eps_r, tgt)
        rec[f'depth_to_{tgt:g}_additive'] = depth_to_reach(grid, eps_a, tgt)
        rec[f'depth_to_{tgt:g}_anticon'] = depth_to_reach(grid, anticon, tgt)
    # the local decay rate at two depths inside the window (PATTERN.md 2.4's
    # spectrum-free diagnostic): constant => isolated mode, elevated and
    # descending like 1/T => unresolved cluster.
    win = np.flatnonzero((eps_r < 1e-1) & (eps_r > 1e-4))
    if win.size > 4:
        i, j = win[1], win[-2]
        rec['local_rate_early'] = float(eps_r[i + 1]/eps_r[i])
        rec['local_rate_late'] = float(eps_r[j + 1]/eps_r[j])
        rec['local_rate_depths'] = [int(grid[i]), int(grid[j])]
    if verbose:
        print(f'  n={n:>3} {sector:>5}: T to 1e-1/1e-2/1e-3 = '
              f'{_f(rec[f"depth_to_0.1_relative"])}/'
              f'{_f(rec["depth_to_0.01_relative"])}/'
              f'{_f(rec["depth_to_0.001_relative"])} (relative), '
              f'{_f(rec["depth_to_0.001_anticon"])} (anticon 1e-3); '
              f'argmax h at 1e-2 = {_argmax_at(rec, 1e-2)}; '
              f'local rate {rec.get("local_rate_early", float("nan")):.5f} -> '
              f'{rec.get("local_rate_late", float("nan")):.5f}')
    return rec


def _f(x):
    return 'none' if x is None else f'{x:.1f}'


def _argmax_at(rec, target):
    d = rec.get(f'depth_to_{target:g}_relative')
    if d is None:
        return 'n/a'
    i = min(int(d), len(rec['argmax_h']) - 1)
    if i + 1 > rec['argmax_valid_to_T']:
        return (f'INVALID (T={i + 1} past argmax_valid_to_T='
                f'{rec["argmax_valid_to_T"]})')
    return f'{rec["argmax_h"][i]} (ties {rec["tie_count"][i]})'


def stage_floor(verbose=True):
    """ `PATTERN.md` 0.6 item 6, as a demonstration rather than a claim: run the
    same curve with the reprojection REMOVED and record what changes. """
    out = []
    q = 2
    for n in (8, 16):
        for sector in ('same', 'mixed'):
            # NOT `h = n` in the mixed sector: that is the absorbing all-ones
            # label, whose Haar reference is `delta_b`, so its deviation is
            # IDENTICALLY zero at every depth and the stage would be vacuous
            # there.  That exact zero is itself a check (`PATTERN.md` 0.6 item
            # 5: include the row and assert it contributes 0) and is recorded
            # by `stage_allones` rather than silently skipped.
            h = n if sector == 'same' else n - 1
            T1, e1, _ = row_curve(n, h, q, sector, eps_stop=0.0,
                                  tmax=40*n, reproject=True)
            T2, e2, _ = row_curve(n, h, q, sector, eps_stop=0.0,
                                  tmax=40*n, reproject=False)
            # "too-clean plateau": the spread of the last 20 depths, relative.
            def flatness(e):
                tail = e[-20:]
                return float((tail.max() - tail.min())/tail.mean())
            rec = dict(n=n, q=q, sector=sector, h=h, depth=int(T1[-1]),
                       floor_with_reprojection=float(e1[-1]),
                       floor_without=float(e2[-1]),
                       tail_flatness_with=flatness(e1),
                       tail_flatness_without=flatness(e2))
            out.append(rec)
            if verbose:
                print(f'  n={n} {sector:>5} h={h}, depth {T1[-1]}: eps_r floor '
                      f'{e1[-1]:.3e} with reprojection, {e2[-1]:.3e} without '
                      f'(ratio {e2[-1]/max(e1[-1], 1e-300):.1f}x); tail '
                      f'flatness {rec["tail_flatness_with"]:.2f} vs '
                      f'{rec["tail_flatness_without"]:.2f}')
    return out


def stage_allones(verbose=True):
    """ `PATTERN.md` 0.6 item 5, as a standing assertion rather than an
    exclusion: the mixed sector's all-ones row is the identity Pauli, its Haar
    reference is `delta_b` and not the support measure, and it must contribute
    EXACTLY zero to every functional.  Including it and asserting zero converts
    the one label where a closed form is most likely to be wrong from a masked
    case into a test. """
    out = []
    for n in (6, 8, 12, 16):
        T, er, tv = row_curve(n, n, 2, 'mixed', eps_stop=-1.0, tmax=20)
        rec = dict(n=n, q=2, sector='mixed', h=n, depths=int(T[-1]),
                   max_eps_r=float(er.max()), max_tvd=float(tv.max()))
        out.append(rec)
        if verbose:
            print(f'  n={n} mixed all-ones row over T=1..{T[-1]}: '
                  f'max eps_r {er.max():.1e}, max TVD {tv.max():.1e}')
        assert er.max() == 0.0 and tv.max() == 0.0, \
            'the mixed all-ones row does not contribute exactly zero'
    return out


def stage_amplitude(ns, verbose=True):
    """ Floor-and-plateau (`PATTERN.md` 0.6 item 6 / 1.1), and the amplitude.

    `eps_r(T)/lambda_1^T` must be FLAT over a window for the curve to be exact
    data at all, and its plateau value is the amplitude `A(n)` that `PATTERN.md`
    2.7 wants a form for.  Both come out of one pass; the plateau is treated as
    primary because a roundoff floor is not monotone and can drift back above a
    bare floor while being pure noise.

    Reported on the SAME-SIGN sector at `h = 0` -- the measured dominant label
    for `n >= 8` (`sweep_n`'s argmax table) and the anticoncentration label by
    definition, so one curve serves both notions here.
    """
    from families.graphs.complete import spectral
    out = []
    for n in ns:
        lam1 = spectral.weight_chain_gap(n, 2, 0)
        T, er, _ = row_curve(n, 0, 2, 'same', eps_stop=1e-9)

        def plateau(lo, hi):
            win = np.flatnonzero((er < hi) & (er > lo))
            if win.size < 5:
                return None
            A = er[win]/lam1**T[win]
            return dict(window_T=[int(T[win[0]]), int(T[win[-1]])],
                        window_eps=[hi, lo], amplitude=float(A.mean()),
                        plateau_spread=float((A.max() - A.min())/A.mean()))
        # TWO windows, and the pair is the finding.  The shallow one is the
        # `eps in [1e-4, 1e-1]` band PATTERN.md 0.7's self-check names; the deep
        # one is above the roundoff floor and below the elbow.  They differ
        # because `g_out(1) = 0.42/n` is SMALL, so the handover depth
        # `ln(R/eta)/ln(lambda_1/lambda_2)` is `O(n)` -- the subleading mode is
        # still worth percent at the depths the shallow band covers.  Reporting
        # only the shallow number would hand back an amplitude contaminated by
        # lambda_2 and call it a plateau.
        shallow, deep = plateau(1e-4, 1e-1), plateau(1e-9, 1e-6)
        if deep is None:
            continue
        rec = dict(n=n, q=2, sector='same', h=0, lambda_1=lam1,
                   shallow=shallow, deep=deep,
                   amplitude=deep['amplitude'],
                   amplitude_over_n=deep['amplitude']/n,
                   handover_depth=float(np.log(1e4)/np.log(
                       lam1/spectral.class_spectrum(
                           n, n//2, 2, 'same',
                           spectral.class_masks(n, n//2, 'same')
                           ['parity_block_even'], k=3)[2])))
        out.append(rec)
        if verbose:
            print(f'  n={n:>3}: lam_1 {lam1:.9f}  A = {rec["amplitude"]:.4f}'
                  f'  A/n = {rec["amplitude_over_n"]:.5f}  plateau spread '
                  f'{deep["plateau_spread"]:.1e} deep (T={deep["window_T"]}) '
                  f'vs {shallow["plateau_spread"]:.1e} shallow '
                  f'(T={shallow["window_T"]}); handover depth '
                  f'{rec["handover_depth"]:.0f}')
        assert deep['plateau_spread'] < 1e-3, \
            'eps_r/lambda_1^T is not flat: this is not clean exact data'
    return out


def main():
    t0 = time.time()
    ns = [int(x) for x in (sys.argv[1:] or
                           ['4', '6', '8', '10', '12', '16', '20', '24'])]
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, 'reference'), exist_ok=True)
    path = os.path.join(here, 'reference', 'phase1.json')
    # PREDICT (rule 16), covering every stage.  Per (n, h): one dense
    # `(h+1)(n-h+1)`-state matvec per depth, depths ~ 200n.  Plus stage_floor at
    # n = 8, 16 with 40n depths.
    def cost(ns_):
        return sum(200*n*sum(((h + 1)*(n - h + 1))**2 for h in range(n + 1))
                   for n in ns_)
    work = 2*cost(ns) + 2*sum(40*n*((n + 1)**2) for n in (8, 16))
    print(f'PREDICT: {work:.3g} flop-equivalents over both sectors; at the '
          f'~4e8 matvec-flops/s this loop sustains, ~{work/4e8:.0f} s. '
          f'Cap {cap.CAP_SECONDS:.0f} s.')
    rows, floor = [], []
    deadline = cap.hard_cap()
    try:
        print('\nPhase 1.1 -- exact depth curves, all n+1 rows, both sectors')
        for n in ns:
            for sector in ('same', 'mixed'):
                if cap.remaining(deadline) < 30:
                    print(f'  stopping before n={n} {sector}: '
                          f'{cap.remaining(deadline):.0f} s left')
                    break
                rows.append(sweep_n(n, 2, sector))
                # checkpoint after every instance: a 600 s window always
                # yields rows, and the next window resumes.
                with open(path, 'w') as f:
                    json.dump(dict(family='graphs/complete', q=2,
                                   generated_by='families/graphs/complete/'
                                                'phase1.py',
                                   cost_seconds=round(time.time() - t0, 2),
                                   curves=rows, floor=floor), f, indent=1)
        print('\nthe reprojection guard, demonstrated')
        floor = stage_floor()
        print('\nthe mixed all-ones row contributes exactly zero')
        allones = stage_allones()
        floor = floor + allones
        print('\nfloor-and-plateau, and the amplitude A(n)')
        amp = stage_amplitude([8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256])
        floor = floor + amp
    finally:
        cap.clear_cap()
        with open(path, 'w') as f:
            json.dump(dict(family='graphs/complete', q=2,
                           generated_by='families/graphs/complete/phase1.py',
                           cost_seconds=round(time.time() - t0, 2),
                           curves=rows, floor=floor), f, indent=1)
    print(f'\nwrote {path}  ({time.time() - t0:.1f} s)')


if __name__ == '__main__':
    main()
