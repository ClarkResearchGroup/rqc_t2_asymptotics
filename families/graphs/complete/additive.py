#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` section C for `graphs/complete`: `additive_weak` and
`additive_strong`, and by `prop:meas` at `k = 2` the two `measurable_*` cells
with them.

THE UNIT, FIRST, BECAUSE IT IS WHERE THIS NOTION IS MOST OFTEN GOT WRONG.
Every number in this file is `eps_a = 2 max_b TVD_b`, the diamond-norm
distance, NOT the TVD.  `perfect_matching` recorded a TVD under
`notion='additive_weak'` and was short by ~1.2 layers at small `n` for weeks.
`readouts.definition_gate` already gates this family's `eps_a` against
`shared.notions.row_functionals` on the dense `2^n` route (worst 3.9e-15,
`n = 6, 8`, both sectors), so the convention here is the project's and not
mine.  `PATTERN.md` section 0.7's `Err` is the OTHER one -- `Err = max_b TVD`,
half of this -- and the factor reaches a reported number.

WHAT IS NEW HERE AND WHAT IS INHERITED.

  inherited, gated elsewhere: the kernel (`phase0.py`), the lumped route
  (`gate.py`), `lambda_1` per parity block (`spectral.py`), the closed-form
  dominant eigenvector `u_1` (`eigenvector.py`, `PATTERN.md` 2.5b), the
  `chi^2` bridge and the `eps_r`/`eps_a` definition gate (`readouts.py`).

  new: the ADDITIVE argmax as its own claim (2.1-2.2), the additive
  amplitude by floor-and-plateau (Phase 1), and the amplitude DERIVED from
  `u_1` by the route section C 2.3-2.5 actually specifies (2.5/2.7).

THE DERIVATION, IN FOUR LINES, BECAUSE IT IS THE POINT OF THE FILE.
Section C's rank-`r` estimate is `eps_a = 2 lambda_1^T max_b ||(sum_{i<=r}
u_i(b) u_i)^+||_{L1(pi)}`.  At `r = 1` the bracket is a SCALAR times a fixed
vector, and `<pi, u_1> = 0` forces `||u_1^+||_{L1(pi)} = ||u_1^-||_{L1(pi)} =
(1/2) E_pi|u_1|`, so

    eps_a(T)  ->  lambda_1^T * max_b |u_1(b)| * E_pi|u_1|                 [D]

with NO erf and NO fitted constant.  Substituting this family's derived
`u_1(a) = sqrt(n) G(|a|/n)` gives `max_b|u_1(b)| = sqrt(n) c`,
`c^2 = 1 - q^-2`; and `u_1` is asymptotically standard normal under `pi` (it
is the degree-1 mode, normalised to `E_pi u_1^2 = 1`, and `|a|` concentrates),
so `E_pi|u_1| -> sqrt(2/pi)` and

    eps_a(T)  ->  sqrt( 2 (1 - q^-2) n / pi ) * lambda_1(n)^T             [D]

Three levels, introduced ONE AT A TIME (rule 1) and each checked against the
exact curve before the next: (i) rank-1 truncation with the exact numerical
`u_1`; (ii) the closed-form `u_1`; (iii) the Gaussian limit.  The erf closure
of section C Phase 1 is then an ABLATION rather than an input -- it is a third
approximation (section C 2.8) and this route does not use it.

WHY THE SIGN RULE IS ABSENT.  Section 0.4's free check ("an estimate above the
truth is a bug") is NOT available on an `l1` readout: there is no expansion of
`||w_T||_1` as a non-negative spectral sum.  Section C 2.3b asks for `C/A` in
its place and `C` is not obtainable by any route this project licenses -- that
is a named open hole in `PATTERN.md`, not a detail, and `stage_conditioning`
reports what can be reported instead.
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

from scipy.special import gammaln                                  # noqa: E402
from shared import budget as cap                                   # noqa: E402
from shared import notions as N_                                   # noqa: E402
from families.graphs.complete import chains                        # noqa: E402
from families.graphs.complete import spectral                      # noqa: E402
from families.graphs.complete import eigenvector as ev             # noqa: E402
from families.graphs.complete.ensemble import A1_LICENSED          # noqa: E402,F401

TIE_RTOL = 1e-9
EPS_BAND = (1e-1, 1e-2, 1e-3, 1e-5)
#: `A1_LICENSED` (imported above, from `ensemble.py` where it is declared and
#: justified once for the whole family) is what lets `shared.notions`
#: collapse the strong-notion max onto `{same, mixed}` here -- see that
#: module's docstring for the citation (`lem:palindrome(3)`).


# ------------------------------------------------------------- the curves
def tvd_rows(n, q, sector, tmax):
    """ `TVD_h(T)` for EVERY query weight `h`, on the common grid `1..tmax`.

    NO EARLY STOP AND NO PADDING.  `phase1.sweep_n` stops each row at
    `eps_r < 1e-5` and pads the rest of the grid with that row's last value;
    for a max over rows that is safe at the depths where every row is still
    live and WRONG afterwards, because a frozen row overtakes a live one.  It
    is what produced this family's retracted `h = n/4 + 1` additive argmax
    (`working_notes.md`, this date): at the mixed-sector depth where
    `eps_r = 1e-2` -- which is `T ~ n^2` there, far past where the light rows
    had stopped -- the padded table reported `h = 6, 7, 9, 11, 13, 17` where
    the truth is `h = n-1` by a factor of `5.3e3` to `2.5e4`.

    Every row here is propagated to the same `tmax` in the deviation gauge with
    the reprojection (`PATTERN.md` 0.6 item 6), so the max is over live rows at
    every depth on the grid.
    """
    V = np.zeros((n + 1, tmax))
    for h in range(n + 1):
        W = chains.orbit_transition_sparse(n, h, q, sector)
        lp = chains.log_reference_masses(n, h, q, sector)
        Pi = np.exp(lp)
        lc, le, d = chains.support_gate(n, h, sector, lp)
        if d > 1e-9:
            raise AssertionError(f'support gate failed at n={n} h={h}')
        w = chains.initial_masses(n, h) - Pi
        for t in range(tmax):
            w = W.T @ w
            w -= w.sum()*Pi
            V[h, t] = 0.5*float(np.abs(w).sum())
    return V


def log_pi_label(n, h, q, sector):
    """ `log pi(b)` for a LABEL `b` of weight `h` -- per label, not per class.

    Same-sign: `pi(a) ~ ((q+1)/2)^(n-w) ((q-1)/2)^w` on `b`'s own parity block
    (`A7`: which block matters).  Mixed: `pi(a) ~ (q^2-1)^(n-w)` on the
    complement of the absorbing all-ones label.  Normalised over the class.
    """
    if sector == 'same':
        w = np.arange(h % 2, n + 1, 2).astype(float)
        lp = (n - w)*np.log((q + 1)/2.0) + w*np.log((q - 1)/2.0)
        lm = gammaln(n + 1) - gammaln(w + 1) - gammaln(n - w + 1)
    else:
        w = np.arange(0, n).astype(float)
        lp = (n - w)*np.log(q*q - 1.0)
        lm = gammaln(n + 1) - gammaln(w + 1) - gammaln(n - w + 1)
    tot = lm + lp
    m = tot.max()
    Z = m + np.log(np.exp(tot - m).sum())
    i = int(np.flatnonzero(w == h)[0])
    return float(lp[i] - Z), float(lp.max() - Z)


# ------------------------------------------------- 2.1-2.2 the additive argmax
def stage_argmax(ns, q=2, verbose=True):
    """ `PATTERN.md` section C 2.1-2.2: the additive argmax **in its own
    right**, with tie counts and `pi(argmax)/pi_max`.

    THE TIE COUNT'S UNIT IS QUERY WEIGHTS, and both units are reported.  There
    are `n+1` distinct query rows here (the layer commutes with `S_n`, so `b`
    and `sigma b` give the same curve), so a tie count of `1` means one
    WEIGHT.  In LABELS that same argmax is `C(n,h)`-fold degenerate by
    symmetry -- `1` label at `h = 0`, `n` labels at `h = n-1`.  Naming the unit
    is not pedantry: a route that picks a representative from a symmetry orbit
    is picking, not measuring.

    `pi(argmax)/pi_max` is section 0.6 item 6's coordinate, and here it says
    something the label alone does not: in the same-sign sector the additive
    argmax sits at the TOP of the reference measure (ratio 1), while in the
    mixed sector it sits at `~(q^2-1)^(1-n)`, exponentially deep in the tail --
    which is where that sector's exponentially large amplitude comes from.
    """
    out = []
    for n in ns:
        for sector, mult in (('same', 16), ('mixed', 34)):
            tmax = mult*n
            V = tvd_rows(n, q, sector, tmax)
            ea = 2*V.max(axis=0)
            am = V.argmax(axis=0)
            ties = (V >= (1 - TIE_RTOL)*V.max(axis=0)[None, :]).sum(axis=0)
            rec = dict(n=n, q=q, sector=sector, tmax=tmax, unit='eps_a',
                       eps_unit='2*max_b TVD_b (diamond-norm distance)',
                       tie_unit='query weights h (n+1 of them); the same '
                                'argmax is C(n,h) labels',
                       at=[])
            settle = 1
            for t in range(tmax - 1, -1, -1):
                if am[t] != am[tmax - 1]:
                    settle = t + 2
                    break
            rec['argmax_final'] = int(am[-1])
            rec['settles_at_T'] = settle
            for tgt in EPS_BAND:
                i = np.flatnonzero(ea <= tgt)
                if i.size == 0:
                    continue
                i = int(i[0])
                h = int(am[i])
                lpb, lpm = log_pi_label(n, h, q, sector)
                rec['at'].append(dict(
                    target=tgt, T=i + 1, argmax_h=h,
                    tie_count_weights=int(ties[i]),
                    tie_count_labels=int(round(np.exp(
                        gammaln(n + 1) - gammaln(h + 1) - gammaln(n - h + 1)))),
                    log10_pi_argmax_over_pi_max=(lpb - lpm)/np.log(10.0),
                    eps_a=float(ea[i])))
            out.append(rec)
            if verbose:
                s = ', '.join(f'{a["target"]:.0e}@T{a["T"]}:h={a["argmax_h"]}'
                              f'(ties {a["tie_count_weights"]},'
                              f' log10 pi/pimax '
                              f'{a["log10_pi_argmax_over_pi_max"]:.2f})'
                              for a in rec['at'])
                print(f'  n={n:>3} {sector:>5}: {s}; settles at T='
                      f'{settle}, final h={rec["argmax_final"]}')
    return out


def stage_retraction(ns, q=2, verbose=True):
    """ The padded-argmax artefact, measured so the retraction is a number.

    This family recorded `additive argmax h = n/4 + 1 exactly for n = 20..64`
    in the mixed sector, tagged `[V]`, and drew from it the conclusion that
    complete is "the cleanest possible demonstration" that the additive and
    relative dominant-label claims differ.  Both the measurement and the
    conclusion are withdrawn: the table was read off `phase1.sweep_n`'s PADDED
    array at a depth past where most rows had stopped.  The true argmax is
    `h = n-1` -- the SAME label the relative readout picks -- at every depth
    from `T = 2`.
    """
    out = []
    for n in ns:
        T = int({20: 475, 24: 677, 32: 1189}.get(n, 0)) or int(
            1.16*n*n*np.log(1e2)/np.log(1e2))
        V = np.zeros(n + 1)
        for h in range(n + 1):
            W = chains.orbit_transition_sparse(n, h, q, 'mixed')
            lp = chains.log_reference_masses(n, h, q, 'mixed')
            Pi = np.exp(lp)
            w = chains.initial_masses(n, h) - Pi
            for _ in range(T):
                w = W.T @ w
                w -= w.sum()*Pi
            V[h] = 0.5*float(np.abs(w).sum())
        i = int(V.argmax())
        claimed = n//4 + 1
        rec = dict(n=n, q=q, sector='mixed', T=T, true_argmax_h=i,
                   claimed_argmax_h=claimed, tvd_true=float(V[i]),
                   tvd_claimed=float(V[claimed]),
                   ratio=float(V[i]/V[claimed]))
        out.append(rec)
        if verbose:
            print(f'  n={n} T={T}: true argmax h={i}, retracted claim '
                  f'h={claimed}, wrong by {rec["ratio"]:.2e}x')
    return out


# --------------------------------------- Phase 1: floor-and-plateau, additive
def additive_amplitude(n, q, sector='same', h=0, windows=((1e-4, 1e-1),
                                                          (1e-9, 1e-6))):
    """ `B(n)` = the plateau of `eps_a(T)/lambda_1^T` for one query row.

    `PATTERN.md` 1.1: exact data is data that has passed floor-and-plateau.
    Two windows on purpose -- the shallow one is the deliverable's band and
    sits inside this family's elbow (`D(1) = O(1/n)`, so the handover depth is
    `~2.2x` the depth-to-reach-1e-3); the deep one is what the form is worth.
    """
    lam = spectral.weight_chain_gap(n, q, h % 2)
    W = chains.orbit_transition_sparse(n, h, q, sector)
    lp = chains.log_reference_masses(n, h, q, sector)
    Pi = np.exp(lp)
    w = chains.initial_masses(n, h) - Pi
    Ts, ea = [], []
    for T in range(1, 400*max(n, 4)):
        w = W.T @ w
        w -= w.sum()*Pi
        v = float(np.abs(w).sum())
        Ts.append(T)
        ea.append(v)
        if v < 1e-10:
            break
    Ts, ea = np.array(Ts), np.array(ea)
    out = {}
    for lo, hi in windows:
        m = np.flatnonzero((ea < hi) & (ea > lo))
        if m.size < 5:
            out[hi] = None
            continue
        B = ea[m]/lam**Ts[m]
        out[hi] = dict(window_T=[int(Ts[m[0]]), int(Ts[m[-1]])],
                       B=float(B.mean()),
                       spread=float((B.max() - B.min())/B.mean()))
    return lam, out


def stage_plateau(ns, qs=(2, 3), verbose=True):
    """ Phase 1 for the additive readout: `B(n)` same-sign, at `h = 0`. """
    out = []
    for q in qs:
        for n in ns:
            lam, w = additive_amplitude(n, q)
            if w[1e-6] is None:
                continue
            B = w[1e-6]['B']
            rec = dict(n=n, q=q, sector='same', h=0, lambda_1=lam,
                       B=B, B_over_sqrt_n=B/np.sqrt(n),
                       deep=w[1e-6], shallow=w[1e-1],
                       B_gauss=float(np.sqrt(2*(1 - q**-2.0)*n/np.pi)))
            out.append(rec)
            # The gate is `1e-4`; the FINDING is the trend under it, which is
            # the elbow closing -- 2.3e-5 at n=16 down to 3.8e-8 at n=128 at
            # q=2.  A window that has not flattened is not exact data
            # (`PATTERN.md` 1.1), and the shallow window is reported beside it
            # precisely because it has NOT flattened: it is the deliverable's
            # band and it sits inside this family's elbow.
            assert w[1e-6]['spread'] < 1e-4, \
                f'eps_a/lambda^T is not flat at n={n} q={q}: not exact data'
            if verbose:
                print(f'  q={q} n={n:>4}: B={B:9.5f}  B/sqrt(n)='
                      f'{rec["B_over_sqrt_n"]:.6f}  (derived limit '
                      f'{np.sqrt(2*(1 - q**-2.0)/np.pi):.6f})  spread deep '
                      f'{w[1e-6]["spread"]:.1e} / shallow '
                      f'{w[1e-1]["spread"]:.1e}')
    return out


# -------------------------------------- 2.5 / 2.7: the amplitude, three levels
def l1_amplitude(n, q, parity=0, form=False):
    """ `max_b|u_1(b)| * E_pi|u_1|` on the same-sign weight chain.

    `form=False` uses the exact numerical eigenvector (`eigenvector.shoot`,
    the route with no tail wall); `form=True` uses this family's derived
    closed form `u_1(a) = sqrt(n) G(|a|/n)`, renormalised on the same discrete
    measure so that the only thing being tested is the SHAPE.
    """
    lam, v, h, lpb, mm = ev.exact_mode(n, q, parity, j=1)
    Pi = np.exp(lpb)
    if form:
        v = np.sqrt(n)*ev.G(h/float(n), q)
        v = v/np.sqrt((Pi*v*v).sum())
    e_abs = float((Pi*np.abs(v)).sum())
    return lam, float(np.abs(v).max()), e_abs, float(mm)


def stage_derived(ns, qs=(2, 3), verbose=True):
    """ 2.5 then 2.7, one approximation at a time, checked against 1.1.

    Level (i) rank-1 truncation with the EXACT numerical `u_1`; level (ii) the
    closed-form `u_1`; level (iii) the Gaussian limit `E_pi|u_1| -> sqrt(2/pi)`
    and `max_b|u_1| -> sqrt(n) c`.  Level (iv) is the erf CLOSURE, carried here
    only as the ablation section C 2.8 asks for -- it is not on the derivation
    path.

    Residuals are quoted in LAYERS, the deliverable's currency:
    `ln(B_hat/B) / ln(1/lambda_1)`.  Section 0.4's sign check is unavailable on
    this readout and is deliberately not run.
    """
    out = []
    for q in qs:
        for n in ns:
            lam, w = additive_amplitude(n, q)
            if w[1e-6] is None:
                continue
            B = w[1e-6]['B']
            lam_e, umax, eabs, mm = l1_amplitude(n, q, 0, form=False)
            _, umax_f, eabs_f, _ = l1_amplitude(n, q, 0, form=True)
            c = np.sqrt(1 - q**-2.0)
            levels = dict(
                exact_u1=umax*eabs,
                form_u1=umax_f*eabs_f,
                closed_form=np.sqrt(n)*c*np.sqrt(2/np.pi))
            # THE ERF CLOSURE IS NOT A FOURTH THING -- it is level (iii)'s
            # Gaussian step reached by another argument, and that is an
            # identity rather than a coincidence.  `eps_a = 2 erf(sqrt(D(2T)/2)
            # /2)` with `D = A lambda^s` has small-argument limit
            # `sqrt(2A/pi) lambda^T = max_b|u_1(b)| sqrt(2/pi) lambda^T`, since
            # `A = max_b u_1(b)^2` on the diagonal.  So the closure replaces
            # `E_pi|u_1|` by `sqrt(2/pi)` and changes nothing else.  Carried
            # with the EXACT `max_b|u_1|` so that it isolates exactly that one
            # substitution (section C 2.8: the closure is a third
            # approximation, and this is it, alone).
            levels['erf_closure'] = umax*np.sqrt(2/np.pi)
            g = np.log(1.0/lam)
            rec = dict(n=n, q=q, B_exact=B, lambda_1=lam,
                       shoot_mismatch=mm,
                       levels={k: float(v) for k, v in levels.items()},
                       ratio={k: float(v/B) for k, v in levels.items()},
                       layers={k: float(np.log(v/B)/g)
                               for k, v in levels.items()})
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>4}: B={B:9.5f}  '
                      + '  '.join(f'{k}={rec["ratio"][k]:.6f}'
                                  f'({rec["layers"][k]:+.3f}L)'
                                  for k in ('exact_u1', 'form_u1',
                                            'erf_closure', 'closed_form')))
    return out


# --------------------------------------------- additive_strong: the mixed half
def mixed_curve(n, q, h=None, tmax=None):
    """ `eps_a(T)` for one mixed-sector query row, deviation gauge, reprojected.
    """
    h = n - 1 if h is None else h
    W = chains.orbit_transition_sparse(n, h, q, 'mixed')
    lp = chains.log_reference_masses(n, h, q, 'mixed')
    Pi = np.exp(lp)
    w = chains.initial_masses(n, h) - Pi
    Ts, ea = [], []
    for T in range(1, (tmax or 40*n) + 1):
        w = W.T @ w
        w -= w.sum()*Pi
        v = float(np.abs(w).sum())
        Ts.append(T)
        ea.append(v)
        if v < 1e-13:
            break
    return np.array(Ts), np.array(ea)


def mixed_slope(n, q, lo=1e-9, hi=1e-13):
    """ `(b, T_0, residual, lambda_1)` of `eps_a^mixed(T) = lambda_1^T b
    (T - T_0)`, by a RELATIVE-weighted least squares of `B(T) = eps_a/lam^T`
    against `a + bT` on the window `eps_a in (hi, lo)`.

    THE WINDOW IS PART OF THE MEASUREMENT AND IT MOVED (2026-09-01).  It was
    `eps_a in (1e-13, 1e-5)`, whose upper end is still inside the two-mode
    form's own error: the neglected term is `O((T delta)^2)` and the residual
    there tracked the splitting `delta` (`1.9e-2` at `n = 16`, where `delta` is
    `7.2e-4`).  Deepening the window to `1e-9` drops the residual to `1e-11` at
    `n >= 32`, at every `q`, and moves `b` by under `1e-6` relative there.  It
    moves `b` by `5%` at `n = 16` and `0.6%` at `n = 20` -- which is the whole
    reason those two rows were being dropped by hand.  Both windows are
    recorded per row so the change is visible rather than silent.

    The weight is `1/B` so that the reported residual and the fit minimise the
    same thing; unweighted, the fit chases the top of the window, where `B`
    is largest, and reports a residual dominated by the first point. """
    lam = spectral.weight_chain_gap(n, q, 0)
    Ts, ea = mixed_curve(n, q)
    B = ea/lam**Ts
    m = np.flatnonzero((ea < lo) & (ea > hi))
    if m.size < 10:
        raise ValueError(f'n={n} q={q}: only {m.size} depths in the fit window')
    T = Ts[m].astype(float)
    w = 1.0/B[m]
    a, b = np.linalg.lstsq((np.vstack([np.ones(T.size), T]).T)*w[:, None],
                           B[m]*w, rcond=None)[0]
    return (float(b), float(-a/b),
            float(np.abs((a + b*T)/B[m] - 1).max()), float(lam))


def stage_mixed_conditioning(cases=((32, 2), (64, 2), (32, 5), (64, 5)),
                             eps=(1e-13, 1e-9, 1e-6), verbose=True):
    """ **`b` IS WELL CONDITIONED WHERE THE SPLITTING IT IS MADE OF IS NOT.**
    The one check this row needed and did not have.

    `b = delta E_pi|u_bulk|/sqrt(pi(shell))` is a product of a `Theta(q^-n)`
    splitting and a `Theta(q^n)` amplitude, and at `n = 64` the splitting is
    thirty decades under the float64 floor -- so the obvious objection to every
    `b` on this row is that it is rounding noise.  It is not, and the reason is
    that `b` is not COMPUTED that way: `mixed_curve` propagates class masses,
    where nothing is exponential, and the factorisation into `delta` times an
    amplitude is a statement about the eigenbasis rather than about the route.

    Measured: perturb the lumped kernel's off-diagonals by a relative `eps`
    (renormalising rows), and compare the refitted `b` against `eigh`'s
    splitting on the same perturbed matrix.

      * at `eps = 1e-13` the measured splitting is DESTROYED -- it comes back
        `0.0`, `5.2e-8`, `1.4e-7` on three seeds where the true value is
        `1e-18` (`q=2, n=64`) or `1e-41` (`q=5, n=64`) -- while `b` moves by
        `<= 8e-12` relative;
      * `b`'s sensitivity is LINEAR in `eps` with a condition number of order
        `10`: `1e-6` moves it by `1e-5`.

    So `b` is a well-conditioned functional of the kernel and the numbers on
    this row are real at every `n` reached, and separately: **do not read
    `eigh`'s splitting at these sizes as a splitting** -- invert `b` for it
    instead (`mixed_eigenvector.splitting_tunnelling`). """
    from scipy import sparse
    out = []
    for n, q in cases:
        b0 = mixed_slope(n, q)[0]
        W0 = chains.orbit_transition(n, n - 1, q, 'mixed')
        rec = dict(n=n, q=q, b_unperturbed=b0, perturbations=[])
        for e in eps:
            bs, ds = [], []
            for seed in (1, 2, 3):
                rng = np.random.default_rng(seed)
                W = W0.copy()
                off = ~np.eye(W.shape[0], dtype=bool)
                W[off] *= 1.0 + e*rng.standard_normal(W[off].shape)
                np.fill_diagonal(W, 0.0)
                np.fill_diagonal(W, 1.0 - W.sum(axis=1))
                lam = spectral.weight_chain_gap(n, q, 0)
                Wc = sparse.csr_matrix(W)
                lp = chains.log_reference_masses(n, n - 1, q, 'mixed')
                Pi = np.exp(lp)
                w = chains.initial_masses(n, n - 1) - Pi
                Ts, eav = [], []
                for T in range(1, 40*n + 1):
                    w = Wc.T @ w
                    w -= w.sum()*Pi
                    v = float(np.abs(w).sum())
                    Ts.append(T)
                    eav.append(v)
                    if v < 1e-13:
                        break
                Ts, eav = np.array(Ts), np.array(eav)
                Bv = eav/lam**Ts
                msk = np.flatnonzero((eav < 1e-9) & (eav > 1e-13))
                Tv = Ts[msk].astype(float)
                wt = 1.0/Bv[msk]
                aa, bb = np.linalg.lstsq(
                    (np.vstack([np.ones(Tv.size), Tv]).T)*wt[:, None],
                    Bv[msk]*wt, rcond=None)[0]
                bs.append(float(bb))
                ev = np.sort(np.linalg.eigvals(W).real)[::-1]
                ds.append(float(ev[2] - ev[3]))
            rec['perturbations'].append(dict(
                eps=e, b_values=bs,
                b_max_rel_move=float(max(abs(x/b0 - 1) for x in bs)),
                eigh_splittings=ds))
            if verbose:
                print(f'  n={n:>3} q={q} eps={e:.0e}: b moves '
                      f'{max(abs(x/b0-1) for x in bs):.1e} relative; eigh '
                      f'splitting reads '
                      + ' '.join(f'{d:.2e}' for d in ds))
        out.append(rec)
        assert rec['perturbations'][0]['b_max_rel_move'] < 1e-9, \
            f'n={n} q={q}: b is NOT robust to a 1e-13 kernel perturbation'
    return out


def stage_mixed(ns, qs=(2, 3), verbose=True):
    """ `additive_strong` = the max over sectors, and the mixed sector is it.

    THE FINDING IS THAT THE SHAPE IS NOT `amplitude x lambda^T`.  Mixed is
    `PATTERN.md` 0.3's third case here: `lambda_1(mixed) = lambda_1(same,even)`
    and `lambda_2(mixed) = lambda_1(same,odd)` exactly, so the cluster's inner
    splitting IS the parity-block splitting, `Theta(q^-n)` -- `7.2e-4` at
    `n = 16`, `3.1e-8` at `32`, `7.8e-13` at `48`, float64 noise by `64`.  The
    two modes carry nearly opposite coefficients at this label, so the `l1`
    readout of their sum is a near-cancellation whose residual GROWS with
    depth, and

        eps_a^mixed(T)  =  lambda_1(n)^T * b(n) * (T - T_0(n))

    over every accessible depth (`T << 1/delta = Theta(q^n)`).  That is exactly
    the shape `PATTERN.md` 2.3 names for an unresolved cluster,
    `lambda^T (delta + c eps T)`, and its local-rate signature
    `rho(T) = lambda (1 + 1/(T - T_0))` is checked here as an INDEPENDENT
    identity rather than as a fit: it is a one-line prediction with no freedom
    left in it once `b` and `T_0` are fixed by a least squares on a different
    quantity.

    Two consequences worth separating:

      * **No single amplitude constant exists**, and fitting one is
        `perfect_matching`'s `kappa`: `eps_a/lambda_1^T` runs a factor of `3.4`
        at `n = 32` over the window a fit would be taken on, and the digits of
        the fit would record the window, not the object.  Diagnosed rather than
        fitted around.
      * **The depth-to-reach is `Theta(n log n)`, not `Theta(n^2)`.**  The
        `1.16 n^2` on record for this sector is the RELATIVE strong error,
        whose amplitude is `Theta(q^n)`; the additive error is bounded by `2`
        by definition and carries only the linear factor, so the two notions
        scale differently in kind in this sector.  Measured
        `T(eps_a = 1e-3) = 173, 274, 379, 595` at `n = 16, 24, 32, 48`.

    `b` IS NOW DERIVED, `T_0` IS STILL `[F]` (2026-09-01).  The shape is `[D]`
    from the rank-2 structure and `[V]` by the local-rate identity.  The slope
    is `[D]` too, by a two-level tunnelling argument on this sector's cluster
    (`mixed_eigenvector.b_tunnelling`, `stage_tunnelling`, `stage_b_derived`):

        b(n) = dn[n-1] |u_bulk(n-2)| E_pi|u_bulk| / lambda_1
             -> c_q sqrt(n),   c_q = 2 (q^2-1)^{5/2} sqrt(2/pi) / (q^2 (q^2+1))

    -- `1.24378 / 3.20961 / 5.11245 / 6.92763` at `q = 2,3,4,5`, no fitted
    constant, `b_derived/b_fit = 1 + O(1/n)` measured at all four `q` over
    `n = 24..256`.  Two exponentials cancel inside it: the splitting
    `lambda_1-lambda_2 = 2 sqrt(pi(shell)) dn[n-1] |u_bulk(n-2)|` is
    `Theta(n q^-n)` and the trap amplitude `1/sqrt(pi(shell))` is `Theta(q^n)`,
    so `b` itself has nothing exponential in it -- which is why it is
    measurable at `n = 256` where the splitting is thirty decades under the
    float64 floor (`stage_mixed_conditioning`).

    **A `sqrt(pi/2)` reading of `c_2` is refuted, and by the flatness test
    rather than by decimals.**  `sqrt(pi/2) = 1.25331` sits `0.8%` above
    `c_2 = 1.24378` and inside the residual of a `sqrt(n)(c + d/n)` fit taken
    on `n <= 64`.  With `c_2` the deficit `n(1 - b/(c sqrt n))` is flat at
    `7.40 -> 7.17` over `n = 24..256`; with `sqrt(pi/2)` it drifts
    `7.52 -> 9.07`.

    `T_0` remains `[F]`: it is `-1/b` plus the trap direction's near-shell
    tail, which is the `O(sqrt(kappa_q/n))` piece
    `mixed_eigenvector.stage_additive_shape` names and does not close.
    """
    from families.graphs.complete import mixed_eigenvector as mev
    out = []
    for q in qs:
        for n in ns:
            lam = spectral.weight_chain_gap(n, q, 0)
            lam_o = spectral.weight_chain_gap(n, q, 1)
            Ts, ea = mixed_curve(n, q)
            B = ea/lam**Ts
            b, T0, fit_res, _ = mixed_slope(n, q)
            b_sh, T0_sh, res_sh, _ = mixed_slope(n, q, lo=1e-5)
            m = np.flatnonzero((ea < 1e-9) & (ea > 1e-13))
            i = int(m[-2])
            lr = float(ea[i + 1]/ea[i])
            lr_pred = float(lam*(1 + 1.0/(Ts[i] - T0)))
            lpb, lpm = log_pi_label(n, n - 1, q, 'mixed')
            b_der = mev.b_tunnelling(n, q, True)
            c_q = mev.c_additive(q)
            rec = dict(n=n, q=q, sector='mixed', h=n - 1,
                       lambda_1=lam, lambda_2=lam_o,
                       splitting_eigh=float(lam - lam_o),
                       splitting_tunnelling=mev.splitting_tunnelling(n, q),
                       window_T=[int(Ts[m[0]]), int(Ts[m[-1]])],
                       window_eps_a=[1e-13, 1e-9],
                       b=float(b), T_0=T0, fit_residual=fit_res,
                       b_shallow_window=b_sh, T_0_shallow_window=T0_sh,
                       fit_residual_shallow_window=res_sh,
                       b_derived=float(b_der),
                       b_derived_over_fit=float(b_der/b),
                       c_q=float(c_q),
                       b_over_c_q_sqrt_n=float(b/(c_q*np.sqrt(n))),
                       rank1_B_range=[float(B[m].min()), float(B[m].max())],
                       rank1_B_factor=float(B[m].max()/B[m].min()),
                       local_rate=lr, local_rate_predicted=lr_pred,
                       local_rate_reldiff=float(abs(lr/lr_pred - 1)),
                       log10_pi_argmax_over_pi_max=(lpb - lpm)/np.log(10.0))
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>3}: b={b:9.5f} (derived '
                      f'{b_der:9.5f}, ratio {b_der/b:.5f})  T_0={T0:7.2f}  '
                      f'fit residual {fit_res:.1e} on T={rec["window_T"]};  '
                      f'b/(c_q sqrt n) = {b/(c_q*np.sqrt(n)):.5f};  a '
                      f'constant amplitude would have to cover a factor '
                      f'{rec["rank1_B_factor"]:.2f};  local rate '
                      f'{lr:.9f} vs predicted {lr_pred:.9f}')
    return out


def stage_strong_max(ns, q=2, verbose=True):
    """ `additive_strong = max(same-sign, mixed)` -- which sector, and from
    what depth.  A max over sectors is not a sector you may assume.

    THE SAME-SIGN SIDE IS NOW A GENUINE MAX OVER ALL `n+1` WEIGHTS, not the
    `h = 0` row alone.  `h = 0` is that sector's own additive argmax only
    from `T = settles_at_T` on (`stage_argmax`'s own field: `T = 25/44/64/109`
    at `n = 16/24/32/48`) -- before that the true same-sign max sits at a
    DIFFERENT weight and the old `h = 0` propagation was a LOWER BOUND on the
    sector, not its value.  So the cross-sector comparison used to read
    `mixed_curve` against a lower bound from `T = 1`.  Auditor finding
    F-C1.5/F-C1.9(3): `reference/additive.json:strong_max[n=48]
    .mixed_wins_from_T` was recorded `1` where the true value is `2`, and at
    `n = 64, 80` (added to this grid here) it is `8` and `6` respectively --
    the same-sign sector genuinely attains the additive strong max at
    `T = 1..7` when `n = 64`.  **Blast radius: that field only** -- mixed
    dominates by `105x`-`1011x` at every depth an `eps_a` number is actually
    quoted (`ratio_at_1e_3` below), so no other field in this file, and no
    form or figure reading `mixed_curve` at depth, moves.

    Both the same-sign row-max and the cross-sector max are taken through
    `shared.notions.additive_error`, with `A1_LICENSED` (declared above)
    passed explicitly, rather than re-implemented as a local `ratio > 1` --
    that is what makes the A1 declaration load-bearing: if A1 were not
    licensed here, this call would raise instead of silently comparing two
    sectors that had not been shown collapsible.
    """
    out = []
    for n in ns:
        Tm, em = mixed_curve(n, q)                    # eps_a, h = n-1 only
        tmax = len(Tm)
        V = tvd_rows(n, q, 'same', tmax)               # TVD_h(T), every h
        rows_same = np.arange(n + 1)
        es = np.empty(tmax)
        cross_val = np.empty(tmax)
        for t in range(tmax):
            es[t] = N_.additive_error(
                {'same': V[:, t]}, {'same': rows_same}, strong=False)
            cross_val[t] = N_.additive_error(
                {'same': V[:, t], 'mixed': np.array([em[t]/2.0])},
                {'same': rows_same, 'mixed': np.array([0])},
                strong=True, sector_collapse_licensed=A1_LICENSED)
        assert np.allclose(cross_val, np.maximum(es, em)), (
            'shared.notions.additive_error disagrees with a bare max(es,em) '
            'at n=%d -- the cross-sector call is not doing what this stage '
            'assumes.' % n)
        same_argmax_h = V.argmax(axis=0)
        peak_ratio = V.max(axis=0)/np.maximum(V[0], 1e-300)
        peak = int(np.argmax(peak_ratio))
        mixed_wins = em > es
        cross = int(np.flatnonzero(mixed_wins)[0] + 1) if mixed_wins.any() \
            else None
        rec = dict(n=n, q=q, mixed_wins_from_T=cross,
                   a1='theorem, lem:palindrome(3), i.i.d. layers, every '
                      'depth (A1_LICENSED above)',
                   cross_sector='shared.notions.additive_error, both '
                                'sectors genuine (same-sign: max over all '
                                'n+1 weights via tvd_rows; mixed: h=n-1 row)',
                   same_argmax_h_at_T1=int(same_argmax_h[0]),
                   same_max_over_h0_peak=float(peak_ratio[peak]),
                   same_max_over_h0_peak_at_T=peak + 1,
                   same_max_over_h0_peak_h=int(same_argmax_h[peak]),
                   ratio_at_1e_3=float((em/es)[int(np.flatnonzero(
                       em <= 1e-3)[0])]) if (em <= 1e-3).any() else None,
                   T_mixed_1e_3=int(np.flatnonzero(em <= 1e-3)[0] + 1)
                   if (em <= 1e-3).any() else None,
                   T_same_1e_3=int(np.flatnonzero(es <= 1e-3)[0] + 1)
                   if (es <= 1e-3).any() else None)
        out.append(rec)
        if verbose:
            print(f'  n={n:>3}: mixed exceeds same-sign from T='
                  f'{cross}; same-sign own max/h=0 peaks at '
                  f'{rec["same_max_over_h0_peak"]:.4f} (T='
                  f'{rec["same_max_over_h0_peak_at_T"]}, h='
                  f'{rec["same_max_over_h0_peak_h"]}); T to eps_a=1e-3 is '
                  f'{rec["T_same_1e_3"]} (same) / {rec["T_mixed_1e_3"]} '
                  f'(mixed), ratio {rec["T_mixed_1e_3"]/rec["T_same_1e_3"]:.3f}')
    return out


# ------------------------------------------------ section C 2.3b, as far as it goes
def stage_conditioning(ns, q=2, verbose=True):
    """ Section C 2.3b asks for `C/A` beside every number this notion
    produces, and `C` is NOT OBTAINABLE by a route this project licenses --
    that is a named open hole in `PATTERN.md`, with the Theorist, not a detail
    to substitute a proxy for.  So: report `A`, report the rank `r` and the
    `g_out(r)` that justifies it, and say plainly what is missing.

    Reported per sector because the rank differs by sector here.
    """
    out = []
    for n in ns:
        ee = ev.block_eigenvalues(n, q, 0, k=3)
        eo = ev.block_eigenvalues(n, q, 1, k=3)
        lam_e, lam_o = float(ee[1]), float(eo[1])
        g_out_same = 1.0 - float(ee[2])/lam_e
        D_same = np.log(lam_e/float(ee[2]))/np.log(1.0/lam_e)
        # mixed: the cluster is {lam_e, lam_o}; the first mode below it is the
        # larger of the two blocks' lambda_2.
        below = max(float(ee[2]), float(eo[2]))
        g_out_mixed = 1.0 - below/lam_e
        D_mixed = np.log(lam_e/below)/np.log(1.0/lam_e)
        rec = dict(n=n, q=q,
                   same=dict(r=1, lambda_1=lam_e, lambda_next=float(ee[2]),
                             g_out=g_out_same, D=float(D_same),
                             A='sqrt(n) c * E_pi|u_1| -> sqrt(2(1-q^-2)n/pi)',
                             C_over_A='not computable by a licensed route '
                                      '(PATTERN.md C 2.3b, open)'),
                   mixed=dict(r=2, lambda_1=lam_e, lambda_2=lam_o,
                              g_in=float(lam_e - lam_o)/lam_e,
                              lambda_next=below, g_out=g_out_mixed,
                              D=float(D_mixed),
                              A='C(n)[lam_e^T - lam_o^T]/lam_e^T, not a '
                                'constant over any accessible window',
                              C_over_A='not computable by a licensed route '
                                       '(PATTERN.md C 2.3b, open)'))
        out.append(rec)
        if verbose:
            print(f'  n={n:>4}: same r=1 g_out={g_out_same:.5f} D={D_same:.4f}'
                  f' | mixed r=2 g_in={rec["mixed"]["g_in"]:.3e} '
                  f'g_out={g_out_mixed:.5f} D={D_mixed:.4f}')
    return out


def main():
    t0 = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, 'reference'), exist_ok=True)
    path = os.path.join(here, 'reference', 'additive.json')
    # PREDICT (rule 16), derived from the stage list rather than written by
    # hand (Phase 0's "enumerate the stages, then cost each one").  The unit is
    # a sparse matvec on an (h+1)(n-h+1)-state orbit chain, ~5 nnz per state.
    # THE RATE IS RE-MEASURED ON THIS FAMILY AND ON THIS LOOP (Phase 0: do not
    # transplant a cost constant).  The first version of this line carried
    # 3e6 state-depths/s from a dense-matvec loop and predicted 99 s against a
    # measured 10.1 s -- 9.8x high, which `shared.budget` calls a defect in the
    # cost model and which is reported rather than quietly corrected.  The
    # measured rate for THIS loop is ~3e7/s.
    def rows_cost(ns_, mult):
        return sum(mult*n*sum((h + 1)*(n - h + 1) for h in range(n + 1))
                   for n in ns_)
    ARG = [4, 6, 8, 12, 16, 24, 32, 48, 64]
    ARG3 = [8, 16, 24, 32]
    RET = [20, 24, 32]
    PLA = [16, 24, 32, 48, 64, 96, 128]
    MIX = [16, 20, 24, 32, 40, 48, 64]
    STRONG = [16, 24, 32, 48, 64, 80]
    work = (rows_cost(ARG, 16) + rows_cost(ARG, 34)          # stage_argmax
            + rows_cost(ARG3, 16) + rows_cost(ARG3, 34)      # ... at q = 3
            + sum(475*(n + 1)*((n//2 + 1)**2) for n in RET)  # stage_retraction
            + 2*sum(400*n*(n + 1) for n in PLA)              # plateau (2 q)
            + 2*sum(400*n*(n + 1) for n in PLA)              # derived reruns
            + 2*sum(40*n*2*n for n in MIX)                   # stage_mixed
            + 2*sum(40*n*2*n for n in MIX)                   # ... its 2 windows
            + 9*sum(40*n*2*n for n in [32, 64, 32, 64])      # conditioning
            + rows_cost(STRONG, 16))     # strong_max, now `tvd_rows` over
                                          # all h (F-C1.5), not the h=0 row
    print(f'PREDICT: {work:.3g} state-depths over all eight stages; at the '
          f'~3e7/s this loop sustains, ~{work/3e7:.0f} s. Project cap is '
          f'120 s (shared.budget.CAP_SECONDS reads {cap.CAP_SECONDS:.0f} and '
          f'is NOT the constraint being measured against).')
    res = {}
    deadline = cap.hard_cap()
    try:
        print('\n2.1-2.2 -- the ADDITIVE argmax, its own claim, both sectors')
        res['argmax'] = stage_argmax(ARG)
        print('\n   the same table at q = 3 (rule 21: vary q before adding '
              'digits -- a dominant-label claim checked at one q is a claim '
              'about that q)')
        res['argmax_q3'] = stage_argmax(ARG3, q=3)
        print('\nthe retracted h = n/4+1 argmax, measured as an artefact')
        res['retraction'] = stage_retraction(RET)
        print('\nPhase 1 -- floor-and-plateau on eps_a; B(n) same-sign')
        res['plateau'] = stage_plateau(PLA)
        print('\n2.5/2.7 -- the amplitude from u_1, three levels + the erf '
              'ablation')
        res['derived'] = stage_derived(PLA)
        print('\nadditive_strong -- the mixed sector, r = 2, two-mode form')
        res['mixed'] = stage_mixed(MIX)
        print('\nis b conditioned? perturb the kernel where the splitting '
              'is already gone')
        res['mixed_conditioning'] = stage_mixed_conditioning()
        print('\nadditive_strong -- which sector attains the max, and from '
              'what depth')
        res['strong_max'] = stage_strong_max([16, 24, 32, 48, 64, 80])
        print('\nsection C 2.3b -- what can be reported in place of C/A')
        res['conditioning'] = stage_conditioning([16, 32, 64, 128])
    finally:
        cap.clear_cap()
        with open(path, 'w') as f:
            json.dump(dict(family='graphs/complete', q=2,
                           generated_by='families/graphs/complete/additive.py',
                           unit='eps_a = 2 max_b TVD_b (diamond-norm '
                                'distance); NOT the TVD',
                           eps_unit='eps_a',
                           cost_seconds=round(time.time() - t0, 2),
                           **res), f, indent=1)
    print(f'\nwrote {path}  ({time.time() - t0:.1f} s)')


if __name__ == '__main__':
    main()
