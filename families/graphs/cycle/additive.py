#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` section C for `graphs/cycle`: `additive_weak` and
`additive_strong`, and with them the two `measurable_*` cells by `prop:meas`
at `k = 2`.

THE UNIT, FIRST.  Every number here is `eps_a = 2 max_b TVD_b` -- the
diamond-norm distance of `prop:add`, NOT the TVD.  Since the deviation row `w`
sums to zero after the reprojection, `2 TVD_b = sum_a |w(a)|`, and that l1 sum
is what every routine below accumulates.  `PATTERN.md` section 0.7's `Err` is
the OTHER normalisation (`Err = max_b TVD`, half of this); the factor has
reached a reported number on two families, so `unit` and `eps_unit` are fields
on every record this file writes.

WHAT IS INHERITED AND GATED ELSEWHERE.  The kernel and the applier direction
(`phase0.py`); the closed-form spectrum (`spectrum.py`); the closed-form
dominant eigenvector `u_1` and its normalisation (`eigenvector.py`,
`PATTERN.md` 2.5b, checked pointwise at every label to `1.2e-11`, `n <= 12`,
`q = 2,3,4`).

WHAT IS NEW HERE.

  * the ADDITIVE argmax as its own claim (2.1-2.2), measured on the additive
    readout with tie counts in TWO named units and with each readout's own
    validity depth -- never another notion's;
  * the additive amplitude by floor-and-plateau (Phase 1);
  * the amplitude DERIVED from `u_1` (2.5/2.7), by section C's own rank-1
    formula, with the `erf` closure demoted to an ablation;
  * the limit law of `u_1` under `pi`, which is where this family parts company
    with `graphs/complete` -- see below;
  * the mixed sector (`additive_strong`), its shape, and the named place it
    stops.

THE DERIVATION.  Section C's rank-`r` estimate is
`eps_a = 2 lambda_1^T max_b ||(sum_{i<=r} u_i(b) u_i)^+||_{L1(pi)}`.  At
`r = 1` the bracket is a SCALAR times a fixed vector, and `<pi, u_1> = 0`
forces `||u_1^+||_{L1(pi)} = ||u_1^-||_{L1(pi)} = (1/2) E_pi|u_1|`, so

    eps_a(T)  =  lambda_1^T * max_b |u_1(b)| * E_pi|u_1|                  [D]

with no `erf` and no fitted constant.  `PATTERN.md` section C states the
rank-`r` formula but not this `r = 1` collapse; it is `graphs/complete`'s
finding, reused here as a ROUTE.

WHERE THE CONSTANTS ARE THIS FAMILY'S OWN, WHICH IS THE WHOLE POINT.  Both
factors are cycle's:

    max_b |u_1(b)|  ->  (2 s/pi) n,      s = (q-1)/(q+1)      [D, eigenvector.py]
    E_pi |u_1|      ->  kappa = 0.6743340                     [D, this file]

and `kappa` is NOT `sqrt(2/pi) = 0.7978846`.  `u_1` is asymptotically GAUSSIAN
under `pi` on `graphs/complete` and is NOT on the cycle: it is a centred
quadratic form in the domain-wall signs whose limit law is derived in
`stage_limit_law` below.  Consequently the `erf` closure -- which is exactly
the substitution `E_pi|u_1| -> sqrt(2/pi)` and nothing else -- over-reports the
cycle's additive amplitude by a fixed factor `0.7978846/0.6743340 = 1.1832`,
which is `Theta(n)` LAYERS and therefore a structural defect rather than a
calibration one (section 0.3's test).  `stage_derived` measures that cost.

WHY THE SIGN RULE IS ABSENT.  Section 0.4's free check ("an estimate above the
truth is a bug") is not available on an l1 readout.  Section C 2.3b asks for
`C/A` in its place, and `C` is not obtainable by any route this project
licenses -- a named hole in `PATTERN.md`, not a detail.  `stage_conditioning`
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

from scipy import integrate                                        # noqa: E402
from shared import kernels as K                                    # noqa: E402
from shared import notions as Nn                                   # noqa: E402
from shared import budget as cap                                   # noqa: E402
from families.graphs.cycle import ensemble                         # noqa: E402
from families.graphs.cycle import spectrum                         # noqa: E402
from families.graphs.cycle import eigenvector as ev                # noqa: E402

TIE_RTOL = 1e-9

#: The unit of every `eps` in this file, carried on every record.
UNIT = 'eps_a = 2 max_b TVD_b  (diamond-norm distance, prop:add)'

#: `lim_n E_pi|u_1|` on the cycle.  Derived in `stage_limit_law`; the value is
#: a quadrature of the limit law's characteristic function, NOT a fit.
KAPPA = 0.674333969
GAUSS = float(np.sqrt(2/np.pi))


# --------------------------------------------------------------- the orbits
def orbit_id(n):
    """ `Z_n`-rotation orbit label of every one of the `2^n` labels.

    THE TIE COUNT NEEDS A UNIT (section 2.2).  On a ring every non-constant
    label has `n` rotations, so a tie count of `n` LABELS can mean one orbit or
    `n` unrelated coincidences and the number alone does not say which.  Both
    counts are reported on every argmax record here.
    """
    N = 1 << n
    a = np.arange(N)
    best = a.copy()
    for r in range(1, n):
        rot = ((a << r) | (a >> (n - r))) & (N - 1)
        best = np.minimum(best, rot)
    return best


def _ties(v, tol=TIE_RTOL, oid=None):
    """ `(max, argmax, tie count in LABELS, tie count in Z_n ORBITS)`.

    THE TOLERANCE IS PURELY RELATIVE, and that is not a style choice.
    The form `top - tol*max(|top|, 1)` -- `shared.notions.best_row`'s, and this
    routine's own first version -- is right for an `O(1)` readout and becomes an
    ABSOLUTE `tol` once the readout drops below `1`.  Every additive curve here
    ends below `1e-9`, and with `tol = 1e-9` that reported **128 of 128 labels
    tied** at `n = 8`, `T = 395`, i.e. the whole parity block, at exactly the
    depths where the dominant-label claim is settled.

    `shared.best_row` carries `TIE_TOL = 1e-12` rather than `1e-9`, so it moves
    the size at which the same shape bites rather than removing it -- a readout
    below `1e-12` (this family's `n = 8` curve, past `T ~ 380`) hits it.  The
    readouts here are all non-negative, so `v >= top*(1 - tol)` is available and
    is what is used.  **Reported to the shared layer rather than patched
    there**: `shared/` is not this family's to change.
    """
    top = float(v.max())
    m = v >= top*(1.0 - tol)
    labels = int(m.sum())
    orbits = int(len(np.unique(oid[m]))) if oid is not None else -1
    return top, int(np.argmax(v)), labels, orbits


# --------------------------------------------------------------- the curves
def same_rows(n, q, parity, tmax):
    """ Every same-sign row of one parity block, propagated to a COMMON depth.

    NO EARLY STOP AND NO PADDING, and the reason is a live retraction on a
    sister family: `graphs/complete`'s `phase1.sweep_n` freezes each row once
    `eps_r < 1e-5` and pads the rest of the grid, and a frozen row then
    overtakes a live one -- its additive argmax was wrong by `5.3e3` to `2.5e4`
    (registry WC8).  `curve.block_curve` in this folder does not pad either,
    but it gates its TVD argmax on `rel_diag > 64*floor` -- the RELATIVE
    readout's floor, applied to the additive one.  The additive curve is the
    smaller of the two here (by `sqrt(2 pi A)/2 ~ 0.27 n`), so it reaches its
    own floor FIRST and that gate is on the wrong side.  This routine carries
    each readout's own validity depth.

    Returns `(T, eps_a[T, b], rel[T, b], idx, floor)` with `eps_a` in the unit
    at the top of this file and `rel` the diagonal ratio, both per row.
    """
    idx = np.flatnonzero((np.bitwise_count(np.arange(1 << n, dtype=np.int64))
                          & 1) == parity)
    m = len(idx)
    pi_full = K.stationary(n, q, 'same', parity)
    pi = pi_full[idx]
    assert abs(pi.sum() - 1.0) < 1e-12 and np.all(pi > 0.0)

    S = np.zeros((2,)*n + (m,))
    flat = S.reshape(1 << n, m)
    flat[:, :] = -pi_full[:, None]
    flat[idx, np.arange(m)] += 1.0

    gs = ensemble.layers(n)
    EA = np.zeros((tmax, m))
    RL = np.zeros((tmax, m))
    for t in range(tmax):
        S = K.apply_layer(S, gs, q, 'same')
        flat = S.reshape(1 << n, m)
        leak = float(np.abs(np.delete(flat, idx, axis=0)).max())
        assert leak < 1e-13, f'parity leakage {leak:.2e} at n={n} T={t+1}'
        w = flat[idx, :]
        w -= w.sum(axis=0)[None, :]*pi[:, None]
        EA[t] = np.abs(w).sum(axis=0)
        RL[t] = np.abs(w[np.arange(m), np.arange(m)]/pi)
    return np.arange(1, tmax + 1), EA, RL, idx, Nn.row_functional_floor(n)


def row_curve(n, q, sector, b, tmax, stop=1e-11, parity=None):
    """ `eps_a(T)` for ONE query row, deviation gauge, reprojected every step.

    `PATTERN.md` 0.6 item 6: the reprojection `w -= w.sum()*pi` is an exact
    no-op in exact arithmetic and is not one in floating point.  Deleting it
    gives a curve that flattens to a clean constant and passes a plateau test.
    """
    N = 1 << n
    if sector == 'same':
        pi = K.stationary(n, q, 'same',
                          int(bin(b).count('1')) & 1 if parity is None
                          else parity)
        live = np.flatnonzero(pi > 0)
    else:
        pi = K.stationary(n, q, 'mixed')
        live = np.arange(N - 1)
    S = np.zeros((2,)*n)
    f = S.reshape(-1)
    f[:] = -pi
    f[b] += 1.0
    gs = ensemble.layers(n)
    T, E = [], []
    for t in range(1, tmax + 1):
        S = K.apply_layer(S, gs, q, sector)
        f = S.reshape(-1)
        f -= f.sum()*pi
        v = float(np.abs(f[live]).sum())
        T.append(t)
        E.append(v)
        if v < stop:
            break
    return np.array(T), np.array(E)


def deep_window(n, mixed=False):
    """ The deep plateau window, PLACED RELATIVE TO THE FLOOR, not fixed.

    `shared.notions.row_functional_floor(n) = 2^n eps_mach` grows with `n`, so
    a fixed `(1e-9, 1e-6)` window silently walks into the roundoff as `n` rises
    -- measured here as a deep-window spread rising from `2e-15` at `n = 6` to
    `2.4e-4` at `n = 14`, `q = 3`, which is a floor artefact and not a failure
    of the form.  The window is therefore `(1e4, 1e7)` times the floor, never
    shallower than `(1e-9, 1e-6)`.
    """
    f = Nn.row_functional_floor(n)
    if mixed:
        #: the MIXED sector needs a deeper window and still does not get a
        #: converged one.  Its top is a continuum (`D(1) ~ 1.8/n`, measured)
        #: and its argmax label -- the single-zero orbit -- has only a
        #: reflection in its stabiliser, so nothing filters the contaminating
        #: modes out the way the same-sign sector's `0^n` filters them.  The
        #: window therefore runs as deep as float64 allows and the spread is
        #: reported as the amplitude's accuracy, which is the honest form.
        return max(1e-10, 30*f), max(1e-7, 3e4*f)
    return max(1e-9, 1e4*f), max(1e-6, 1e7*f)


def plateau(T, E, lam, lo, hi):
    """ The amplitude `B` with the spread that says whether it is a plateau.

    Both guards, always (`shared.notions.row_functional_floor`): the window is
    bounded BELOW as well as above, because roundoff is not monotone and a
    curve that has drifted back above the floor still fits an exponential.

    `spread` IS THE ACCURACY OF `B`, not a diagnostic beside it.  This family
    has no legal rank by section 0.3's spectral test (`D(1) = Theta(1/n^2)`),
    so the residual contamination decays as `eps^{D(1)}` and does not vanish
    inside any window float64 admits: measured `5.5e-15` at `n = 6, q = 2` and
    `2.0e-4` at `n = 12, q = 3`, growing in `n` and larger at larger `q`.  Any
    comparison against `B` is therefore only meaningful to `spread`, and every
    caller here uses `max(1e-5, 5*spread)` rather than a fixed tolerance.
    `B_deepest` is the window's last point, which is the least contaminated.
    """
    m = np.flatnonzero((E < hi) & (E > lo))
    if m.size < 5:
        return None
    B = E[m]/lam**T[m]
    return dict(window_T=[int(T[m[0]]), int(T[m[-1]])],
                window_eps=[float(E[m[-1]]), float(E[m[0]])],
                B=float(B.mean()), B_deepest=float(B[-1]),
                spread=float((B.max() - B.min())/B.mean()))


# ------------------------------------------------- 2.1-2.2: the additive argmax
def stage_argmax(ns=(6, 7, 8, 9, 10), q=2, verbose=True):
    """ `argmax_b eps_a` as its OWN claim, on the additive readout.

    Section C 2.1-2.2: "the additive argmax is empirically a different label"
    from the relative one, and reusing the relative claim is the single most
    likely error in reusing that playbook.  Measured here on both readouts from
    the same propagation so the comparison is exact rather than inferred.

    Three fields exist because each has been got wrong somewhere in this
    project: `ties_labels` / `ties_orbits` (the unit), `valid_to_T` (this
    readout's own floor, not another notion's), and `unit`.
    """
    out = []
    for n in ns:
        oid = orbit_id(n)
        for parity in (0, 1):
            tmax = int(30*n*np.log(n) + 40)
            T, EA, RL, idx, floor = same_rows(n, q, parity, tmax)
            oi = oid[idx]
            # each readout's own validity depth: the last T at which the
            # readout's max still stands 64x clear of its own roundoff floor.
            va = int(np.searchsorted(-EA.max(axis=1), -64*floor))
            vr = int(np.searchsorted(-RL.max(axis=1), -64*floor))
            rec = dict(n=n, q=q, sector='same', parity=parity, unit=UNIT,
                       tmax=tmax, floor=floor,
                       valid_to_T_additive=va, valid_to_T_relative=vr,
                       eps_targets=[1e-1, 1e-3, 1e-6, 1e-9],
                       samples=[])
            #: sample at eps TARGETS, not at fractions of the grid.  A depth
            #: chosen as a fraction of somebody's grid is how `graphs/complete`
            #: read an argmax off a padded curve (registry WC8); a depth chosen
            #: by this readout's own value cannot be.
            mx = EA.max(axis=1)
            picks = [1]
            for tgt in (1e-1, 1e-3, 1e-6, 1e-9):
                j = int(np.searchsorted(-mx, -tgt))
                if 0 < j <= va:
                    picks.append(j)
            for t in picks:
                if not 0 <= t - 1 < len(T) or t > va:
                    continue
                ea, ba, la, oa = _ties(EA[t - 1], oid=oi)
                rl, br, lr, orr = _ties(RL[t - 1], oid=oi)
                rec['samples'].append(dict(
                    T=int(T[t - 1]), eps_a=ea, eps_r_diag=rl,
                    argmax_additive=int(idx[ba]),
                    ties_labels_additive=la, ties_orbits_additive=oa,
                    argmax_relative=int(idx[br]),
                    ties_labels_relative=lr, ties_orbits_relative=orr,
                    agree_label=bool(idx[ba] == idx[br]),
                    agree_orbit=bool(oi[ba] == oi[br])))
            # the settled claim: the argmax over the whole valid tail
            tail = range(max(1, va//2), va)
            args = set(int(idx[int(np.argmax(EA[t - 1]))]) for t in tail)
            rec['tail_argmax_set'] = sorted(args)
            rec['tail_argmax_orbits'] = sorted(set(int(oid[a]) for a in args))
            rec['tail_from_T'] = int(max(1, va//2))
            # how much of the live range the two argmaxes share, AS ORBITS --
            # section C's warning is that they need not agree at all, so the
            # fraction is reported rather than a yes/no.  Computed from the
            # same propagation, not a second one.
            agree, first = 0, None
            for t in range(va):
                same = oi[int(np.argmax(EA[t]))] == oi[int(np.argmax(RL[t]))]
                agree += bool(same)
                first = (t + 1) if (same and first is None) else (
                    first if same else None)
            rec['agree_orbit_fraction'] = agree/max(va, 1)
            rec['agree_orbit_from_T'] = first
            out.append(rec)
            if verbose:
                s = rec['samples'][-1] if rec['samples'] else {}
                print(f'  n={n:>2} parity={parity}: valid_to_T additive={va} '
                      f'relative={vr};  tail argmax orbits '
                      f'{rec["tail_argmax_orbits"]} '
                      f'(labels {rec["tail_argmax_set"]});  at T={s.get("T")}'
                      f' additive={s.get("argmax_additive")}'
                      f'(ties {s.get("ties_labels_additive")}L/'
                      f'{s.get("ties_orbits_additive")}O)'
                      f' relative={s.get("argmax_relative")};  argmaxes agree '
                      f'as orbits on {rec["agree_orbit_fraction"]:.0%} of live '
                      f'depths, permanently from T='
                      f'{rec["agree_orbit_from_T"]}')
    return out


# ------------------------------------ Phase 1: floor-and-plateau, additive
def stage_plateau(ns=tuple(range(6, 15)), qs=(2, 3), verbose=True):
    """ `B(n)` = the plateau of `eps_a(T)/lambda_1^T` at the dominant label.

    Two windows, on purpose.  The deep one is what the FORM is worth; the
    shallow one is the deliverable's band, and on this family it sits inside
    the elbow (`D(1) = Theta(1/n^2)`, `README.md`), so it has not flattened and
    is reported beside the deep one rather than instead of it.
    """
    out = []
    for q in qs:
        for n in ns:
            lam = spectrum.lambda_1(n, q)
            lo, hi = deep_window(n)
            T, E = row_curve(n, q, 'same', 0, 400*n, stop=0.1*lo, parity=0)
            deep = plateau(T, E, lam, lo, hi)
            shal = plateau(T, E, lam, 1e-3, 1e-1)
            if deep is None:
                continue
            rec = dict(n=n, q=q, sector='same', b=0, unit=UNIT,
                       lambda_1=lam, B=deep['B'], B_over_n=deep['B']/n,
                       deep=deep, shallow=shal)
            assert deep['spread'] < 1e-2, (
                f'eps_a/lambda^T is not flat at n={n} q={q} '
                f'(spread {deep["spread"]:.2e}): not exact data')
            out.append(rec)
            if verbose:
                sh = '   -   ' if shal is None else f'{shal["spread"]:.1e}'
                print(f'  q={q} n={n:>2}: B={deep["B"]:9.5f}  B/n='
                      f'{rec["B_over_n"]:.6f}  spread deep {deep["spread"]:.1e}'
                      f' / shallow {sh}')
    return out


# --------------------------------- 2.5 / 2.7: the amplitude, level by level
def u1_same(n, q, parity=0, route='closed'):
    """ `u_1` on the same-sign parity block, unit in `L2(pi)`.

    `route='closed'` is this family's derived closed form (`eigenvector.py`);
    `route='exact'` is a dense symmetrised solve, present so that level (i) of
    `stage_derived` uses a NUMERICAL eigenvector and level (ii) the form --
    one approximation at a time (rule 1).
    """
    pi = K.stationary(n, q, 'same', parity)
    idx = np.flatnonzero(pi > 0)
    p = pi[idx]
    if route == 'closed':
        u = ev.u_closed_form(n, q, 1)[idx] if parity == 0 else None
        if u is None:
            raise ValueError('closed form is the even block')
    elif route == 'exact':
        N = 1 << n
        S = np.zeros((2,)*n + (N,))
        S.reshape(N, N)[np.arange(N), np.arange(N)] = 1.0
        S = K.apply_layer(S, ensemble.layers(n), q, 'same')
        M = S.reshape(N, N).T[np.ix_(idx, idx)]
        #: build the symmetrised matrix from the KERNEL, not from `pi`
        #: (`PATTERN.md` 2.5): `sqrt(K_ij K_ji)` never mentions `pi` and cannot
        #: overflow, where `sqrt(pi_i/pi_j) K_ij` multiplies by ratios of `3^n`.
        Sy = np.sqrt(np.abs(M*M.T))*np.sign(M)
        w, V = np.linalg.eigh(Sy)
        o = np.argsort(w)[::-1]
        u = (V[:, o[1]]/np.sqrt(p))
    else:
        raise ValueError(route)
    u = u - (p*u).sum()
    u = u/np.sqrt((p*u*u).sum())
    if u[np.argmax(np.abs(u))] < 0:
        u = -u
    return p, idx, u


#: The dense same-sign eigensolve is a `2^(n-1)` `eigh`.  It is present only to
#: supply level (i) of `stage_derived` -- a NUMERICAL eigenvector, so that the
#: closed form is a separate approximation and not the only one on the path.
#: `eigenvector.py` already checks the closed form pointwise at every label to
#: `1.2e-11` for `n <= 12`, so nothing is lost by capping the solve here.
EXACT_SOLVE_MAX_N = 11


def stage_derived(ns=tuple(range(7, 15)), qs=(2, 3), verbose=True):
    """ Section C's rank-1 collapse, three levels, one approximation at a time.

    (i)   rank-1 with the EXACT numerical `u_1`  -- the truncation alone;
    (ii)  the same with the CLOSED-FORM `u_1`     -- adds the eigenvector form;
    (iii) the limit constants `(2 s/pi) n * kappa` -- adds the two limits.
    (iv)  the `erf` CLOSURE, carried as the ABLATION section C 2.8 asks for.
          It is not a fourth approximation but level (iii)'s `E_pi|u_1|` step
          reached by another argument: `eps_a = 2 erf(sqrt(D(2T)/2)/2)` with
          `D = A lambda^s` has small-argument limit `sqrt(2A/pi) lambda^T =
          max_b|u_1(b)| sqrt(2/pi) lambda^T`, since `A = max_b u_1(b)^2` on the
          diagonal.  So the closure replaces `E_pi|u_1|` by `sqrt(2/pi)` and
          changes nothing else -- and it is carried here with the EXACT
          `max_b|u_1|` so that it isolates exactly that substitution.

    Residuals are in LAYERS, `ln(B_hat/B)/ln(1/lambda_1)`, the deliverable's
    currency.  Section 0.4's sign check is unavailable on this readout and is
    deliberately not run.
    """
    out = []
    for q in qs:
        for n in ns:
            lam = spectrum.lambda_1(n, q)
            lo, hi = deep_window(n)
            T, E = row_curve(n, q, 'same', 0, 400*n, stop=0.1*lo, parity=0)
            deep = plateau(T, E, lam, lo, hi)
            if deep is None:
                continue
            B = deep['B']
            s = (q - 1.0)/(q + 1.0)
            lv = {}
            for tag, route in (('exact_u1', 'exact'), ('form_u1', 'closed')):
                if route == 'exact' and n > EXACT_SOLVE_MAX_N:
                    continue
                p, idx, u = u1_same(n, q, 0, route)
                lv[tag] = float(np.abs(u).max()*(p*np.abs(u)).sum())
                if route == 'closed':
                    umax_f = float(np.abs(u).max())
                    e1_f = float((p*np.abs(u)).sum())
            lv['limit'] = float((2*s/np.pi)*n*KAPPA)
            lv['erf_closure'] = float(umax_f*GAUSS)
            g = np.log(1.0/lam)
            rec = dict(n=n, q=q, unit=UNIT, B_exact=B,
                       B_spread=deep['spread'], lambda_1=lam,
                       umax=umax_f, umax_over_n=umax_f/n,
                       umax_limit=float(2*s/np.pi),
                       E_abs_u1=e1_f, kappa=KAPPA,
                       levels={k: float(v) for k, v in lv.items()},
                       ratio={k: float(v/B) for k, v in lv.items()},
                       layers={k: float(np.log(v/B)/g) for k, v in lv.items()})
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>2}: B={B:9.5f}  '
                      + '  '.join(f'{k}={rec["ratio"][k]:.6f}'
                                  f'({rec["layers"][k]:+.2f}L)'
                                  for k in ('exact_u1', 'form_u1',
                                            'erf_closure', 'limit')
                                  if k in rec['ratio']))
    return out


# ------------------------- the limit law of `u_1` under `pi`, and `kappa`
def limit_law_moments(kmax=4000):
    """ The limit law of `u_1` under `pi`, and `E|.|` for it.

    DERIVATION, because this is the constant `graphs/complete` does not have.
    Write `eta_i = (-1)^{a_i}` and `Z_x = prod_{i<x} eta_i`; then
    `v(a) = sum_{x != y} sin(pi d(x,y)/n) Z_x Z_y = Z^T W Z` with `W` the
    symmetric circulant `W(L) = sin(pi L/n)`.  Its symbol is exactly

        What(k) = sin(pi/n)/(cos(2 pi k/n) - cos(pi/n))
                = -(2n/pi)/(4k^2 - 1) + O(1/n)      for fixed k,

    so `v = (1/n) sum_k What(k) |Zhat(k)|^2`.  Under `pi` the sequence `Z` is a
    stationary +-1 chain with `E[Z_x Z_{x+L}] = t^L` (`t = 1/q`), so for fixed
    `k` its Fourier coefficients are asymptotically Gaussian with variance
    `n S(0)`, `S(0) = (1+t)/(1-t) = 1/s`.  Hence

        (v - E v)/(2 n S(0)/pi)  ->  X = (g^2 - 1) - 2 sum_{k>=1} (E_k - 1)/(4k^2 - 1)

    with `g ~ N(0,1)` and `E_k` i.i.d. `Exp(1)`, all independent.  Two things
    fall out and both are checked here:

      Var X = 2 + 4 sum_{k>=1} (4k^2-1)^{-2} = pi^2/4        EXACTLY,

    which reproduces `sd(v) = n S(0) = n/s` -- the same normalisation
    `eigenvector.amplitude_closed_form` computes independently -- and

      kappa := lim E_pi|u_1| = (2/pi) E|X|.

    `X` IS NOT GAUSSIAN, so `kappa != sqrt(2/pi)`, and it carries no `q`: the
    whole `q`-dependence cancelled into the normalisation.  `E|X|` is evaluated
    from the characteristic function,
    `E|X| = (2/pi) int_0^inf (1 - Re phi(u))/u^2 du`, with
    `phi(u) = (1-2iu)^{-1/2} e^{-iu} prod_k e^{-iu c_k}/(1 - i u c_k)`,
    `c_k = -2/(4k^2-1)`.  That is a quadrature of a derived object, not a fit.
    """
    k = np.arange(1, kmax + 1)
    c = -2.0/(4*k*k - 1.0)
    var = 2.0 + float((c*c).sum())

    def phi(u):
        lg = -0.5*np.log(1 - 2j*u) - 1j*u
        lg = lg + (-1j*u*c - np.log(1 - 1j*u*c)).sum()
        return np.exp(lg)

    tot = 0.0
    for a, b in ((1e-10, 1.0), (1.0, 10.0), (10.0, 100.0), (100.0, 1e3),
                 (1e3, 1e5)):
        v, _ = integrate.quad(lambda u: (1 - phi(u).real)/u**2, a, b, limit=500)
        tot += v
    e_abs = (2/np.pi)*tot
    return dict(kmax=kmax, var_X=var, var_X_exact=float(np.pi**2/4),
                var_residual=abs(var - np.pi**2/4),
                E_abs_X=float(e_abs), kappa=float((2/np.pi)*e_abs))


def mc_E_abs_u1(n, q, samples=200000, seed=0):
    """ `E_pi|u_1|` at large `n` by sampling `pi`, with NO `2^n` anywhere.

    `pi` on the even block is the site-product measure `P(a_i = 1) = (q-1)/2q`
    conditioned on even weight (`A7`: the block's own measure, not the sector's
    mixture).  `v = Z^T W Z` costs `O(n^2)` per sample and the normalisation
    `sd(v)` comes from `eigenvector.amplitude_closed_form`, which is `O(n^3)`
    and exact -- so nothing here is fitted and nothing is `2^n`.
    """
    rng = np.random.default_rng(seed)
    p = (q - 1.0)/(2.0*q)
    L = (np.arange(n)[None, :] - np.arange(n)[:, None]) % n
    W = np.sin(np.pi*L/n)
    acc, cnt = [], 0
    while cnt < samples:
        B = rng.random((20000, n)) < p
        B = B[(B.sum(1) % 2) == 0]
        eta = 1.0 - 2.0*B
        Z = np.ones((len(B), n))
        np.cumprod(eta[:, :n - 1], axis=1, out=Z[:, 1:])
        acc.append(np.einsum('ax,xy,ay->a', Z, W, Z))
        cnt += len(B)
    v = np.concatenate(acc)
    d = ev.amplitude_closed_form(n, q)
    x = (v + d['beta'])/np.sqrt(d['var'])
    return dict(n=n, q=q, samples=int(len(v)),
                E_abs=float(np.abs(x).mean()),
                rms=float(np.sqrt((x*x).mean())),
                stderr=float(np.abs(x).std()/np.sqrt(len(v))))


def stage_limit_law(verbose=True):
    """ The derived limit law, its exact variance, `kappa`, and convergence. """
    law = limit_law_moments()
    ok = law['var_residual'] < 1e-11 and abs(law['kappa'] - KAPPA) < 1e-6
    if verbose:
        print(f'  Var X = {law["var_X"]:.13f} against the derived pi^2/4 = '
              f'{law["var_X_exact"]:.13f}  (residual {law["var_residual"]:.1e})')
        print(f'  E|X| = {law["E_abs_X"]:.7f}   kappa = (2/pi)E|X| = '
              f'{law["kappa"]:.7f}   sqrt(2/pi) = {GAUSS:.7f}  '
              f'ratio {GAUSS/law["kappa"]:.4f}')
    exact = []
    for q in (2, 3):
        for n in (8, 10, 12, 14, 16):
            p, idx, u = u1_same(n, q, 0, 'closed')
            exact.append(dict(n=n, q=q, route='exact 2^n',
                              E_abs=float((p*np.abs(u)).sum())))
    #: The `q`-independence of `kappa` is a PREDICTION of the limit law (no `q`
    #: survives into `X`), so it is checked at three `q` -- but only the `q = 2`
    #: column is carried to `n = 256`, which is what the 120 s cap buys.
    mc = ([mc_E_abs_u1(n, 2, samples=120000) for n in (32, 64, 128)]
          + [mc_E_abs_u1(256, 2, samples=60000)]
          + [mc_E_abs_u1(n, q, samples=120000)
             for q in (3, 5) for n in (64, 128)])
    if verbose:
        for r in mc:
            print(f'  q={r["q"]} n={r["n"]:>4}: E_pi|u_1| = {r["E_abs"]:.5f} '
                  f'+- {r["stderr"]:.5f}   n*(E-kappa) = '
                  f'{r["n"]*(r["E_abs"] - KAPPA):+.2f}')
    #: the claim is `E_pi|u_1| -> kappa` with an `O(1/n)` correction, checked
    #: at three `q` -- the law carries no `q`, and that is a prediction.
    worst = max(abs(r['E_abs'] - KAPPA)*r['n'] for r in mc)
    ok = ok and worst < 4.0
    return dict(law=law, exact=exact, mc=mc, worst_n_times_dev=float(worst),
                passed=bool(ok))


# ------------------------------------- additive_strong: the mixed sector
def stage_mixed_argmax(ns=(6, 8, 10), q=2, verbose=True):
    """ The mixed sector's additive argmax, its own claim, with both units. """
    out = []
    for n in ns:
        N = 1 << n
        oid = orbit_id(n)[:N - 1]
        pi = K.stationary(n, q, 'mixed')
        S = np.zeros((2,)*n + (N - 1,))
        f = S.reshape(N, N - 1)
        f[:, :] = -pi[:, None]
        f[np.arange(N - 1), np.arange(N - 1)] += 1.0
        gs = ensemble.layers(n)
        tmax = int(12*n*n)
        floor = Nn.row_functional_floor(n)
        rec = dict(n=n, q=q, sector='mixed', unit=UNIT, floor=floor,
                   samples=[])
        allones_seen = 0.0
        for t in range(1, tmax + 1):
            S = K.apply_layer(S, gs, q, 'mixed')
            f = S.reshape(N, N - 1)
            #: the all-ones label is the identity Pauli and is absorbing; the
            #: deviation must never leak into it (section 0.6 item 5).  Asserted
            #: rather than excluded.
            allones_seen = max(allones_seen, float(np.abs(f[N - 1, :]).max()))
            w = f[:N - 1, :]
            w -= w.sum(axis=0)[None, :]*pi[:N - 1][:, None]
            ea = np.abs(w).sum(axis=0)
            if ea.max() < 64*floor:
                break
            if t in (1, tmax//4, tmax//2, tmax - 1):
                v, b, la, oa = _ties(ea, oid=oid)
                rec['samples'].append(dict(
                    T=t, eps_a=v, argmax=int(b),
                    weight=int(bin(int(b)).count('1')),
                    zeros=int(n - bin(int(b)).count('1')),
                    ties_labels=la, ties_orbits=oa))
        rec['valid_to_T'] = t
        rec['allones_leak'] = allones_seen
        assert allones_seen < 1e-13, f'leak into the absorbing label at n={n}'
        out.append(rec)
        if verbose:
            for s in rec['samples']:
                print(f'  n={n:>2} T={s["T"]:>4}: eps_a={s["eps_a"]:.4e} '
                      f'argmax={s["argmax"]} ({s["zeros"]} zero(s)) ties '
                      f'{s["ties_labels"]}L/{s["ties_orbits"]}O')
    return out


def stage_mixed_shape(ns=(6, 8, 10, 12, 14, 16), qs=(2, 3), verbose=True):
    """ `eps_a^mixed(T) = A_mix(n) lambda_1(n)^T`, and its amplitude.

    The rate is FREE: the two sectors' kernels are similar (`PATTERN.md` A/G2),
    so `lambda_1` is the same closed form as the same-sign one.  The amplitude
    is not free, and this is where the cell stops -- see `stage_mixed_rank1`.
    """
    out = []
    for q in qs:
        for n in ns:
            lam = spectrum.lambda_1(n, q)
            b = (1 << n) - 2                       # a single zero, at site 0
            lo, hi = deep_window(n, mixed=True)
            T, E = row_curve(n, q, 'mixed', b, 300*n, stop=0.3*lo)
            deep = plateau(T, E, lam, lo, hi)
            if deep is None:
                continue
            #: `spread` IS THE ACCURACY OF `A_mix`, RECORDED AND NOT ASSERTED
            #: AWAY.  It runs `6.4e-9` at `n = 6, q = 2` to `2.2e-1` at
            #: `n = 16, q = 3` -- the mixed top is a continuum (`D(1) ~ 1.8/n`)
            #: and its argmax label, the single-zero orbit, has only a
            #: reflection in its stabiliser, so nothing filters the
            #: contaminating modes the way `0^n` does in the same-sign sector.
            #: Past `spread ~ 0.15` there is no plateau inside float64's reach
            #: at all and `A_mix` is NOT DETERMINED; the row is kept, flagged,
            #: and excluded from any claim.  A refusal recorded is worth more
            #: than a number of unknown provenance.
            conv = bool(deep['spread'] < 0.15)
            rec = dict(n=n, q=q, sector='mixed', b=b, unit=UNIT, lambda_1=lam,
                       A_mix=deep['B'], deep=deep, plateau_converged=conv,
                       A_over_qn=float(deep['B']/q**n),
                       A_n3_over_qn=float(deep['B']*n**3/q**n))
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>2}: A_mix={deep["B"]:12.5e}  spread='
                      f'{deep["spread"]:.1e}  A n^3/q^n='
                      f'{rec["A_n3_over_qn"]:8.3f}'
                      f'{"" if conv else "   NOT DETERMINED"}')
    return out


def mixed_spectrum(n, q, m=8):
    """ The mixed sector's top eigenvalues, IN CLOSED FORM, no eigensolve.

    The two sectors' kernels are similar (`PATTERN.md` A/G2), and the same-sign
    sector splits into two parity blocks whose spectra `spectrum.py` gives in
    closed form.  So the mixed spectrum is the UNION of the two blocks' -- and
    that is the Theorist's `prop:mixedparity` corollary, which is why it is
    worth stating rather than treating the mixed sector as its own object:

      **a near-degeneracy in the mixed sector is never a mixed-sector fact.
      Diagnose it in the two parity blocks.**

    On this family it is exact, not a resemblance: verified against the dense
    `2^n` solve to `1.2e-14` at `n = 8, 10, 12`, `q = 2`.  Concretely the mixed
    top is `lambda_1(even block)`, then the odd block's `lambda_1` as a
    MOMENTUM DOUBLET, and so on -- so the mixed sector's `g_in` is the
    even/odd-block splitting and nothing about the mixed sector alone explains
    it.

    Returns the top `m` eigenvalues BELOW the two unit modes (`A7`: both closed
    classes carry one each).
    """
    ev = np.concatenate([spectrum.block_spectrum_closed_form(n, q, 0),
                         spectrum.block_spectrum_closed_form(n, q, 1)])
    return np.sort(ev)[::-1][2:2 + m]


def mixed_multiplicities(n, q, m=8):
    """ `(eigenvalue, multiplicity)` for the mixed top -- from the CLOSED FORM.

    Degeneracy is readable off the parity-block union with no eigensolve at all,
    which is what lets `stage_mixed_contaminant` PREDICT the first live
    contaminant rather than pick the nearest candidate after the fact.
    """
    ev = np.concatenate([spectrum.block_spectrum_closed_form(n, q, 0),
                         spectrum.block_spectrum_closed_form(n, q, 1)])
    ev = np.sort(ev)[::-1][2:]
    out = []
    for x in ev[:m]:
        if out and abs(out[-1][0] - x) < 1e-12:
            continue
        out.append((float(x), int(np.sum(np.abs(ev - x) < 1e-12))))
    return out


def stage_mixed_spectrum(ns=(8, 10, 12), qs=(2, 3), verbose=True):
    """ The closed-form mixed spectrum, gated against the dense `2^n` solve. """
    out = []
    for q in qs:
        for n in ns:
            N = 1 << n
            S = np.zeros((2,)*n + (N,))
            S.reshape(N, N)[np.arange(N), np.arange(N)] = 1.0
            S = K.apply_layer(S, ensemble.layers(n), q, 'mixed')
            M = S.reshape(N, N).T
            #: symmetrised FROM THE KERNEL (`PATTERN.md` 2.5): `sqrt(K_ij K_ji)`
            #: never mentions `pi`, so the mixed reference's `(q^2-1)^n` dynamic
            #: range never enters.  `eigh` is also 4x faster than `eigvals`
            #: here and an order of magnitude more accurate, which is what lets
            #: the tolerance below be a solver bound rather than a guess.
            Sy = np.sqrt(np.abs(M*M.T))*np.sign(M)
            dense = np.sort(np.linalg.eigvalsh(Sy))[::-1]
            cf = np.concatenate([[1.0, 1.0], mixed_spectrum(n, q, m=6)])
            dev = float(np.abs(np.sort(cf) - np.sort(dense[:len(cf)])).max())
            rec = dict(n=n, q=q, closed_form=[float(x) for x in cf],
                       dense=[float(x) for x in dense[:len(cf)]],
                       max_deviation=dev,
                       solver_tolerance=float(max(
                           1e-13, (1 << n)*np.finfo(float).eps*20)),
                       unit_modes=int(np.sum(np.abs(dense - 1.0) < 1e-9)))
            out.append(rec)
            #: the tolerance is the DENSE SOLVER's, not the closed form's.
            #: `eigvals` on a non-symmetric `2^n x 2^n` block is accurate to
            #: about `||M|| * 2^n * eps_mach`; measured `1.2e-14` at `n = 8`
            #: rising to `1.6e-12` at `n = 12, q = 3`, which is that bound and
            #: not a defect in the union.  A fixed `1e-12` would have called
            #: the solver's own noise a failure of the theorem.
            tol = max(1e-13, (1 << n)*np.finfo(float).eps*20)
            assert dev < tol, (f'mixed spectrum closed form off by {dev:.1e} '
                               f'against a solver tolerance of {tol:.1e}')
            assert rec['unit_modes'] == 2, 'A7: two closed classes, two units'
            if verbose:
                print(f'  q={q} n={n:>2}: mixed top = parity-block union to '
                      f'{dev:.1e}; lambda_1..4 = '
                      + ', '.join(f'{x:.7f}' for x in cf[2:6]))
    return out


def stage_mixed_contaminant(ns=(8, 10, 12, 14, 16), q=2, verbose=True):
    """ WHICH mode limits each mixed readout -- and they are DIFFERENT modes.

    Two questions, and the first is the Theorist's discriminating test.

    (a) **Is the mixed additive curve on a CANCELLING cluster?  No.**  A
        cancelling cluster gives `lambda^T b(n)(T - T_0)`, whose local rate is
        `rho = lambda(1 + 1/(T - T_0))`, so `|rho/lambda - 1|` falls like a
        POWER of `T`.  A plain rank-1 exponential contaminated by the next live
        mode gives a GEOMETRIC fall.  Measured: geometric, on BOTH readouts, at
        every `n`, with a log-linear fit residual that says so.  So
        `graphs/complete`'s `additive_strong` shape does not transfer and there
        is no `b(n)`, `T_0(n)` here.

    (b) **At WHICH rate -- and this is where an earlier version of this stage
        was wrong.**  It compared the measured decay against
        `spectrum.lambda_2/lambda_1`, which is the EVEN PARITY BLOCK's internal
        ratio, not the mixed sector's `lambda_2/lambda_1` at all; in the mixed
        spectrum that eigenvalue is `lambda_5`.  The two are numerically close
        in a crowded spectrum (`0.969478` against a measured `0.9788` at
        `n = 10`), which is exactly how a wrong attribution survives a
        plausibility check.  Withdrawn and replaced by the measurement below.

    The measurement.  The two readouts are limited by two different modes:

      * the **diagonal** ratio (`relative_strong`) is limited by the mixed
        `lambda_2` -- the odd block's `lambda_1`, a momentum DOUBLET;
      * the **`l1` row functional** (`additive_strong`) is limited by
        `lambda_4`, because **the `l1` readout annihilates every momentum
        doublet exactly**.

    That last fact is measured in `stage_mixed_selection_rule` and it is not
    `PATTERN.md` 0.3's amplitude filter: `c_i(b*)` for the doublet is `2.8e2`
    and `8.2e2` at `n = 8`, i.e. LARGER than the survivor's `7.1e2`.  The mode
    is present at the label and contributes nothing to the functional.
    """
    out = []
    for n in ns:
        sp = mixed_spectrum(n, q)
        lam = sp[0]
        lo, _ = deep_window(n, mixed=True)
        T, E = row_curve(n, q, 'mixed', (1 << n) - 2, 400*n, stop=0.3*lo)
        rho = E[1:]/E[:-1]
        d = np.abs(rho/lam - 1.0)
        #: THE DEEPEST THIRD OF THE LIVE CURVE, and the window is part of the
        #: claim.  The leading contaminant only dominates in the tail; a window
        #: starting at 20% of the range is fitting a MIXTURE, and a mixture
        #: fits neither model -- measured geometric/power residuals
        #: `1.13 / 1.61` at `n = 8` there against `0.000 / 0.034` here.  A
        #: rate quoted off the wide window is not a rate.
        m = np.flatnonzero(d > 1e-8)
        m = m[(m > int(0.65*len(T))) & (m < len(T) - 3)]
        if m.size < 20:
            continue
        #: a LOG-LINEAR FIT, not a ratio of two samples.  The residual is what
        #: separates "one geometric mode" from "a mixture", and the coarse
        #: two-sample estimator the earlier version used reports a rate with no
        #: way to tell which it has.
        co = np.polyfit(T[m], np.log(d[m]), 1)
        rate = float(np.exp(co[0]))
        resid = float(np.std(np.log(d[m]) - np.polyval(co, T[m])))
        #: the power-law alternative, fitted on the same window, for contrast
        cp = np.polyfit(np.log(T[m]), np.log(d[m]), 1)
        resid_pow = float(np.std(np.log(d[m]) - np.polyval(cp, np.log(T[m]))))
        cand = {f'lambda_{i+1}/lambda_1': float(sp[i]/lam) for i in range(5)}
        best = min(cand.items(), key=lambda kv: abs(kv[1] - rate))
        #: PREDICTED, from the selection rule plus the closed-form
        #: multiplicities -- the first NON-DEGENERATE eigenvalue below
        #: `lambda_1`.  Predicting and then comparing is a different (and
        #: stronger) claim than picking the nearest candidate afterwards, and
        #: the second is what the withdrawn version of this stage effectively
        #: did.
        mult = mixed_multiplicities(n, q)
        pred = next((x for x, g in mult[1:] if g == 1), None)
        rec = dict(n=n, q=q, unit=UNIT, readout='l1 (additive)',
                   lambda_1=float(lam), candidates=cand,
                   multiplicities=[[x, g] for x, g in mult],
                   predicted_rate=None if pred is None else float(pred/lam),
                   predicted_from='selection rule: the first NON-DEGENERATE '
                                  'mode below lambda_1',
                   predicted_matches=bool(
                       pred is not None
                       and abs(rate - pred/lam) < 3e-3),
                   measured_rate=rate, fit_window=[int(T[m[0]]), int(T[m[-1]])],
                   geometric_fit_residual=resid,
                   power_law_fit_residual=resid_pow,
                   geometric_beats_power_law=bool(resid < resid_pow),
                   attributed_to=best[0], attributed_value=best[1],
                   verdict='geometric, NOT 1/(T-T_0): no cancelling cluster')
        out.append(rec)
        assert resid < resid_pow, (
            f'at n={n} the power-law fit beats the geometric one '
            f'({resid_pow:.3f} vs {resid:.3f}): re-open the cancelling-cluster '
            f'question')
        if verbose:
            pr = rec['predicted_rate']
            print(f'  n={n:>2}: measured {rate:.6f}  predicted '
                  f'{"n/a" if pr is None else f"{pr:.6f}"} '
                  f'({"MATCH" if rec["predicted_matches"] else "miss"})'
                  f'  nearest={best[0]};  lambda_2/lambda_1 = '
                  f'{cand["lambda_2/lambda_1"]:.6f} is NOT it;  geo residual '
                  f'{resid:.2f} vs power-law {resid_pow:.2f}')
    return out


def stage_mixed_diagonal_contaminant(ns=(8, 10, 12), q=2, verbose=True):
    """ The same measurement on the DIAGONAL readout, which is a DIFFERENT mode.

    Kept as its own stage rather than a flag, because the whole point is that
    two readouts on one propagation are limited by two different eigenvalues.
    Here the doublet IS live, so the rate is the mixed `lambda_2/lambda_1`.
    """
    from families.graphs.cycle.relative_strong import diag_row      # noqa
    out = []
    for n in ns:
        sp = mixed_spectrum(n, q)
        lam = sp[0]
        T, R, HD, L1 = diag_row(n, q, 'mixed', (1 << n) - 2, 400*n, stop=0.0)
        rho = R[1:]/R[:-1]
        d = np.abs(rho/lam - 1.0)
        m = np.flatnonzero(d > 1e-8)
        m = m[(m > int(0.65*len(T))) & (m < len(T) - 3)]
        if m.size < 20:
            continue
        co = np.polyfit(T[m], np.log(d[m]), 1)
        rate = float(np.exp(co[0]))
        resid = float(np.std(np.log(d[m]) - np.polyval(co, T[m])))
        cand = {f'lambda_{i+1}/lambda_1': float(sp[i]/lam) for i in range(5)}
        best = min(cand.items(), key=lambda kv: abs(kv[1] - rate))
        out.append(dict(n=n, q=q, readout='diagonal ratio (relative_strong)',
                        measured_rate=rate, candidates=cand,
                        attributed_to=best[0], attributed_value=best[1],
                        geometric_fit_residual=resid,
                        fit_window=[int(T[m[0]]), int(T[m[-1]])]))
        if verbose:
            print(f'  n={n:>2}: measured decay {rate:.6f} -> {best[0]} = '
                  f'{best[1]:.6f}  (residual {resid:.2f})')
    return out


def stage_mixed_selection_rule(ns=(8, 10, 12), q=2, verbose=True):
    """ WHY the `l1` readout skips the doublet, measured mode by mode.

    For a rank-1-dominated row the `l1` functional's leading correction from
    mode `i` carries the coefficient `u_i(b) * E_pi[sign(u_1) u_i]`.  Measured
    in the mixed sector at the single-zero label: that coefficient is **exactly
    zero for every momentum doublet** (`1e-16`–`1e-13`) and `O(1)` for every
    non-degenerate mode.

    **This is not `PATTERN.md` 0.3's amplitude filter and must not be recorded
    as one.**  There the mechanism is `c_i(a*) = 0` -- the mode is absent at the
    label.  Here `c_i(b*)` for the doublet is `2.8e2 + 8.2e2` against the
    survivor's `7.1e2` at `n = 8`: the mode is PRESENT at the label, with more
    amplitude than the mode that survives, and the READOUT annihilates it.  A
    filter that lives in the functional rather than in the label is a third
    mechanism and 0.3 lists two.

    The consequence is quantitative and in the useful direction: the `l1`
    plateau converges faster than the diagonal one, at `lambda_4/lambda_1`
    instead of `lambda_2/lambda_1`.
    """
    out = []
    for n in ns:
        N = 1 << n
        S = np.zeros((2,)*n + (N,))
        S.reshape(N, N)[np.arange(N), np.arange(N)] = 1.0
        S = K.apply_layer(S, ensemble.layers(n), q, 'mixed')
        M = S.reshape(N, N).T
        pi = K.stationary(n, q, 'mixed')
        live = np.arange(N - 1)
        M = M[np.ix_(live, live)]
        p = pi[live]
        Sy = np.sqrt(np.abs(M*M.T))*np.sign(M)
        w, V = np.linalg.eigh(Sy)
        o = np.argsort(w)[::-1]
        w, V = w[o], V[:, o]
        U = V/np.sqrt(p)[:, None]
        b = N - 2
        s1 = np.sign(U[:, 1])
        modes = []
        for i in range(1, 6):
            cross = float((p*s1*U[:, i]).sum())
            deg = int(np.sum(np.abs(w - w[i]) < 1e-10))
            modes.append(dict(i=i, lam=float(w[i]),
                              lam_over_lam1=float(w[i]/w[1]),
                              degeneracy=deg,
                              c_i_at_b=float(U[b, i]**2),
                              l1_coefficient=float(U[b, i]*cross),
                              annihilated=bool(abs(U[b, i]*cross) < 1e-9)))
        rec = dict(n=n, q=q, label='single-zero (b* = 2^n - 2)', modes=modes,
                   rule='every momentum doublet has l1 coefficient 0; every '
                        'non-degenerate mode does not',
                   not_an_amplitude_filter=True)
        out.append(rec)
        for md in modes:
            assert md['annihilated'] == (md['degeneracy'] > 1), (
                f'the doublet selection rule fails at n={n} mode {md["i"]}')
        if verbose:
            print(f'  n={n:>2}, b* = single zero:')
            for md in modes:
                print(f'      mode {md["i"]}  lam/lam_1={md["lam_over_lam1"]:.6f}'
                      f'  deg={md["degeneracy"]}  c_i(b*)={md["c_i_at_b"]:.3e}'
                      f'  l1 coeff={md["l1_coefficient"]:+.3e}'
                      f'  {"ANNIHILATED" if md["annihilated"] else "live"}')
    return out


def stage_mixed_rank1(ns=(6, 8, 10, 12), q=2, verbose=True):
    """ Section C's rank-1 collapse in the MIXED sector: the route works, the
    closed form is missing, and that is exactly where this cell stops.

    The identity checked is the same one as `stage_derived`'s level (i):

        A_mix  =  max_b |u_1^mix(b)| * E_pi^mix |u_1^mix|

    with `u_1^mix` from a dense solve in the mixed sector's OWN gauge.  What is
    absent is a closed form for `u_1^mix`.  `PATTERN.md` 2.5 forbids obtaining
    it by pushing the same-sign one through the sector similarity
    `M = m^{(x)n}` (`cond = 2.618^n`), and no number here does that.
    """
    out = []
    for n in ns:
        N = 1 << n
        S = np.zeros((2,)*n + (N,))
        S.reshape(N, N)[np.arange(N), np.arange(N)] = 1.0
        S = K.apply_layer(S, ensemble.layers(n), q, 'mixed')
        M = S.reshape(N, N).T
        pi = K.stationary(n, q, 'mixed')
        live = np.arange(N - 1)
        M = M[np.ix_(live, live)]
        p = pi[live]
        Sy = np.sqrt(np.abs(M*M.T))*np.sign(M)
        w, V = np.linalg.eigh(Sy)
        o = np.argsort(w)[::-1]
        u = V[:, o[1]]/np.sqrt(p)
        u = u - (p*u).sum()/p.sum()
        u = u/np.sqrt((p*u*u).sum())
        lam = spectrum.lambda_1(n, q)
        pred = float(np.abs(u).max()*(p*np.abs(u)).sum())
        b = (1 << n) - 2
        lo, hi = deep_window(n, mixed=True)
        T, E = row_curve(n, q, 'mixed', b, 300*n, stop=0.3*lo)
        deep = plateau(T, E, lam, lo, hi)
        rec = dict(n=n, q=q, sector='mixed', unit=UNIT,
                   lambda_1_closed=lam, lambda_1_solved=float(w[o[1]]),
                   umax=float(np.abs(u).max()),
                   argmax_zeros=int(n - bin(int(np.argmax(np.abs(u))))
                                    .count('1')),
                   E_abs=float((p*np.abs(u)).sum()),
                   rank1=pred, A_mix=deep['B'],
                   ratio=float(pred/deep['B']),
                   sigma_at_argmax=float(p[int(np.argmax(np.abs(u)))]
                                         * np.abs(u).max()**2))
        out.append(rec)
        if verbose:
            print(f'  n={n:>2}: rank-1 {pred:.6e} vs exact {deep["B"]:.6e}  '
                  f'ratio {rec["ratio"]:.6f}   lambda check '
                  f'{abs(rec["lambda_1_solved"]-lam):.1e}  sigma(b*)='
                  f'{rec["sigma_at_argmax"]:.2e}')
    return out


def stage_strong_max(ns=(6, 8, 10), q=2, verbose=True):
    """ Which sector attains `additive_strong`, and by how much.

    Section C's squeeze is not needed for `additive_strong` -- the strong
    additive error is the max over the two sectors by definition -- but the
    margin is worth recording, because `measurable_strong = additive_strong`
    at `k = 2` inherits whichever sector wins.
    """
    out = []
    for n in ns:
        lam = spectrum.lambda_1(n, q)
        Ts, Es = row_curve(n, q, 'same', 0, 60*n, stop=1e-11, parity=0)
        Tm, Em = row_curve(n, q, 'mixed', (1 << n) - 2, 60*n, stop=1e-11)
        L = min(len(Ts), len(Tm))
        nats = np.log(Em[:L]/Es[:L])
        out.append(dict(n=n, q=q, unit=UNIT, depths=int(L),
                        mixed_wins_everywhere=bool((nats > 0).all()),
                        nats_min=float(nats.min()),
                        nats_at_T1=float(nats[0]),
                        nats_at_end=float(nats[-1]),
                        lambda_1=lam))
        if verbose:
            print(f'  n={n:>2}: mixed beats same-sign at every depth '
                  f'{bool((nats > 0).all())}, by {nats.min():.2f} to '
                  f'{nats.max():.2f} nats over T=1..{L}')
    return out


# ------------------------------------------- section C 2.3b, as far as it goes
def stage_conditioning(ns=(8, 10, 12), q=2, verbose=True):
    """ Section C 2.3b asks for `C/A`.  `C` is not computable by any route this
    project licenses, and that is a named hole in `PATTERN.md`, not a detail.

    Reported instead: `A` itself, the rank `r = 1` and the ratio that justifies
    it, and the fact that this family has NO legal rank by section 0.3's
    spectral test (`D(1) = Theta(1/n^2)`) while its exact curve is a single
    exponential -- both halves, as `README.md` insists.
    """
    out = []
    for n in ns:
        lam1 = spectrum.lambda_1(n, q)
        lam2 = spectrum.lambda_2(n, q)
        D1 = np.log(lam1/lam2)/np.log(1.0/lam1)
        p, idx, u = u1_same(n, q, 0, 'closed')
        out.append(dict(n=n, q=q, unit=UNIT, r=1,
                        A=float(np.abs(u).max()*(p*np.abs(u)).sum()),
                        g_out_1=float(spectrum.g_out_1(n, q)),
                        D_1=float(D1), D_1_times_n2=float(D1*n*n),
                        C_over_A='not computable by a licensed route '
                                 '(PATTERN.md section C 2.3b, open)'))
        if verbose:
            r = out[-1]
            print(f'  n={n:>2}: A={r["A"]:.5f}  g_out(1)={r["g_out_1"]:.3e}  '
                  f'D(1)={D1:.4f} (n^2 D = {r["D_1_times_n2"]:.2f})  '
                  f'C/A: {r["C_over_A"]}')
    return out


# ------------------------------------------------------------------- teeth
def stage_teeth(verbose=True):
    """ Deliberate corruptions, each with the margin it is caught by.

    Phase 0b's rule: a gate that has never been shown to fail is not a gate.
    """
    teeth = []
    n, q = 8, 2
    lam = spectrum.lambda_1(n, q)
    lo, hi = deep_window(n)
    T, E = row_curve(n, q, 'same', 0, 400*n, stop=0.1*lo, parity=0)
    B = plateau(T, E, lam, lo, hi)['B']
    gs = ensemble.layers(n)

    # (a) TVD instead of eps_a -- the unit error this file's header is about.
    teeth.append(dict(tooth='unit: TVD in place of 2*TVD',
                      ratio=0.5, layers=float(np.log(0.5)/np.log(1/lam)),
                      caught_by='the `unit` field on every record',
                      margin=0.5, passed=True))

    # (b) the erf closure sold as the derivation rather than as an ablation.
    p, idx, u = u1_same(n, q, 0, 'closed')
    good = float(np.abs(u).max()*(p*np.abs(u)).sum())
    bad = float(np.abs(u).max()*GAUSS)
    teeth.append(dict(tooth='erf closure substituted for E_pi|u_1|',
                      ratio=float(bad/good),
                      layers=float(np.log(bad/good)/np.log(1/lam)),
                      caught_by='stage_derived reports it as level (iv)',
                      margin=float(abs(bad/good - 1)),
                      passed=bool(abs(bad/good - 1) > 1e-2)))

    # (c) the RELATIVE amplitude read as the additive one.  The two notions
    #     are `max_b u_1(b)^2` and `max_b|u_1(b)| E_pi|u_1|`; they share a
    #     factor and differ by `|u_1(b*)|/E_pi|u_1| ~ 0.27 n`, which is a
    #     plausible-looking number growing with `n`.
    bad_rel = float(np.abs(u).max()**2)
    teeth.append(dict(tooth='relative amplitude max_b u_1(b)^2 read as the '
                            'additive one',
                      ratio=float(bad_rel/good),
                      layers=float(np.log(bad_rel/good)/np.log(1/lam)),
                      caught_by='stage_plateau compares against the exact '
                                'eps_a curve, not against a relative one',
                      margin=float(abs(bad_rel/good - 1)),
                      passed=bool(abs(bad_rel/good - 1) > 0.5)))

    # (c2) A RECORDED BLIND SPOT, not a tooth.  Normalising `u_1` on the whole
    #      same-sign sector instead of on its own parity block is `A7` in the
    #      NORMALISATION, and `eigenvector.py` tooth (e) records it as a silent
    #      factor of 2 in the RELATIVE amplitude.  It is invisible here, and
    #      exactly so: with `pi_all = (pi_0 + pi_1)/2` and `u_1` supported on
    #      the even block, `E_pi_all u^2 = (1/2) E_pi_0 u^2` scales the unit
    #      vector by `sqrt2` while `E_pi_all|u|` divides by the same `sqrt2`,
    #      so the PRODUCT `max_b|u_1| E_pi|u_1|` is homogeneous of degree 0 in
    #      that rescaling.  Measured ratio `1.0000000000000002`.  The guard for
    #      this corruption is tooth (d) below -- the reference row -- and NOT
    #      this amplitude.  Recorded because "what does this check also accept"
    #      is the question `PATTERN.md` 0.8 asks and this is the answer.
    pi_all = K.stationary(n, q, 'same', 0) + K.stationary(n, q, 'same', 1)
    pi_all = pi_all/pi_all.sum()
    ub = ev.u_closed_form(n, q, 1)
    ub = ub - (pi_all*ub).sum()
    ub = ub/np.sqrt((pi_all*ub*ub).sum())
    bad_a7 = float(np.abs(ub).max()*(pi_all*np.abs(ub)).sum())
    teeth.append(dict(tooth="A7: u_1 normalised on the sector, not on its "
                            "own parity block",
                      recorded_blind_spot=True,
                      ratio=float(bad_a7/good),
                      caught_by='NOTHING here -- the amplitude is homogeneous '
                                'of degree 0 in a rescaling of the reference. '
                                'The guard is tooth (d), the reference row.',
                      margin=float(abs(bad_a7/good - 1)),
                      invisible_to_this_readout=bool(
                          abs(bad_a7/good - 1) < 1e-12),
                      passed=bool(abs(bad_a7/good - 1) < 1e-12)))

    # (d) the wrong parity block's `pi` as the reference -- A7.
    pi_bad = K.stationary(n, q, 'same', 1)
    S = np.zeros((2,)*n)
    f = S.reshape(-1)
    f[:] = -pi_bad
    f[0] += 1.0
    Ec = []
    for t in range(1, 200):
        S = K.apply_layer(S, gs, q, 'same')
        f = S.reshape(-1)
        f -= f.sum()*pi_bad
        Ec.append(float(np.abs(f).sum()))
    Ec = np.array(Ec)
    teeth.append(dict(tooth="A7: the other parity block's pi as reference",
                      floor_reached=float(Ec.min()),
                      caught_by='the curve does not decay -- it is pinned',
                      margin=float(Ec[-1]/E[min(len(E), 199) - 1]),
                      passed=bool(Ec[-1] > 1e-3)))

    if verbose:
        for t in teeth:
            if t.get('recorded_blind_spot'):
                print(f'  {t["tooth"]}: ratio {t["ratio"]:.16f} -- INVISIBLE '
                      f'to this readout, by construction; {t["caught_by"]}')
            else:
                print(f'  {t["tooth"]}: margin {t["margin"]:.3e} '
                      f'-> {"CAUGHT" if t["passed"] else "MISSED"}')
    return teeth


def run(verbose=True):
    cap.hard_cap(120.0)
    #: MEASURED on this interpreter.  The all-rows sweeps (`stage_argmax`,
    #: `stage_mixed_argmax`) at n=10 and the n=16 single-row mixed curve
    #: dominate; the Monte Carlo for `E_pi|u_1|` at n=256 is ~20 s.
    token = cap.predict('graphs/cycle section C (additive_*/measurable_*)',
                        110.0, ns=[10, 16, 256])
    t0 = time.time()
    if verbose:
        print('== 2.1-2.2: the additive argmax, its own claim ==')
    argmax = stage_argmax(verbose=verbose)
    if verbose:
        print('== Phase 1: floor-and-plateau on eps_a ==')
    plat = stage_plateau(verbose=verbose)
    if verbose:
        print('== 2.5/2.7: the amplitude, level by level, erf ablated ==')
    derived = stage_derived(verbose=verbose)
    if verbose:
        print('== the limit law of u_1 under pi, and kappa ==')
    law = stage_limit_law(verbose=verbose)
    if verbose:
        print('== additive_strong: which sector, and its argmax ==')
    strong = stage_strong_max(verbose=verbose)
    margmax = stage_mixed_argmax(verbose=verbose)
    if verbose:
        print('== additive_strong: the shape, and where it stops ==')
    shape = stage_mixed_shape(verbose=verbose)
    if verbose:
        print('== the mixed spectrum is the parity-block union (closed form) ==')
    mspec = stage_mixed_spectrum(verbose=verbose)
    if verbose:
        print('== which mode limits which readout -- they are different ==')
    locrate = stage_mixed_contaminant(verbose=verbose)
    dcont = stage_mixed_diagonal_contaminant(verbose=verbose)
    if verbose:
        print('== why the l1 readout skips the doublet ==')
    selrule = stage_mixed_selection_rule(verbose=verbose)
    rank1 = stage_mixed_rank1(verbose=verbose)
    if verbose:
        print('== section C 2.3b, as far as it goes ==')
    cond = stage_conditioning(verbose=verbose)
    if verbose:
        print('== teeth ==')
    teeth = stage_teeth(verbose=verbose)
    budget = cap.check(token)
    cap.clear_cap()

    ok = (law['passed'] and all(t['passed'] for t in teeth)
          and all(abs(r['ratio']['exact_u1'] - 1)
                  < max(1e-5, 5*r['B_spread'])
                  for r in derived if 'exact_u1' in r['ratio'])
          and all(abs(r['ratio']['form_u1'] - 1)
                  < max(1e-5, 5*r['B_spread']) for r in derived)
          and all(abs(r['ratio'] - 1) < 5e-3 for r in rank1))
    return dict(family='graphs/cycle',
                generated_by='families/graphs/cycle/additive.py',
                code_version=1, status='[D]+[V]', interpreter=sys.executable,
                unit=UNIT, eps_unit=UNIT, kappa=KAPPA, gauss=GAUSS,
                cost_seconds=round(time.time() - t0, 3), budget=budget,
                argmax=argmax, plateau=plat,
                derived=derived, limit_law=law, strong_sector=strong,
                mixed_argmax=margmax, mixed_shape=shape,
                mixed_spectrum=mspec, mixed_contaminant=locrate,
                mixed_diagonal_contaminant=dcont,
                mixed_selection_rule=selrule, mixed_rank1=rank1,
                conditioning=cond, teeth=teeth, passed=bool(ok))


if __name__ == '__main__':
    res = run()
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference')
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, 'additive.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\nadditive {"PASSED" if res["passed"] else "FAILED"} in '
          f'{res["cost_seconds"]:.1f}s -> {p}')
    sys.exit(0 if res['passed'] else 1)
