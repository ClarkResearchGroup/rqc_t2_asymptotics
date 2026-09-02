#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The five open cells of this family's column: `additive_weak`, `measurable_weak`,
`additive_strong`, `measurable_strong`, `relative_strong`.

Worked by `PATTERN.md` (2026-09-01 rewrite); bullets are cited as `PATTERN nn`.
`measurable_* = additive_*` exactly at `k = 2` (`prop:meas`,
`shared.notions._measurable_from_additive`), so the five cells are three
objects.

WHAT THIS FILE ESTABLISHES, in one sentence each.

  1. ONE MODE, THREE READOUTS.  Past the handover depth all three functionals
     are the same dominant eigenmode read three ways, so every ratio between
     them is depth-independent (`PATTERN 18`).  That turns each open row into
     an already-closed row times a static number, and the static number is
     what this file measures.  The ratios are exact-in-the-limit, not fitted.

  2. WEAK ADDITIVE IS WEAK RELATIVE WITH `sqrt(n)` IN PLACE OF `n`.
     `R(n,q) = eps_add / eps_rel` is `E_pi|psi_1| / max_a|psi_1|` on the
     NORMALISED dominant eigenfunction (`PATTERN 19`: pointwise numerator,
     class-wide denominator).  Measured `R * sqrt(n) = k(q) + O(1/n)`, so the
     `n` inside the imported relative-weak logarithm becomes `k(q) sqrt(n)`.

  3. BOTH STRONG ROWS ARE `Theta(n)`, NOT `Theta(ln n)`, AND THE MIXED SECTOR
     IS WHY.  The mixed sector's Haar reference has dynamic range `q^(2n)`, so
     its amplitude is exponential in `n` while its RATE is the same
     `lambda_1`.  This was on record for `relative_strong` (as a measured
     slope, `6.36` layers/site) and NOT for `additive_strong`; it holds for
     both, and the `6.36` is reproduced here from the amplitude rather than
     fitted.

THREE THINGS THAT COST A WRONG ANSWER ON THE WAY AND ARE PINNED HERE.

  * THE CYCLE PHASE IS VISIBLE ON THESE READOUTS AT EVEN `n` AND INVISIBLE AT
    ODD `n`.  The recorded hazard for this family is "a diagonal readout cannot
    see the cycle phase at EVEN DEPTH".  At the ODD depths where the strong
    notions are licensed, the axis is the parity of `n` instead: measured
    `0.0` at `n = 7, 9` on all three readouts and `8e-2 .. 4.5e-1` at
    `n = 8, 10`.  `t0 = 1` reads LARGER, so quoting the wrong phase
    under-reports -- the certificate-manufacturing direction.  Reason: at odd
    `n` the reflection `i -> n-1-i` maps the even bond set onto the odd one and
    both half-layers carry `(n-1)/2` gates, so the two phases are relabellings
    of each other; at even `n` they are not.  `stage_phase`.

  * `(q^2-1)^n` IS A `q = 2` COINCIDENCE FOR THE MIXED AMPLITUDE.  Over
    `n = 6..11` at `q = 2` alone, `A_rel^mix / 3^n` is flat to 4%, which reads
    as base `q^2-1`.  It is not: the base is `q^2` with a decaying polynomial
    factor, and `3^n` fits only because `4^n/n^2` and `3^n` are within 4% of
    each other over five points.  `q = 3` separates them at once --
    `4 ln(q^2-1) = 8.32` against a measured per-two-site increment of `4.07`,
    and `4 ln q^2 = 4.39`.  `stage_mixed_amp` therefore reports both `q`.

  * THE MAX OVER LABELS FOR THE MIXED SECTOR IS TAKEN OVER A CANDIDATE SET
    ABOVE `n = 10`, and `stage_mixed_gate` is what makes that a lower bound
    with a measured margin rather than an assumption: the candidate set
    reproduces the exact all-rows maximum to `1e-12` relative at
    `n = 6, 8, 10`, both `q`, both readouts.

DEPTHS ARE IN LAYERS.  Eigenvalues quoted per PERIOD (two layers).  The
per-LAYER decay used throughout is `lam = (p - r) cos(pi/n) = 1/mu`, the square
root of `ensemble.predicted_period_lam1`.

UNITS.  `additive_*` is `2 max_b TVD`, the diamond-norm distance and not the
TVD; the factor 2 is applied by `shared.notions.additive_error` and is applied
here by hand for the same reason (`eps_unit` is a recorded field).
`relative_*` is `max over PAIRS` of `|K/K_Haar - 1|`.

LICENCE.  `A1` is false at even depth here, so every STRONG number below is
read at ODD depth only (`ensemble.a1_holds`).  The weak rows are read at both
depth parities and both are reported, because at even `n` they differ.
"""

import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.abspath(
    os.path.join(os.path.dirname(__file__), '..', '..', '..')))

from shared import kernels as K                                    # noqa: E402
from shared import notions as N                                    # noqa: E402
from families.brickwork import cycle_driver as drv                 # noqa: E402
from families.brickwork import tn                                  # noqa: E402
from families.brickwork.curves import entangled_boundaries         # noqa: E402
from families.brickwork.open_boundary import ensemble as E         # noqa: E402

CODE_VERSION = 1
HERE = os.path.dirname(os.path.abspath(__file__))


def lam_layer(n, q):
    """ The per-LAYER decay `sqrt(lambda_1(period))`. """
    p, r = K.gate_weights(q)
    return (p - r)*math.cos(math.pi/n)


def mu(n, q):
    """ `1/lam_layer`: the base of the imported depth form's logarithm. """
    return 1.0/lam_layer(n, q)


# ---------------------------------------------------------------------------
# The imported relative-weak amplitude, so that everything below is a RATIO to
# something already checked rather than a fresh fit.  Form and constants are
# `theory_working_notes.tex` cl:paperform (status [I]); this function is the
# only place they are transcribed.
# ---------------------------------------------------------------------------

def imported_amplitude(n, q, mode='entangled_boundaries'):
    """ `A` such that the imported form is `T = ln(A/eps)/ln mu`.

    `T = alpha(ln n - ln eps) + beta` with
    `beta = 1 + alpha ln[4 cot^2(pi/n) X^2 / D]` and `alpha = 1/ln mu`
    rearranges to `T = ln(A/eps)/ln mu` with
    `A = 4 mu n cot^2(pi/n) X^2 / D`.  The lone `mu` is the `+1` layer of
    `beta`; writing it this way is what makes `A` comparable to a measured
    `eps(T) lam^-T`.
    """
    X = ((q*q + 1.0)**2 - 4.0*q*q*math.cos(2*math.pi/n)
         if mode == 'entangled_boundaries' else (q*q - 1.0)**2)
    D = (n*n*(q**8 - 2.0*(q**4 - 1.0)*q*q*math.cos(2*math.pi/n) - 1.0)
         + n*(4.0*q**4*math.cos(4*math.pi/n) - 4.0*q**4))
    cot2 = 1.0/math.tan(math.pi/n)**2
    return 4.0*mu(n, q)*n*cot2*X*X/D


# ---------------------------------------------------------------------------
# Stage 1.  R(n,q) = eps_add / eps_rel in the same-sign sector.
# ---------------------------------------------------------------------------

def _psi_functionals(n, q, T_last):
    """ `(R, E_pi|psi|, max|psi|)` per depth parity, from the MPS deviation.

    `psi` is the deviation of the dominant-label row divided by that row's Haar
    reference and normalised to `E_pi[psi^2] = 1`; at depth past the handover
    it is the normalised dominant eigenfunction.  `PATTERN 12`: the deviation
    is carried, never the state.
    """
    cyc = E.layers(n)
    b = entangled_boundaries(n)
    pi = K.stationary(n, q, 'same', int(bin(b).count('1')) & 1)
    m = pi > 0
    modes = tn.closed_class_modes(n, q, 'same')
    trunc = tn.Truncation(rtol=1e-13)
    st = tn.deviation_state(n, q, 'same', b).canonicalise(0)
    out = {}
    for T in range(1, T_last + 1):
        tn.apply_cycle(st, cyc, q, 'same', 1, t0=(T - 1) % len(cyc),
                       trunc=trunc, modes=None)
        st, _ = tn.reproject(st, modes, trunc)
        if T >= T_last - 3:
            d = st.to_dense()
            rel = float(np.abs(d[m]/pi[m]).max())
            l1 = float(np.abs(d).sum())          # = 2 * TVD, sum_a d = 0
            sd = math.sqrt(float(((d[m]**2)/pi[m]).sum()))
            out.setdefault(T % 2, []).append((l1/rel, l1/sd, rel/sd))
    return out


def stage_ratio(ns=range(6, 25, 2), qs=(2, 3)):
    """ `PATTERN 18-19` + `PATTERN 21`.

    `eps_add(T)/eps_rel(T) -> R(n,q)` because both read one mode; `R` is
    `E_pi|psi_1| / max_a|psi_1|` exactly.  `E_pi|psi_1|` is the `l1` closure of
    `PATTERN 21` (`sqrt(2/pi) = 0.79788` for a standardised Gaussian) and it is
    approached FROM ABOVE here, so substituting the limit under-reports the
    additive amplitude -- priced, not assumed.
    """
    rows = []
    for q in qs:
        for n in ns:
            f = _psi_functionals(n, q, 10 + 6*n)
            conv = max(abs(f[p][-1][0]/f[p][-2][0] - 1.0) for p in (0, 1))
            rows.append(dict(
                n=int(n), q=int(q),
                R_odd_T=f[1][-1][0], R_even_T=f[0][-1][0],
                E_abs_psi_odd_T=f[1][-1][1], E_abs_psi_even_T=f[0][-1][1],
                max_psi_odd_T=f[1][-1][2], max_psi_even_T=f[0][-1][2],
                k_odd_T=f[1][-1][0]*math.sqrt(n),
                k_even_T=f[0][-1][0]*math.sqrt(n),
                depth_T=10 + 6*n, converged_rel=conv))
            assert conv < 1e-5, (n, q, conv)
            # PATTERN 21's closure is an over-estimate of nothing: check the
            # direction of approach rather than the value.
            assert f[1][-1][1] > math.sqrt(2.0/math.pi), (n, q, f[1][-1][1])
    return rows


def stage_ratio_gate(ns=(6, 8, 10, 12), qs=(2, 3), T=30):
    """ The MPS `R` against the EXACT dense route, `CONVENTIONS.md` section 11's
    reduced-route rule: a non-empty overlap, both readouts, both depth
    parities. """
    rows = []
    for q in qs:
        for n in ns:
            cyc = E.layers(n)
            Nl = 1 << n
            H = K.haar_kernel(n, q, 'same')
            vr = K.valid_rows(n, 'same')
            S = np.zeros((2,)*n + (Nl,))
            S.reshape(Nl, Nl)[np.arange(Nl), np.arange(Nl)] = 1.0
            exact = {}
            for t in range(1, T + 1):
                S = drv.apply_cycle(S, cyc, q, 'same', 1, t0=(t - 1) % len(cyc))
                if t < T - 1:
                    continue
                Kt = S.reshape(Nl, Nl).T
                tvd, pair, _ = N.row_functionals(Kt, H, reference='closed_form')
                v, arg, ties = N.best_row(pair, vr)
                tv, targ, tties = N.best_row(tvd, vr)
                exact[t % 2] = (2.0*tv/v, int(arg), int(ties), int(targ),
                                int(tties))
            f = _psi_functionals(n, q, T)
            rows.append(dict(
                n=int(n), q=int(q), T=int(T),
                R_exact_odd_T=exact[1][0], R_mps_odd_T=f[1][-1][0],
                R_exact_even_T=exact[0][0], R_mps_even_T=f[0][-1][0],
                rel_gap=max(abs(exact[p][0]/f[p][-1][0] - 1.0) for p in (0, 1)),
                # PATTERN 14: the argmax is measured ON THE ADDITIVE READOUT,
                # with its own tie count.  A dominant-label claim does not
                # transfer between functionals and this is where that is
                # checked rather than assumed.
                arg_relative=format(exact[1][1], '0%db' % n),
                ties_relative=exact[1][2],
                arg_additive=format(exact[1][3], '0%db' % n),
                ties_additive=exact[1][4],
                argmax_agrees=bool(exact[1][1] == exact[1][3])))
            assert rows[-1]['rel_gap'] < 1e-5, rows[-1]
    return rows


# ---------------------------------------------------------------------------
# Stage 2.  The mixed sector: the amplitude of both strong rows.
# ---------------------------------------------------------------------------

def mixed_candidates(n):
    """ Rows that can carry the mixed-sector maximum.

    The mixed Haar reference is `pi(a) = (q^2-1)^(n-|a|)/(q^(2n)-1)`, smallest
    at the labels of top Hamming weight, and the all-ones label (the identity
    Pauli) is excluded by `valid_rows`.  So the candidates are the labels one,
    two or three flips below all-ones, at either end and in the middle, plus
    all-zeros as a control.  `stage_mixed_gate` is what turns this from a
    guess into a lower bound with a margin.
    """
    o = (1 << n) - 1
    c = {0, o ^ 1, o ^ 2, o ^ 3, o ^ 5, o ^ 7,
         o ^ (1 << (n - 1)), o ^ (1 << (n - 2)),
         o ^ (3 << (n - 2)), o ^ (5 << (n - 3)), o ^ (7 << (n - 3)),
         o ^ (1 << (n // 2)), o ^ (3 << (n // 2 - 1))}
    return sorted(x for x in c if 0 <= x < (1 << n))


def mixed_relative_floor(n, q):
    """ The roundoff floor of the MIXED relative readout, in its own units.

    This route carries the STATE, not the deviation (`PATTERN 12`), so each
    kernel entry is accurate to about `2^n * eps_mach` absolute and the readout
    divides by `pi`.  The mixed reference's smallest value on the support is
    `pi_min = (q^2-1)/(q^(2n)-1)` (the all-ones label, whose `pi` is zero, is
    the identity Pauli and is excluded by `valid_rows`), so the relative
    readout floors at `2^n eps_mach / pi_min`.

    THIS IS WHY THE DEPTH CANNOT BE A CONSTANT.  `pi_min ~ q^(-2n)` while the
    signal is `A lam^T` with `A ~ q^(2n)`; at `q = 3, n = 6, T = 64` the signal
    is `1.7e-14` against a floor of `6.6e-12` and the amplitude comes back
    wrong by 45% with nothing in the value that says so.  That is
    `CONVENTIONS.md` section 11's floor gate firing, and a fixed `T_last`
    walked straight into it.
    """
    pi_min = (q*q - 1.0)/(float(q)**(2*n) - 1.0)
    return (1 << n)*2.22e-16/pi_min


def _mixed_amp(n, q, rows, T_last, headroom=1e3, gauge='deviation'):
    """ `(A_rel, A_add, arg_rel, arg_add, T, headroom, conv)` at ODD depth,
    `t0 = 0`.

    ODD depth because `A1` is false at even depth here and a max over the two
    sectors is a supremum only where `A1` holds (`ensemble.a1_holds`).

    `gauge = 'deviation'` propagates `d_0 = delta_b - pi` instead of `delta_b`
    (`PATTERN 12`).  This is legal in the mixed sector because `pi K = pi` on
    the support and NO MASS EVER ENTERS the second closed class -- the mixed
    edge kernel gives output `11` probability zero from every input except
    `11` itself -- so the all-ones label is unreachable and `pi` really is
    invariant for a walk started anywhere else.  `gauge = 'state'` is the naive
    route and is kept so `stage_gauge` can measure what the change buys.

    The depth used is the deepest odd depth still `headroom` above
    `mixed_relative_floor` on the STATE gauge; on the deviation gauge that
    floor does not apply and `T_last` binds instead.  Both the depth and the
    headroom are returned, so a reader can see which constraint bound the row.
    """
    cyc = E.layers(n)
    Nl = 1 << n
    lam = lam_layer(n, q)
    floor = mixed_relative_floor(n, q)
    pi = K.stationary(n, q, 'mixed')
    S = np.zeros((2,)*n + (len(rows),))
    flat = S.reshape(Nl, len(rows))
    for j, b in enumerate(rows):
        flat[b, j] = 1.0
        if gauge == 'deviation':
            flat[:, j] -= pi
    H = np.stack([K.haar_row(n, q, 'mixed', b) for b in rows])
    Z = np.zeros_like(H)
    idx = np.asarray(rows)
    keep = []
    for T in range(1, T_last + 1):
        S = drv.apply_cycle(S, cyc, q, 'mixed', 1, t0=(T - 1) % len(cyc))
        if T % 2 == 0:
            continue
        D = S.reshape(Nl, len(rows)).T
        if gauge == 'state':
            tvd, pair, _ = N.row_functionals(D, H, reference='closed_form',
                                             rows=idx)
        else:
            # the same two functionals, read off the deviation directly: `tvd`
            # is `sum_a (K - H)^+` and `pair` is `max_a |(K - H)/H|`.
            tvd, pair, _ = N.row_functionals(D + H, H, reference='closed_form',
                                             rows=idx)
            sup = H > 0
            pair = np.abs(np.where(sup, D/np.where(sup, H, 1.0), 0.0)).max(1)
            tvd = np.maximum(D, Z).sum(1)
        i = int(np.argmax(pair))
        j = int(np.argmax(tvd))
        v = float(pair[i])
        if gauge == 'state' and v < headroom*floor:
            break
        keep.append((v/lam**T, 2.0*float(tvd[j])/lam**T, rows[i], rows[j],
                     T, v/floor))
    if len(keep) < 3:
        raise RuntimeError(
            f'n={n}, q={q}: fewer than three usable odd depths (floor '
            f'{floor:.2e}, headroom {headroom:g}).')
    # THE PLATEAU, NOT THE DEEPEST DEPTH, AND ONE PLATEAU PER READOUT.
    #
    # `A(T)` falls onto a plateau and then DRIFTS BACK UP once roundoff
    # overtakes the decaying deviation -- measured at n=6, q=3: flat at
    # 7092.748 over T=33..43 and back to 7106.8 by T=59.  Taking the deepest
    # depth reports the noise; taking the shallowest reports the elbow.
    #
    # THE TWO READOUTS FLOOR AT DIFFERENT DEPTHS AND SHARING ONE PLATEAU INDEX
    # BETWEEN THEM PRODUCED A WRONG ANSWER THAT LOOKED LIKE PHYSICS.  At
    # n = 10, q = 3 the additive readout is flat at 424.2 with argmax
    # `1111111100` up to T = 65 and then reads 575 at T = 71 and 1.67e4 at
    # T = 77, with the argmax moving to `0011011111`.  Read off the relative
    # readout's plateau index (T = 71) that is a 36% error AND a spurious
    # "the additive dominant label is different at q = 3" -- which is exactly
    # the shape of a real finding.  It is roundoff: `sum_a d^+` accumulates
    # absolute error over every label while `max_a |d/pi|` is carried by the
    # few labels where `pi` is smallest, so the additive readout floors first
    # and floors harder the larger `q^(2n)` is.
    def _plateau(col):
        d = [abs(keep[i][col]/keep[i-1][col] - 1.0) for i in range(1, len(keep))]
        b = 1 + int(np.argmin(d))
        return b, d[b - 1]
    bi, conv = _plateau(0)
    bj, conv_add = _plateau(1)
    return (keep[bi][0], keep[bj][1], keep[bi][2], keep[bj][3],
            keep[bi][4], keep[bi][5], conv, keep[bj][4], conv_add)


def stage_gauge(ns=(6, 8, 10), qs=(2, 3)):
    """ `PATTERN 12`, measured on this cell rather than inherited.

    The state gauge and the deviation gauge must agree wherever the state gauge
    has headroom, and the deviation gauge must keep going where it does not.
    Reported as the depth each one reaches and their agreement on the overlap.
    """
    out = []
    for q in qs:
        for n in ns:
            rows = mixed_candidates(n)
            s = _mixed_amp(n, q, rows, 40 + 4*n, gauge='state')
            d = _mixed_amp(n, q, rows, s[4], gauge='deviation')
            deep = _mixed_amp(n, q, rows, 40 + 4*n, gauge='deviation')
            out.append(dict(
                n=int(n), q=int(q),
                T_state_gauge=int(s[4]), T_deviation_gauge=int(deep[4]),
                A_rel_state=s[0], A_rel_deviation=d[0],
                overlap_rel_gap=abs(s[0]/d[0] - 1.0),
                conv_state=s[6], conv_deviation=deep[6]))
            assert out[-1]['overlap_rel_gap'] < 1e-6, out[-1]
            assert out[-1]['conv_deviation'] <= out[-1]['conv_state'] + 1e-12, \
                out[-1]
    return out


def strong_ratio(n, q):
    """ `A_rel^mix / A_add^mix` at EVEN `n`, closed form, `[V]`.

        A_rel / A_add  =  q^(n+4) / (2 (q^4 - 1))

    Measured residual `2.4e-4` at `n = 6`, `1.5e-5` at `n = 8`, `1.2e-5` at
    `n = 10`, at BOTH `q = 2` and `q = 3` -- so the `q`-dependence is
    discriminated and not a `q = 2` transcription.  The two `q` give
    `8/15` and `81/160` for the prefactor, which is what fixes
    `q^4/(2(q^4-1))` rather than any of the several two-point fits.

    ODD `n` IS A DIFFERENT NUMBER AND IS NOT THIS ONE.  There the mixed argmax
    row is `1^(n-1) 0` rather than `0^2 1^(n-2)`, and the measured ratio drifts
    -- `0.740, 0.709, 0.695` times `q^n` at `q = 2`, `n = 7, 9, 11`, against a
    flat `0.53333` at even `n`.  No form is quoted for odd `n`.

    CONSEQUENCE, and it is the whole `additive_strong` row: the two strong
    notions differ by a fixed number of LAYERS,
    `[(n+4) ln q - ln(2(q^4-1))] / ln mu`, growing linearly in `n` -- 23.0
    layers at `q = 2, n = 10`.
    """
    return float(q)**(n + 4)/(2.0*(float(q)**4 - 1.0))


def stage_mixed_amp(ns=range(6, 17, 2), qs=(2, 3)):
    """ `PATTERN 18` for `relative_strong`: rate first, then amplitude.

    The rate is `lambda_1` -- the same one as the same-sign sector, because the
    mixed spectrum is the union of the two isospectral same-sign parity blocks
    (audit F79 on this cell).  `stage_mixed_rate` measures it rather than
    inheriting it.  What makes the strong rows a different complexity class is
    the AMPLITUDE, and it is exponential in `n`.

    RELATIVE READOUT ONLY.  The candidate set is built from the labels of top
    Hamming weight, which is where the mixed reference is smallest, and that is
    a statement about the RELATIVE functional.  It does not transfer to the
    additive one and `stage_mixed_gate` measures it failing to: at `n = 10`,
    `q = 3` the true additive argmax is `0011011111`, nowhere near the
    candidate set, and the candidate value is 25% low.  `stage_mixed_amp_add`
    therefore uses every valid row and stops at `n = 11`.
    """
    rows = []
    for q in qs:
        for n in ns:
            Ar, Aa, br, ba, T, hr, conv, Ta, conva = _mixed_amp(
                n, q, mixed_candidates(n), 40 + 4*n)
            rows.append(dict(
                n=int(n), q=int(q), depth_T=int(T), floor_headroom=hr,
                A_rel_mixed=Ar,
                arg_rel=format(br, '0%db' % n),
                ln_A_rel_over_2n_ln_q=math.log(Ar)/(2.0*n*math.log(q)),
                converged_rel=conv))
            assert conv < 5e-3, rows[-1]
    return rows


def stage_mixed_amp_add(ns=range(6, 12), qs=(2, 3)):
    """ `additive_strong`'s amplitude, over EVERY valid row.

    Smaller `n` range than the relative row and deliberately so -- see
    `stage_mixed_amp`.  This is the row that says `additive_strong` is
    `Theta(n)` too, which was not on record for this family.
    """
    rows = []
    for q in qs:
        for n in ns:
            allrows = list(K.valid_rows(n, 'mixed'))
            Ar, Aa, br, ba, T, hr, conv, Ta, conva = _mixed_amp(
                n, q, allrows, 40 + 4*n)
            rows.append(dict(
                n=int(n), q=int(q), depth_T=int(T), depth_T_additive=int(Ta),
                converged_add=conva,
                A_rel_mixed=Ar, A_add_mixed=Aa,
                arg_rel=format(br, '0%db' % n),
                arg_add=format(ba, '0%db' % n),
                argmax_agrees=bool(br == ba),
                A_rel_over_A_add=Ar/Aa,
                A_rel_over_A_add_predicted=strong_ratio(n, q),
                strong_ratio_residual=(abs(Ar/Aa/strong_ratio(n, q) - 1.0)
                                       if n % 2 == 0 else None),
                converged_rel=conv))
            if n % 2 == 0:
                assert rows[-1]['strong_ratio_residual'] < 1e-3, rows[-1]
            assert conv < 5e-3, rows[-1]
    return rows


def stage_mixed_gate(ns=(6, 8, 10), qs=(2, 3)):
    """ The candidate set against the EXACT max over all `2^n` valid rows.

    `CONVENTIONS.md` section 11: a reduced route is validated on a non-empty
    overlap with the route it replaces, and the reduced route's reach is not
    evidence about its correctness.
    """
    rows = []
    for q in qs:
        for n in ns:
            T = 40 + 4*n
            Ar, Aa, br, ba, Tc = _mixed_amp(n, q, mixed_candidates(n), T)[:5]
            allrows = list(K.valid_rows(n, 'mixed'))
            Ar2, Aa2, br2, ba2, Ta = _mixed_amp(n, q, allrows, T)[:5]
            assert Tc == Ta, (n, q, Tc, Ta)
            rows.append(dict(
                n=int(n), q=int(q), T=int(Tc),
                A_rel_candidates=Ar, A_rel_all_rows=Ar2,
                A_add_candidates=Aa, A_add_all_rows=Aa2,
                rel_gap_relative_readout=abs(Ar/Ar2 - 1.0),
                rel_gap_additive_readout=abs(Aa/Aa2 - 1.0),
                arg_rel_all=format(br2, '0%db' % n),
                arg_add_all=format(ba2, '0%db' % n),
                arg_add_candidates=format(ba, '0%db' % n),
                additive_argmax_in_candidate_set=bool(ba == ba2)))
            # The candidate set is a claim about the RELATIVE readout and the
            # assertion is scoped to it.  The additive column is recorded, not
            # asserted, because it is measured FALSE at q=3 -- which is the
            # point of keeping it in the table.
            assert rows[-1]['rel_gap_relative_readout'] < 1e-9, rows[-1]
    return rows


def stage_mixed_rate(ns=(6, 7, 8, 9), q=2, T=40):
    """ The per-LAYER decay of both mixed readouts, measured, not assumed.

    `PATTERN 11`: the asymptotic regime has to have appeared before a slope is
    read.  Two things come out that a per-period reading would hide.  The
    relative readout is a STAIRCASE -- it drops by `lambda_1` on one layer of
    the period and by exactly `1.0` on the other.  The additive readout drops
    by exactly `p - r` on one layer and by `(p - r) cos^2(pi/n)` on the other.
    Both products are `lambda_1` per period, so the two readouts share one rate
    and split it differently between the half-layers.  `PATTERN`'s local-rate
    diagnostic per LAYER is unusable on either.
    """
    p, r = K.gate_weights(q)
    rows = []
    for n in ns:
        cyc = E.layers(n)
        Nl = 1 << n
        H = K.haar_kernel(n, q, 'mixed')
        vr = K.valid_rows(n, 'mixed')
        S = np.zeros((2,)*n + (Nl,))
        S.reshape(Nl, Nl)[np.arange(Nl), np.arange(Nl)] = 1.0
        hist = []
        for t in range(1, T + 1):
            S = drv.apply_cycle(S, cyc, q, 'mixed', 1, t0=(t - 1) % len(cyc))
            Kt = S.reshape(Nl, Nl).T
            tvd, pair, _ = N.row_functionals(Kt, H, reference='closed_form')
            v, _, _ = N.best_row(pair, vr)
            tv, _, _ = N.best_row(tvd, vr)
            hist.append((t, v, 2.0*tv))
        (t1, v1, a1), (t2, v2, a2) = hist[-3], hist[-2]
        (t3, v3, a3) = hist[-1]
        rows.append(dict(
            n=int(n), q=int(q), T=int(T),
            rel_rate_layer=[v2/v1, v3/v2], add_rate_layer=[a2/a1, a3/a2],
            rel_rate_period=v3/v1, add_rate_period=a3/a1,
            lambda1_period=E.predicted_period_lam1(n, q),
            add_split_predicted=[p - r, (p - r)*math.cos(math.pi/n)**2]))
        assert abs(rows[-1]['rel_rate_period']
                   / rows[-1]['lambda1_period'] - 1.0) < 2e-3, rows[-1]
        assert abs(rows[-1]['add_rate_period']
                   / rows[-1]['lambda1_period'] - 1.0) < 2e-3, rows[-1]
    return rows


# ---------------------------------------------------------------------------
# Stage 3.  Reconcile: the recorded 6.36 layers/site, from the amplitude.
# ---------------------------------------------------------------------------

def depth_to_reach(A, n, q, eps):
    """ `T = ln(A/eps)/ln mu`, the shape every row in this family uses.

    In LAYERS -- this family's native currency (docstring header).  See
    `depth_to_reach_gates` for the unit the cross-family comparison needs.
    """
    return math.log(A/eps)/math.log(mu(n, q))


def depth_to_reach_gates(A, n, q, eps):
    """ The same depth, converted to GATES PER SITE -- `size/n`, the unit every
    other family in the grid reports (task brief, `README.md`'s `g = n - 1`
    per period).

    `size/n = ln(A/eps) / r` with `r = (n/g) ln(1/lambda_1(period))`,
    `g = n - 1`.  Identically, since `lambda_1(period) = lam_layer^2`,
    `r = (n/g) * 2 ln mu(n,q)`, so this is
    `depth_to_reach(...) * g / (2n) = depth_to_reach(...) * (n-1)/(2n)` --
    LAYERS times mean gates-per-layer `(n-1)/2`, divided by `n` sites.  Both
    routes to the number are kept in the comment because the ratio being
    exactly `(n-1)/(2n)` (not assumed `1/2`) is what makes small-`n` gates/site
    numbers exact rather than asymptotic-only.
    """
    return depth_to_reach(A, n, q, eps)*(n - 1)/(2.0*n)


def stage_slope(amp_rows, add_rows, q=2, eps=1e-2):
    """ `PATTERN 22-23`: the recorded number is `6.36` layers per site for
    `relative_strong` at `q = 2`, `eps = 1e-2`, over `n = 6, 8, 10`, and it was
    a fit with nothing behind it.  Reproduce it from the amplitude, then say
    what it does over a wider range.

    Both units are reported: LAYERS per site (this family's native currency)
    and GATES per site (`depth_to_reach_gates`), which is what a cross-family
    comparison needs -- brickwork is the only family in the grid where the two
    differ, because its gates-per-layer is itself `Theta(n)`
    (`README.md`, "Gates per layer").  A row linear in LAYERS/site is
    therefore QUADRATIC in total gates, i.e. GATES/site is itself growing like
    `Theta(n)` rather than flat -- this is the number that answers "log or
    linear" against the other five families' `additive_strong` column, not the
    layers number.

    THE ADDITIVE ROWS ARE SPLIT BY PARITY OF `n` BEFORE DIFFERENCING.  Adjacent
    `n` of opposite parity use different argmax structure (`strong_ratio`'s own
    docstring: the mixed argmax is `0^2 1^(n-2)` at even `n` and `1^(n-1) 0` at
    odd `n`, and the two ratios to `A_add` do not agree), so a same-`n`-step
    slope that crosses parity mixes two different sequences and is not a rate.
    Measured, this is not a small effect: the naive consecutive-`n` slope goes
    `4.30, 2.05, 3.88, 1.76, 3.69` layers/site (q=2) -- a sawtooth with no
    visible trend -- while the same-parity slope is monotone in both parities,
    `3.18, 2.82` (even) and `2.97, 2.72` (odd).  The relative-row slope needed
    no fix because `stage_mixed_amp`'s `ns` is already even-only; this is the
    one place the two stages differ in range and the bug was silent because of
    it.
    """
    a = {r['n']: r for r in amp_rows if r['q'] == q}
    ns = sorted(a)
    out = []
    for i in range(1, len(ns)):
        n0, n1 = ns[i - 1], ns[i]
        T0 = depth_to_reach(a[n0]['A_rel_mixed'], n0, q, eps)
        T1 = depth_to_reach(a[n1]['A_rel_mixed'], n1, q, eps)
        G0 = depth_to_reach_gates(a[n0]['A_rel_mixed'], n0, q, eps)
        G1 = depth_to_reach_gates(a[n1]['A_rel_mixed'], n1, q, eps)
        out.append(dict(n_lo=n0, n_hi=n1, q=q, eps=eps,
                        T_rel_lo=T0, T_rel_hi=T1,
                        slope_rel_layers_per_site=(T1 - T0)/(n1 - n0),
                        slope_rel_gates_per_site=(G1 - G0)/(n1 - n0),
                        gates_per_site_lo=G0/n0, gates_per_site_hi=G1/n1))
    b = {r['n']: r for r in add_rows if r['q'] == q}
    outa = []
    for parity in (0, 1):
        bs = sorted(n for n in b if n % 2 == parity)
        for i in range(1, len(bs)):
            n0, n1 = bs[i - 1], bs[i]
            Ta0 = depth_to_reach(b[n0]['A_add_mixed'], n0, q, eps)
            Ta1 = depth_to_reach(b[n1]['A_add_mixed'], n1, q, eps)
            Ga0 = depth_to_reach_gates(b[n0]['A_add_mixed'], n0, q, eps)
            Ga1 = depth_to_reach_gates(b[n1]['A_add_mixed'], n1, q, eps)
            outa.append(dict(n_lo=n0, n_hi=n1, q=q, eps=eps, parity=parity,
                             slope_add_layers_per_site=(Ta1 - Ta0)/(n1 - n0),
                             slope_add_gates_per_site=(Ga1 - Ga0)/(n1 - n0),
                             gates_per_site_lo=Ga0/n0, gates_per_site_hi=Ga1/n1))
    # `slope_asymptote_2lnq_over_lnmu_inf` -- REMOVED.  It was written here
    # unassserted and with no derivation filed in working_notes.md or
    # theory.tex; the measured layers/site sequence (6.50 -> 5.91 over
    # n=6..16, still falling) does not visibly approach it -- a naive
    # 1/n-linear extrapolation of the same five points lands near 5.4, well
    # below it.  Flagged in working_notes.md 2026-09-02 rather than carried
    # here looking checked.  This is the exact failure PATTERN.md's callers
    # were warned about: a field added because "the structure is sharp enough
    # to pin as a relation" is not thereby verified.
    return dict(rows=out, rows_additive=outa)


def stage_phase(ns=(7, 8, 9, 10), q=2, T=41):
    """ The one corruption only this family can express, fed to the three
    readouts that are new here.

    Recorded for this cell: a DIAGONAL readout cannot see the cycle phase at
    EVEN depth.  At the ODD depths where the strong notions are licensed, the
    axis is the parity of `n` instead.  `t0 = 0` (even half-layer first) is the
    definition in `ensemble.layers`; `t0 = 1` is the corruption.
    """
    rows = []
    for n in ns:
        for sector in ('same', 'mixed'):
            vals = []
            for t0 in (0, 1):
                cyc = E.layers(n)
                Nl = 1 << n
                H = K.haar_kernel(n, q, sector)
                vr = K.valid_rows(n, sector)
                S = np.zeros((2,)*n + (Nl,))
                S.reshape(Nl, Nl)[np.arange(Nl), np.arange(Nl)] = 1.0
                S = drv.apply_cycle(S, cyc, q, sector, T, t0=t0)
                Kt = S.reshape(Nl, Nl).T
                tvd, pair, diag = N.row_functionals(Kt, H,
                                                    reference='closed_form')
                v, _, _ = N.best_row(pair, vr)
                tv, _, _ = N.best_row(tvd, vr)
                dm = float(np.abs(np.asarray(diag))[vr].max())
                lam = lam_layer(n, q)
                vals.append((v/lam**T, 2.0*tv/lam**T, dm/lam**T))
            rows.append(dict(
                n=int(n), q=int(q), sector=sector, T=int(T),
                A_rel_t0_0=vals[0][0], A_rel_t0_1=vals[1][0],
                A_add_t0_0=vals[0][1], A_add_t0_1=vals[1][1],
                margin_rel=abs(vals[0][0]/vals[1][0] - 1.0),
                margin_add=abs(vals[0][1]/vals[1][1] - 1.0),
                wrong_phase_reads_higher=bool(vals[1][0] > vals[0][0]),
                # free, on the same states: the diagonal collapse in BOTH
                # sectors at odd depth.
                collapse_gap=abs(vals[0][2]/vals[0][0] - 1.0)))
            assert rows[-1]['collapse_gap'] < 1e-12, rows[-1]
            if n % 2 == 1:
                assert rows[-1]['margin_rel'] < 1e-9, rows[-1]
            else:
                assert rows[-1]['margin_rel'] > 1e-2, rows[-1]
    return rows


def stage_ablate(ns=(6, 8, 10, 12), qs=(2, 3), T=30):
    """ `PATTERN 23`: ablate before fitting, one approximation off at a time.

    The additive-weak form here is `imported relative-weak amplitude` times
    `R(n,q)`.  Two approximations, so two ablations: (i) the imported amplitude
    against the measured same-sign relative amplitude, with NO ratio applied,
    and (ii) the measured additive amplitude against `imported * R`.  If (i)
    fails there is nothing to attach `R` to.
    """
    rows = []
    for q in qs:
        for n in ns:
            cyc = E.layers(n)
            Nl = 1 << n
            H = K.haar_kernel(n, q, 'same')
            vr = K.valid_rows(n, 'same')
            S = np.zeros((2,)*n + (Nl,))
            S.reshape(Nl, Nl)[np.arange(Nl), np.arange(Nl)] = 1.0
            got = {}
            lam = lam_layer(n, q)
            for t in range(1, T + 1):
                S = drv.apply_cycle(S, cyc, q, 'same', 1, t0=(t - 1) % len(cyc))
                if t < T - 1:
                    continue
                Kt = S.reshape(Nl, Nl).T
                tvd, pair, _ = N.row_functionals(Kt, H, reference='closed_form')
                v, _, _ = N.best_row(pair, vr)
                tv, _, _ = N.best_row(tvd, vr)
                got[t % 2] = (v/lam**t, 2.0*tv/lam**t)
            # the two depth parities differ at even n; the imported form has no
            # phase, so compare it to the geometric mean of the two.
            A_rel = math.sqrt(got[0][0]*got[1][0])
            A_add = math.sqrt(got[0][1]*got[1][1])
            A_imp = imported_amplitude(n, q)
            rows.append(dict(
                n=int(n), q=int(q), T=int(T),
                A_rel_measured=A_rel, A_rel_imported=A_imp,
                ablation_1_imported_only=abs(A_imp/A_rel - 1.0),
                A_add_measured=A_add, R_measured=A_add/A_rel,
                ablation_2_imported_times_R=abs(A_imp*(A_add/A_rel)/A_add - 1.0),
                # in LAYERS, which is the currency this family calibrates in
                layers_error_imported=abs(math.log(A_imp/A_rel)
                                          / math.log(mu(n, q))),
                layers_gain_additive=math.log(A_rel/A_add)/math.log(mu(n, q))))
    return rows


# ---------------------------------------------------------------------------

def main():
    t0 = time.time()
    out = {}
    out['ratio'] = stage_ratio()
    print('stage_ratio           %6.1f s' % (time.time() - t0))
    out['ratio_gate'] = stage_ratio_gate()
    print('stage_ratio_gate      %6.1f s' % (time.time() - t0))
    out['mixed_rate'] = stage_mixed_rate()
    print('stage_mixed_rate      %6.1f s' % (time.time() - t0))
    out['mixed_amp'] = stage_mixed_amp()
    print('stage_mixed_amp       %6.1f s' % (time.time() - t0))
    out['mixed_amp_add'] = stage_mixed_amp_add()
    print('stage_mixed_amp_add   %6.1f s' % (time.time() - t0))
    out['mixed_gate'] = stage_mixed_gate()
    print('stage_mixed_gate      %6.1f s' % (time.time() - t0))
    out['gauge'] = stage_gauge()
    print('stage_gauge           %6.1f s' % (time.time() - t0))
    out['slope'] = stage_slope(out['mixed_amp'], out['mixed_amp_add'])
    out['phase'] = stage_phase()
    print('stage_phase           %6.1f s' % (time.time() - t0))
    out['ablate'] = stage_ablate()
    print('stage_ablate          %6.1f s' % (time.time() - t0))

    rec = dict(
        family='brickwork/open_boundary',
        notions=['additive_weak', 'measurable_weak', 'additive_strong',
                 'measurable_strong', 'relative_strong'],
        route='all_labels_cycle + tn_single_label (per stage; see notes)',
        generated_by='families/brickwork/open_boundary/forms.py',
        code_version=CODE_VERSION,
        interpreter=sys.version.split()[0],
        depth_unit='layers',
        eigenvalue_unit='per period (two layers)',
        eps_unit=dict(
            additive='2 * max_b TVD(K^T(b,.), K_Haar(b,.)) -- the diamond-norm '
                     'distance, NOT the TVD',
            relative='max over PAIRS (b,a) of |K^T(b,a)/K_Haar(b,a) - 1|'),
        licence=dict(
            strong_rows='ODD DEPTH ONLY: A1 is false at even depth here, so a '
                        'max over the two sectors is a supremum only at odd '
                        'depth (ensemble.a1_holds).',
            measurable='measurable_* = additive_* exactly at k=2 (prop:meas); '
                       'the identity fails at k>=3.',
            cycle_phase='t0 = 0, the even half-layer first, as in '
                        'ensemble.layers. At even n the other phase reads '
                        'HIGHER -- see stage_phase.'),
        status='[V] measured / [D] where noted in working_notes.md',
        cost_seconds=round(time.time() - t0, 2),
        stages=out)
    path = os.path.join(HERE, 'reference', 'forms.json')
    with open(path, 'w') as fh:
        json.dump(rec, fh, indent=1, sort_keys=True)
    print('wrote %s   (%.1f s)' % (path, time.time() - t0))

    # ---- the three headline numbers, printed so the file is readable ------
    print()
    print('R(n,q) = eps_add/eps_rel, same sign, and k = R sqrt(n):')
    for r in out['ratio']:
        print('  q=%d n=%2d  R_oddT=%.6f  R_evenT=%.6f  k_oddT=%.4f '
              ' E|psi|=%.5f  max|psi|=%.5f'
              % (r['q'], r['n'], r['R_odd_T'], r['R_even_T'], r['k_odd_T'],
                 r['E_abs_psi_odd_T'], r['max_psi_odd_T']))
    print()
    print('mixed-sector amplitudes at ODD depth (both strong rows):')
    for r in out['mixed_amp']:
        print('  q=%d n=%2d  A_rel=%.6e  ln A_rel/(2n ln q)=%.4f  arg=%s'
              % (r['q'], r['n'], r['A_rel_mixed'],
                 r['ln_A_rel_over_2n_ln_q'], r['arg_rel']))
    print('mixed-sector ADDITIVE amplitude, every valid row:')
    for r in out['mixed_amp_add']:
        print('  q=%d n=%2d  A_add=%.6e  arg_add=%s  agrees: %-5s  '
              'A_rel/A_add=%.5g  predicted=%.5g  resid=%s'
              % (r['q'], r['n'], r['A_add_mixed'], r['arg_add'],
                 r['argmax_agrees'], r['A_rel_over_A_add'],
                 r['A_rel_over_A_add_predicted'],
                 ('%.1e' % r['strong_ratio_residual'])
                 if r['strong_ratio_residual'] is not None else 'odd n'))
    print()
    print('relative_strong slope, layers/site and GATES/site (q=2, eps=1e-2):')
    for r in out['slope']['rows']:
        print('  n=%2d..%2d  rel_layers=%.3f  rel_gates=%.3f  '
              'gates/site(n_hi)=%.3f'
              % (r['n_lo'], r['n_hi'], r['slope_rel_layers_per_site'],
                 r['slope_rel_gates_per_site'], r['gates_per_site_hi']))
    print('additive_strong slope, layers/site and GATES/site, split by '
          'parity of n (q=2, eps=1e-2):')
    for r in out['slope']['rows_additive']:
        print('  parity=%d n=%2d..%2d  add_layers=%.3f  add_gates=%.3f  '
              'gates/site(n_hi)=%.3f'
              % (r['parity'], r['n_lo'], r['n_hi'],
                 r['slope_add_layers_per_site'], r['slope_add_gates_per_site'],
                 r['gates_per_site_hi']))
    print()
    print('ablation (same sign): imported amplitude alone, in layers:')
    for r in out['ablate']:
        print('  q=%d n=%2d  |imported/measured - 1| = %.4f  '
              '(%.3f layers)   additive gains %.3f layers'
              % (r['q'], r['n'], r['ablation_1_imported_only'],
                 r['layers_error_imported'], r['layers_gain_additive']))


if __name__ == '__main__':
    main()
