#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The dominant eigenvector of `graphs/path`, and the three scalars every notion
reads off it.  `PATTERN.md` 2.4 test 2, 2.5, and the `r = 1` closed form of
section C.

WHY ONE FILE FOR THREE NOTIONS.  Under `A6` + `A7` the whole amplitude side of
this family is functionals of ONE object, `u_1`:

    relative_weak / relative_strong   c_1(b) = u_1(b)^2                 (2.5)
    anticoncentration                 c_1(0) = u_1(0)^2                 (B)
    additive_* / measurable_*         max_b |u_1(b)| * E_pi|u_1|        (C)

The third line is the one worth stating carefully, because it is what makes the
additive amplitude DERIVABLE rather than fitted.  `PATTERN.md` section C:
`<pi, u_1> = 0` (every non-stationary right eigenvector is `L2(pi)`-orthogonal
to the constant), so `E_pi[u_1^+] = E_pi[u_1^-] = (1/2) E_pi|u_1|`, the positive
part of `u_1(b) u_1` is `|u_1(b)|` times whichever half matches the sign, and
the `2` in `eps_a = 2 max_b TVD` cancels the half exactly:

    eps_a(T)  =  lambda_1^T * max_b |u_1(b)| * E_pi|u_1|      [r = 1, no erf]

No `erf` and no fitted constant.  `assert_pi_orthogonal` checks the hypothesis
numerically rather than assuming it -- it is simultaneously the check that what
we hold is the eigenvector and not a surviving stationary component.

THE GAUGE.  `eigh` on `S = sign(K) sqrt(K K^T)`, built from the KERNEL and never
from `pi` (`spectrum.symmetrise`; `PATTERN.md` 2.5).  `u_i = v_i / sqrt(pi)`
recovers the stochastic-gauge right eigenvector normalised so that
`sum_a pi(a) u_i(a) u_j(a) = delta_ij`, which is the normalisation the expansion
`K^T(b,a)/pi(a) - 1 = sum_i lambda_i^T u_i(a) u_i(b)` needs.  Both are asserted.

Reach is `n <= 12`: dense `4^n` in `apply_layer`.

WHAT THIS FILE DOES NOT CLAIM.  There is no semi-empirical FORM for `u_1` here
(`PATTERN.md` 2.5b), and the working notes record the search that failed: `u_1`
regressed on `{1, a_j}`, `{1, (-1)^{a_j}}`, `{1, walls}` and
`{1, signed walls}` leaves relative max residuals `0.20`-`0.85` at `n = 6, 8`.
It is a Slater determinant over the wall modes and the pointwise formula is
unwritten -- this family's `README.md` already lists it as the open item, and
`PATTERN.md`'s coverage table records that no family on the grid has a derived
amplitude.  So the amplitudes below are `[V]` measurements over a stated `n`
range, and the additive one is `[D]` *given* the relative one, which is a
strictly weaker and honest claim than a closed form.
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
from families.graphs.path import spectrum as SP                    # noqa: E402


#: A `c_i(a)` at or below this is read as an EXACT zero produced by the label's
#: stabiliser, not as a small amplitude.  Measured separation on this family is
#: enormous and that is the point of quoting a number rather than a verdict:
#: the dead modes come back at `1e-32`-`1e-27` and the live ones at
#: `1e-2`-`1e+1`, so 25 orders of magnitude separate the two populations at
#: every `n = 6..12` and `q = 2, 3`.  `PATTERN.md` section 0.3: quote the floor
#: value, because `0` and `1e-25` license different claims.
DEAD_TOL = 1e-20

#: "This label also attains the maximum", relative.  Same constant as
#: `shared.notions.TIE_TOL`; named here so the tie counts below say what they
#: were counted with.
TIE_TOL = 1e-12


def b_star(n):
    """ The reflection-symmetric label `10...01` -- bits set at BOTH endpoints
    of the chain and nowhere else, in `shared.kernels`' site-0-is-MSB
    convention: `9, 33, 129, 513` at `n = 4, 6, 8, 10`.

    This is a CANDIDATE the code checks, never an input it trusts:
    `stage_amplitude` measures `argmax_b |u_1(b)|` over all labels and records
    whether it agrees.  The same label is the
    `relative_weak` pair argmax on the curve, measured independently.
    """
    if n < 2:
        raise ValueError(f'need n >= 2, got n={n}')
    return (1 << (n - 1)) | 1


def eigensystem(n, q, sector='same', p=0, top=8, allow_mixed_columns=False):
    """ `(labels, lambdas, U, pi)` for one ergodic class.

    **REFUSES THE MIXED SECTOR BY DEFAULT, AND THE REFUSAL IS THE POINT.**  On
    this family every non-unit mixed level is exactly two-fold, so an
    individual `u_i` there is defined only up to a rotation inside its doublet
    and every per-mode or per-label number read off one member is a LAPACK basis
    artefact.  `lem:cutbasis` sharpens that from "moves by up to 2.2x" to "no
    information at all": the point value sweeps the whole interval `[c, c+t_M]`
    with both endpoints attained, and **no tolerance can detect it**, because
    the identity a guard would check can always be restored by a basis choice.
    Use `mixed_projector` instead, which is `P_r`-measurable and therefore well
    posed.  `allow_mixed_columns=True` exists only for `stage_teeth`, which
    exhibits the sweep rather than using it.

    `sector='same'` -> one parity block of `|b|`; `sector='mixed'` -> the
    complement of the absorbing all-ones label.  The two restrictions are
    different objects (`PATTERN.md` A G1) and applying the same-sign one in the
    mixed sector silently returns `lambda_1 = 1`; `assert_class_restriction`
    below is what refuses that.

    `U[:, i] = u_i`, columns ordered by descending eigenvalue with `i = 0` the
    stationary mode.  `top` truncates the returned columns only.
    """
    Kd = SP.dense_kernel(n, q, sector)
    if sector == 'same':
        idx = SP.parity_index(n, p)
        pi = K.stationary(n, q, 'same', p)[idx]
    elif sector == 'mixed':
        if not allow_mixed_columns:
            raise AssertionError(
                'refusing to hand out individual mixed-sector eigenvectors on '
                'graphs/path: every non-unit mixed level is exactly two-fold '
                '(F76), so a per-mode reading is a basis artefact and no '
                'tolerance detects it (lem:cutbasis). Use mixed_projector().')
        idx = SP.mixed_index(n)
        pi = K.stationary(n, q, 'mixed')[idx]
        pi = pi/pi.sum()
    else:
        raise ValueError(f'{sector!r} is not a sector')
    Kb = Kd[np.ix_(idx, idx)]
    w, V = np.linalg.eigh(SP.symmetrise(Kb))
    o = np.argsort(w)[::-1]
    w, V = w[o], V[:, o]
    U = V/np.sqrt(pi)[:, None]
    # sign convention: make u_i positive at its own largest-|.| entry, so that
    # `max_b u_1(b)` and `max_b |u_1(b)|` agree and a reported sign is stable.
    for i in range(U.shape[1]):
        j = int(np.argmax(np.abs(U[:, i])))
        if U[j, i] < 0:
            U[:, i] = -U[:, i]
    assert_class_restriction(w, sector)
    return idx, w[:top + 1], U[:, :top + 1], pi


def assert_class_restriction(w, sector, tol=1e-10):
    """ Exactly ONE unit eigenvalue after the restriction.

    `A7`: each sector has two closed classes, so the UNRESTRICTED kernel has
    `lambda_1 = 1` in both sectors and every downstream number is vacuous.  This
    is the assertion `PATTERN.md` A G1 asks to be written rather than
    remembered, and it names the decomposition it is enforcing.
    """
    units = int(np.sum(np.abs(w - 1.0) < tol))
    if units != 1:
        raise AssertionError(
            f'{units} unit eigenvalues after restricting the {sector} sector, '
            f'expected 1. Two means the restriction did not happen: same-sign '
            f'wants a parity block of |b|, mixed wants the complement of the '
            f'absorbing all-ones label, and they are different objects.')


def assert_pi_orthogonal(pi, U, tol=1e-11):
    """ `<pi, u_i> = 0` for every `i >= 1`, and `<pi u_i, u_j> = delta_ij`.

    The first is the hypothesis the `r = 1` additive closed form rests on
    (`PATTERN.md` section C) AND the check that no stationary component
    survived; the second is the normalisation the eigenvector expansion needs.
    Both are one reduction each, so there is no reason to assume either.
    """
    ov = np.abs(pi @ U[:, 1:]).max()
    if ov > tol:
        raise AssertionError(f'<pi, u_i> = {ov:.2e} > {tol:.0e}: either the '
                             f'reference measure is not stationary or a '
                             f'stationary component survived in u_i')
    G = U.T @ (pi[:, None]*U)
    off = float(np.abs(G - np.eye(G.shape[0])).max())
    if off > 1e-9:
        raise AssertionError(f'L2(pi) orthonormality residual {off:.2e}')
    return float(ov), off


# ------------------------------------------------------- the three functionals
def amplitude_relative(n, q, p=0):
    """ `c_1(b*) = max_b u_1(b)^2` in one parity block -- the `relative_weak`
    amplitude at rank 1 (`PATTERN.md` 2.5, on the diagonal under `A6`). """
    idx, w, U, pi = eigensystem(n, q, 'same', p, top=1)
    return float(np.max(U[:, 1]**2))


def amplitude_additive(n, q, p=0):
    """ `max_b |u_1(b)| * E_pi|u_1|` -- the `additive_weak` amplitude at rank 1,
    section C's `l1` closed form, with the factor `2` of `eps_a = 2 max_b TVD`
    already cancelled against the `1/2` from `<pi, u_1> = 0`. """
    idx, w, U, pi = eigensystem(n, q, 'same', p, top=1)
    assert_pi_orthogonal(pi, U)
    u = U[:, 1]
    return float(np.abs(u).max()*(pi @ np.abs(u)))


def mixed_projector(n, q, r=2):
    """ The rank-`r` spectral projector of the mixed sector's non-absorbing
    class, and the two `P_r`-MEASURABLE quantities a readout may use.

    `r` is closed upward through `spectrum.close_multiplet` first, so an
    odd `r` becomes the next even one and a cut this family cannot justify is
    REFUSED rather than silently taken.  Returns
    `(labels, r_used, lambdas, P, pi, diag)` where `P` is `2^n-1` square and
    `diag(b) = P[b,b]/pi(b)` is the amplitude the relative readout wants --
    formed as a projector diagonal, never as a sum of two squared eigenvector
    components and a difference (`PATTERN.md` 0.3: at `n=64` in another family
    the two contributions were `1.05e12` each and `8.7e-2` together).
    """
    Kd = SP.dense_kernel(n, q, 'mixed')
    idx = SP.mixed_index(n)
    pi = K.stationary(n, q, 'mixed')[idx]
    pi = pi/pi.sum()
    w, V = np.linalg.eigh(SP.symmetrise(Kd[np.ix_(idx, idx)]))
    o = np.argsort(w)[::-1]
    w, V = w[o], V[:, o]
    assert_class_restriction(w, 'mixed')
    r_used = SP.close_multiplet(w, r)
    Q = V[:, 1:r_used + 1]
    P = Q @ Q.T                       # symmetrised gauge: P is D^1/2 P_stoch D^-1/2
    diag = np.diag(P)/pi              # = sum_{i<=r} u_i(b)^2, basis-free
    return idx, r_used, w[:r_used + 1], P, pi, diag


# ----------------------------------------------------------------- the stages
NS = (4, 5, 6, 7, 8, 9, 10, 11, 12)
QS = (2, 3)


def stage_live_modes(ns=(6, 8, 10, 11, 12), qs=QS, verbose=True):
    """ `PATTERN.md` 2.4 test 2 / A G3 item 2: `c_i(b*)` for the top levels,
    with the level's SUBSET label attached rather than its rank.

    A rank is not a durable name for a level on this family -- the level
    ordering of `{3}` against `{1,2}` changes with `n` -- so the live/dead
    verdict is recorded against `S`, which is what makes it comparable across
    `n` and what `spectrum.lambda_live_next` reads.
    """
    rows = []
    for n in ns:
        for q in qs:
            idx, w, U, pi = eigensystem(n, q, 'same', 0, top=7)
            assert_pi_orthogonal(pi, U)
            bs = b_star(n)
            j = int(np.where(idx == bs)[0][0])
            top = SP.top_block_levels(n, q, 8)
            modes = []
            for i in range(1, len(w)):
                ci = float(U[j, i]**2)
                lam, S = top[i] if i < len(top) else (float(w[i]), None)
                if abs(lam - w[i]) > 1e-9:
                    lam, S = float(w[i]), None       # level order surprised us
                modes.append(dict(i=i, lam=float(w[i]), subset=list(S) if S
                                  else None, c_i_bstar=ci,
                                  live=bool(ci > DEAD_TOL)))
            rows.append(dict(n=n, q=q, b_star=int(bs),
                             b_star_bits=format(bs, f'0{n}b'),
                             stabiliser='reflection j -> n-1-j',
                             dead_tol=DEAD_TOL, modes=modes,
                             lambda_live_next_closed_form=SP.lambda_live_next(
                                 n, q)))
            if verbose:
                lv = [m for m in modes if m['live']]
                dd = [m for m in modes if not m['live']]
                print(f'  n={n} q={q}: live S='
                      f'{[m["subset"] for m in lv]} '
                      f'dead S={[m["subset"] for m in dd]} '
                      f'(dead mass <= {max(m["c_i_bstar"] for m in dd):.1e})')
                got = max(m['lam'] for m in lv if m['i'] > 1)
                print(f'       largest live level below lambda_1: {got:.9f}, '
                      f'closed form '
                      f'{rows[-1]["lambda_live_next_closed_form"]:.9f}, '
                      f'diff {abs(got - rows[-1]["lambda_live_next_closed_form"]):.1e}')
    return rows


def stage_amplitude(ns=NS, qs=QS, verbose=True):
    """ The three functionals, per parity block, with argmax + tie count.

    TIE UNIT IS **LABELS**.  There is no lumped or class coordinate anywhere in
    this route -- it is the dense `2^n` one -- so `labels` is the only unit
    available and saying so is the whole of `PATTERN.md` section C 2.1-2.2's
    `tie_unit` requirement.  A weight count would be a different integer.
    """
    rows = []
    for n in ns:
        for q in qs:
            for p in (0, 1):
                idx, w, U, pi = eigensystem(n, q, 'same', p, top=2)
                ov, orth = assert_pi_orthogonal(pi, U)
                u = U[:, 1]
                au = np.abs(u)
                mx = float(au.max())
                ties = int(np.sum(au >= (1 - TIE_TOL)*mx))
                arg = int(idx[int(np.argmax(au))])
                Epi = float(pi @ au)
                rows.append(dict(
                    n=n, q=q, parity=p, dim=int(len(idx)),
                    lambda_1=float(w[1]),
                    argmax_label=arg, argmax_bits=format(arg, f'0{n}b'),
                    is_b_star=bool(arg == b_star(n)),
                    tie_count=ties, tie_unit='labels (dense 2^n route; there '
                                             'is no class coordinate here)',
                    tie_tol=TIE_TOL,
                    pi_at_argmax_over_pi_max=float(
                        pi[int(np.argmax(au))]/pi.max()),
                    max_abs_u1=mx,
                    amplitude_relative=mx*mx,
                    E_pi_abs_u1=Epi,
                    amplitude_additive=mx*Epi,
                    sqrt_2_over_pi=float(np.sqrt(2/np.pi)),
                    erf_closure_ratio=Epi/float(np.sqrt(2/np.pi)),
                    pi_orthogonality=ov, orthonormality=orth))
                if verbose and p == 0:
                    r = rows[-1]
                    print(f'  n={n:>3} q={q} p={p}: argmax='
                          f'{r["argmax_bits"]} (b*? {r["is_b_star"]}) ties='
                          f'{ties} | max|u1|={mx:.6f} c_1={mx*mx:.6f} '
                          f'E_pi|u1|={Epi:.7f} '
                          f'(/sqrt(2/pi) = {r["erf_closure_ratio"]:.5f}) '
                          f'A_add={mx*Epi:.6f}')
    return rows


def stage_anticoncentration_amplitude(ns=NS, qs=QS, verbose=True):
    """ Section B: the label is fixed at all-zeros, so the amplitude is
    `c_1(0) = u_1(0)^2` and nothing else.  Reported beside `max_b c_1(b)` so the
    gap between the two notions -- which IS the dominant-label question -- is a
    number rather than a remark. """
    rows = []
    for n in ns:
        for q in qs:
            idx, w, U, pi = eigensystem(n, q, 'same', 0, top=1)
            j = int(np.where(idx == 0)[0][0])
            c0 = float(U[j, 1]**2)
            cmax = float(np.max(U[:, 1]**2))
            rows.append(dict(n=n, q=q, c_1_allzeros=c0, c_1_max=cmax,
                             ratio=c0/cmax))
            if verbose:
                print(f'  n={n:>3} q={q}: c_1(0)={c0:.6f} vs max_b c_1(b)='
                      f'{cmax:.6f}, ratio={c0/cmax:.6f}')
    return rows


def stage_teeth(verbose=True):
    """ Show the two assertions can fail (`PATTERN.md` section 0.8 item 4). """
    out = {}
    n, q = 6, 2
    # 1. no restriction at all -> two unit eigenvalues
    Kd = SP.dense_kernel(n, q, 'same')
    w = np.sort(np.linalg.eigh(SP.symmetrise(Kd))[0])[::-1]
    try:
        assert_class_restriction(w, 'same')
        out['unrestricted_same'] = 'DID NOT FIRE -- BUG'
    except AssertionError as exc:
        out['unrestricted_same'] = f'fired: {exc}'
    out['unrestricted_same_lambda_1'] = float(w[1])
    # 2. a stationary component planted in u_1
    idx, wv, U, pi = eigensystem(n, q, 'same', 0, top=2)
    Ubad = U.copy()
    Ubad[:, 1] = Ubad[:, 1] + 1e-6
    try:
        assert_pi_orthogonal(pi, Ubad)
        out['planted_stationary_1e-6'] = 'DID NOT FIRE -- BUG'
    except AssertionError as exc:
        out['planted_stationary_1e-6'] = f'fired: {exc}'
    # 3. lem:cutbasis: a per-mode read inside a mixed doublet is a basis
    #    artefact.  Rotate inside the doublet and watch the POINT value sweep
    #    while the projector diagonal does not move.
    idxm, r_used, wm, P, pim, dg = mixed_projector(n, q, 1)
    _, _, _, Um, _ = None, None, None, None, None
    idx2, wm2, U2, pi2 = eigensystem(n, q, 'mixed', top=2,
                                     allow_mixed_columns=True)
    b = int(np.argmax(dg))
    sweep = []
    for th in np.linspace(0, np.pi, 9):
        a = np.cos(th)*U2[:, 1] + np.sin(th)*U2[:, 2]
        sweep.append(float(a[b]**2))
    out['mixed_doublet_point_sweep'] = dict(
        label=int(idxm[b]), rank_used=int(r_used),
        min=float(min(sweep)), max=float(max(sweep)),
        projector_diagonal=float(dg[b]),
        note='the point value sweeps the doublet; the projector diagonal is '
             'the basis-free number and is what any readout must quote')
    # 4. the mixed sector read with the same-sign restriction
    try:
        Kmix = SP.dense_kernel(n, q, 'mixed')
        ip = SP.parity_index(n, 0)
        wp = np.sort(np.linalg.eigvals(Kmix[np.ix_(ip, ip)]).real)[::-1]
        out['mixed_with_parity_mask_lambda_1'] = float(wp[1])
    except Exception as exc:                                  # pragma: no cover
        out['mixed_with_parity_mask_lambda_1'] = repr(exc)
    if verbose:
        for k, v in out.items():
            print(f'  {k}: {v}')
    return out


def run(verbose=True):
    t0 = time.time()
    rec = dict(family='graphs/path', generated_by='families/graphs/path/'
                                                  'eigenvector.py',
               code_version=1, notion='amplitude (relative/additive/anticon)',
               sector='same', interpreter=sys.executable, status='[V]',
               tolerance=1e-11, route='dense_2n eigh, symmetrised from the '
                                      'kernel, stochastic-gauge u_i = v/sqrt(pi)')
    if verbose:
        print('live modes at b* (2.4 test 2):')
    rec['live_modes'] = stage_live_modes(verbose=verbose)
    if verbose:
        print('amplitudes:')
    rec['amplitude'] = stage_amplitude(verbose=verbose)
    if verbose:
        print('anticoncentration amplitude (section B):')
    rec['anticoncentration'] = stage_anticoncentration_amplitude(
        verbose=verbose)
    if verbose:
        print('teeth:')
    rec['teeth'] = stage_teeth(verbose=verbose)
    rec['cost_seconds'] = round(time.time() - t0, 3)
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, 'results', 'eigenvector.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(rec, fh, indent=1, sort_keys=True)
    if verbose:
        print(f'wrote {path}  ({rec["cost_seconds"]} s)')
    return rec


if __name__ == '__main__':
    run()
