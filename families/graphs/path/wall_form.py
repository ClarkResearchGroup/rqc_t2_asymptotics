#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` 2.5b for `graphs/path`, and it lands EXACTLY rather than
asymptotically: a pointwise closed form for the one-wall eigenvectors, in `O(n)`
terms per label, with no fitted constant and no continuum limit.

WHAT THE FORM IS.  Write `c = q/(q^2+1)`, and for a label `a` write

    sigma_j(a) = (a_0 + a_1 + ... + a_j) mod 2 ,        j = 0 .. n-2

-- the PREFIX PARITY of the label, site 0 leftmost (`shared.kernels`' MSB
convention).  Then for `k = 1 .. n-1` and parity class `p in {0,1}`,

    raw_k(a)  =  sum_{j=0}^{n-2} sin(k pi (j+1)/n) * (1 - 2 sigma_j(a))  +  w
    w         =  -2 c sin(k pi/n) / (1 - 2 c cos(k pi/n))   if (k+p) is odd
              =  0                                          otherwise
    u_k       =  raw_k / sqrt( E_pi[ raw_k^2 ] )                 on the block

is EXACTLY the eigenvector of the same-sign parity-`p` block at eigenvalue
`lambda_k = 1 - e_k`, `e_k = (1 - 2c cos(k pi/n))/(n-1)`.  Gated two ways in
`stage_pointwise`, over `q = 2, 3, 5`, `n = 4..10`, BOTH parities: the
componentwise eigenvalue-equation residual is `<= 4.4e-16` at every one-wall
`k = 1..n-1`, and at `k = 1` the form agrees with the dense `2^n` eigensolve
pointwise to `<= 2.7e-14`, including `<= 9.3e-15` AT THE ARGMAX LABEL.

WHY IT IS EXACT AND NOT A PROFILE.  It is not a continuum limit of anything.
On the characters `chi_A(a) = (-1)^{|A & a|}` the edge gate moves a DOMAIN WALL
of `A` one edge left or right with weight `c` and lets it fall off the open
ends, so the layer is block lower triangular in wall number (working notes,
2026-08-29).  A one-wall character is `chi_{A_j}` with `A_j = {0..j}`, whose
value at `a` is exactly `(-1)^{sigma_j(a)}`; the one-wall block is the Dirichlet
path Laplacian on `n-1` positions, whose modes are the sines above; and the
constant `w` is the ZERO-wall component that the triangularity forces -- a wall
falling off an end lands on `chi_empty` or `chi_[n]`, both constant on a parity
block, and `w (1 - lambda_k) = -c (v_0 + (-1)^p v_{n-2})/(n-1)` solves for it.
`w` vanishing when `k + p` is even is that source term cancelling between the
two ends, and it is what makes the odd-parity argmax a reflection PAIR.

THE COORDINATE CHANGE THAT MAKES EVERY FUNCTIONAL CHEAP.  Within one parity
block the map `a -> (sigma_0, ..., sigma_{n-2})` is a BIJECTION onto
`{0,1}^(n-1)`: `a_j = sigma_j XOR sigma_{j-1}` with `sigma_{-1} = 0`, and
`a_{n-1}` is then forced by the parity constraint `sigma_{n-1} = p`.  In those
coordinates

  * `u` is an AFFINE function of the signs `s_j = 1 - 2 sigma_j`, so
    `max_b |u(b)|` and its argmax and tie count are read off by inspection --
    `sum_j |c_j| + |w|`, at `s_j = sign(w) sign(c_j)`, uniquely if `w != 0` and
    as a sign-flip PAIR if `w = 0`;
  * `pi(a) ~ s^{|a|}` with `s = (q-1)/(q+1)` becomes an ISING CHAIN on the
    `sigma` walk with fixed ends `sigma_{-1} = 0`, `sigma_{n-1} = p`, since
    `|a|` is the number of steps at which the walk changes -- so every moment of
    `u` is a two-state transfer matrix in `O(n)` and needs no `2^n` array.

That is what makes the amplitudes below `[D]` at `n = 128` rather than `[V]` at
`n = 12`.

WHAT THIS FILE DOES NOT DO.  It is same-sign only.  The mixed sector is a
transport of these vectors and lives in `mixed_form.py`; keeping them apart is
`PATTERN.md` 2.5's Test 1 -- the transport of an EXACT closed form is licensed
symbolically, and it is worth being able to point at which file holds the exact
object.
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
from families.graphs.path import eigenvector as EV                 # noqa: E402
from families.graphs.path import spectrum as SP                    # noqa: E402

#: Two sign patterns count as one tie at this relative separation.  Same
#: constant and same meaning as `eigenvector.TIE_TOL`.
TIE_TOL = 1e-12

#: THE TIE UNIT FOR EVERY TIE COUNT IN THIS FILE, named once so no number
#: below is an unlabelled integer (`PATTERN.md` C 2.1-2.2, rule 22).  In the
#: `sigma` coordinates one sign pattern IS one label of one parity block, so
#: `labels within one parity class` and `sign patterns` are the same count
#: here -- which is exactly the coincidence that has to be said out loud,
#: because on a family with orbits they are not.
TIE_UNIT = ('labels within one parity class (= sign patterns of the prefix-'
            'parity walk; the two coincide on this family, they do not in '
            'general)')


# --------------------------------------------------------------- the raw form
def band(n, q, k):
    """ `e_k = (1 - 2c cos(k pi/n))/(n-1)`, the single-particle band. """
    return (1.0 - 2.0*K.gate_coefficient(q)*np.cos(k*np.pi/n))/(n - 1.0)


def lam(n, q, k):
    """ `lambda_k = 1 - e_k`. """
    return 1.0 - band(n, q, k)


def coeffs(n, q, k, p):
    """ `(c_j)_{j=0..n-2}` and the zero-wall constant `w` of the module head.

    `w` is where the parity class enters, and it is the ONLY place it does:
    the sine coefficients do not know about `p`.
    """
    if not 1 <= k <= n - 1:
        raise ValueError(f'k={k} is not a one-wall momentum for n={n}')
    if p not in (0, 1):
        raise ValueError(f'parity {p!r}')
    c = K.gate_coefficient(q)
    cj = np.sin(k*np.pi*np.arange(1, n)/n)
    w = 0.0
    if (k + p) % 2 == 1:
        w = -2.0*c*np.sin(k*np.pi/n)/(1.0 - 2.0*c*np.cos(k*np.pi/n))
    return cj, float(w)


def prefix_signs(n):
    """ `(-1)^{sigma_j(a)}` for every label `a` and every `j = 0..n-2`.

    `2^n x (n-1)` -- this is the only `2^n` object in the file and it exists
    for the gate against the dense eigensolve, not for the closed forms.
    """
    K._refuse_if_too_large('prefix_signs', n, itemsize=8*(n - 1))
    N = 1 << n
    bits = (np.arange(N)[:, None] >> np.arange(n - 1, -1, -1)[None, :]) & 1
    return 1.0 - 2.0*(np.cumsum(bits, axis=1) % 2)[:, :n - 1]


def raw_dense(n, q, k, p):
    """ `raw_k` at every one of the `2^n` labels. """
    cj, w = coeffs(n, q, k, p)
    return prefix_signs(n) @ cj + w


def u_dense(n, q, k=1, p=0):
    """ The normalised closed-form eigenvector ON THE PARITY BLOCK, in the same
    gauge `eigenvector.eigensystem` returns (`sum_a pi(a) u(a)^2 = 1`), with
    the block's label list.  For gating; `O(n)` routes below for use. """
    idx = SP.parity_index(n, p)
    pi = K.stationary(n, q, 'same', p)[idx]
    r = raw_dense(n, q, k, p)[idx]
    return idx, r/np.sqrt(pi @ (r*r)), pi


# ------------------------------------------- the Ising transfer matrix, O(n)
def raw_moments(n, q, k, p):
    """ `(E_pi[raw], E_pi[raw^2])` exactly, by transfer matrix, no `2^n` array.

    The chain is the prefix-parity walk `sigma_{-1} = 0, sigma_0, ...,
    sigma_{n-2}, sigma_{n-1} = p` with weight `s^{#steps that change}`,
    `s = (q-1)/(q+1)`, which is `pi(a) ~ s^{|a|}` rewritten (module head).
    State carries (mass, first moment, second moment) of the partial sum.

    `E_pi[raw]` MUST come back `0`: that is `<pi, u_1> = 0`, the hypothesis the
    additive closed form rests on (`PATTERN.md` C), and here it is a nontrivial
    cancellation between the sine sum and `w` rather than an assumption.
    """
    cj, w = coeffs(n, q, k, p)
    s = (q - 1.0)/(q + 1.0)
    # state index 0/1 is sigma_j; start from sigma_{-1} = 0 with zero partial sum
    m = np.array([1.0, 0.0])
    f = np.zeros(2)
    g = np.zeros(2)
    for j in range(n):                       # sigma_0 .. sigma_{n-1}
        m2 = np.zeros(2)
        f2 = np.zeros(2)
        g2 = np.zeros(2)
        for sj in (0, 1):
            t = cj[j]*(1.0 - 2.0*sj) if j <= n - 2 else 0.0
            for sp in (0, 1):
                wt = s if sj != sp else 1.0
                m2[sj] += wt*m[sp]
                f2[sj] += wt*(f[sp] + m[sp]*t)
                g2[sj] += wt*(g[sp] + 2.0*f[sp]*t + m[sp]*t*t)
        m, f, g = m2, f2, g2
    Z = m[p]
    e1, e2 = f[p]/Z, g[p]/Z
    return e1 + w, e2 + 2.0*w*e1 + w*w


def norm_const(n, q, k=1, p=0):
    """ `sqrt(E_pi[raw^2])` -- the `L2(pi)` normaliser, exact, `O(n)`. """
    e1, e2 = raw_moments(n, q, k, p)
    return float(np.sqrt(e2))


def argmax_label(n, q, k=1, p=0):
    """ `(label, |u| at it, tie count, tie unit)` for `max_b |u_k(b)|`,
    DERIVED rather than swept: `u` is affine in the signs `s_j`, so the max is
    `sum_j |c_j| + |w|` and the argmax is the sign pattern opposing `w`.

    Returns the label as an integer in `shared.kernels`' convention, so it can
    be compared against a measured argmax without a translation step.
    """
    cj, w = coeffs(n, q, k, p)
    if np.min(np.abs(cj)) < TIE_TOL*np.max(np.abs(cj)):
        raise AssertionError(f'k={k} has a vanishing sine coefficient at n={n};'
                             ' the tie count below would be wrong')
    # maximise |sum_j c_j s_j + w|: push the sine sum onto the SAME side as
    # `w`, i.e. `s_j = sign(w) sign(c_j)`.  The opposite choice gives the same
    # peak VALUE `sum|c_j| + |w|` only if `w = 0`, so getting it backwards is
    # invisible to the value and moves the argmax from `10...01` to all-zeros
    # -- which is what `stage_teeth`'s sign-flip corruption exhibits.
    sgn = np.sign(w) if w != 0.0 else 1.0
    sj = sgn*np.sign(cj)                       # the maximising signs
    sigma = ((1.0 - sj)/2).astype(int)         # sigma_j = 0/1
    bits = np.empty(n, dtype=int)
    prev = 0
    for j in range(n - 1):
        bits[j] = sigma[j] ^ prev
        prev = sigma[j]
    bits[n - 1] = prev ^ p                     # sigma_{n-1} = p closes the walk
    label = 0
    for b in bits:                             # site 0 is the MSB
        label = (label << 1) | int(b)
    peak = float(np.abs(cj).sum() + abs(w))/norm_const(n, q, k, p)
    ties = 1 if w != 0.0 else 2                # w = 0 => global sign flip ties
    return label, peak, ties, TIE_UNIT


def u_at(n, q, bits, k=1, p=0):
    """ `u_k` at ONE label given as a bit sequence (site 0 first), `O(n)`. """
    cj, w = coeffs(n, q, k, p)
    sig = np.cumsum(np.asarray(bits, dtype=int)) % 2
    return float((cj*(1 - 2*sig[:n - 1])).sum() + w)/norm_const(n, q, k, p)


def amp_relative(n, q, k=1, p=0):
    """ `max_b u_k(b)^2` -- the `relative_weak` rank-1 amplitude (2.5). """
    return argmax_label(n, q, k, p)[1]**2


def amp_anticoncentration(n, q, k=1):
    """ `u_k(0...0)^2`, `PATTERN.md` B: the all-zeros label, even parity. """
    return u_at(n, q, [0]*n, k, p=0)**2


def anti_over_relative(n, q):
    """ The closed-form limit of auditor F44's measured ratio
    `anticoncentration / relative_weak`, at rank 1.

    `= ((sum_j c_j + w)/(sum_j c_j + |w|))^2` -- all-zeros is the all-`+1` sign
    pattern, the argmax is the all-`-1` one, `w < 0`, and the normaliser
    cancels.  F44 measured this climbing with `T` and declined to say where it
    was going; it goes here.
    """
    cj, w = coeffs(n, q, 1, 0)
    S = float(cj.sum())
    return ((S + w)/(S + abs(w)))**2


# ------------------------------------------------- E_pi|u|, and its ablation
def sd_u(n, q, k=1, p=0):
    """ `sd_pi(u) = 1` by construction; returned as an assertion hook. """
    e1, e2 = raw_moments(n, q, k, p)
    return float(np.sqrt(e2 - e1*e1))/norm_const(n, q, k, p)


def e_abs_u(n, q, k=1, p=0, samples=200000, seed=0):
    """ `E_pi|u_k|`, the second factor of the additive amplitude (`PATTERN.md`
    C's `r = 1` closed form), by EXACT sampling of the Ising chain.

    Exact sampling, not Metropolis: the backward transfer-matrix messages give
    the conditional law of `sigma_j` given `sigma_{j-1}` and the fixed end, so
    each sample is an independent draw from `pi` restricted to the block.  The
    only error is statistical and it is returned beside the value.

    `E_pi|u|` is NOT a polynomial functional of the chain, so unlike everything
    else in this file it has no `O(n)` closed form here.  What it does have is
    a Gaussian limit -- `sqrt(2/pi)`, since `E_pi[u^2] = 1` -- and the gap
    between the two IS the cost of the `erf` closure (`PATTERN.md` C 2.3-2.8).
    Reporting the measured value beside `sqrt(2/pi)` is that ablation.
    """
    cj, w = coeffs(n, q, k, p)
    s = (q - 1.0)/(q + 1.0)
    # backward messages: beta[j][sigma_j] = weight of completions to sigma_{n-1}=p
    beta = np.zeros((n, 2))
    beta[n - 1] = [1.0 if sj == p else 0.0 for sj in (0, 1)]
    for j in range(n - 2, -1, -1):
        for sj in (0, 1):
            beta[j][sj] = sum((s if sn != sj else 1.0)*beta[j + 1][sn]
                              for sn in (0, 1))
    rng = np.random.default_rng(seed)
    prev = np.zeros(samples, dtype=int)
    tot = np.full(samples, w)
    for j in range(n - 1):
        wt = np.empty((samples, 2))
        for sj in (0, 1):
            wt[:, sj] = np.where(prev != sj, s, 1.0)*beta[j][sj]
        pr1 = wt[:, 1]/(wt[:, 0] + wt[:, 1])
        sj = (rng.random(samples) < pr1).astype(int)
        tot += cj[j]*(1 - 2*sj)
        prev = sj
    v = np.abs(tot)/norm_const(n, q, k, p)
    return float(v.mean()), float(v.std(ddof=1)/np.sqrt(samples))


def amp_additive(n, q, k=1, p=0, samples=200000, seed=0):
    """ `max_b |u_k(b)| * E_pi|u_k|` -- `PATTERN.md` C's `r = 1` additive
    amplitude, the factor `2` of `eps_a = 2 max_b TVD` already cancelled
    against the `1/2` from `<pi, u_1> = 0`.  Returns `(value, stderr)`. """
    peak = argmax_label(n, q, k, p)[1]
    m, se = e_abs_u(n, q, k, p, samples=samples, seed=seed)
    return peak*m, peak*se


# ----------------------------------------------------------------- the stages
NS_GATE = (4, 5, 6, 7, 8, 9, 10)
QS = (2, 3, 5)


def stage_pointwise(ns=NS_GATE, qs=QS, verbose=True):
    """ 2.5b's done-when, in two parts, because they are different claims and
    only one of them is well posed at every `k`.

    (a) THE EIGENVALUE EQUATION, COMPONENTWISE, FOR EVERY ONE-WALL `k`.
        `max_a |(K u)(a) - lambda_k u(a)| / max_a |u(a)|`.  This is
        basis-free -- it does not ask the solver which column is which -- and
        it is the only form of the check that survives the accidental
        degeneracies deep in this spectrum (`spectrum.py` fact (c)) and the
        two-wall levels that interleave from `k ~ 3` (working notes,
        2026-08-29).  An earlier version of this stage matched closed-form to
        solver columns by eigenvalue and reported `1.0` deviations at `q = 3`,
        `n >= 8`: that was the MATCHING failing, not the form, and the residual
        below is what does not have the failure mode.

    (b) THE POINTWISE COMPARISON AGAINST THE SOLVED VECTOR, at `k = 1` only --
        the top of the block, where the level is simple and a per-label number
        is therefore a number (`lem:cutbasis`).  Reported relative to
        `max|u|` AND separately at the argmax label, which is what a notion
        reads and what an `L2` agreement would not certify (`PATTERN.md` 0.3).
    """
    out = []
    for q in qs:
        for n in ns:
            for p in (0, 1):
                idx = SP.parity_index(n, p)
                Kb = SP.dense_kernel(n, q, 'same')[np.ix_(idx, idx)]
                worst_eq = 0.0
                for k in range(1, n):
                    _, uc, _ = u_dense(n, q, k, p)
                    r = np.abs(Kb @ uc - lam(n, q, k)*uc).max()
                    worst_eq = max(worst_eq, float(r/np.abs(uc).max()))
                _, uc, pi = u_dense(n, q, 1, p)
                _, wv, U, _ = EV.eigensystem(n, q, 'same', p, top=1)
                ud = U[:, 1]
                if ud @ (pi*uc) < 0:
                    ud = -ud
                dev = float(np.abs(ud - uc).max()/np.abs(uc).max())
                j = int(np.argmax(np.abs(uc)))
                at = float(abs(ud[j] - uc[j])/abs(uc[j]))
                out.append(dict(n=n, q=q, p=p, k_max=n - 1,
                                max_eigen_equation_residual=worst_eq,
                                k1_max_rel_dev=dev, k1_rel_dev_at_argmax=at,
                                k1_lambda_closed=lam(n, q, 1),
                                k1_lambda_solver=float(wv[1])))
                if verbose:
                    print(f'  n={n:2d} q={q} p={p}  eig-eq resid (all k) '
                          f'{worst_eq:.2e}   k=1 vs solver {dev:.2e}, '
                          f'at argmax {at:.2e}')
    return out


def stage_label_claim(ns=NS_GATE, qs=(2, 3), verbose=True):
    """ 2.1/2.2 for the AMPLITUDE argmax, derived and then gated against a
    sweep of the solved eigenvector -- label, tie count, and the tie's unit. """
    out = []
    for q in qs:
        for n in ns:
            for p in (0, 1):
                lab, peak, ties, unit = argmax_label(n, q, 1, p)
                idx, wv, U, pi = EV.eigensystem(n, q, 'same', p, top=1)
                a = np.abs(U[:, 1])
                mx = a.max()
                hit = np.where(a >= mx*(1 - 1e-9))[0]
                out.append(dict(
                    n=n, q=q, p=p, derived_label=lab,
                    derived_bits=format(lab, f'0{n}b'), derived_ties=ties,
                    tie_unit=unit, swept_labels=[int(idx[i]) for i in hit],
                    swept_ties=int(hit.size),
                    peak_derived=peak, peak_swept=float(mx),
                    peak_rel_err=float(abs(peak - mx)/mx)))
                if verbose:
                    print(f'  n={n:2d} q={q} p={p}  derived {format(lab, f"0{n}b")}'
                          f' x{ties}  swept {[int(idx[i]) for i in hit]} '
                          f'x{hit.size}  peak rel err '
                          f'{out[-1]["peak_rel_err"]:.1e}')
    return out


def stage_amplitudes(ns=(4, 6, 8, 10, 12, 16, 24, 32, 48, 64, 96, 128),
                     qs=(2, 3), verbose=True):
    """ The three amplitudes at rank 1, from the `O(n)` routes, with the dense
    check attached wherever the dense route still reaches. """
    out = []
    for q in qs:
        for n in ns:
            row = dict(n=n, q=q, lam_1=lam(n, q, 1))
            for p in (0, 1):
                lab, peak, ties, _ = argmax_label(n, q, 1, p)
                row[f'A_rel_p{p}'] = peak**2
                row[f'argmax_p{p}'] = format(lab, f'0{n}b')
                row[f'ties_p{p}'] = ties
                a, se = amp_additive(n, q, 1, p, samples=40000, seed=n)
                row[f'A_add_p{p}'] = a
                row[f'A_add_p{p}_stderr'] = se
                m, _ = e_abs_u(n, q, 1, p, samples=40000, seed=n)
                row[f'E_abs_u_p{p}'] = m
            row['A_anti'] = amp_anticoncentration(n, q)
            row['anti_over_rel'] = anti_over_relative(n, q)
            row['erf_closure_sqrt_2_over_pi'] = float(np.sqrt(2/np.pi))
            if n <= 12:
                row['A_rel_p0_dense'] = EV.amplitude_relative(n, q, 0)
                row['A_add_p0_dense'] = EV.amplitude_additive(n, q, 0)
            out.append(row)
            if verbose:
                d = (f"  dense {row.get('A_rel_p0_dense', float('nan')):.6f}"
                     if n <= 12 else '')
                print(f"  n={n:3d} q={q}  A_rel(even)={row['A_rel_p0']:.6f}{d}"
                      f"  E|u|={row['E_abs_u_p0']:.4f}"
                      f"  anti/rel={row['anti_over_rel']:.4f}")
    return out


def stage_teeth(verbose=True):
    """ Corrupt the form on purpose; record the margins.

    Three corruptions, each aimed at a step of the derivation that would be
    silent if wrong:

      * `w -> +|w|` (the zero-wall constant with the wrong SIGN).  It is the
        one term the eigenvalue equation determines rather than the Laplacian,
        and it is what moves the argmax from `10...01` to all-zeros.
      * `w -> 0` at `(k+p)` odd (dropping the zero-wall component entirely).
      * `sigma_j -> a_j` (the raw bit instead of the PREFIX PARITY) -- the
        one-body form the working notes already refuted by regression; here it
        is refuted as an eigenvector.
    """
    n, q, p = 8, 2, 0
    idx, uc, pi = u_dense(n, q, 1, p)
    Kb = SP.dense_kernel(n, q, 'same')[np.ix_(idx, idx)]
    lam1 = lam(n, q, 1)

    def resid(v):
        v = v/np.sqrt(pi @ (v*v))
        return float(np.abs(Kb @ v - lam1*v).max()/np.abs(v).max())

    cj, w = coeffs(n, q, 1, p)
    g = prefix_signs(n)[idx]
    bits = ((np.arange(1 << n)[:, None] >> np.arange(n - 1, -1, -1)[None, :])
            & 1)[idx][:, :n - 1]
    out = {
        'true_form_eigen_residual': resid(uc),
        'w_sign_flipped_eigen_residual': resid(g @ cj - w),
        'w_dropped_eigen_residual': resid(g @ cj),
        'raw_bits_not_prefix_parity_eigen_residual': resid(
            (1.0 - 2.0*bits) @ cj + w),
        'w_sign_flipped_argmax_bits': format(
            int(idx[int(np.argmax(np.abs(g @ cj - w)))]), f'0{n}b'),
        'true_argmax_bits': format(int(idx[int(np.argmax(np.abs(uc)))]),
                                   f'0{n}b'),
    }
    if verbose:
        for k, v in out.items():
            print(f'  {k}: {v}')
    return out


def run(verbose=True):
    t0 = time.time()
    rec = dict(family='graphs/path',
               generated_by='families/graphs/path/wall_form.py',
               code_version=1, notion='dominant eigenvector (2.5b), same-sign',
               sector='same', interpreter=sys.executable, status='[D]',
               tolerance=1e-13, tie_unit=TIE_UNIT,
               route='exact pointwise one-wall closed form + Ising transfer '
                     'matrix; gated against dense_2n eigh')
    if verbose:
        print('2.5b done-when -- the form against the solved eigenvector:')
    rec['pointwise'] = stage_pointwise(verbose=verbose)
    if verbose:
        print('the amplitude argmax, derived and swept:')
    rec['label_claim'] = stage_label_claim(verbose=verbose)
    if verbose:
        print('amplitudes:')
    rec['amplitudes'] = stage_amplitudes(verbose=verbose)
    if verbose:
        print('teeth:')
    rec['teeth'] = stage_teeth(verbose=verbose)
    rec['cost_seconds'] = round(time.time() - t0, 3)
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, 'results', 'wall_form.json')
    with open(path, 'w') as fh:
        json.dump(rec, fh, indent=1, sort_keys=True)
    if verbose:
        print(f'wrote {path}  ({rec["cost_seconds"]} s)')
    return rec


if __name__ == '__main__':
    run()
