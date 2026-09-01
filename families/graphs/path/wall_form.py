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
    inv = 1.0/(1.0 + s)                        # the per-step rescale, below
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
        # RESCALE BY THE PER-STEP MASS FACTOR.  The unnormalised chain mass
        # grows like `(1+s)^n`, which overflows a float64 at `n ~ 2000` for
        # `q = 3, 5, 7` (silently: `inf/inf -> nan`).  `m`, `f`, `g` are all
        # LINEAR in the unnormalised measure and only their ratios to `Z` are
        # read, so one common divisor per step changes no returned digit.
        m, f, g = m2*inv, f2*inv, g2*inv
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


def _char_fn(n, q, k, p, t):
    """ `E_pi[ exp(i t u_k) ]` -- the characteristic function of the normalised
    eigenvector under `pi`, exactly, by a complex two-state transfer matrix.
    Vectorised over `t`. """
    cj, w = coeffs(n, q, k, p)
    s = (q - 1.0)/(q + 1.0)
    inv = 1.0/(1.0 + s)
    Z = norm_const(n, q, k, p)
    t = np.atleast_1d(np.asarray(t, float))
    m = np.zeros((t.size, 2), complex)
    m[:, 0] = 1.0
    for j in range(n):
        e0 = np.exp(1j*t*cj[j]/Z) if j <= n - 2 else 1.0
        e1 = np.exp(-1j*t*cj[j]/Z) if j <= n - 2 else 1.0
        a = m[:, 0] + s*m[:, 1]
        b = m[:, 1] + s*m[:, 0]
        # same per-step rescale as `raw_moments`, applied to BOTH recursions
        # by the SAME constant so the ratio below is untouched.
        m[:, 0], m[:, 1] = e0*a*inv, e1*b*inv
    zs = np.array([1.0, 0.0])
    for _ in range(n):
        zs = np.array([zs[0] + s*zs[1], zs[1] + s*zs[0]])*inv
    return m[:, p]/zs[p]*np.exp(1j*t*w/Z)


#: `(n, q, k, p) -> (value, bound)` for `e_abs_u`.  A CACHE, not a store of
#: results: `CONVENTIONS.md` 7 -- nothing reads it to establish a number, only
#: to skip work.  It exists because `C/A` evaluates `E_pi|u_k|` for every
#: `k = 1..n-1` and `deliverables.py` then asks for the same `(n, q)` once per
#: additive/measurable notion, so without it the same integral is computed
#: four times over and the module went past the 120 s cap.
_EABS_CACHE = {}


def e_abs_u(n, q, k=1, p=0, nodes=4000, tmax0=40.0, tmax_cap=400.0):
    """ `E_pi|u_k|`, the second factor of the additive amplitude
    (`PATTERN.md` C's `r = 1` closed form), DETERMINISTICALLY.

    `E|X| = (2/pi) integral_0^inf (1 - Re phi(t))/t^2 dt` with `phi` the
    characteristic function above, split at `tmax` and the tail integrated
    ANALYTICALLY as `(2/pi)(1/tmax)` -- the `1` half of `1 - Re phi`.  What is
    dropped is `-(2/pi) int_tmax^inf Re phi / t^2`, and `tmax` is grown until
    `|phi(tmax)| < 1e-8`, which bounds that by `1e-8 * 2/(pi tmax)`.

    **The analytic tail is not optional and is the whole accuracy.**  Without
    it the quadrature runs `1.2%` LOW at every `n` and `q` -- a flat,
    plausible, `n`-independent deficit that reads as a real feature of `E|u|`
    and is `2/(pi tmax)` exactly.  With it: `<= 3.2e-4` against the dense
    `2^n` value at `n = 6..12`, `q = 2,3,5`, and `0.017 s` at `n = 128`.

    `E_pi|u|` has no `O(n)` closed form here -- it is not a polynomial
    functional of the chain.  What it has is a Gaussian limit `sqrt(2/pi)`
    (since `E_pi[u^2] = 1`), and the gap between the two IS the cost of the
    `erf` closure (`PATTERN.md` C 2.3-2.8).
    """
    key = (n, q, k, p, nodes, tmax0, tmax_cap)
    if key in _EABS_CACHE:
        return _EABS_CACHE[key]

    def bound(tm):
        return float(abs(_char_fn(n, q, k, p, [tm])[0])*2/(np.pi*tm))
    tmax = float(tmax0)
    while bound(tmax) > 1e-8 and tmax < tmax_cap:
        tmax *= 2.0
    N = max(nodes, int(200*tmax))
    t = (np.arange(N) + 0.5)*tmax/N
    f = (1.0 - np.real(_char_fn(n, q, k, p, t)))/(t*t)
    out = (float(2/np.pi*(f.sum()*tmax/N + 1.0/tmax)), bound(tmax))
    _EABS_CACHE[key] = out
    return out


def e_abs_u_mc(n, q, k=1, p=0, samples=200000, seed=0):
    """ The same quantity by EXACT SAMPLING of the Ising chain -- an
    independent second route, kept because two routes agreeing is a check and
    a tolerance is not.  Backward transfer-matrix messages give the conditional
    law of `sigma_j`, so each draw is independent and exactly from `pi`
    restricted to the block; the only error is statistical and is returned.
    """
    cj, w = coeffs(n, q, k, p)
    s = (q - 1.0)/(q + 1.0)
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


def amp_additive(n, q, k=1, p=0):
    """ `max_b |u_k(b)| * E_pi|u_k|` -- `PATTERN.md` C's `r = 1` additive
    amplitude, the factor `2` of `eps_a = 2 max_b TVD` already cancelled
    against the `1/2` from `<pi, u_1> = 0`.  Returns `(value, phi_tail)`. """
    peak = argmax_label(n, q, k, p)[1]
    m, tail = e_abs_u(n, q, k, p)
    return peak*m, tail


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
                a, tail = amp_additive(n, q, 1, p)
                row[f'A_add_p{p}'] = a
                row[f'A_add_p{p}_phi_tail'] = tail
                m, _ = e_abs_u(n, q, 1, p)
                row[f'E_abs_u_p{p}'] = m
                mc, se = e_abs_u_mc(n, q, 1, p, samples=40000, seed=n)
                row[f'E_abs_u_p{p}_mc'] = mc
                row[f'E_abs_u_p{p}_mc_stderr'] = se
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


def stage_weak_exact(ns=(4, 6, 8), qs=(2, 3), n_depths=5, verbose=True):
    """ 2.3/2.5's "check against exact" for all THREE weak readouts at once,
    off one propagation, plus auditor F44's ratio measured against the closed
    form's limit.

        anticoncentration:  |K^T(0,0)/pi(0) - 1|   ~  u_1(0)^2 lambda_1^T
        relative_weak:      max over pairs         ~  max_b u_1(b)^2 lambda_1^T
        additive_weak:      2 max_b TVD_b          ~  max_b|u_1| E_pi|u_1| lam^T
        F44 ratio:          anticoncentration / relative_weak

    The three share `lambda_1` exactly and differ only in the amplitude, which
    is the whole content of `PATTERN.md` C's "same rate, the separation is in
    the amplitude" and of B's "the deleted label step reappears as the gap".

    All three are taken over BOTH parity blocks (the same-sign sector is their
    union), which is what the deliverable is; the closed forms are evaluated
    per block and maxed, and even parity wins at every `(n, q)` here.
    """
    from shared import notions as NT
    out = []
    for q in qs:
        for n in ns:
            Kd = SP.dense_kernel(n, q, 'same')
            H = K.haar_kernel(n, q, 'same')
            pi0 = K.stationary(n, q, 'same', 0)
            lam1 = lam(n, q, 1)
            A_rel = max(amp_relative(n, q, 1, 0), amp_relative(n, q, 1, 1))
            A_add = max(amp_additive(n, q, 1, 0)[0], amp_additive(n, q, 1, 1)[0])
            A_anti = amp_anticoncentration(n, q)
            floor = NT.row_functional_floor(n)
            T_stop = int(np.log(1e3*floor/A_add)/np.log(lam1))
            depths = [max(1, int(round(T_stop*j/n_depths)))
                      for j in range(1, n_depths + 1)]
            P = Kd.copy()
            reached = 1
            for T in depths:
                while reached < T:
                    P = P @ Kd
                    reached += 1
                pair, col, at, ties = NT.pair_functional(P, H, 'closed_form')
                tvd, _, _ = NT.row_functionals(P, H, 'closed_form')
                eps_r = float(pair.max())
                eps_a = 2.0*float(tvd.max())
                anti = float(abs(P[0, 0]/pi0[0] - 1.0))
                out.append(dict(
                    n=n, q=q, T=T, lam_1=lam1,
                    ratio_anticoncentration=anti/(A_anti*lam1**T),
                    ratio_relative_weak=eps_r/(A_rel*lam1**T),
                    ratio_additive_weak=eps_a/(A_add*lam1**T),
                    F44_ratio_exact=anti/eps_r,
                    F44_ratio_closed=anti_over_relative(n, q),
                    eps_unit='eps_a = 2 max_b TVD (diamond norm); eps_r and '
                             'anticoncentration are multiplicative',
                    above_floor=bool(float(tvd.max()) > 1e3*floor)))
                if verbose:
                    r = out[-1]
                    print(f'  n={n} q={q} T={T:4d}  exact/est: anti '
                          f'{r["ratio_anticoncentration"]:.6f}  rel '
                          f'{r["ratio_relative_weak"]:.6f}  add '
                          f'{r["ratio_additive_weak"]:.6f}   F44 ratio '
                          f'{r["F44_ratio_exact"]:.6f} vs closed '
                          f'{r["F44_ratio_closed"]:.6f}'
                          f'{"" if r["above_floor"] else "  BELOW FLOOR"}')
    return out


def stage_erf_ablation(ns=(8, 12, 16, 24, 32, 48, 64, 96, 128), qs=(2, 3),
                       verbose=True):
    """ 2.8 / C: price the `erf` closure IN LAYERS, at three `q`, past the
    dense wall.

    The closure is exactly this family's rank-1 formula with `E_pi|u_1|`
    frozen at its Gaussian value `sqrt(2/pi)` and nothing else changed
    (`PATTERN.md` C 2.3).  So its cost is
    `ln(A_l1/A_erf) / ln(lambda_1)` layers, and it is signed: a closure that
    UNDER-states the amplitude under-states the depth, which is the direction
    that certifies a design that has not been certified.
    """
    out = []
    g = float(np.sqrt(2/np.pi))
    for q in qs:
        for n in ns:
            peak = argmax_label(n, q, 1, 0)[1]
            eu, _ = e_abs_u(n, q, 1, 0)
            A_l1, A_erf = peak*eu, peak*g
            cost = np.log(A_l1/A_erf)/np.log(lam(n, q, 1))
            out.append(dict(n=n, q=q, E_pi_abs_u1=eu, gaussian=g,
                            A_l1=A_l1, A_erf=A_erf,
                            erf_cost_layers=float(cost),
                            l1_cost_layers=0.0,
                            unit='layers (= gates here; one layer is one gate '
                                 'on this family)'))
            if verbose:
                print(f'  n={n:3d} q={q}  E|u1|={eu:.6f} vs sqrt(2/pi)='
                      f'{g:.6f}   erf costs {cost:+.3f} layers')
    return out


def rank1_residual_one_wall(n, q, T, p=0):
    """ The part of the rank-1 truncation residual at the argmax label that
    the ONE-WALL modes carry, exactly:

        sum_{k>=2} u_k(b*)^2 lambda_k^T  /  ( u_1(b*)^2 lambda_1^T )

    This is a LOWER BOUND on the true residual, not the residual: the
    multi-wall levels also contribute, they are not written in closed form
    here, and at `b*` some of them carry MORE amplitude than `u_1` does
    (`c_{1,2}(b*) = 9.39` against `c_1 = 4.31` at `n = 10`, measured in the
    2026-09-01 exploratory entry).  What makes it useful anyway is that it is
    available at every `n` and that `stage_rank1_residual` measures the ratio
    between it and the true residual where both exist.
    """
    lab, peak, _, _ = argmax_label(n, q, 1, p)
    bits = [(lab >> (n - 1 - i)) & 1 for i in range(n)]
    top = u_at(n, q, bits, 1, p)**2
    num = 0.0
    for k in range(2, n):
        num += u_at(n, q, bits, k, p)**2*(lam(n, q, k)/lam(n, q, 1))**T
    return num/top


def c_over_a_one_wall(n, q, p=0):
    """ `PATTERN.md` C 2.3b's `C/A`, over the ONE-WALL modes -- the step that
    document marks "Pending: the theory does not resolve this yet".

        A = |u_1(b*)| ||u_1||_{L1(pi)}
        C = sum_{k>=2} |u_k(b*)| ||u_k||_{L1(pi)}

    **Why it is computable here and not in general.**  2.3b's obstruction is
    that `C` needs EVERY eigenvector above the cut, which sections 0.3 and 2.5
    forbid obtaining.  That obstruction is about a SOLVER.  On a family whose
    eigenvectors are a closed-form family indexed by a momentum, every `u_k` is
    an `O(n)` evaluation and the sum is a sum, so the step is available.  What
    is reported is therefore a real `C/A` restricted to the one-wall sector and
    a LOWER bound on the full one -- the multi-wall modes are not written in
    closed form here (`stage_rank1_residual` measures how much they are worth:
    the ratio to the exact residual falls to `1.1x` by `n = 12`).

    No `L2` proxy is substituted anywhere; that is the substitution 0.3 says
    cannot certify an amplitude.
    """
    lab, _, _, _ = argmax_label(n, q, 1, p)
    bits = [(lab >> (n - 1 - i)) & 1 for i in range(n)]
    A = abs(u_at(n, q, bits, 1, p))*e_abs_u(n, q, 1, p)[0]
    C = 0.0
    for k in range(2, n):
        C += abs(u_at(n, q, bits, k, p))*e_abs_u(n, q, k, p)[0]
    return C/A, A, C


def stage_c_over_a(ns=(6, 8, 12, 16, 24, 32, 48, 64), qs=(2, 3), verbose=True):
    """ 2.3b, reported per `(n, q)` as that section asks, with its scope. """
    out = []
    for q in qs:
        for n in ns:
            ratio, A, C = c_over_a_one_wall(n, q, 0)
            out.append(dict(n=n, q=q, C_over_A=ratio, A=A, C=C,
                            scope='one-wall modes only; a LOWER bound on the '
                                  'full C, and no L2 proxy is substituted',
                            rank=1))
            if verbose:
                print(f'  n={n:3d} q={q}  A={A:.4f}  C={C:.4f}  '
                      f'C/A={ratio:.4f}')
    return out


def stage_rank1_residual(ns_exact=(6, 8, 10, 12),
                         ns_model=(16, 24, 32, 48, 64, 96, 128),
                         qs=(2, 3), eps=1e-3, verbose=True):
    """ 2.4/2.8: how wrong is rank 1 at the depth the deliverable is quoted at,
    and what does that cost IN LAYERS.

    The 2026-08-29 correction in `working_notes.md` established that a ratio of
    decay RATES is not a residual -- `g_out(1)` overstated this by `1e3`,
    because `u_2(b*) = 0` exactly at the reflection-symmetric argmax.  With the
    closed form that zero is an identity (the sine sum cancels `j <-> n-j` for
    even `k`, and `w = 0` there), and the leading competitor is `k = 3`.

    Two columns, and the difference between them is the honest part:
      `exact`     -- every mode of the parity block, from the dense eigensolve,
                     available to `n = 12`;
      `one_wall`  -- the closed form's `k >= 2` sum, available at every `n`,
                     and a LOWER bound on `exact`.
    The ratio between them is what says whether the closed-form column can be
    read as an estimate of the true residual or only as a floor.

    The last column converts the residual into the currency that matters:
    `ln(1 + residual)/(-ln lambda_1)` layers of error in `T_reach`.
    """
    out = []
    for q in qs:
        for n in list(ns_exact) + list(ns_model):
            lam1 = lam(n, q, 1)
            A = amp_relative(n, q, 1, 0)
            T = float(np.log(A/eps)/(-np.log(lam1)))
            ow = rank1_residual_one_wall(n, q, T, 0)
            ex = None
            if n in ns_exact:
                idx, wv, U, pi = eigensystem_full(n, q, 0)
                j = int(np.where(idx == argmax_label(n, q, 1, 0)[0])[0][0])
                c = U[j, :]**2
                # INTEGER exponent: subset sums push levels deep in this
                # spectrum NEGATIVE, and a fractional power of a negative
                # eigenvalue is `nan` -- which propagates through the sum and
                # reports the whole residual as `nan` at exactly the `n` where
                # a negative level first appears.  Rounding the depth is
                # harmless (the ratio moves by `lambda^0.5`); silently losing
                # the row is not.
                Ti = int(round(T))
                num = float(np.sum(c[2:]*(wv[2:]**Ti)/(lam1**Ti)))
                ex = num/float(c[1])
            row = dict(n=n, q=q, T_reach=T, residual_one_wall=ow,
                       residual_exact=ex,
                       exact_over_one_wall=(None if ex is None
                                            else ex/ow if ow > 0 else None),
                       layers_of_error=float(np.log1p(ow)/(-np.log(lam1))),
                       layers_of_error_exact=(None if ex is None else
                                              float(np.log1p(ex)
                                                    / (-np.log(lam1)))),
                       unit='layers (= gates on this family)')
            out.append(row)
            if verbose:
                e = 'n/a  ' if ex is None else f'{ex:.3e}'
                r = ('    ' if row['exact_over_one_wall'] is None
                     else f'{row["exact_over_one_wall"]:5.1f}x')
                print(f'  n={n:3d} q={q}  T_reach={T:8.1f}  one-wall '
                      f'{ow:.3e}  exact {e}  ratio {r}  '
                      f'costs {row["layers_of_error"]:.2f} layers')
    return out


def eigensystem_full(n, q, p=0):
    """ The whole parity block's eigensystem -- every column, for the residual
    stage only.  `eigenvector.eigensystem` truncates by design. """
    return EV.eigensystem(n, q, 'same', p, top=(1 << (n - 1)) - 1)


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
        print('against exact -- all three weak readouts, and F44:')
    rec['weak_exact'] = stage_weak_exact(verbose=verbose)
    if verbose:
        print('C/A (section C 2.3b), one-wall:')
    rec['c_over_a'] = stage_c_over_a(verbose=verbose)
    if verbose:
        print('rank 1 at the deliverable depth:')
    rec['rank1_residual'] = stage_rank1_residual(verbose=verbose)
    if verbose:
        print('the erf closure, priced in layers:')
    rec['erf_ablation'] = stage_erf_ablation(verbose=verbose)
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
