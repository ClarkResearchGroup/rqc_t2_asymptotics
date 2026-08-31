#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` 2.5b on `graphs/cycle`: the dominant eigenVECTOR as an object.

WHAT IS CLAIMED, and it is stronger than 2.5b asks for -- the form is EXACT,
not semi-empirical, and it has NO fitted constant.

Work in the character basis, `chi_S(a) = prod_{i in S} (-1)^{a_i}`.  The
same-sign edge kernel acts on characters as

    chi_S  ->  chi_S                      if S is constant on the edge
    chi_S  ->  c (chi_{S-i} + chi_{S+j})  if S meets the edge in {i} only,

with `c = q/(q^2+1)` the shared gate coefficient.  Read on the DOMAIN WALLS of
`S` -- the edges where the indicator of `S` changes -- that says: each wall
hops one step left or right with amplitude `c/n`, and the wall NUMBER never
increases.  So the layer kernel is block-triangular in the wall number and the
walls are free particles; that is the same structure `spectrum.py` verified as
the free-fermion eigenvalue list, seen in position space.

The dominant non-trivial eigenvector lives in the 2-wall sector.  A 2-wall
character is an ARC `A(x, l) = {x, ..., x+l-1}` on the ring, `l = 1..n-1`.
Translation invariance plus zero total momentum makes its coefficient a
function of the arc LENGTH alone, and the two escape channels (`l -> 0` and
`l -> n`, where two walls annihilate and the state leaves the sector) are a
DIRICHLET condition at `l = 0` and `l = n`.  So the coefficients are sines:

    psi_j(l) = sin(pi j l / n),   lambda_j = (n-2)/n + (4c/n) cos(pi j/n),

and `j = 1` is `lambda_1 = 1 - 2[1 - 2c cos(pi/n)]/n`, the closed form already
recorded.  The escaped amplitude comes back as a multiple of the 0-wall
characters `chi_empty` and `chi_full`, which on a parity block are both the
constant function.  Hence

    ---------------------------------------------------------------------
    u_1(a)  =  sum_{x != y} sin(pi d(x,y)/n) Z_x(a) Z_y(a)  +  beta,
               a of EVEN |a|;   u_1(a) = 0 for odd |a|,

    Z_x(a) = (-1)^{a_0 + ... + a_{x-1}},   d(x,y) = cyclic distance,
    beta   = - 2 n c sin(pi/n) / (1 - 2c cos(pi/n))   ->   -2 pi q/(q-1)^2
    ---------------------------------------------------------------------

`beta` is DERIVED twice over, from the eigenvalue equation and from
`pi_0`-orthogonality to the constant, and the two agree to machine precision;
it is not fitted.  It is this family's analogue of the star's hub
back-reaction: `O(1)` against a `u_1(0^n)` of `O(n^2)`, so invisible in the
leading amplitude, and `O(1)` in the eigenvalue EQUATION because the rate the
equation measures is itself `O(1/n)`.  Dropping it is tooth (a) below.

WHAT IT BUYS.  `c_1(b) = u_1(b)^2` at every label, so the amplitude is an
evaluation and not a fit:

    A(n) = c_1(0^n) = (V + beta)^2 / (E[v^2] - E[v]^2),   V = n cot(pi/2n),

every piece a finite sum over arcs -- `O(n^3)` and no `2^n` anywhere.  Its
limit is closed form,

    A(n)/n^2  ->  a(q) = 4 s^2 / pi^2,     s = (q-1)/(q+1),

which is `4/(9 pi^2) = 0.04503164` at `q = 2` and `1/pi^2 = 0.10132118` at
`q = 3`.  THIS RETIRES THE REFUTED DECIMAL.  `theory_working_notes.tex`, in its
section of refuted claims ("Refuted, so nobody re-walks it"), records
`a = 10c/(9 pi^2)` as refuted: it reproduces `q = 2` to five significant
figures and is wrong by a factor of 3 at `q = 3`.  It agrees at `q = 2` because
`10c = 10 q/(q^2+1)` reads `4` there and `((q+1)/(q-1))^2` reads `9`, so both
expressions read `4/(9 pi^2)` at `q = 2` and nowhere else.  A one-`q`
coincidence, exactly as `PATTERN.md` 2.5b says.

THE SELECTION RULE IS DERIVED, not measured.  `psi_j(n-l) = (-1)^{j+1}
psi_j(l)`, so odd `j` sits in the even-`|a|` block and even `j` in the odd one;
and `sum_l sin(pi j l/n) = 0` for even `j`.  Non-zero total momentum kills the
sum over the arc's position.  So inside the dominant block the modes visible at
`0^n` are `j = 1, 3, 5, ...` -- which is why `g_eff = 2 g_out(1)` exactly, the
factor of `2.0000` `amplitude.py` measured.

WHAT IS NOT DONE HERE: the mixed sector (the spectrum transports, the
eigenvector does not), and the 4-wall sectors, which carry `R_1`.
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
from shared import notions as NOT                                  # noqa: E402
from shared import budget as cap                                   # noqa: E402


TOL_MULTIPLE = 64.0

#: `PATTERN.md` section 0.6 item 4: the symmetrised gauge has
#: `cond = sqrt(pi_max/pi_min) = 3^(n/2)` at `q = 2` in this sector.  `eigh`
#: is used ONLY below this ceiling, where the condition number is `<= 3^6`.
EIGH_CEILING = 12


def tol(n):
    return TOL_MULTIPLE*NOT.row_functional_floor(n)


# ---------------------------------------------------------------- the ensemble
def ring_edges(n):
    return [(i, (i + 1) % n) for i in range(n)]


def apply_function(u, n, q):
    """ `(K u)(b) = sum_a K[b, a] u(a)` -- the FUNCTION direction.

    `PATTERN.md` section 0.6 item 1, and this family is the worst case for it:
    `working_notes.md` records the transposed applier moving the diagonal by
    exactly `0.0` on 22 of 24 rows.  So this is gated against the dense kernel
    as a WHOLE OBJECT in `stage_applier`, never on a diagonal, and the
    transposed variant is carried there as a tooth.

    Eigenvectors are FUNCTIONS on labels: `K u = lambda u` with `K`
    row-stochastic is this direction, not `apply_layer`'s.  Both are correct
    appliers of different objects and the confusion is silent on the diagonal.
    """
    p, r = K.gate_weights(q)
    U = u.reshape((2,)*n)
    out = np.zeros_like(U)
    for i, j in ring_edges(n):
        A = np.moveaxis(U, (i, j), (0, 1))
        B = np.empty_like(A)
        even = p*A[0, 0] + r*A[1, 1]
        odd = 0.5*A[0, 1] + 0.5*A[1, 0]
        B[0, 0] = even
        B[1, 1] = even
        B[0, 1] = odd
        B[1, 0] = odd
        out += np.moveaxis(B, (0, 1), (i, j))
    return (out/n).reshape(-1)


def dense_block(n, q, parity):
    """ The same-sign layer kernel restricted to one parity block of `|a|`,
    row-stochastic, shape `(2^(n-1), 2^(n-1))`, plus the label list. """
    N = 1 << n
    lab = np.arange(N)
    w = np.bitwise_count(lab) & 1
    keep = np.flatnonzero(w == parity)
    pos = np.full(N, -1, np.int64)
    pos[keep] = np.arange(keep.size)
    p, r = K.gate_weights(q)
    M = np.zeros((keep.size, keep.size))
    b = keep
    for i, j in ring_edges(n):
        bi = (b >> (n - 1 - i)) & 1
        bj = (b >> (n - 1 - j)) & 1
        mi = 1 << (n - 1 - i)
        mj = 1 << (n - 1 - j)
        same = bi == bj
        cleared = b & ~(mi | mj)
        rows = np.arange(keep.size)
        # b_i == b_j  ->  00 with p, 11 with r
        np.add.at(M, (rows[same], pos[cleared[same]]), p/n)
        np.add.at(M, (rows[same], pos[(cleared | mi | mj)[same]]), r/n)
        # b_i != b_j  ->  01 and 10, half each
        o = ~same
        np.add.at(M, (rows[o], pos[(cleared | mj)[o]]), 0.5/n)
        np.add.at(M, (rows[o], pos[(cleared | mi)[o]]), 0.5/n)
    return M, keep


# ------------------------------------------------------------- the closed form
def lambda_j(n, q, j):
    """ The `j`-th zero-total-momentum two-wall level.  `j = 1` reproduces
    `spectrum.py`'s `lambda_1`. """
    c = q/(q*q + 1.0)
    return (n - 2.0)/n + 4*c*np.cos(np.pi*j/n)/n


def escape_amplitudes(n, q, j):
    """ `(gamma, gamma')`: the amplitude the two-wall sector LOSES per layer
    into `chi_empty` and into `chi_full`.

    Two walls annihilate when an arc of length `1` shrinks (two of the four
    hops do it, at each of the `n` positions) or an arc of length `n-1` grows.
    So `gamma = (c/n) . n . 2 . psi_j(1)` and `gamma' = (c/n) . n . 2 .
    psi_j(n-1)`.
    """
    c = q/(q*q + 1.0)
    return (2*c*np.sin(np.pi*j/n), 2*c*np.sin(np.pi*j*(n - 1)/n))


def beta_j(n, q, j):
    """ The 0-wall back-reaction: the TOTAL constant added on a parity block.

    `K v = lambda v + gamma chi_empty + gamma' chi_full`, and both 0-wall
    characters have eigenvalue `1`, so `u = v + gamma/(lambda-1) chi_empty +
    gamma'/(lambda-1) chi_full`.  On a parity block `chi_empty = chi_full = 1`
    and the two collapse to one constant.  DERIVED, not fitted -- and
    `stage_amplitude` checks it against the independent determination
    `beta = -E_{pi_0}[v]` (orthogonality of `u_1` to the constant).
    """
    g, gp = escape_amplitudes(n, q, j)
    return (g + gp)/(lambda_j(n, q, j) - 1.0)


def _Z(n):
    """ `Z[a, x] = (-1)^{a_0 + ... + a_{x-1}}`, shape `(2^n, n)`. """
    N = 1 << n
    bits = (np.arange(N)[:, None] >> np.arange(n - 1, -1, -1)[None, :]) & 1
    z = 1.0 - 2.0*bits
    Z = np.ones((N, n))
    np.cumprod(z[:, :n - 1], axis=1, out=Z[:, 1:])
    return Z


def u_closed_form(n, q, j=1, route='Z', beta=None):
    """ The closed form, length `2^n`.

    Two routes that must agree.  `'char'` sums over the `n(n-1)` arc characters
    and is the definition; `'Z'` is the compact form in the text above and is
    what a reader would write down.  They differ off the even-`|a|` block by a
    sign the wrap-around arcs carry, which is why both are here.
    """
    N = 1 << n
    par = np.bitwise_count(np.arange(N)) & 1
    blk = 0 if j % 2 == 1 else 1
    if beta is None:
        beta = beta_j(n, q, j)
    Z = _Z(n)
    chi_full = Z[:, n - 1]*(1.0 - 2.0*((np.arange(N) & 1)))
    if route == 'Z':
        L = (np.arange(n)[None, :] - np.arange(n)[:, None]) % n
        W = np.sin(np.pi*j*L/n)
        v = np.einsum('ax,xy,ay->a', Z, W, Z)
        return np.where(par == blk, v + beta, 0.0)
    if route == 'char':
        v = np.zeros(N)
        for x in range(n):
            for y in range(n):
                if x == y:
                    continue
                lgt = (y - x) % n
                chi = Z[:, x]*Z[:, y]*(1.0 if y > x else chi_full)
                v += np.sin(np.pi*j*lgt/n)*chi
        g, gp = escape_amplitudes(n, q, j)
        lam = lambda_j(n, q, j)
        scale = beta/((g + gp)/(lam - 1.0))
        return v + scale*(g*1.0 + gp*chi_full)/(lam - 1.0)
    raise ValueError(route)


# --------------------------------------------- the amplitude, without any 2^n
def amplitude_closed_form(n, q):
    """ `A(n) = c_1(0^n) = u_1(0^n)^2` with `u_1` unit in `L2(pi_0)`.

    `O(n^3)`, no `2^n`.  Gated against the `2^n` route in `stage_amplitude`.

    `pi(a) ~ s^{|a|}` with `s = (q-1)/(q+1)` gives `E_pi[chi_S] = q^{-|S|}` on
    the FULL label set, and the parity-0 block reweights that by
    `(x + x_complement)/(1 + q^{-n})` -- `PATTERN.md` `A7`, and using the full
    measure instead is a silent factor of 2 (tooth (e)).
    """
    t = 1.0/q
    ell = np.arange(1, n)
    psi = np.sin(np.pi*ell/n)
    tn = t**n
    V = n*psi.sum()                                    # v(0^n) = n cot(pi/2n)
    beta = beta_j(n, q, 1)
    Ev = n*(psi*(t**ell + t**(n - ell))).sum()/(1.0 + tn)
    d = np.arange(n)
    tot = 0.0
    for L in ell:
        m = ell[:, None]
        e1 = d[None, :]
        e2 = e1 - n
        inter = (np.maximum(0.0, np.minimum(L, e1 + m) - np.maximum(0, e1))
                 + np.maximum(0.0, np.minimum(L, e2 + m) - np.maximum(0, e2)))
        sym = L + m - 2*inter
        tot += np.sin(np.pi*L/n)*(psi[:, None]
                                  * (t**sym + t**(n - sym))/(1.0 + tn)).sum()
    Ev2 = n*tot
    return dict(n=n, q=q, A=float((V + beta)**2/(Ev2 - Ev**2)),
                V=float(V), beta=float(beta), minus_Ev=float(-Ev),
                var=float(Ev2 - Ev**2))


def a_limit(q):
    """ `lim A(n)/n^2 = 4 s^2/pi^2`, `s = (q-1)/(q+1)`.  DERIVED. """
    s = (q - 1.0)/(q + 1.0)
    return 4*s*s/np.pi**2


# ------------------------------------------------------------------- the gates
def stage_applier(verbose=True):
    """ The function-direction applier against the dense kernel, WHOLE OBJECT.

    Tooth: the transposed applier, which on this family is exactly invisible on
    the diagonal (`working_notes.md`, 22 of 24 rows at `0.00e+00`).
    """
    rows = []
    rng = np.random.default_rng(20260830)
    for q in (2, 3):
        for n in (5, 6, 8):
            M, keep = dense_block(n, q, 0)
            u = np.zeros(1 << n)
            u[keep] = rng.normal(size=keep.size)
            got = apply_function(u, n, q)[keep]
            want = M @ u[keep]
            d = float(np.abs(got - want).max())
            dT = float(np.abs(M.T @ u[keep] - want).max())
            ddiag = float(np.abs(np.diag(M.T) - np.diag(M)).max())
            rows.append(dict(n=n, q=q, applier_vs_dense=d, tol=tol(n),
                             transposed_full=dT, transposed_diagonal=ddiag,
                             passed=bool(d < tol(n) and dT > tol(n))))
            if verbose:
                print(f'  q={q} n={n}: |applier - dense| = {d:.2e}  '
                      f'| transposed tooth: full {dT:.2e} CAUGHT, '
                      f'diagonal {ddiag:.2e} '
                      f'{"MISSED" if ddiag < tol(n) else "caught"}')
    return rows


def stage_eigenequation(verbose=True):
    """ `PATTERN.md` 2.5b's first check: `K u = lambda u` at EVERY component,
    with `n x deviation` tabulated against `n`.

    The deviation is reported the way 2.5b asks -- relative to the order the
    eigenvalue lives at, `1 - lambda = O(1/n)`:

        dev = max_a |(K u)(a) - lambda u(a)| / [(1 - lambda) max_a |u(a)|]

    For the exact form this is at the floor, so neither of 2.5b's two failure
    shapes applies.  The ABLATION (`beta` dropped) is carried in the same row
    because it is the shape 2.5b predicts for a dropped back-reaction: `O(1)`
    and NOT falling like `1/n`.
    """
    rows = []
    for q in (2, 3, 4, 5):
        for n in (5, 6, 7, 8, 9, 10, 12, 14, 16):
            lam = lambda_j(n, q, 1)
            u = u_closed_form(n, q, 1, route='Z')
            scale = (1.0 - lam)*np.abs(u).max()
            dev = float(np.abs(apply_function(u, n, q) - lam*u).max()/scale)
            v = u_closed_form(n, q, 1, route='Z', beta=0.0)
            dev0 = float(np.abs(apply_function(v, n, q)
                                - lam*v).max()/((1.0 - lam)*np.abs(v).max()))
            r = dict(n=n, q=q, lam=lam, dev=dev, n_dev=n*dev,
                     dev_no_beta=dev0, n_dev_no_beta=n*dev0,
                     passed=bool(dev < 1e-11))
            if q == 2 and n <= 10:
                uc = u_closed_form(n, q, 1, route='char')
                r['route_disagreement'] = float(np.abs(uc - u).max())
                r['passed'] = bool(r['passed']
                                   and r['route_disagreement'] < tol(n))
            rows.append(r)
            if verbose:
                print(f'  q={q} n={n:>2}  n x dev = {n*dev:.2e}   '
                      f'ablate beta: dev {dev0:.3f}, n x dev '
                      f'{n*dev0:.2f}   {"ok" if r["passed"] else "FAIL"}')
    return rows


def stage_pointwise(verbose=True):
    """ 2.5b's third check: the POINTWISE residual against the exact
    eigenvector, at every label and at the dominant label `0^n` -- never an
    `L2` distance (`PATTERN.md` section 0.3).

    The exact side is `eigh` in the symmetrised gauge, used only at
    `n <= EIGH_CEILING` where `cond = 3^(n/2) <= 3^6`.
    """
    rows = []
    for q in (2, 3, 4):
        for n in (6, 8, 10, 12):
            if n > EIGH_CEILING:
                continue
            M, keep = dense_block(n, q, 0)
            pi = K.stationary(n, q, 'same', parity=0)[keep]
            S = np.sqrt(np.abs(M*M.T))*np.sign(M)
            w, V = np.linalg.eigh(S)
            order = np.argsort(w)[::-1]
            w, V = w[order], V[:, order]
            phi = V[:, 1]
            ex = phi/np.sqrt(pi)
            ex = ex/np.sqrt(float((pi*ex*ex).sum()))
            form = u_closed_form(n, q, 1, route='Z')[keep]
            form = form/np.sqrt(float((pi*form*form).sum()))
            if np.dot(form, ex) < 0:
                ex = -ex
            zero = int(np.flatnonzero(keep == 0)[0])
            rel = np.abs(form - ex)/np.abs(ex)
            rows.append(dict(
                n=n, q=q, lam_exact=float(w[1]),
                lam_closed=lambda_j(n, q, 1),
                lam_err=float(abs(w[1] - lambda_j(n, q, 1))),
                pointwise_max_rel=float(rel.max()),
                pointwise_at_0n=float(rel[zero]),
                pointwise_at_min=float(rel[np.argmin(np.abs(ex))]),
                A_form=float(form[zero]**2), A_exact=float(ex[zero]**2),
                cond=float(3.0**(n/2)), tol=tol(n)))
            rows[-1]['passed'] = bool(rows[-1]['pointwise_max_rel'] < 1e-8
                                      and rows[-1]['lam_err'] < tol(n))
            if verbose:
                r = rows[-1]
                print(f'  q={q} n={n:>2}  pointwise max rel '
                      f'{r["pointwise_max_rel"]:.2e}  at 0^n '
                      f'{r["pointwise_at_0n"]:.2e}  |lam - closed| '
                      f'{r["lam_err"]:.1e}  A {r["A_form"]:.8f} vs exact '
                      f'{r["A_exact"]:.8f}  {"ok" if r["passed"] else "FAIL"}')
    return rows


def stage_ladder(verbose=True):
    """ The whole zero-total-momentum two-wall band, `j = 1..5`, and the
    selection rule as a DERIVATION rather than a measurement.

    Odd `j` sits in the even-`|a|` block; even `j` in the odd one; and
    `u_j(0^n) = 0` for even `j` because `sum_l sin(pi j l/n) = 0` there.  So
    inside the dominant block the visible ladder is `j = 1, 3, 5, ...` and the
    first contaminant is `j = 3`, which is `g_eff = 2 g_out(1)`.
    """
    rows = []
    for q in (2, 3):
        for n in (7, 8, 9, 10, 12):
            for j in (1, 2, 3, 4, 5):
                # `j = n/2` is the self-conjugate mode `theta = pi/2` and the
                # arc-length profile degenerates there (the vector is
                # identically zero); it is excluded rather than fudged.
                if 2*j == n:
                    continue
                lam = lambda_j(n, q, j)
                # `route='char'` and not `'Z'`: the compact `Z` form is only
                # valid on the EVEN-|a| block (its cyclic `Z` needs
                # `chi_full = 1`), and the even-`j` modes live in the ODD one.
                u = u_closed_form(n, q, j, route='char')
                scale = (1.0 - lam)*np.abs(u).max()
                dev = float(np.abs(apply_function(u, n, q)
                                   - lam*u).max()/scale)
                blk = 0 if j % 2 == 1 else 1
                pi = K.stationary(n, q, 'same', parity=blk)
                nrm = float((pi*u*u).sum())
                c0 = float(u[0]**2/nrm)
                rows.append(dict(n=n, q=q, j=j, block=blk, lam=lam,
                                 n_dev=n*dev, c_j_at_0n=c0,
                                 c_pred=float(4*n*n/(np.pi**2*j*j
                                                     * ((q + 1)/(q - 1))**2)),
                                 passed=bool(dev < 1e-11)))
                if verbose and n == 10:
                    print(f'  q={q} n={n} j={j} block {blk}  lam '
                          f'{lam:.9f}  n x dev {n*dev:.1e}  c_j(0^n) '
                          f'{c0:.6e}  (asymptotic {rows[-1]["c_pred"]:.4f})')
    return rows


def stage_amplitude(verbose=True):
    """ 2.5b's payoff: `A(n)` by EVALUATION of the form, and its limit.

    Three independent things are compared and they must all agree: the
    `O(n^3)` closed-form route here, the `2^n` route (`u(0^n)^2` with the form
    normalised against the exact `pi_0`), and `reference/amplitude.json`'s
    `A(n)`, which came from the depth curve and shares no code with either.
    """
    ref = {}
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     'reference', 'amplitude.json')
    if os.path.exists(p):
        with open(p) as f:
            d = json.load(f)
        for key in ('amplitude_q2', 'amplitude_q3'):
            for r in d.get(key, []):
                ref[(r['n'], r['q'])] = r['A']

    rows = []
    for q in (2, 3, 4, 5):
        lim = a_limit(q)
        for n in (6, 8, 10, 12, 14, 16, 18, 24, 32, 48, 64, 96, 128, 192, 256):
            cf = amplitude_closed_form(n, q)
            r = dict(cf)
            r['a_limit'] = lim
            r['A_over_n2'] = cf['A']/n**2
            r['ratio_to_limit'] = cf['A']/n**2/lim
            if n <= 14:
                u = u_closed_form(n, q, 1, route='Z')
                pi = K.stationary(n, q, 'same', parity=0)
                A2n = float(u[0]**2/(pi*u*u).sum())
                r['A_dense_route'] = A2n
                r['route_rel'] = float(abs(A2n - cf['A'])/A2n)
            if (n, q) in ref:
                r['A_curve_reference'] = ref[(n, q)]
                r['curve_rel'] = float(abs(ref[(n, q)] - cf['A'])/cf['A'])
            # `curve_rel` is compared against `reference/amplitude.json`,
            # whose `A` is itself a least-squares extrapolation off the depth
            # plateau with a recorded accuracy of `~1e-7` at `n = 6` degrading
            # with `n`.  `3e-5` is that reference's own precision, not this
            # form's: the `2^n` route above agrees to `4e-15`.
            r['passed'] = bool(r.get('route_rel', 0.0) < 1e-10
                               and r.get('curve_rel', 0.0) < 1e-4)
            rows.append(r)
            if verbose and (n <= 16 or n in (64, 256)):
                extra = ''
                if 'route_rel' in r:
                    extra += f' | 2^n route {r["route_rel"]:.1e}'
                if 'curve_rel' in r:
                    extra += f' | curve ref {r["curve_rel"]:.1e}'
                print(f'  q={q} n={n:>3}  A {cf["A"]:12.6f}  A/n^2 '
                      f'{r["A_over_n2"]:.8f}  /limit '
                      f'{r["ratio_to_limit"]:.6f}{extra}')
    return rows


def stage_teeth(verbose=True):
    """ `PATTERN.md` rule 15.  Five corruptions, each one somebody would write.

      (a) `beta = 0`      -- the back-reaction dropped.  The informative one:
          CAUGHT by the eigenvalue equation at `O(1)`, and NOT caught at the
          dominant label, where it is `O(1/n^2)`.  Both halves recorded.
      (b) `psi(l) = 1`    -- the flat profile, i.e. no Dirichlet condition.
      (c) `psi(l) = cos`  -- periodic instead of Dirichlet at the wall
          annihilation points; this is the choice that looks natural on a ring
          and is the one the free-fermion momentum list would suggest.
      (d) `j = 2`         -- the next mode, which is in the OTHER parity block.
      (e) full `pi` instead of the block's `pi_0` -- `PATTERN.md` `A7`.  A
          silent factor of exactly 2 in `A`.
    """
    rows = []
    for q in (2, 3):
        for n in (8, 10, 12):
            lam = lambda_j(n, q, 1)
            par = np.bitwise_count(np.arange(1 << n)) & 1
            Z = _Z(n)
            L = (np.arange(n)[None, :] - np.arange(n)[:, None]) % n
            pi0 = K.stationary(n, q, 'same', parity=0)

            def dev_of(u):
                s = (1.0 - lam)*np.abs(u).max()
                return float(np.abs(apply_function(u, n, q) - lam*u).max()/s)

            good = u_closed_form(n, q, 1, route='Z')
            base = dev_of(good)
            A_good = float(good[0]**2/(pi0*good*good).sum())

            bad_a = u_closed_form(n, q, 1, route='Z', beta=0.0)
            A_a = float(bad_a[0]**2/(pi0*bad_a*bad_a).sum())

            flat = np.where(par == 0, np.einsum(
                'ax,xy,ay->a', Z, (L != 0).astype(float), Z), 0.0)
            cosr = np.where(par == 0, np.einsum(
                'ax,xy,ay->a', Z, np.where(L != 0, np.cos(np.pi*L/n), 0.0),
                Z), 0.0)
            j2 = u_closed_form(n, q, 2, route='Z')

            # (e) the full-measure normalisation, on the same good vector
            D = float(q)**n
            w = np.bitwise_count(np.arange(1 << n))
            trace = D*((q + 1)/2.0)**(n - w)*((q - 1)/2.0)**w
            pif = trace/trace.sum()
            A_e = float(good[0]**2/(pif*good*good).sum())

            rows.append(dict(
                n=n, q=q, baseline_dev=base, A_good=A_good,
                no_beta_dev=dev_of(bad_a), no_beta_A_rel=abs(A_a/A_good - 1),
                flat_dev=dev_of(flat), cos_dev=dev_of(cosr),
                j2_dev=dev_of(j2), full_pi_A_ratio=A_e/A_good,
                full_pi_A_predicted=2.0/(1.0 + q**(-float(n)))))
            r = rows[-1]
            r['passed'] = bool(base < 1e-11 and r['no_beta_dev'] > 1e-2
                               and r['flat_dev'] > 1e-2 and r['cos_dev'] > 1e-2
                               and r['j2_dev'] > 1e-2
                               and abs(r['full_pi_A_ratio']
                                       - r['full_pi_A_predicted']) < 1e-9)
            if verbose:
                print(f'  q={q} n={n:>2} baseline {base:.1e} | (a) no beta '
                      f'{r["no_beta_dev"]:.2f} CAUGHT, but A off by only '
                      f'{r["no_beta_A_rel"]:.2e} MISSED | (b) flat '
                      f'{r["flat_dev"]:.2f} | (c) cos {r["cos_dev"]:.2f} | '
                      f'(d) j=2 {r["j2_dev"]:.2f} | (e) full pi -> A x '
                      f'{r["full_pi_A_ratio"]:.6f}')
    return rows


def run(verbose=True):
    cap.hard_cap()
    #: MEASURED on this interpreter.  `eigh` at n=12 (2048x2048, four (n,q)
    #: cells) and the n=16 appliers dominate; the O(n^3) amplitude route to
    #: n=256 is ~2 s for all four q.
    token = cap.predict('graphs/cycle dominant eigenvector (2.5b)', 15.0,
                        ns=[16])
    t0 = time.time()
    if verbose:
        print('== the function-direction applier against the dense kernel ==')
    applier = stage_applier(verbose=verbose)
    if verbose:
        print('== 2.5b check 1: the eigenvalue equation, componentwise ==')
    eqn = stage_eigenequation(verbose=verbose)
    if verbose:
        print('== 2.5b check 3: pointwise against the exact eigenvector ==')
    pw = stage_pointwise(verbose=verbose)
    if verbose:
        print('== the two-wall band and the selection rule (n=10 shown) ==')
    ladder = stage_ladder(verbose=verbose)
    if verbose:
        print('== the amplitude, by evaluation, and its limit ==')
    amp = stage_amplitude(verbose=verbose)
    if verbose:
        print('== teeth ==')
    teeth = stage_teeth(verbose=verbose)
    budget = cap.check(token)
    cap.clear_cap()

    ok = (all(r['passed'] for r in applier)
          and all(r['passed'] for r in eqn)
          and all(r['passed'] for r in pw)
          and all(r['passed'] for r in ladder)
          and all(r['passed'] for r in amp)
          and all(r['passed'] for r in teeth))
    return dict(family='graphs/cycle',
                generated_by='families/graphs/cycle/eigenvector.py',
                code_version=1, status='[D]+[V]', interpreter=sys.executable,
                cost_seconds=round(time.time() - t0, 3), budget=budget,
                a_limit={str(q): a_limit(q) for q in (2, 3, 4, 5)},
                applier=applier, eigen_equation=eqn, pointwise=pw,
                ladder=ladder, amplitude=amp, teeth=teeth, passed=bool(ok))


if __name__ == '__main__':
    res = run()
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference')
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, 'eigenvector.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\neigenvector {"PASSED" if res["passed"] else "FAILED"} in '
          f'{res["cost_seconds"]:.1f}s -> {p}')
    sys.exit(0 if res['passed'] else 1)
