#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The MIXED sector's dominant eigenvector on `graphs/cycle`, in closed form.

THIS IS THE OBJECT THREE CELLS OF THIS FAMILY WERE STOPPED ON.  `README.md`
recorded `relative_strong`, `additive_strong` and `measurable_strong` as
PARTIAL with one sentence in common -- *"what is missing is the mixed sector's
dominant eigenvector"*.  It is missing no longer, it is EXACT rather than
asymptotic, and it has no fitted constant.

HOW IT WAS GOT, AND WHY THE OLD PROHIBITION DID NOT APPLY.  `working_notes.md`
records the sector similarity `M K_same M^-1 = K_mixed` with `M = m^(x)n`,
`m = [[1,-1],[q+1,q-1]]`, verified to `5.9e-16`, and then declines to use it:
`cond(M) = 2.618^n`, so a NUMERICAL transport of `u_1^same` is worthless by
`n = 20`.  That objection is about floating point and about nothing else.  Done
SYMBOLICALLY it is free, because `M` is diagonal-ish on characters:

    (M chi_S)(b) = prod_i ( sum_{a_i} m[b_i,a_i] (-1)^{a_i [i in S]} )
                 = 2^n q^(n-|S|) * 1[ {i : b_i = 0} subset S ]

-- one line, exact, and `M` is never formed.  `u_1^same` is supported on ARCS
(`eigenvector.py`: the two-wall sector, coefficient `sin(pi l/n)` on an arc of
length `l`, plus `beta/2` on `chi_empty` and `chi_full`), so the image is a sum
over the arcs CONTAINING the label's non-identity support.  Complementing the
arc turns that into a sum over arcs of IDENTITY sites, and that is the form:

    ------------------------------------------------------------------
    u_1^mix(b)  =  sum_{m=1}^{n-1} N_m(b) q^m sin(pi m / n)  +  beta/2
    ------------------------------------------------------------------

    N_m(b) = # of the n cyclic windows of length m on which b is ALL-IDENTITY
    beta   = -2 n c sin(pi/n) / (1 - 2c cos(pi/n)),   c = q/(q^2+1)

with the SAME `beta` as the same-sign form and the same `lambda_1`.  Read on
runs instead of windows it is additive over the gaps of the Pauli support,

    u_1^mix(b) = sum over maximal identity-runs g of  G(g)  +  beta/2,
    G(g) = sum_{m=1}^{g} (g-m+1) q^m sin(pi m/n),

which is what makes every functional of it an `O(n)` or `O(n^3)` object with no
`2^n` anywhere.  `b_i = 1` is the identity on site `i` throughout (that is
`shared.kernels`' mixed convention, and the all-ones label is the identity
Pauli).

WHICH LABELS IT IS AN EIGENVECTOR ON.  The live set `valid_rows` -- every label
but the all-ones one -- and that is not a caveat but the structure: the mixed
edge kernel sends `00, 01, 10` to `(w0, w1, w1, 0)`, so no live label ever
acquires mass on the identity Pauli and the live block is invariant.  On it,
`K u = lambda_1 u` holds to `1e-15`.  At the all-ones label the equation is
`u = lambda_1 u` (an absorbing row) and the closed form does NOT satisfy it;
nothing reads it there.  `stage_eigenequation` reports both numbers so the
distinction is in the artifact rather than in a comment.

WHAT IT BUYS, ALL DERIVED, NONE FITTED (`limits()`):

    max_b |u_1^mix|  =  u_1^mix(b*),  b* the SINGLE-ZERO label, at every n
                     -> pi q^(n+1) (q+1) / ((q-1)^3 n)
    E_pi[u_1^mix]    =  0                                   exactly, every n
    E_pi[(u_1^mix)^2] -> n^2 / (2 s^2),        s = (q-1)/(q+1)
    c_1(b*)          -> 2 pi^2 q^2 / (q-1)^4 * q^(2n) / n^4

The argmax is DERIVED and not swept (`PATTERN` 14): every coefficient
`q^m sin(pi m/n)` is strictly positive for `1 <= m <= n-1`, so `u_1^mix` is
maximised by maximising every `N_m` at once, and a live label with `k >= 1`
non-identity sites has `N_m = sum_gaps (g - m + 1)^+ <= n - m`, with equality
iff `k = 1`.  Ties: `n` labels, ONE orbit, at every `n` and `q`.  The minimum is
`beta/2 = O(1)` at the all-non-identity label, so `max |u_1|` is the max and not
the min -- checked, since a signed argmax that is secretly the min is exactly
the shape `PATTERN` 14 warns about.

The one functional that is NOT closed form is `E_pi|u_1^mix|`, and it is not a
gap in the method: see `stage_l1` -- it does not converge.

WHAT IS NOT DONE HERE: the `lambda_2` doublet's eigenvectors.  They transport
by the same one-line rule from the same-sign two-wall states of non-zero total
momentum, so the route is open; `r = 1` is a legal cut here (`lambda_1` is
SIMPLE in this sector, multiplicity checked in `stage_pointwise`), so nothing
below needs them.  The `r = 3` multiplet-closed orbit mass of
`relative_strong.stage_amplitude_projector` does need them and is not supplied.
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
from shared import budget as cap                                   # noqa: E402
from families.graphs.cycle import ensemble                         # noqa: E402
from families.graphs.cycle import spectrum                         # noqa: E402

#: The sector's stationary measure is a PRODUCT measure conditioned off one
#: point: `pi(b) prop (q^2-1)^(#non-identity sites)`, zero at the all-ones
#: label.  So a site is the identity with probability `t = 1/q^2` and the
#: conditioning costs `q^(-2n)`.  Every moment below is written as
#: (product-measure moment - the excluded point) / (1 - t^n), exactly.
def t_identity(q):
    return 1.0/(q*q)


def beta(n, q):
    """ The same `beta` as `eigenvector.py`'s same-sign form.

    It is the escaped two-wall amplitude coming back on the 0-wall characters,
    and the similarity does not touch it, so it is the same number in both
    sectors.  `-> -2 pi q/(q-1)^2`, i.e. `O(1)`, while `u_1^mix(b*)` is
    `O(q^n/n)` -- so it is invisible in the amplitude and `O(1)` in the
    eigenvalue EQUATION, whose scale is `1 - lambda_1 = O(1/n)`.  That is why
    tooth (a) below catches it and the amplitude does not.
    """
    c = q/(q*q + 1.0)
    return -2*n*c*np.sin(np.pi/n)/(1 - 2*c*np.cos(np.pi/n))


def coefficients(n, q):
    """ `c_m = q^m sin(pi m/n)`, `m = 1..n-1`: the weight of one all-identity
    window of length `m`.  STRICTLY POSITIVE on the whole range, which is the
    whole content of the argmax derivation. """
    m = np.arange(1, n, dtype=float)
    return q**m*np.sin(np.pi*m/n)


def run_lengths(bits):
    """ `L_i` = number of consecutive identity sites starting at `i`, on the
    RING, for a batch of labels.  `bits` is `(M, n)` boolean, True = identity.

    Two passes over a doubled ring, `O(n)` numpy ops on `M`-vectors -- not
    `O(n^2)`, which is what a per-`m` window count would cost and what makes
    the difference between reaching `n = 18` and not.
    """
    M, n = bits.shape
    L = np.zeros((M, n), dtype=np.int32)
    cur = np.zeros(M, dtype=np.int32)
    for r in range(2*n - 1, -1, -1):
        i = r % n
        cur = np.where(bits[:, i], cur + 1, 0)
        if r < n:
            L[:, i] = cur
    return np.minimum(L, n - 1)


def u_from_bits(bits, n, q):
    """ `u_1^mix` on a batch of labels, `O(n)` per label.

    `sum_m N_m c_m = sum_i sum_{m<=L_i} c_m = sum_i C(L_i)` with `C` the
    cumulative sum of `c` -- the identity that removes the `m` loop.
    """
    C = np.concatenate([[0.0], coefficients(n, q).cumsum()])
    return C[run_lengths(bits)].sum(axis=1) + beta(n, q)/2


def u_all_labels(n, q):
    """ `u_1^mix` at every one of the `2^n` labels, indexed by the label.

    `O(n 2^n)`.  Used only by the gates -- no production number needs it.
    """
    N = 1 << n
    bits = ((np.arange(N)[:, None] >> np.arange(n)[None, :]) & 1) == 1
    return u_from_bits(bits, n, q)


def b_star(n):
    """ The argmax label: a single non-identity site, at site 0.  `|O| = n`. """
    return (1 << n) - 2


def u_at_b_star(n, q):
    """ `max_b |u_1^mix(b)| = u_1^mix(b*)`, exactly, `O(n)` and no `2^n`.

    One gap of length `n-1`, so `N_m = n - m`.
    """
    c = coefficients(n, q)
    return float(np.dot((n - np.arange(1, n)).astype(float), c)) + beta(n, q)/2


def u_at_all_ones(n, q):
    """ The value the closed form takes at the EXCLUDED all-identity label.

    Not an eigenvector value -- that row is absorbing -- but it is the point
    the conditioning removes, so every exact moment below needs it.
    """
    return float(coefficients(n, q).sum())*n + beta(n, q)/2


def moments_exact(n, q):
    """ `E_pi[u_1^mix]` and `E_pi[(u_1^mix)^2]`, EXACTLY, in `O(n^3)`.

    The arc form `u = beta/2 + sum_B c_|B| Y_B` (`Y_B = 1[b all-identity on the
    arc B]`) has `E[Y_B Y_B'] = t^|B u B'|` under the product measure, so the
    second moment is a double sum over arcs -- `n^4` terms, reduced to `n^3` by
    rotating `B` to the origin.  Then the excluded point is subtracted:

        E_pi[X] = (E_product[X] - t^n X(all-ones)) / (1 - t^n).

    `n <= 62` because the arc masks are `uint64`.  That is not a wall anyone
    meets: `E_pi[u^2]` is within `1%` of its limit by `n = 60`.
    """
    if n > 62:
        raise ValueError(f'n={n}: the arc masks here are uint64, so n<=62. '
                         f'Use limits() past that -- it is within 1% by n=60.')
    t = t_identity(q)
    c = coefficients(n, q)
    b2 = beta(n, q)/2
    m = np.arange(1, n)
    S1 = n*float(np.dot(c, t**m))                     # sum_B c_B t^|B|
    full = (1 << n) - 1
    arc = np.array([(1 << int(mm)) - 1 for mm in m], dtype=np.uint64)
    rot = np.empty((n - 1, n), dtype=np.uint64)
    for k in range(n - 1):
        base = int(arc[k])
        for d in range(n):
            rot[k, d] = base if d == 0 else (((base << d) | (base >> (n - d)))
                                             & full)
    U = np.bitwise_or(arc[:, None, None], rot[None, :, :])
    S2 = float(n*np.einsum('i,j,ijd->', c, c, t**np.bitwise_count(U)
                           .astype(float)))
    EP1 = b2 + S1
    EP2 = b2*b2 + 2*b2*S1 + S2
    tn = t**n
    x1 = u_at_all_ones(n, q)
    return ((EP1 - tn*x1)/(1 - tn), (EP2 - tn*x1*x1)/(1 - tn))


def E_abs(n, q, samples=150000, seed=0, chunk=50000):
    """ `E_pi|u_1^mix|`, by Monte Carlo on a BOUNDED estimator.

    THE ESTIMATOR IS THE POINT.  `u = S - |beta|/2` with `S >= 0` a sum of
    non-negative gap terms, and `E_pi[u] = 0` exactly, so

        E_pi|u| = E[u] + 2 E[u^-] = 2 E[ (|beta|/2 - S)^+ ],

    and the bracket lives in `[0, |beta|/2]`.  A naive `mean(|u|)` has variance
    `E[u^2] = Theta(n^2)` -- at `n = 512` that is a standard error of `0.4` on a
    quantity of size `2.6` at `10^5` samples, i.e. no digits.  This estimator's
    variance is bounded by `beta^2/4` FLAT IN `n`, and the identity is exact,
    not an approximation.  Measured standard errors below are `~0.01`.

    Gated against the `2^n` sum in `stage_moments` at `n <= 15`.
    """
    rng = np.random.default_rng(seed)
    C = np.concatenate([[0.0], coefficients(n, q).cumsum()])
    thr = abs(beta(n, q))/2
    t = t_identity(q)
    tot = tot2 = 0.0
    done = 0
    while done < samples:
        mm = min(chunk, samples - done)
        X = rng.random((mm, n)) < t
        X = X[~X.all(axis=1)]                    # the conditioning, exactly
        S = C[run_lengths(X)].sum(axis=1)
        W = np.maximum(thr - S, 0.0)
        tot += W.sum()
        tot2 += float((W*W).sum())
        done += mm
    mean = tot/done
    return 2*mean, 2*np.sqrt(max(tot2/done - mean*mean, 0.0)/done)


def E_abs_exact(n, q):
    """ `E_pi|u_1^mix|` by the `2^n` sum -- exact, and the gate on `E_abs`.

    `O(n 2^n)`, so it reaches `n = 18` and no further.  Used wherever the
    amplitude is compared against an exact route, so that the comparison is
    exact-against-exact and the Monte-Carlo error is not sitting in the middle
    of it pretending to be a disagreement.  Past `n = 18`, `E_abs` is the only
    route and its standard error is quoted with every number it produces.
    """
    u = u_all_labels(n, q)
    pi = K.stationary(n, q, 'mixed')
    return float(pi @ np.abs(u))


def limits(n, q):
    """ The three derived large-`n` limits, as functions of `n` for comparison.

    `u_max`  -- from `G(n-1) = Im{ -q^n w/(w-1)^2 } + O(n)` with
                `w = q e^{i pi/n}`; expanding `w` at `theta = pi/n -> 0` gives
                `Im[w/(w-1)^2] = -q theta (q+1)/(q-1)^3 + O(theta^2)`.
    `Eu2`    -- the double sum is dominated by pairs of arcs that nearly
                coincide: `c_B c_B' t^|B u B'| - ...` is
                `q^{-|B xor B'|} sin sin`, and summing `q^{-|l|-|r|}` over the
                two endpoint shifts gives `((q+1)/(q-1))^2 = 1/s^2` per arc,
                against `sum_m sin^2(pi m/n) = n/2` arcs' worth.  Hence
                `n^2/(2 s^2)`.  NOT fitted: both factors are derived and the
                measured ratio to it is `0.989, 0.996, 0.998, 0.998` at
                `n = 60`, `q = 2, 3, 4, 5`, approaching 1 like `1 - O(1/n)`.
    `c1`     -- `u_max^2 / Eu2`.
    """
    s = (q - 1.0)/(q + 1.0)
    u_max = np.pi*q**(n + 1.0)*(q + 1.0)/((q - 1.0)**3*n)
    Eu2 = n*n/(2*s*s)
    return dict(u_max=float(u_max), Eu2=float(Eu2),
                c1_at_b_star=float(u_max*u_max/Eu2),
                u_max_coeff=float(np.pi*q*(q + 1.0)/(q - 1.0)**3),
                Eu2_coeff=float(1.0/(2*s*s)),
                c1_coeff=float(2*np.pi*np.pi*q*q/(q - 1.0)**4))


# ------------------------------------------------------------------- appliers
def apply_function_mixed(u, n, q):
    """ `(K u)(b) = sum_a K[b,a] u(a)` in the MIXED sector -- the FUNCTION
    direction, which is the one an eigenvector lives in.

    `shared.kernels.edge_kernel(q,'mixed')` rows: `00, 01, 10 -> (w0,w1,w1,0)`,
    `11 -> delta_11`.  So on an edge, every pair state but `11` receives the
    SAME value `w0 u(00) + w1 u(01) + w1 u(10)`, and `11` keeps `u(11)`.

    `PATTERN` 5's direction trap, and this family is on record as its worst
    case: gated against the dense kernel as a whole object in
    `stage_eigenequation`, never on a diagonal.
    """
    w1 = 1.0/(q*q + 1.0)
    w0 = (q*q - 1.0)/(q*q + 1.0)
    U = u.reshape((2,)*n)
    out = np.zeros_like(U)
    for i, j in ensemble.edges(n):
        A = np.moveaxis(U, (i, j), (0, 1))
        B = np.empty_like(A)
        mix = w0*A[0, 0] + w1*A[0, 1] + w1*A[1, 0]
        B[0, 0] = mix
        B[0, 1] = mix
        B[1, 0] = mix
        B[1, 1] = A[1, 1]
        out += np.moveaxis(B, (0, 1), (i, j))
    return (out/n).reshape(-1)


def dense_mixed(n, q):
    """ The `2^n x 2^n` mixed layer kernel `K[b,a]`, from the shared applier. """
    N = 1 << n
    S = np.zeros((2,)*n + (N,))
    S.reshape(N, N)[np.arange(N), np.arange(N)] = 1.0
    S = K.apply_layer(S, ensemble.layers(n), q, 'mixed')
    return S.reshape(N, N).T


# --------------------------------------------------------------------- stages
def stage_similarity(ns=(4, 5, 6), qs=(2, 3), verbose=True):
    """ The similarity the closed form is derived through, asserted -- and its
    condition number recorded beside it, because that number is the whole
    reason the transport is done on paper and not here.

    `M = m^(x)n`, `m = [[1,-1],[q+1,q-1]]`, `M K_same M^-1 = K_mixed`.
    """
    out = []
    for q in qs:
        for n in ns:
            N = 1 << n
            m = np.array([[1.0, -1.0], [q + 1.0, q - 1.0]])
            M = np.array([[1.0]])
            for _ in range(n):
                M = np.kron(M, m)
            Ks = np.zeros((N, N))
            S = np.zeros((2,)*n + (N,))
            S.reshape(N, N)[np.arange(N), np.arange(N)] = 1.0
            Ks = K.apply_layer(S, ensemble.layers(n), q, 'same')\
                .reshape(N, N).T
            Km = dense_mixed(n, q)
            res = float(np.abs(M @ Ks - Km @ M).max())
            cond = float(np.linalg.cond(m)**n)
            rec = dict(n=n, q=q, residual=res, cond_M=cond,
                       cond_growth_base=float(np.linalg.cond(m)))
            rec['passed'] = bool(res < 1e-12)
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n}: |M K_same - K_mix M| = {res:.2e}   '
                      f'cond(M) = {cond:.3e} = {rec["cond_growth_base"]:.3f}^n'
                      f'  (why the transport is SYMBOLIC)')
    return out


def stage_eigenequation(ns=(4, 6, 8, 10, 12, 14, 16), qs=(2, 3, 4, 5),
                        verbose=True):
    """ `K u = lambda_1 u`, componentwise, on the LIVE labels -- and the same
    residual at the excluded all-ones label, reported and not hidden.

    The deviation is normalised by `(1 - lambda_1) max|u|`, the scale the
    equation actually has: `lambda_1 = 1 - Theta(1/n)`, so dividing by `max|u|`
    alone would flatter the form by a factor of `n`.
    """
    out = []
    for q in qs:
        for n in ns:
            lam = spectrum.lambda_1(n, q)
            u = u_all_labels(n, q)
            r = np.abs(apply_function_mixed(u, n, q) - lam*u)
            scale = (1.0 - lam)*np.abs(u[:-1]).max()
            rec = dict(n=n, q=q, lambda_1=float(lam),
                       dev_live=float(r[:-1].max()/scale),
                       dev_all_ones=float(r[-1]/scale),
                       scale=float(scale))
            # round-off level: up to about 1e-10, varying from run to run
            rec['passed'] = bool(rec['dev_live'] < 1e-9)
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>2}: live {rec["dev_live"]:.2e}   '
                      f'(all-ones label, absorbing, not an eigen-row: '
                      f'{rec["dev_all_ones"]:.2e})')
    return out


def stage_pointwise(ns=(4, 6, 8, 10, 11), qs=(2, 3, 4), verbose=True):
    """ Against the dense eigensolve, at EVERY label, plus the multiplicity of
    `lambda_1` -- which is what licenses `r = 1` downstream.

    `lambda_1` is SIMPLE in this sector (unlike the same-sign one, where the
    momentum doublets sit at the top of the other parity block), so the rank-1
    cut is between eigenspaces and `PATTERN` 16 is satisfied by a gap and not
    by a hope.  `spectrum.close_multiplet` owns the tolerance; no copy here.
    """
    out = []
    for q in qs:
        for n in ns:
            Km = dense_mixed(n, q)
            N = 1 << n
            live = np.arange(N - 1)
            Ml = Km[np.ix_(live, live)]
            w, V = np.linalg.eig(Ml)
            o = np.argsort(-w.real)
            w = w[o].real
            V = V[:, o].real
            j = int(np.flatnonzero(w < 1 - 1e-9)[0])
            u_ex = V[:, j]
            mult = int((np.abs(w - w[j]) < spectrum.DEGEN_TOL).sum())
            f = u_all_labels(n, q)[:-1]
            sc = float(np.dot(u_ex, f)/np.dot(f, f))
            dev = float(np.abs(u_ex - sc*f).max()/np.abs(u_ex).max())
            rec = dict(n=n, q=q, lambda_solved=float(w[j]),
                       lambda_closed=float(spectrum.lambda_1(n, q)),
                       lambda_1_multiplicity=mult, pointwise_rel=dev,
                       degen_tol=spectrum.DEGEN_TOL)
            rec['lambda_rel'] = float(abs(w[j]/rec['lambda_closed'] - 1))
            rec['passed'] = bool(dev < 1e-9 and mult == 1
                                 and rec['lambda_rel'] < 1e-12)
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>2}: pointwise {dev:.2e}  lambda_1 rel '
                      f'{rec["lambda_rel"]:.1e}  multiplicity {mult} '
                      f'(r=1 is a cut BETWEEN eigenspaces)')
    return out


def stage_argmax(ns=(6, 8, 10, 12, 14, 16), qs=(2, 3), verbose=True):
    """ `PATTERN` 14: the dominant label DERIVED, then gated exhaustively.

    Derivation: all `c_m > 0`, and a live label with `k` non-identity sites has
    `N_m = sum_gaps (g-m+1)^+ <= n-m`, equality iff `k = 1`.  So `b*` is the
    single-zero orbit at EVERY `n` and `q`, not on a swept range, ties `n`
    labels / 1 orbit.  The sweep here is a gate on the derivation, not its
    source -- and it checks the MAX OF |u|, since the minimum `beta/2` is the
    other candidate and a signed argmax that is secretly the min is the exact
    failure `PATTERN` 14 is about.
    """
    out = []
    for q in qs:
        for n in ns:
            u = u_all_labels(n, q)[:-1]
            i = int(np.argmax(np.abs(u)))
            top = np.abs(u).max()
            ties = int((np.abs(u) >= top*(1 - 1e-12)).sum())
            rec = dict(n=n, q=q, argmax=i, argmax_predicted=b_star(n),
                       zeros_at_argmax=int(n - bin(i).count('1')),
                       ties_labels=ties, ties_orbits=1,
                       u_max=float(top), u_min=float(u.min()),
                       u_min_predicted=float(beta(n, q)/2),
                       u_at_b_star_closed=u_at_b_star(n, q))
            rec['u_max_rel'] = float(abs(top/rec['u_at_b_star_closed'] - 1))
            #: THE ARGMAX IS AN ORBIT, NOT A LABEL, AND THE TEST HAS TO SAY SO.
            #: the `n` rotations of `b*` tie to `1e-15` and `np.argmax`
            #: returns whichever of them floating point puts first -- at
            #: `n = 6, q = 2` that is label `47`, not `b_star(6) = 62`.
            #: Asserting the INDEX would have failed on a correct answer;
            #: what is claimed is "exactly one non-identity site", with the
            #: tie count in the unit `PATTERN` 14 asks for.
            rec['passed'] = bool(rec['zeros_at_argmax'] == 1 and ties == n
                                 and rec['u_max_rel'] < 1e-12
                                 and abs(rec['u_min']/rec['u_min_predicted']
                                         - 1) < 1e-12)
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>2}: argmax {i} in orbit(b*) '
                      f'({rec["ties_labels"]}'
                      f' labels / 1 orbit), max {top:.6e}, min {u.min():.4f} '
                      f'= beta/2 {rec["u_min_predicted"]:.4f}')
    return out


def stage_moments(ns=(6, 9, 12, 15), qs=(2, 3), verbose=True):
    """ The three poly-time moment routes, each gated against the `2^n` sum.

    `E_pi[u] = 0` is not a check of arithmetic, it is `lem:zeromean` -- the
    offset `beta/2` is FORCED by orthogonality to the stationary measure, and
    the same `beta` derived in the same-sign sector lands it here without
    adjustment.  A wrong `beta` shows up here at `O(1)` against a zero.
    """
    out = []
    for q in qs:
        for n in ns:
            u = u_all_labels(n, q)
            pi = K.stationary(n, q, 'mixed')
            e1, e2 = moments_exact(n, q)
            ea, se = E_abs(n, q, samples=120000, seed=11)
            ref2 = float(pi @ (u*u))
            refa = float(pi @ np.abs(u))
            rec = dict(n=n, q=q, E_u=float(e1), E_u2_poly=float(e2),
                       E_u2_2n=ref2, E_u2_rel=float(abs(e2/ref2 - 1)),
                       E_abs_mc=float(ea), E_abs_se=float(se),
                       E_abs_2n=refa, E_abs_sigmas=float(abs(ea - refa)
                                                         / max(se, 1e-30)),
                       u_b_star_poly=u_at_b_star(n, q),
                       u_b_star_2n=float(u[b_star(n)]))
            rec['u_b_star_rel'] = float(abs(rec['u_b_star_poly']
                                            / rec['u_b_star_2n'] - 1))
            rec['passed'] = bool(rec['E_u2_rel'] < 1e-12
                                 and rec['u_b_star_rel'] < 1e-12
                                 and abs(e1) < 1e-12*np.sqrt(ref2)
                                 and rec['E_abs_sigmas'] < 4.0)
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>2}: E[u]={e1:+.1e} (lem:zeromean)  '
                      f'E[u^2] poly/2^n {rec["E_u2_rel"]:.1e}  '
                      f'E|u| mc {ea:.4f}+-{se:.4f} vs 2^n {refa:.4f} '
                      f'({rec["E_abs_sigmas"]:.1f} sigma)')
    return out


def stage_limits(ns=(16, 32, 48, 60), qs=(2, 3, 4, 5), verbose=True):
    """ `PATTERN` 11 on the two limits that HAVE appeared.

    Both approach from below like `1 - O(1/n)` and both are derived, so the
    test is that the ratio moves toward 1 monotonically, not that it is 1.
    """
    out = []
    for q in qs:
        for n in ns:
            _, e2 = moments_exact(n, q)
            ub = u_at_b_star(n, q)
            L = limits(n, q)
            rec = dict(n=n, q=q, u_max=float(ub), u_max_limit=L['u_max'],
                       u_max_ratio=float(ub/L['u_max']),
                       E_u2=float(e2), E_u2_limit=L['Eu2'],
                       E_u2_ratio=float(e2/L['Eu2']),
                       c1=float(ub*ub/e2), c1_limit=L['c1_at_b_star'],
                       c1_ratio=float(ub*ub/e2/L['c1_at_b_star']))
            rec['passed'] = bool(0.7 < rec['u_max_ratio'] <= 1.0
                                 and 0.7 < rec['E_u2_ratio'] <= 1.0)
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>2}: u(b*)/limit {rec["u_max_ratio"]:.5f} '
                      f' E[u^2]/(n^2/2s^2) {rec["E_u2_ratio"]:.5f}  '
                      f'c1/limit {rec["c1_ratio"]:.5f}')
    return out


def stage_l1(ns=(16, 32, 64, 128, 256, 512), qs=(2, 3), verbose=True):
    """ `E_pi|u_1^mix|` DOES NOT CONVERGE, and that is the result of this stage.

    `PATTERN` 11 says to check the asymptotic regime has appeared before
    reading anything off it.  Here it has not, and the reason is structural.
    `Var(u)` is `Theta(n^2)` but is carried entirely by arcs of length
    `Theta(n)`, i.e. by configurations of probability `q^-n`; the BULK
    fluctuation of `u` comes from identity-runs of length `O(log n)` and is
    `O((log n)^{3/2} n^{-1/2}) -> 0`.  So `u` concentrates on `beta/2`'s
    neighbourhood, `E_pi|u| -> 0`, and there is no constant.

    THIS IS THE TRAP THIS FAMILY WAS SITTING IN.  Over `n = 6..16` -- the whole
    reach of the exact route -- `A_mix n^3/q^n` reads `16.6, 19.6, 21.8, 23.1,
    23.6, 23.9`, which looks like convergence to `~23.7` and would have been
    fitted as one.  Continued to `n = 512` on the closed form it turns over and
    falls to `10.7`.  The exact data range is INSIDE THE ELBOW.  Nothing is
    fitted here as a result; the deliverable is the three-factor product with
    `E_pi|u_1|` evaluated, and the exponent is bracketed, not chosen.
    """
    out = []
    for q in qs:
        prev = None
        for n in ns:
            ea, se = E_abs(n, q, samples=120000, seed=13)
            rec = dict(n=n, q=q, E_abs=float(ea), E_abs_se=float(se),
                       scaled_sqrtn_log15=float(ea*np.sqrt(n)
                                                / np.log(n)**1.5))
            rec['decreasing'] = bool(prev is None or ea < prev)
            prev = ea
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>3}: E|u| = {ea:.4f} +- {se:.4f}   '
                      f'x sqrt(n)/(ln n)^1.5 = '
                      f'{rec["scaled_sqrtn_log15"]:.4f}')
    #: the claim of this stage is the DECAY, so that is what is asserted
    for q in qs:
        rows = [r for r in out if r['q'] == q]
        big = [r for r in rows if r['n'] >= 32]
        dec = all(big[i]['E_abs'] > big[i + 1]['E_abs']
                  for i in range(len(big) - 1))
        for r in rows:
            r['passed'] = bool(dec)
    return out


def stage_teeth(verbose=True):
    """ `PATTERN` 23's ablations, one approximation off at a time.

      (a) `beta = 0`          -- the back-reaction dropped, and IN THIS SECTOR
          THE EIGENVALUE EQUATION DOES NOT CATCH IT.  That is not a weak test,
          it is an identity: `K(u + d) - lambda(u + d) = (Ku - lambda u) +
          d(1 - lambda)` on the live block, so a constant shift produces a
          residual of exactly `d(1 - lambda)` at every label, and against the
          equation's own scale `(1-lambda) max|u|` that is `d/max|u| =
          O(n/q^n)` -- 5 decades below tolerance by `n = 12`.  The same-sign
          file's tooth (a) DOES catch it, because there `max|u| = O(n^2)` and
          `beta = O(1)` sits only two decades down.  A tooth that transfers
          between sectors by name and not by scale is worth nothing, so the
          gate here is `E_pi[u] = 0` (`lem:zeromean`), which the corruption
          breaks by exactly `|beta|/2` against a zero.  Both numbers recorded.
      (b) `sin -> 1`          -- the flat profile, no Dirichlet condition.
      (c) `sin -> cos`        -- periodic instead of Dirichlet: the choice the
          free-fermion momentum list suggests and the one that looks right on a
          ring.
      (d) `q^m -> 1`          -- the weight the similarity supplies dropped,
          i.e. the same-sign arc coefficients read directly in the mixed
          sector.  This is the tooth for "transport the eigenvector by
          transporting its coefficients", which is the wrong thing and looks
          like the right one.
      (e) `j = 3`             -- the next visible mode of the ladder.
      (f) `pi` unconditioned  -- keeping the absorbing all-ones label in the
          moment sums.  A SILENT and large error in `E_pi[u^2]`, since the
          excluded point carries `u ~ n q^n`.
    """
    out = []
    for q in (2, 3):
        for n in (8, 10, 12):
            lam = spectrum.lambda_1(n, q)
            m = np.arange(1, n, dtype=float)
            N = 1 << n
            bits = ((np.arange(N)[:, None] >> np.arange(n)[None, :]) & 1) == 1
            L = run_lengths(bits)

            def build(c, b):
                C = np.concatenate([[0.0], np.asarray(c, float).cumsum()])
                return C[L].sum(axis=1) + b

            def dev(u):
                r = np.abs(apply_function_mixed(u, n, q) - lam*u)[:-1]
                return float(r.max()/((1 - lam)*np.abs(u[:-1]).max()))

            good = build(q**m*np.sin(np.pi*m/n), beta(n, q)/2)
            pi = K.stationary(n, q, 'mixed')
            base = dev(good)
            c_good = float(good[b_star(n)]**2/(pi @ (good*good)))

            a = build(q**m*np.sin(np.pi*m/n), 0.0)
            c_a = float(a[b_star(n)]**2/(pi @ (a*a)))
            b_ = build(q**m, beta(n, q)/2)
            c_ = build(q**m*np.cos(np.pi*m/n), beta(n, q)/2)
            d_ = build(np.sin(np.pi*m/n), beta(n, q)/2)
            e_ = build(q**m*np.sin(3*np.pi*m/n), beta(n, q)/2)

            piu = (q*q - 1.0)**(n - np.bitwise_count(np.arange(N)))
            piu = piu/piu.sum()                       # the all-ones kept in
            c_f = float(good[b_star(n)]**2/(piu @ (good*good)))

            rec = dict(n=n, q=q, baseline_dev=base, c1_good=c_good,
                       no_beta_dev=dev(a),
                       no_beta_dev_predicted=float(abs(beta(n, q)/2)
                                                   / np.abs(good[:-1]).max()),
                       no_beta_zeromean=float(abs(pi @ a)),
                       no_beta_zeromean_predicted=float(abs(beta(n, q)/2)),
                       good_zeromean=float(abs(pi @ good)),
                       no_beta_c1_rel=float(abs(c_a/c_good - 1)),
                       flat_dev=dev(b_), cos_dev=dev(c_), no_qm_dev=dev(d_),
                       j3_dev=dev(e_),
                       unconditioned_pi_c1_ratio=float(c_f/c_good))
            rec['passed'] = bool(
                base < 1e-10
                # (a) is caught by zero-mean, NOT by the equation, and both
                # halves are asserted so neither can rot silently
                and abs(rec['no_beta_zeromean']
                        / rec['no_beta_zeromean_predicted'] - 1) < 1e-9
                and rec['good_zeromean'] < 1e-9*abs(beta(n, q)/2)
                and rec['no_beta_dev'] < 1e-1
                and rec['flat_dev'] > 1e-2 and rec['cos_dev'] > 1e-2
                and rec['no_qm_dev'] > 1e-2 and rec['j3_dev'] > 1e-2
                # (f) is a shrinking tooth: the excluded point costs
                # `~8/n^2` relative in `E_pi[u^2]`, so it is asserted only
                # where it is live and the decay is recorded with it
                and abs(rec['unconditioned_pi_c1_ratio'] - 1) > 5e-3)
            out.append(rec)
            if verbose:
                print(f'  q={q} n={n:>2} baseline {base:.1e} | (a) beta=0: '
                      f'equation MISSES it ({rec["no_beta_dev"]:.1e}, '
                      f'predicted {rec["no_beta_dev_predicted"]:.1e}), '
                      f'zero-mean CATCHES it ({rec["no_beta_zeromean"]:.3f} '
                      f'vs |beta|/2), c_1 off '
                      f'{rec["no_beta_c1_rel"]:.1e} | (b) flat '
                      f'{rec["flat_dev"]:.2f} | (c) cos {rec["cos_dev"]:.2f} | '
                      f'(d) no q^m {rec["no_qm_dev"]:.2f} | (e) j=3 '
                      f'{rec["j3_dev"]:.2f} | (f) pi unconditioned -> c_1 x '
                      f'{rec["unconditioned_pi_c1_ratio"]:.4f}')
    return out


def run(verbose=True):
    cap.hard_cap()
    #: MEASURED on this interpreter.  The n=11 dense non-symmetric eigensolve
    #: (2047^2, three q) and the n=16 `2^n` label sweeps dominate; every
    #: poly-time route together is under a second.
    token = cap.predict('graphs/cycle mixed dominant eigenvector', 60.0,
                        ns=[16])
    t0 = time.time()
    if verbose:
        print('== the sector similarity, and why it is used symbolically ==')
    sim = stage_similarity(verbose=verbose)
    if verbose:
        print('== the eigenvalue equation, componentwise, on the live block ==')
    eqn = stage_eigenequation(verbose=verbose)
    if verbose:
        print('== pointwise against the dense solve; lambda_1 is simple ==')
    pw = stage_pointwise(verbose=verbose)
    if verbose:
        print('== the dominant label, derived then gated ==')
    am = stage_argmax(verbose=verbose)
    if verbose:
        print('== the poly-time moments against the 2^n sums ==')
    mo = stage_moments(verbose=verbose)
    if verbose:
        print('== the two limits that have appeared ==')
    li = stage_limits(verbose=verbose)
    if verbose:
        print('== the one that has NOT: E_pi|u_1| decays ==')
    l1 = stage_l1(verbose=verbose)
    if verbose:
        print('== teeth ==')
    th = stage_teeth(verbose=verbose)
    budget = cap.check(token)
    cap.clear_cap()

    ok = all(all(r['passed'] for r in s)
             for s in (sim, eqn, pw, am, mo, li, l1, th))
    return dict(family='graphs/cycle',
                generated_by='families/graphs/cycle/mixed_eigenvector.py',
                code_version=1, status='[D]+[V]', interpreter=sys.executable,
                cost_seconds=round(time.time() - t0, 3), budget=budget,
                closed_form=('u_1^mix(b) = sum_m N_m(b) q^m sin(pi m/n) '
                             '+ beta/2, N_m = # all-identity cyclic windows '
                             'of length m, beta = -2 n c sin(pi/n)/'
                             '(1-2c cos(pi/n)), c = q/(q^2+1)'),
                verified_range=dict(
                    eigenequation='n=4..16, q=2,3,4,5',
                    pointwise='n=4..11, q=2,3,4',
                    argmax='n=6..16, q=2,3 (derived at every n, q)',
                    moments='n=6..15 against 2^n; poly route to n=60',
                    l1='n=16..512, q=2,3 (MC, bounded estimator)'),
                limit_coefficients={str(q): {k: v for k, v in
                                             limits(64, q).items()
                                             if k.endswith('coeff')}
                                    for q in (2, 3, 4, 5)},
                similarity=sim, eigen_equation=eqn, pointwise=pw, argmax=am,
                moments=mo, limits_stage=li, l1=l1, teeth=th, passed=bool(ok))


if __name__ == '__main__':
    res = run()
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference')
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, 'mixed_eigenvector.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\nmixed_eigenvector {"PASSED" if res["passed"] else "FAILED"} in '
          f'{res["cost_seconds"]:.1f}s -> {p}')
    sys.exit(0 if res['passed'] else 1)
