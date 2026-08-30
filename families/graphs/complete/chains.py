#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The reduced (lumped) chains for `graphs/complete`.  This is the family's
production route; `phase0.production_kernel` is the `2^n` gate, not the route.

WHY THERE IS A REDUCTION AT ALL, in one paragraph, because everything here
rests on it.  The layer is a uniform average over *all* `C(n,2)` edges, so it
commutes with the full symmetric group `S_n` -- measured in `phase0.py`
(`stage_oracles`, `sn_invariance`) at `0.0e+00 .. 1.1e-16`, not assumed.  Two
consequences:

  * The query row `K^T(b, .)` starts at `delta_b`, which is invariant under
    `Stab(b) = S_h x S_{n-h}` (`h = |b|`), so it stays constant on the orbits of
    `Stab(b)` at every depth.  An orbit is a pair `(k, l)`: `k` = how many of
    `a`'s ones sit inside `b`'s ones, `l` = how many sit inside `b`'s zeros.
    That is `(h+1)(n-h+1) = O(n^2)` states.
  * `K` commutes with `Stab(b)` too, so `sum_{a' in O'} K(a, a')` is constant
    for `a` in an orbit `O`: the orbit process is **strongly lumpable** and its
    transition matrix is exact, not an approximation.

  And there are only `n+1` distinct rows, one per `h`, because `b` and `sigma b`
  give the same curve.  So every label-resolved quantity for the whole family
  costs `O(n^3)` per depth instead of `O(|E| 2^n)`.

TWO ROUTES, TWO LICENCES -- do not collapse them.  `h = 0` (the all-zeros query
label) has `Stab(b) = S_n`, so its orbit chain collapses to the `n+1`-state
**Hamming-weight chain**: that is the `anticoncentration` / single-label curve,
and it is `O(n)` per depth.  The **max over labels** needs the `O(n^2)`-state
orbit chain at every `h`.  Upstream verified the handover between them only to
`N <= 24` and it is unproven generally; porting only the cheap one and calling
it the family's error is the trap the Archivist flagged.

CARRY CLASS MASSES, NEVER PER-STATE PROBABILITIES.  `P[(k,l)]` here is the total
probability of the orbit, `sum_{a in O} K^T(b,a)`, and `TVD = (1/2) sum_O |P[O]
- Pi[O]|` is then exact.  Dropping the multiplicity `m(k,l) = C(h,k) C(n-h,l)`
divides each class term by `m`, which **always under-reports** the TVD and
therefore **passes every upper-bound assertion** (correctness audit C1 Class 1;
`perfect_matching` measured 1.1866e-1 true against 6.9218e-2 dropped, with the
chi^2 bridge passing at every depth).  The guards that do fire are here and are
run by `gate.py`: total mass 1 at every depth, `sum_O m(O) = 2^n`, and detailed
balance of the lumped kernel against the lumped reference.

MULTIPLICITIES ARE CARRIED IN LOGS.  `C(n, n/2)` overflows float64 at `n ~ 1030`
and `pi(a)` underflows at the same sizes, while their product `Pi[O]` is an
ordinary probability.  Forming `m * pi` directly is the float64-dynamic-range
failure the Archivist named as this project's unnamed third resource: it is
silent (`inf * 0 = nan`, comparisons go False, crossing detection reports the
wrong depth).  So `reference_masses` builds `log m + log pi` and exponentiates
once.
"""

import numpy as np
from scipy.special import gammaln


def _logcomb(n, k):
    """ `log C(n, k)`, vectorised, `-inf` outside `0 <= k <= n`. """
    n = np.asarray(n, dtype=float)
    k = np.asarray(k, dtype=float)
    ok = (k >= 0) & (k <= n)
    out = np.full(np.broadcast(n, k).shape, -np.inf)
    nn, kk = np.broadcast_arrays(n, k)
    out[ok] = (gammaln(nn[ok] + 1) - gammaln(kk[ok] + 1)
               - gammaln(nn[ok] - kk[ok] + 1))
    return out


def orbit_states(n, h):
    """ The `(h+1)(n-h+1)` orbits of `Stab(b) = S_h x S_{n-h}`, as arrays
    `(k, l)` in the flat order `idx = k*(n-h+1) + l`. """
    k, l = np.meshgrid(np.arange(h + 1), np.arange(n - h + 1), indexing='ij')
    return k.ravel(), l.ravel()


def log_multiplicities(n, h):
    """ `log m(k,l) = log C(h,k) + log C(n-h,l)`.  In logs on purpose -- see
    the module docstring; `C(n, n/2)` overflows float64 near `n = 1030`. """
    k, l = orbit_states(n, h)
    return _logcomb(h, k) + _logcomb(n - h, l)


def orbit_transition_sparse(n, h, q, sector):
    """ `orbit_transition` as CSR.  The lumped kernel has **at most 9 nonzeros
    per row** whatever `n` is -- the steps are `(0,0)`, `(+-2,0)`, `(0,+-2)`,
    `(+-1,+-1)` in same-sign and `(0,0)`, `(+-1,0)`, `(0,+-1)`, `(+-1,-+1)` in
    mixed -- so a dense matvec at `n = 64` does `1089^2 = 1.2e6` multiplies to
    accomplish `9*1089 = 1.0e4` of work.  100x, exactly, and it is the whole
    reason the depth sweep reaches `n = 96` rather than `n = 32`.

    Kept as a separate function rather than a flag on the dense one: the
    spectral route needs the dense array and the depth route needs this, and a
    silent `.toarray()` inside one of them is how a 2.2 GB allocation happens.
    """
    from scipy import sparse
    rows, cols, vals, S = _orbit_triples(n, h, q, sector)
    M = sparse.csr_matrix((vals, (rows, cols)), shape=(S, S))
    rs = np.asarray(M.sum(axis=1)).ravel()
    if not np.allclose(rs, 1.0, atol=1e-13):
        raise AssertionError(f'lumped kernel is not row-stochastic: '
                             f'max |rowsum-1| = {np.abs(rs-1).max():.2e}')
    return M


def orbit_transition(n, h, q, sector):
    """ The exact lumped kernel `W[(k,l), (k',l')] = sum_{a' in O'} K(a, a')`
    for any `a` in orbit `(k,l)`.  Row-stochastic, `O(n^2) x O(n^2)`, with at
    most 9 nonzeros per row.

    DERIVED FROM THE EDGE KERNEL BY COUNTING PAIRS, not fitted and not read off
    a dense matrix.  A layer picks one of the `C(n,2)` edges uniformly; the edge
    kernel then acts on the two endpoints' label bits.  What an outcome does to
    `(k, l)` depends on each endpoint's REGION (inside `b`'s ones, or inside
    `b`'s zeros) as well as its bit, so the pair count is broken out by all four
    (region, bit) categories.  `gate.py` checks the result against the dense
    `2^n` route rather than trusting this derivation.
    """
    from shared.kernels import gate_weights
    rows, cols, vals, S = _orbit_triples(n, h, q, sector)
    W = np.zeros((S, S))
    np.add.at(W, (rows, cols), vals)
    rs = W.sum(axis=1)
    if not np.allclose(rs, 1.0, atol=1e-13):
        raise AssertionError(f'lumped kernel is not row-stochastic: '
                             f'max |rowsum-1| = {np.abs(rs-1).max():.2e}')
    return W


def _orbit_triples(n, h, q, sector):
    """ The lumped kernel as COO triples.  Shared by the dense and sparse
    builders so the sparse one never allocates an `S x S` array -- at n = 128
    that is 143 MB and at n = 256 it is 2.2 GB, which is how the first version
    of `spectral.py` was killed at the cap. """
    from shared.kernels import gate_weights
    ks, ls = orbit_states(n, h)
    S = ks.size
    E = n*(n - 1)/2.0
    rows, cols, vals = [], [], []

    def idx(k, l):
        return k*(n - h + 1) + l

    if sector == 'same':
        p, r = gate_weights(q)
    elif sector == 'mixed':
        w1 = 1.0/(q*q + 1.0)
        w0 = (q*q - 1.0)/(q*q + 1.0)
    else:
        raise ValueError(sector)

    for s in range(S):
        k, l = int(ks[s]), int(ls[s])
        b1, b0 = k, h - k                 # sites in b's ONES, with a=1 / a=0
        z1, z0 = l, n - h - l             # sites in b's ZEROS, with a=1 / a=0
        row = {}

        def add(dk, dl, w):
            if w == 0.0:
                return
            kk, ll = k + dk, l + dl
            if not (0 <= kk <= h and 0 <= ll <= n - h):
                raise AssertionError(f'orbit step leaves the grid: '
                                     f'({k},{l}) -> ({kk},{ll})')
            row[idx(kk, ll)] = row.get(idx(kk, ll), 0.0) + w

        c2 = lambda m: m*(m - 1)/2.0                             # noqa: E731

        if sector == 'same':
            # equal-bit pairs: resampled to 00 w.p. p, to 11 w.p. r
            add(-2, 0, c2(b1)*p);      add(0, 0, c2(b1)*r)
            add(+2, 0, c2(b0)*r);      add(0, 0, c2(b0)*p)
            add(0, -2, c2(z1)*p);      add(0, 0, c2(z1)*r)
            add(0, +2, c2(z0)*r);      add(0, 0, c2(z0)*p)
            add(-1, -1, b1*z1*p);      add(0, 0, b1*z1*r)
            add(+1, +1, b0*z0*r);      add(0, 0, b0*z0*p)
            # unequal-bit pairs: swapped w.p. 1/2, which moves (k,l) only when
            # the two endpoints are in DIFFERENT regions
            add(0, 0, b1*b0*1.0)
            add(0, 0, z1*z0*1.0)
            add(-1, +1, b1*z0*0.5);    add(0, 0, b1*z0*0.5)
            add(+1, -1, b0*z1*0.5);    add(0, 0, b0*z1*0.5)
        else:
            # both-zero pairs: one endpoint flips 0->1, w.p. w1 each
            add(+1, 0, c2(b0)*2*w1);   add(0, 0, c2(b0)*w0)
            add(0, +1, c2(z0)*2*w1);   add(0, 0, c2(z0)*w0)
            add(+1, 0, b0*z0*w1);      add(0, +1, b0*z0*w1)
            add(0, 0, b0*z0*w0)
            # one-zero-one-one pairs: the ONE flips to zero w.p. w0; w.p. w1
            # nothing happens; w.p. w1 the one flips to zero AND the zero to one
            add(-1, 0, b1*b0*w0);      add(0, 0, b1*b0*2*w1)
            add(0, -1, z1*z0*w0);      add(0, 0, z1*z0*2*w1)
            add(-1, 0, b1*z0*w0);      add(0, 0, b1*z0*w1)
            add(-1, +1, b1*z0*w1)
            add(0, -1, z1*b0*w0);      add(0, 0, z1*b0*w1)
            add(+1, -1, z1*b0*w1)
            # both-one pairs: the identity Pauli is absorbing on that edge
            add(0, 0, c2(b1) + c2(z1) + b1*z1)

        for j, w in row.items():
            rows.append(s)
            cols.append(j)
            vals.append(w/E)
    return (np.array(rows), np.array(cols), np.array(vals), S)


def log_reference_masses(n, h, q, sector):
    """ `log Pi[O]`, the Haar reference as CLASS MASSES on the same orbits.

    `pi_b` depends only on the Hamming weight `w = k + l` of the target label --
    which is why a relative-error readout survives the lumping at all
    (`PATTERN.md` 1.3: kernel lumpability alone gives masses and TVD; the ratio
    additionally needs `pi` constant on classes, and here it is).

    A7 IS NOT OPTIONAL HERE.  Same-sign has two closed classes -- the parity
    blocks of `|a|` -- and `pi_b` is the stationary measure of `b`'s OWN block,
    so it is supported on `w = h (mod 2)` and is zero elsewhere.  Mixed has the
    absorbing all-ones label and its complement, so `pi_b` is the support
    measure for every `b` except all-ones, whose reference is `delta_b` and NOT
    the support measure (`PATTERN.md` 0.6 item 5 -- wrong by exactly 1.0).
    """
    ks, ls = orbit_states(n, h)
    w = ks + ls
    logm = log_multiplicities(n, h)
    if sector == 'same':
        # pi(a) ~ Tr Pi_a = q^n ((q+1)/2)^{n-w} ((q-1)/2)^w on the parity block
        lp = (n - w)*np.log((q + 1)/2.0) + w*np.log((q - 1)/2.0)
        lp = np.where((w & 1) == (h & 1), lp, -np.inf)
    elif sector == 'mixed':
        if h == n:                       # the absorbing identity Pauli
            out = np.full(ks.size, -np.inf)
            out[-1] = 0.0                # delta_b: b itself is orbit (n, 0)
            return out
        lp = np.where(w < n, (n - w)*np.log(q*q - 1.0), -np.inf)
    else:
        raise ValueError(sector)
    tot = logm + lp
    m = tot.max()
    return tot - (m + np.log(np.exp(tot - m).sum()))


def reference_masses(n, h, q, sector):
    return np.exp(log_reference_masses(n, h, q, sector))


def initial_masses(n, h):
    """ `delta_b` in orbit coordinates: `b` is the orbit `(k, l) = (h, 0)`. """
    ks, ls = orbit_states(n, h)
    P = np.zeros(ks.size)
    P[np.flatnonzero((ks == h) & (ls == 0))[0]] = 1.0
    return P


def detailed_balance_residual(n, h, q, sector):
    """ `max |Pi_O W[O,O'] - Pi_O' W[O',O]|`, restricted to the support of the
    reference.  THE guard for this route: `PATTERN.md` and the correctness
    audit both single out detailed balance as what catches a mass/multiplicity
    slip, because an upper-bound assertion provably cannot. """
    W = orbit_transition(n, h, q, sector)
    Pi = reference_masses(n, h, q, sector)
    A = Pi[:, None]*W
    sup = Pi > 0
    M = A[np.ix_(sup, sup)]
    return float(np.abs(M - M.T).max())


def propagate(n, h, q, sector, depths, deviation=True):
    """ Class masses at each requested depth, cheapest-first, as a dict
    `T -> P` (masses, summing to 1).

    `deviation=True` carries `w = P - Pi` and reprojects `w -= w.sum()*Pi`
    every step (`PATTERN.md` 0.6 item 6, additive gauge -- the unconditional
    one).  The single exact subtraction against the reference happens once, in
    the initial condition, instead of once per depth against an already-decayed
    row; and the reprojection kills the `O(eps_mach)` component along the
    stationary direction, which is the one mode that never decays and which
    makes a roundoff floor look like a clean plateau.
    """
    W = orbit_transition(n, h, q, sector)
    Pi = reference_masses(n, h, q, sector)
    want = sorted(set(int(t) for t in depths))
    out = {}
    if deviation:
        w = initial_masses(n, h) - Pi
        t = 0
        for T in want:
            for _ in range(T - t):
                w = w @ W
                w -= w.sum()*Pi
            t = T
            out[T] = Pi + w
    else:
        P = initial_masses(n, h)
        t = 0
        for T in want:
            for _ in range(T - t):
                P = P @ W
            t = T
            out[T] = P.copy()
    return out


def tvd(P, Pi):
    """ `(1/2) sum_O |P[O] - Pi[O]|` on CLASS MASSES -- exact.  Note this is the
    half-sum-of-absolute-values form; `PATTERN.md` section C asks for the
    positive part `sum (P-Pi)^+` instead when accumulating over `2^n` labels to
    avoid cancellation.  On `O(n^2)` classes the two agree to `1e-17` and the
    cancellation argument does not bite; `gate.py` records both. """
    return 0.5*float(np.abs(P - Pi).sum())


def relative_error_row(P, Pi, logm, rtol=1e-12):
    """ `max_a |R_b(a)/pi_b(a) - 1|` over one row, from class masses.

    The ratio is `P[O]/Pi[O]` -- the multiplicities cancel, which is exactly why
    a lumped RATIO route has no cheap normalisation guard and needs the
    full-space gate instead (audit C1 Class 1).  Support is tested with a
    RELATIVE tolerance, never a bare `> 0` (`PATTERN.md` 0.6 item 2): a computed
    reference puts its exact zeros at `+-1e-17` and a bare mask turns them into
    noise.
    """
    sup = Pi > rtol*Pi.max()
    return float(np.abs(P[sup]/Pi[sup] - 1.0).max())
