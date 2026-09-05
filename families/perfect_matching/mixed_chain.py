#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The MIXED sector's two lumped chains for `perfect_matching`, and their gates.

`lumped.py` carries the same-sign sector's pair and shell chains.  Nothing in
this tree carried a mixed-sector lumped route, so the mixed claims in
`_agents/fable/strong-notes-2026-08-30.md` had nothing here to be checked
against.  This file supplies that, from `shared.kernels.edge_kernel(q,'mixed')`
and nothing else, and gates both chains against the full `2^n` route.

COORDINATES, said once and named at every use (`PATTERN.md` section 0.6 item 3).

  * The state of the *support* chain is the Pauli support size
    `k(a) = #{i : a_i = 0}` -- the number of sites carrying a NON-identity
    Pauli.  Our mixed label convention is `a_i = 1 <-> Pi_1 = |Om><Om|`, the
    identity Pauli, so `k` is `n` MINUS the Hamming weight of the label.  The
    all-ones label is `k = 0` and is the absorbing identity Pauli.
  * `weight_layer_matrix` is ROW-STOCHASTIC on `k`.  A row-stochastic lumped
    kernel is the same array in mass and in density coordinates -- it is a
    conditional probability either way -- so no multiplicity appears in it.
  * `weight_reference` is in MASS coordinates: `Pi[k] = C(n,k)(q^2-1)^k/Z`,
    the CLASS mass.  The PER-LABEL measure is `Pi[k]/C(n,k)`.  The two differ
    by `m(k) = C(n,k)`, and at `k = 1` by exactly `n` -- which is the factor
    that separates the class-level and label-level readouts of section
    `relative_strong` below.  Both are reported; neither is "the" answer.
  * `marked_layer_matrix` is the `(k, s)` chain, `s = 1{site 0 is in the
    support}`.  It is the coordinate in which a PER-LABEL diagonal is visible:
    `M^T[(1,1),(1,1)] = K^T(b,b)` for `b` the weight-1 label supported on site
    0, whereas `W^T[1,1]` is the class-to-class probability, larger by the
    number of weight-1 labels the walk has spread over.

WHY THE `(k, s)` CHAIN IS EXACT.  The layer measure (uniform perfect matchings)
is `S_n`-invariant, so it is invariant under the subgroup `S_{n-1}` fixing site
0; the orbits of that subgroup on supports are exactly the `(k, s)` pairs, and
strong lumpability follows.  ASSERTED, not remembered: `gate_marked` compares
`M^T[(1,1),(1,1)]` against the full `2^n` kernel's diagonal entry.

DIRECTION.  `weight_layer_matrix` and `marked_layer_matrix` are ROW kernels:
`P_{t+1} = P_t W`.  The ratio gauge `u = P/Pi - 1` propagates in the FUNCTION
direction, `u_{t+1} = W u_t` (a column action), which is legitimate because both
chains are reversible -- asserted by `assert_detailed_balance`.  Every diagonal
readout is blind to a transposition (`PATTERN.md` section 0.6 item 1), and the
readouts here ARE diagonal, so the gates below compare against the full kernel
rather than relying on that.
"""

import json
import sys
import time
from math import comb, lgamma, log, log10
from pathlib import Path

import numpy as np

from shared import kernels as K_

from . import cap
from . import crosssector as XS
from . import ensemble as E

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'mixed_chain.json'
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/mixed_chain.py'


# ------------------------------------------------------------------ the rule
def edge_rule(q):
    """ `(w0, w1)` for one TOUCHED pair, read off the mixed edge kernel.

    A pair with at least one non-identity site resamples uniformly over the
    `q^4-1` non-identity two-site Paulis, so it lands on
      * both sites non-identity, with weight `w0 = (q^2-1)/(q^2+1)`;
      * exactly one non-identity, with weight `w1 = 1/(q^2+1)` per site.
    At `q = 2` that is the `(3/5, 1/5, 1/5)` rule named in
    `shared.kernels.edge_kernel`'s docstring.  A pair with both sites identity
    is FIXED.

    Read off the array rather than restated, so that a change to the shared
    kernel reaches this file.  NOTE this is the MIXED sector; the same-sign
    `gate_weights(q)` (`(0.9, 0.1)` at `q = 2`) is a different object on a
    different label alphabet and the two must never be compared.
    """
    k = K_.edge_kernel(q, 'mixed')
    # rows 00/01/10 all equal (w0, w1, w1, 0); row 11 is delta_11.
    w0, w1 = float(k[1, 0]), float(k[1, 1])
    assert abs(w0 - (q*q - 1.0)/(q*q + 1.0)) < 1e-14
    assert abs(w1 - 1.0/(q*q + 1.0)) < 1e-14
    assert float(k[3, 3]) == 1.0
    return w0, w1


def lam_inf(q):
    """ `2/(q^2+1)`: the multiplier of the mean map's attracting fixed point
    (`docs/theory/theory.tex`, eq. meanmap).  Equal to `2*w1` -- the probability that a
    touched pair leaves exactly one site non-identity.  That coincidence is
    the resonance of the Fable note; it is checked, not assumed, in
    `assert_resonance`. """
    return 2.0/(q*q + 1.0)


# ------------------------------------------------- the cross-pair count P(m|k)
def _log_dfact_odd(x):
    """ `ln (x)!!` for ODD `x >= -1`, via `(2a-1)!! = (2a)!/(2^a a!)`. """
    if x <= 0:                       # (-1)!! = 1
        return 0.0
    a = (x + 1)//2
    return lgamma(2*a + 1) - a*log(2.0) - lgamma(a + 1)


def cross_pair_law(n, k):
    """ `P(m | k)`: the number of matching edges with exactly one endpoint in a
    fixed support of size `k`, under a uniform perfect matching of `K_n`.

        P(m|k) = C(k,m) C(n-k,m) m! (k-m-1)!! (n-k-m-1)!! / (n-1)!!

    Returned as a length-`n+1` vector over `m`; `m = k (mod 2)` necessarily.
    Not imported from `lumped.py`: that file's `P(u|h)` is the same
    combinatorial object under a same-sign name, and sharing the code would
    make the mixed route's gate a restatement of the same-sign one.

    COMPUTED FROM THE RATIO, NOT FROM `lgamma`.  The successive-`m` ratio is
    exactly `(k-m)(n-k-m)/((m+1)(m+2))`, so the law is accumulated in logs and
    normalised to sum to one.  The `lgamma` form of the same expression carries
    the closed form's `(n-1)!!` explicitly and was `1.8e-13` off at `n = 512`,
    which is above the tolerance `assert_resonance` needs: the resonance
    `W[1,1] = lam_inf` is an EXACT statement and a route that can only deliver
    it to `1e-13` cannot be used to check it.
    """
    out = np.zeros(n + 1)
    g = n - k
    m0 = k % 2
    if m0 > min(k, g):
        return out
    ms = np.arange(m0, min(k, g) + 1, 2)
    lr = np.zeros(len(ms))
    for i in range(1, len(ms)):
        m = ms[i - 1]
        lr[i] = lr[i - 1] + log((k - m)*(g - m)) - log((m + 1.0)*(m + 2.0))
    w = np.exp(lr - lr.max())
    out[ms] = w/w.sum()
    return out


def _touched_law(t, w0, w1):
    """ The law of `k' - t = Binom(t, w0)`, as a length-`t+1` vector, built
    from the same self-normalising ratio recursion as `cross_pair_law`.  At
    `t = 1` it returns exactly `(2 w1, w0)/(2 w1 + w0) = (lam_inf, 1-lam_inf)`,
    which is what makes `assert_resonance` an exact test. """
    j = np.arange(t + 1)
    lr = np.zeros(t + 1)
    ratio = log(w0) - log(2.0*w1)
    for i in range(1, t + 1):
        lr[i] = lr[i - 1] + log((t - i + 1.0)/i) + ratio
    w = np.exp(lr - lr.max())
    return w/w.sum()


# ------------------------------------------------------- the support-size chain
def weight_layer_matrix(n, q):
    """ `W[k, k']`, row-stochastic, `k = 0..n` the Pauli support size.

    Derivation: given a support of size `k` and a uniform matching with `m`
    cross pairs, the touched pairs are the `(k-m)/2` internal ones plus the `m`
    cross ones, `t = (k+m)/2` of them; each touched pair independently leaves
    2 non-identity sites with probability `w0` and 1 with probability `2 w1`,
    and every untouched pair contributes 0.  Hence `k' = t + Binom(t, w0)`.

    `k = 0` is absorbing and `W[k, 0] = 0` for `k >= 1`: `t >= 1` whenever
    `k >= 1`, so the identity Pauli is unreachable.  That is `A7`'s two closed
    classes in this coordinate.
    """
    w0, w1 = edge_rule(q)
    W = np.zeros((n + 1, n + 1))
    W[0, 0] = 1.0
    cache = {}
    for k in range(1, n + 1):
        pm = cross_pair_law(n, k)
        for m in np.nonzero(pm)[0]:
            t = (k + int(m))//2
            b = cache.get(t)
            if b is None:
                b = cache[t] = _touched_law(t, w0, w1)
            W[k, t:2*t + 1] += pm[m]*b
    return W


def weight_reference(n, q):
    """ `(Pi, log10_Pi)`: the stationary CLASS MASS `C(n,k)(q^2-1)^k/(q^{2n}-1)`
    on `k = 1..n`, zero at `k = 0`.

    Exact big-integer numerator and denominator, one correctly-rounded
    division, then a separate exact `log10` -- because `Pi[1] = n(q^2-1)/
    (q^{2n}-1)` is `10^-616` at `n = 1024, q = 2` and underflows float64 from
    about `n = 512`.  The float vector is returned for the small-`n` gates; the
    log vector is what every large-`n` readout uses.  Returning both, with the
    float one KNOWN to underflow, is deliberate: the alternative is a silent
    zero (`PATTERN.md` section 0.6 item 2, second question).
    """
    Z = q**(2*n) - 1
    num = [0] + [comb(n, k)*(q*q - 1)**k for k in range(1, n + 1)]
    Pi = np.array([x/Z for x in num], dtype=float)
    lZ = _big_log10(Z)
    lg = np.array([-np.inf if x == 0 else _big_log10(x) - lZ for x in num])
    return Pi, lg


# --------------------------------------------------------- the marked-site chain
def marked_states(n):
    """ `[(k, s)]` in a fixed order, `s = 1{site 0 in the support}`. """
    out = [(0, 0)]
    for k in range(1, n + 1):
        if k <= n - 1:
            out.append((k, 0))
        out.append((k, 1))
    return out


def marked_layer_matrix(n, q):
    """ `M[(k,s), (k',s')]`, row-stochastic, `s = 1{site 0 in the support}`.

    Site 0's partner `j` is uniform over the other `n-1` sites, so it is in the
    support with probability `(k-s)/(n-1)`; the remaining `n-2` sites carry an
    independent uniform matching and contribute `weight_layer_matrix(n-2, q)`
    applied to their own support size `k - s - s_j`.  The pair `{0, j}` then
    contributes as `edge_rule` says, and its outcome is what sets `s'`.
    """
    w0, w1 = edge_rule(q)
    G = weight_layer_matrix(n - 2, q)
    st = marked_states(n)
    idx = {t: i for i, t in enumerate(st)}
    i0 = np.array([idx.get((k, 0), -1) for k in range(n + 1)])
    i1 = np.array([idx.get((k, 1), -1) for k in range(n + 1)])
    M = np.zeros((len(st), len(st)))
    M[idx[(0, 0)], idx[(0, 0)]] = 1.0
    for (k, s) in st:
        if k == 0:
            continue
        row = idx[(k, s)]
        p1 = (k - s)/(n - 1.0)
        for sj, pj in ((1, p1), (0, 1.0 - p1)):
            kr = k - s - sj
            if pj == 0.0 or kr < 0 or kr > n - 2:
                continue
            rest = pj*G[kr][:n - 1]          # over c = 0 .. n-2
            if s == 0 and sj == 0:           # both endpoints identity: fixed
                np.add.at(M[row], i0[0:n - 1], rest)
            else:
                np.add.at(M[row], i1[2:n + 1], rest*w0)
                np.add.at(M[row], i1[1:n], rest*w1)
                np.add.at(M[row], i0[1:n], rest*w1)
    return M


def marked_reference(n, q):
    """ `(Pi, log10_Pi)` for the `(k, s)` chain, in MASS coordinates:
    `C(n-1, k-s) (q^2-1)^k / (q^{2n}-1)`.  At `(1, 1)` this is the PER-LABEL
    measure of a single weight-1 label, `(q^2-1)/(q^{2n}-1)` -- exactly the
    class mass at `k = 1` divided by its multiplicity `n`. """
    Z = q**(2*n) - 1
    st = marked_states(n)
    num = [0 if k == 0 else comb(n - 1, k - s)*(q*q - 1)**k for (k, s) in st]
    Pi = np.array([x/Z for x in num], dtype=float)
    lg = np.full(len(st), -np.inf)
    lZ = _big_log10(Z)
    for i, x in enumerate(num):
        if x:
            lg[i] = _big_log10(x) - lZ
    return Pi, lg


def _big_log10(x):
    """ `log10` of a Python int of arbitrary size.

    THE BINARY BRANCH IS A REACH FIX, NOT A STYLE POINT, and it is a FALLBACK
    on purpose.  The decimal path needs `str(x)`, and CPython refuses that
    past 4300 digits (`sys.set_int_max_str_digits`, PEP 674).  The reference
    normaliser here is `q^{2n} - 1`, which crosses 4300 digits at
    `q = 5, n = 3072` -- inside the reach this family declares for the marked
    chain, so before this branch existed `q = 5` raised at `n = 4096` while
    `q = 2` and `q = 3` did not.  It is entered ONLY where the decimal path
    raises, so every value any earlier stage recorded is reproduced bitwise
    rather than merely to tolerance.

    `x.bit_length() - 1 = floor(log2 x)`, so `x >> b` is in `[1, 2)` and the
    division is exact-in-range; the two branches agree to `1.5e-15` relative
    where both run (`addstrong_deep.gate_biglog10`).
    """
    try:
        d = len(str(x))
    except ValueError:                      # > sys.get_int_max_str_digits()
        b = x.bit_length() - 1
        return b*log10(2.0) + log10(x/(1 << b))
    return (d - 1) + log10(x/10**(d - 1))


# ----------------------------------------------------------------- the gates
def assert_resonance(n, q, tol=1e-13):
    """ `W[1,1] = lam_inf`, `W[1,2] = 1 - lam_inf`, `W[1,k] = 0` otherwise, and
    `W[2,1] = lam_inf/(n-1)` -- as VALUES OF THE OBJECT, not as properties of
    the numbers (`PATTERN.md`; and the fixed-point lesson in `_agents/TASKS.md`
    of 2026-08-30).  Called by every readout below. """
    W = weight_layer_matrix(n, q)
    L = lam_inf(q)
    bad = []
    if abs(W[1, 1] - L) > tol:
        bad.append(f'W[1,1]={W[1,1]!r} != lam_inf={L!r}')
    if abs(W[1, 2] - (1 - L)) > tol:
        bad.append(f'W[1,2]={W[1,2]!r} != 1-lam_inf')
    if n >= 4 and np.abs(W[1, 3:]).max() > tol:
        bad.append(f'W[1,k>2] = {np.abs(W[1, 3:]).max():.2e} != 0')
    if abs(W[2, 1] - L/(n - 1)) > tol:
        bad.append(f'W[2,1]={W[2,1]!r} != lam_inf/(n-1)={L/(n-1)!r}')
    if bad:
        raise AssertionError('mixed weight chain: ' + '; '.join(bad))
    return W


def assert_detailed_balance(W, Pi, tol=1e-12, what='mixed weight chain'):
    """ `Pi[k] W[k,k'] = Pi[k'] W[k',k]` -- the guard that survives a
    renormalised wrong reference (`PATTERN.md` section 0.6 item 3).  Taken on
    the `k >= 1` class only; `k = 0` is the other closed class (`A7`). """
    F = Pi[:, None]*W
    r = float(np.abs(F - F.T).max()/max(np.abs(F).max(), 1e-300))
    if r > tol:
        raise AssertionError(f'{what}: detailed balance residual {r:.3e}')
    return r


def gate_weight_chain(n, q):
    """ `W` against the FULL `2^n` mixed kernel, lumped by support size.

    Returns `(max |W - W_full|, max within-class spread)`.  The second number
    is the strong-lumpability check: it is the largest disagreement between two
    labels of the SAME support size about where the layer sends them, and a
    non-zero value would mean the support-size chain is not a factor at all.
    """
    from families.perfect_matching import ensemble as E, dense as D
    K = D.layer_matrix(n, q, 'mixed', E.layers(n))
    k = n - np.bitwise_count(np.arange(1 << n, dtype=np.int64)).astype(int)
    cls = np.stack([(k == kk).astype(float) for kk in range(n + 1)])
    rs = K @ cls.T
    spread = max(float(np.abs(rs[k == kk] - rs[k == kk][0]).max())
                 for kk in range(n + 1))
    Wfull = np.stack([rs[k == kk][0] for kk in range(n + 1)])
    return float(np.abs(weight_layer_matrix(n, q) - Wfull).max()), spread


def gate_marked(n, q, depths=(1, 2, 3, 4, 6)):
    """ `M^T[(1,1),(1,1)]` against the full `2^n` kernel's diagonal at the
    weight-1 label supported on site 0, and `Pi^m` against
    `shared.kernels.stationary`.  A KNOWN VALUE OF THE OBJECT, which is the
    only class of check a fixed point of an iteration cannot satisfy. """
    from families.perfect_matching import ensemble as E, dense as D
    b = (1 << n) - 1 - (1 << (n - 1))        # site 0 non-identity, rest identity
    Ks = D.kernel_at_depths(n, q, 'mixed', E.layers(n), depths)
    M = marked_layer_matrix(n, q)
    Pi, _ = marked_reference(n, q)
    i11 = marked_states(n).index((1, 1))
    v = np.zeros(len(Pi))
    v[i11] = 1.0
    out, t = {}, 0
    for T in sorted(depths):
        while t < T:
            v = v @ M
            t += 1
        out[T] = (float(v[i11]), float(Ks[T][b, b]))
    pi_ref = K_.stationary(n, q, 'mixed')
    dpi = abs(float(Pi[i11]) - float(pi_ref[b]))
    return out, dpi


# --------------------------------------------------------------- the readout
def diagonal_curve(W, Pi, lgPi, i0, smax, rescale=1e-100):
    """ `log10 eps(s)`, `s = 1..smax`, for `eps(s) = K^s(i0,i0)/Pi[i0] - 1`.

    THE RATIO GAUGE, `u_{t+1} = W u_t` with `u_0 = (delta_{i0} - Pi[i0] 1)`,
    read at `i0` and divided by `Pi[i0]` in logs.  Three things about it, each
    of which has already produced a wrong curve here:

    * **`u_0` is `delta_{i0} - Pi[i0] * ONES`, not `delta_{i0} - Pi`.**  The
      second is the stationary MEASURE and the first is the constant FUNCTION
      times a scalar; `u` lives in the function direction, so it is the second
      one that is wrong.  Substituting it produces a smooth curve with a clean
      exponential rate and a clean amplitude, decaying at `0.5065` where the
      operator's largest non-trivial eigenvalue is `0.4795` -- a rate the
      spectrum forbids, and the only reason it was caught.  Gated by
      `assert_diagonal_curve`, which compares against a direct
      non-negative-arithmetic power at an `n` where that route still works.
    * **`lgPi[i0]` is an EXACT `log10`, not `log10(Pi[i0])`.**  `Pi[i0]` is
      `10^-613` at `n = 1024, q = 2` and is exactly `0.0` in float64.
    * **`u` is rescaled by `1e100` whenever it gets small**, with the
      compensating decade count carried in the log.  Without it the curve
      underflows near `s = 790` at `q = 2` and the readout returns a spurious
      crossing rather than a refusal -- measured, at `n = 768` and `n = 1024`,
      where the depth-to-reach came back as `807` and `806` against a true
      `1165` and `1552`.

    Returns `(log10_eps, floored_from)`, the second being the first `s` at
    which `u[i0]` stopped moving (`None` if it never did).  A curve is only
    usable BELOW that index: past it the propagation has lost the deviation
    into round-off and returns a flat, plausible, wrong constant.
    """
    Pi = np.asarray(Pi, float)
    one = np.zeros(len(Pi))
    one[Pi > 0] = 1.0
    u = np.zeros(len(Pi))
    u[i0] = 1.0
    u = u - Pi[i0]*one
    out = np.empty(smax)
    shift, floored, last = 0.0, None, None
    for s in range(1, smax + 1):
        u = W @ u
        m = float(np.abs(u).max())
        if m < rescale and m > 0.0:
            u = u/rescale
            shift += log10(rescale)
        v = abs(float(u[i0]))
        out[s - 1] = (np.log10(v) + shift - lgPi[i0]) if v > 0 else -np.inf
        if last is not None and out[s - 1] == last and floored is None:
            floored = s
        last = out[s - 1]
    return out, floored


def assert_diagonal_curve(n, q, smax=40, tol=1e-9):
    """ `diagonal_curve` against a DIRECT non-negative-arithmetic power of the
    same chain, at an `n` small enough that `K^s(1,1)/Pi[1] - 1` can be formed
    without cancellation.  A known value of the object, not a property of the
    numbers: the direct route shares no gauge, no rescaling and no log with the
    curve, and it is the check that caught the `delta - Pi` initial vector. """
    W = assert_resonance(n, q)
    Pi, lg = weight_reference(n, q)
    curve, _ = diagonal_curve(W, Pi, lg, 1, smax)
    P = np.zeros(n + 1)
    P[1] = 1.0
    bad = 0.0
    for s in range(1, smax + 1):
        P = P @ W
        d = P[1]/Pi[1] - 1.0
        if d > 1e-3:                       # above the direct route's own floor
            # (the direct route forms K^s(1,1) - Pi[1] explicitly, so its own
            #  relative accuracy on eps is ~1e-16/eps; below 1e-3 the two
            #  disagree because THE DIRECT ROUTE is wrong, not the curve)
            bad = max(bad, abs(curve[s - 1] - log10(d)))
    if bad > tol:
        raise AssertionError(f'diagonal_curve vs direct power at n={n}, q={q}: '
                             f'max log10 discrepancy {bad:.2e}')
    return bad


# --------------------------------------------------------------- the stage
#: The sizes `theory_revised.tex` `sec:rv-relstrong`'s figure is drawn on.
#: `4, 6, 10` added 2026-08-31, same reason as `ADDSTRONG_SIZES`: `n <= 12` is
#: where the dense `2^n` route can check the claim, and those points cost
#: milliseconds.
#: `80` added 2026-08-31 (night): it is the TOP OF THE VERIFIED RANGE -- the
#: largest `n` at which both the label step and the cross-sector step hold
#: (`crosssector.identified_range`) -- and it was not on the grid, so the
#: figure's largest solid marker was `64` for a grid reason and not a
#: verification one. Uneven spacing is the right trade: a tidy grid that omits
#: the sizes we can vouch for is the worse failure.
#: `20, 28, 40` added with them, for the reason `ADDSTRONG_SIZES` gives.
RELSTRONG_SIZES = (4, 6, 8, 10, 12, 14, 16, 20, 24, 28, 32, 40, 48, 64, 80,
                   96, 128, 192, 256,
                   384, 512, 768, 1024)

#: Targets.  `eps = 1` is not a deliverable -- it is the GATE coordinate:
#: `sec:f-relstrong` quotes measured crossings there at four sizes, so it is
#: the one place a recorded number can be checked against a written one.
RELSTRONG_EPSS = (1.0, 1e-2, 1e-4)

#: `sec:f-relstrong`'s measured `eps = 1` crossings.  Copied from the document
#: on purpose: this is the ONLY external statement of these numbers, and a
#: gate whose reference is recomputed by the code under test is not a gate.
RELSTRONG_QUOTED = {128: 191.212, 256: 384.143, 512: 770.719, 1024: 1544.601}


def relstrong_smax(n):
    """ Depths to propagate.  `1.7n + 140` -- the crossing at `eps = 1e-4` is
    about `1.513n + 5` layers (`eq:relstrongdepth`), and the margin is there so
    the round-off floor is *observed* rather than assumed absent: a curve that
    stops before it floors cannot report `floored_from`, and then the refusal
    below has nothing to refuse on.  Measured cost at `n = 1024`: `1.7 s` for
    the weight chain and `4.1 s` for the marked chain, both `O(n)` states with
    `O(n^2)` matvecs, so the sweep is seconds and not minutes. """
    return int(1.7*n) + 140


def crossing_log10(y, eps):
    """ First `s` at which the `log10` curve `y` (indexed `s = 1..len(y)`)
    falls to `log10(eps)`, linear in `log eps`.  `None` if it never does.

    Separate from `phase1.crossing_depth` on purpose, and not a duplicate of
    it: that one takes the curve in LINEAR eps and logs it, this one takes the
    curve already in `log10` because `diagonal_curve` cannot return linear eps
    -- at `n = 1024` the deviation passes `10^-600` and there is no float to
    put it in.  Sharing the code would mean exponentiating a number that does
    not fit.
    """
    t = log10(eps)
    for i in range(len(y) - 1):
        if y[i] >= t >= y[i + 1]:
            return (i + 1) + (y[i] - t)/(y[i] - y[i + 1])
    return None


def relstrong_curves(n, q=2, smax=None):
    """ `{coordinate: (log10_eps, floored_from)}` for the weight-1 diagonal, in
    BOTH coordinates, with the reversibility guard run on each.

      `class` -- `weight_layer_matrix` at `k = 1` against the CLASS mass
                 `Pi[1] = n(q^2-1)/(q^{2n}-1)`.
      `label` -- `marked_layer_matrix` at `(k, s) = (1, 1)` against the
                 PER-LABEL mass `(q^2-1)/(q^{2n}-1)`.

    **`W`, not `W.T`.**  `u` propagates in the FUNCTION direction, which is a
    column action, so the array passed is the row kernel itself.  This is not
    a style point: passing the transpose returns `225.0` layers at `n = 128`
    where the truth is `191.212` -- a 33-layer error that is smooth, plausible,
    monotone in `n`, and **below its own round-off floor**, so the floor guard
    does not catch it.  `stage_relative_strong` measures that corruption as a
    control rather than describing it.
    """
    smax = relstrong_smax(n) if smax is None else smax
    W = assert_resonance(n, q)
    Pi, lg = weight_reference(n, q)
    assert_detailed_balance(W[1:, 1:], Pi[1:], what='mixed weight chain')
    M = marked_layer_matrix(n, q)
    Pm, lm = marked_reference(n, q)
    assert_detailed_balance(M[1:, 1:], Pm[1:], what='mixed marked chain')
    i11 = marked_states(n).index((1, 1))
    return {'class': diagonal_curve(W, Pi, lg, 1, smax),
            'label': diagonal_curve(M, Pm, lm, i11, smax)}


#: The unit fields every row here carries.  `unit` is the unit of `value`;
#: `eps_unit` is the unit the TARGET is in.  Two fields, not one, because on a
#: depth-to-reach row the value is layers and the threshold is the notion, and
#: the value's unit is the half nobody was confused about.  `ladder.py` is
#: where that confusion actually cost a number.
LAYERS = 'layers (depth)'
ADDITIVE_UNIT = 'diamond = 2*max_b TVD = additive_strong (prop:add)'
RELATIVE_UNIT = 'max over pairs |K/K_Haar - 1| (relative_strong)'


#: F51.  THE CONDITIONALITY HAS TO REACH `status`, because `status` is the
#: field the board and every downstream reader use, and `note` is not read.
#: What every row of this file computes is the curve of ONE label -- the
#: weight-one mixed Pauli.  That curve IS the notion only where the
#: dominant-label claim holds, and is a lower bound on it outside.
#:
#: The range widened on 2026-08-31 (evening) and this is where it is stated:
#: `stab_chain.py`'s `(j,i)` chain searches ALL `h = 0..n` exactly and finds
#: `h = 1` attaining both strong maxima at every `T <= 4n` for `n = 8..64`
#: (`q = 2`), and -- restricted to `h <= 6`, which is labelled a RESTRICTED max
#: on every row it produces -- at every `T <= 3.2n` out to `n = 1024`.  Before
#: that the range was `n <= 14`, `T <= 12`.
#: F55.  **AND THE LABEL STEP IS NOT THE WHOLE IDENTIFICATION.**  A strong
#: notion is the max over BOTH sectors (`theory/convergence_notions.tex`), so a
#: mixed-sector curve is the notion only where the mixed sector has been shown
#: to be the worse one.  That second step has its own range and it is SHORTER
#: in `n` than the label step's: the same-sign side stops at `n = 80` on
#: memory (`lumped.matching_dp`, 1.89 GB there and growing like `n^4.7`) while
#: the mixed all-`h` sweep reaches `n = 100`.  Both ranges are read out of the
#: records by `crosssector.identified_range`, which is why the numbers that
#: used to sit here as literals are gone -- the `n_max = 64` written here was
#: already stale by 16 when it was replaced.
IDENTIFICATION = ('the curve of the weight-one mixed Pauli (h = 1), in the '
                  'MIXED sector; equals the strong notion where the '
                  'dominant-label claim AND the cross-sector step both hold, '
                  'and is a LOWER BOUND on it outside either')

_RANGE_CACHE = {}


def _range(notion):
    """ `crosssector.identified_range`, cached per notion for the row loop. """
    got = _RANGE_CACHE.get(notion)
    if got is None:
        got = _RANGE_CACHE[notion] = XS.identified_range(notion)
    return got


def identification_range(notion='additive_strong'):
    """ The recorded ranges, READ rather than restated.

    `restricted_h_le_6` stays a literal because it is a property of
    `stab_chain.MARGIN_SIZES` / `HMAX` rather than of a recorded max, and it
    is labelled a RESTRICTED max on every row it produces -- a restricted max
    is not an argmax and is deliberately not folded into the range above.
    """
    r = _range(notion)
    return dict(
        notion=notion,
        identified_to=dict(q=2, n_max=r['n_max'], T_max_by_n=r['T_max_by_n'],
                           route='crosssector.identified_range: the label '
                                 'step AND the cross-sector step, intersected'),
        label_step=dict(q=2, n_max=max(r['label']['T_max_by_n'], default=None),
                        T_max_by_n=r['label']['T_max_by_n'],
                        route=r['label']['route']),
        cross_sector_step=dict(
            q=2, sizes=r['cross_sector']['sizes'],
            T_max_by_n=r['cross_sector']['T_max_by_n'],
            mixed_only_sizes=r['cross_sector']['mixed_only_sizes'],
            route=r['cross_sector']['route']),
        restricted_h_le_6=dict(q=2, n_max=1024, T_max='3.2n',
                               route='stab_chain.py margin/margin1024'),
        dense_2n_gate=dict(q=(2, 3), n=(8, 10, 12), also=dict(q=2, n=14),
                           T_max=12, route='stab_chain.py gate/gate14'),
        legacy_all_label_sweep=dict(q=2, n_max=14, T_max=12,
                                    route='all_notions.json'),
        exception='n=2: the argmax has Pauli support 2 and the sectors tie')


def _identified(status, n, T=None, notion='additive_strong'):
    """ Qualify a `[V]` with WHERE THE IDENTIFICATION HOLDS at this `n, T`.

    Applied in `record()` to every status that starts `[V]`, and to no other:
    an `[X]` control and an `[R]` refusal are already saying something stronger
    and must not be relabelled.  The qualifier goes in `status` and not in
    `note` because `status` is the field the status board and every downstream
    reader use, and `note` is the field nothing reads (F51).

    **FOUR OUTCOMES, NOT THREE**, because the identification is two
    independent steps and they run out at different places:

      `[V]`                                 both steps hold at this `(n, T)`
      `[V | label claim: cross-sector step
        checked to T=...]`                  the sectors were compared here but
                                            not this deep
      `[V | label claim: cross-sector step
        UNCHECKED at n=...]`                no same-sign value exists at this
                                            `n` to take the max against
      `[V | label claim: h<=6 ...]`         past the all-`h` sweep too, where
                                            the only evidence is a RESTRICTED
                                            max

    Every bound is read from `crosssector.identified_range`.
    """
    if not str(status).startswith('[V]') or n is None:
        return status
    tail, r = str(status)[3:], _range(notion)
    per, lab = r['T_max_by_n'], r['label']['T_max_by_n']
    if n in per:
        if T is None or T <= per[n]:
            return '[V]' + tail
        return (f'[V | label claim: cross-sector step checked to T={per[n]} '
                f'at n={n}, this row is at T={T:g}]' + tail)
    if n in lab:
        return (f'[V | label claim: cross-sector step UNCHECKED at n={n} -- '
                f'no same-sign value to take the max against]' + tail)
    if n <= 1024:
        return ('[V | label claim: h<=6 restricted max, and cross-sector step '
                'UNCHECKED]' + tail)
    return '[V | label claim]' + tail


def record(rows, **kw):
    row = dict(family='perfect_matching', notion='relative_strong',
               sector='mixed', q=2, n=None, T=None, value=None, route=None,
               unit=LAYERS, eps_unit=RELATIVE_UNIT,
               status=None, tolerance=None, cost_seconds=None,
               identification=IDENTIFICATION, identification_range=None,
               cross_sector=None,
               generated_by=GENERATED_BY, code_version=CODE_VERSION)
    row.update(kw)
    if row['status'] is None:
        row['status'] = '[V]'
    # WHICH NOTION'S RANGE APPLIES TO THIS ROW.  The two strong notions have
    # different cross-sector ranges (`T <= 32` additive against `T <= 40`
    # relative, because the two sectors' recorded depth grids differ), so a
    # single range would be right for one of them by accident.
    notion = ('additive_strong' if 'additive' in str(row.get('notion'))
              or 'measurable' in str(row.get('notion')) else 'relative_strong')
    # A DEPTH-TO-REACH ROW CARRIES ITS DEPTH IN `value`, NOT IN `T`, and the
    # question the qualifier asks -- is this depth inside the window the
    # sectors were compared over? -- is about that depth. Reading only `T`
    # would let every depth row past the window pass as `[V]` because its `T`
    # is None.
    T = row.get('T')
    if T is None and row.get('unit') == LAYERS and isinstance(
            row.get('value'), (int, float)):
        T = float(row['value'])
    if row['identification_range'] is None:
        row['identification_range'] = identification_range(notion)
    row['status'] = _identified(row['status'], row.get('n'), T, notion)
    if row['cross_sector'] is None and row.get('n') is not None:
        xs = _range(notion)['cross_sector']
        row['cross_sector'] = (
            f'both sectors, T<={xs["T_max_by_n"][row["n"]]}'
            if row['n'] in xs['T_max_by_n']
            else 'mixed only -- cross-sector UNCHECKED at this n')
    rows.append(row)


def write(rows, stage):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    blob = json.loads(OUT.read_text()) if OUT.exists() else {}
    blob[stage] = rows
    OUT.write_text(json.dumps(blob, indent=1, sort_keys=True,
                              default=float) + '\n')
    print(f'wrote {len(rows)} rows to {OUT} under stage {stage!r}')


def stage_relative_strong(ns=RELSTRONG_SIZES, q=2, epss=RELSTRONG_EPSS):
    """ **Depth-to-reach `eps` for `relative_strong`** -- the data behind
    `theory_revised.tex` `sec:rv-relstrong`'s figure, in both coordinates.

    THREE THINGS THIS STAGE DOES THAT A SWEEP WOULD NOT.

    1. **It refuses.**  `diagonal_curve` returns `floored_from`, the first `s`
       at which `u[i0]` stopped moving; past it the propagation has lost the
       deviation into round-off and returns a flat, plausible, WRONG constant.
       A crossing at or past that index is recorded as `null` with
       `floored_from` beside it, never as a number.  A refusal is a datum.

    2. **It gates against a written number, not a recomputed one.**
       `RELSTRONG_QUOTED` is `sec:f-relstrong`'s four measured `eps = 1`
       crossings, copied from the document.  If the route moves, this fires.

    3. **It measures the corruption it is guarding against.**  The transposed
       applier is run at one size and its answer recorded as a control, so the
       gate is demonstrated capable of failing rather than asserted to be
       (`CONVENTIONS.md`, "a gate never shown to fail").  The transpose is
       invisible to the diagonal at the level of the KERNEL (`PATTERN.md`
       section 0.6 item 1) but not to this readout, because the readout also
       divides by a stationary measure and propagates a non-symmetric gauge.

    THE TWO COORDINATES.  `class` and `label` differ by the multiplicity
    `m(1) = n`, and `sec:f-relstrong` claims the amplitude `1/pi~(1)` reads
    correctly on either.  Measured here: they agree to `<= 3.2e-9` layers at
    every target for `n >= 24`, and differ by `2.9e-1 / 3.6e-2 / 5.1e-3 /
    9.0e-4 / 1.7e-4 / 5.4e-6` layers at `eps = 1` for
    `n = 4 / 6 / 8 / 10 / 12 / 16`.  That is the transient, not the amplitude
    -- the curves themselves differ by up to `2.1` decades at small `s` -- and
    the gap shrinks exponentially in `n` because the crossing depth grows
    linearly while the transient decays geometrically.  **So the "both
    coordinates agree" claim holds on `n >= 24`, is FALSE at `n = 8` at the
    tolerance one would naively use, and is out by 0.29 LAYERS at `n = 4`; the
    range is part of the claim.**  `n = 4, 6, 10` were added on 2026-08-31 and
    did not weaken the claim -- they measured where it starts.
    """
    E.assert_series_covers_label_claim(ns, 'mixed_chain.stage_relative_strong (relative_strong depth series)')
    # 8 s, MEASURED (6.1 s on the 15 sizes, 2026-08-31), not guessed.  The
    # first estimate here was 40 s and `cap.check` reported it as a COST MODEL
    # MISS -- which is the module doing its job, so the number was corrected
    # rather than the tolerance widened.  Both chains are `O(n)` states with
    # `O(n^2)` matvecs over `O(n)` depths, so the sweep is `O(n^3)` and n=1024
    # alone is 5.8 s of the 6.1.
    tok = cap.predict(f'relative_strong depth-to-reach, {len(ns)} sizes, '
                      f'two coordinates', 8.0, ns=ns[-1])
    rows, gap_by_n = [], {}
    print(f'{"n":>5} {"smax":>5} {"floor":>6} ' +
          ' '.join(f'{f"eps={e:g}":>15}' for e in epss) + f' {"|label-class|":>13}')
    for n in ns:
        t0 = time.time()
        cur = relstrong_curves(n, q)
        cost = round(time.time() - t0, 3)
        vals = {}
        for coord, (y, floored) in cur.items():
            for eps in epss:
                t = crossing_log10(y, eps)
                # THE REFUSAL.  At or past `floored_from` the curve is a flat
                # constant and the crossing it reports is an artifact of
                # round-off, not a depth.  `None`, with the floor recorded, so
                # a later reader can see WHY there is no number here.
                refused = t is None or (floored is not None and t >= floored)
                vals[(coord, eps)] = None if refused else t
                record(rows, n=n, notion='relative_strong', value=vals[(coord, eps)],
                       eps=eps, coordinate=coord,
                       route=('mixed_weight_chain/diagonal_curve' if coord == 'class'
                              else 'mixed_marked_chain/diagonal_curve'),
                       readout='depth_to_reach_exact',
                       floored_from=floored, smax=relstrong_smax(n),
                       label='weight-1 mixed diagonal (b,b), |b| non-identity = 1',
                       status='[V]' if not refused else '[R] refused: at or '
                              'past the round-off floor',
                       tolerance=eps, cost_seconds=cost)
        g = max(abs(vals[('label', e)] - vals[('class', e)])
                for e in epss
                if vals[('label', e)] is not None and vals[('class', e)] is not None)
        gap_by_n[n] = g
        fl = cur['class'][1]
        print(f'{n:5d} {relstrong_smax(n):5d} {str(fl):>6} ' +
              ' '.join(('%15s' % 'refused') if vals[('class', e)] is None
                       else f'{vals[("class", e)]:15.6f}' for e in epss)
              + f' {g:13.2e}')

    # ---- gate 1: the four written numbers ---------------------------------
    got = {n: [r for r in rows if r['n'] == n and r['eps'] == 1.0
               and r['coordinate'] == 'class'][0]['value']
           for n in RELSTRONG_QUOTED if n in ns}
    if not got:
        raise AssertionError('none of the four gated sizes is in the sweep; '
                             'the gate cannot fire and must not be reported '
                             'as passed')
    print(f'\ngate 1 -- sec:f-relstrong eps=1 crossings, class coordinate')
    worst = 0.0
    for n, ref in sorted(RELSTRONG_QUOTED.items()):
        if n not in got:
            continue
        d = abs(got[n] - ref)
        worst = max(worst, d)
        print(f'   n={n:5d}  ours {got[n]:12.6f}  document {ref:10.3f}  '
              f'diff {d:.2e}')
    if worst > 5e-4:
        raise AssertionError(
            f'the eps=1 crossings miss sec:f-relstrong by {worst:.3e} layers, '
            f'against a 5e-4 rounding half-width. THE FIRST THING TO CHECK IS '
            f'THE APPLIER DIRECTION: `diagonal_curve` takes W, not W.T, and '
            f'the transpose gives 225.0 at n=128 where the truth is 191.212.')

    # ---- gate 2: the two coordinates, with the range stated ---------------
    big = {n: g for n, g in gap_by_n.items() if n >= 24}
    print(f'gate 2 -- class vs label coordinate: worst gap '
          f'{max(big.values()):.2e} layers over n>=24, '
          f'{max(gap_by_n.values()):.2e} over all n')
    if max(big.values()) > 1e-8:
        raise AssertionError(
            f'the class-mass and per-label readouts disagree by '
            f'{max(big.values()):.2e} layers at some n>=24. They differ by the '
            f'multiplicity m(1)=n, which sec:f-relstrong says cancels against '
            f'the marked walk\'s 1/n return probability -- so a disagreement '
            f'here is that cancellation failing, not a tolerance.')

    # ---- gate 3: show the guard can fail ---------------------------------
    nc = 128 if 128 in ns else ns[len(ns)//2]
    W = weight_layer_matrix(nc, q)
    Pi, lg = weight_reference(nc, q)
    yb, fb = diagonal_curve(W.T, Pi, lg, 1, relstrong_smax(nc))
    bad = crossing_log10(yb, 1.0)
    print(f'gate 3 -- control, TRANSPOSED applier at n={nc}: '
          f'{bad} layers at eps=1 (floor {fb}), against {got.get(nc)}')
    if bad is None or abs(bad - got[nc]) < 1.0:
        raise AssertionError(
            f'the transposed applier at n={nc} returned {bad}, within 1 layer '
            f'of the correct {got[nc]}. The control did not separate, so this '
            f'stage has NOT demonstrated that its direction is checked.')
    record(rows, n=nc, notion='relative_strong', value=bad, eps=1.0,
           coordinate='class', route='mixed_weight_chain/diagonal_curve',
           readout='depth_to_reach_exact', floored_from=fb,
           smax=relstrong_smax(nc), corruption='TRANSPOSED applier (W.T)',
           status='[X] deliberate corruption, recorded as a control -- '
                  'NOT a result', tolerance=1.0,
           note='below its own round-off floor, so the floor guard does not '
                'catch this one; only the written-number gate does')
    cap.check(tok)
    write(rows, 'relative_strong')



# ==================================================== the ADDITIVE STRONG stage
#
# WHAT THIS ROUTE IS, AND WHY IT IS NOT THE DENSE ONE.  `all_notions.py`
# computes `additive_strong` over all `2^n` labels and caps at `n = 12`
# measured / `n = 14` by route.  That cap belongs to the DENSE route, not to
# the notion: on this family the readout collapses onto the marked chain
# already built above, and then it reaches `n = 4096` in seconds.  Three steps,
# each of which is a claim with its own evidence:
#
#   1. `additive_strong = 2 max_b TVD(K^T(b,.), pi_b)` over BOTH sectors
#      (`shared.notions.additive_error`, `strong=True`).  The max is attained
#      in the MIXED sector, on the weight-one Pauli `b` -- measured, not
#      assumed: `assert_additive_label_claim` reads the argmax, its tie count
#      and the winning sector out of `reference/all_notions.json` and raises if
#      any of the three moves.  VERIFIED RANGE `q = 2`, `n = 4, 6, 8, 14`,
#      `T = 1..12`; `n = 2` is a DOCUMENTED EXCEPTION (the argmax there has
#      Pauli support 2 and the two sectors tie), and outside that range this
#      route reports a LOWER BOUND on `additive_strong`, not the quantity.
#      `PATTERN.md` section C 2.1 is explicit that the additive label claim is a
#      different claim from the relative one and does not inherit its range --
#      so this is checked against the additive argmax rows, NOT against
#      `extremal_row.py`, which measures the relative-strong argmax.
#
#   2. That row is invariant under the `S_{n-1}` fixing `b`'s support site, and
#      the `(k, s)` classes ARE those orbits.  So the per-label `l1` distance
#      equals the CLASS-MASS `l1` distance on `marked_layer_matrix` /
#      `marked_reference` -- the same lumpability that makes the diagonal
#      readout above exact, applied to a whole row instead of one entry.
#      (`PATTERN.md` 0.6 item 3: this is a MASS-coordinate statement, and
#      `marked_reference` is in mass coordinates.  In density coordinates the
#      same sum is wrong by `m(k,s) = C(n-1, k-s)`.)
#
#   3. `measurable_strong = additive_strong` at `k = 2` by `prop:meas`.
#      Recorded as its OWN rows rather than implied, and gated: the difference
#      in `reference/all_notions.json` is exactly `0.0` bitwise at every
#      `n in {2,4,6,8,14}` and every `T <= 12`.
#
# THE READOUT IS THE POSITIVE PART, `2 sum_a (P - Pi)^+`, per `PATTERN.md`
# section C Phase 1 -- not `0.5 sum |P - Pi|`.  The two differ by exactly the
# normalisation drift, `2 sum (P-Pi)^+ - sum|P-Pi| = sum P - 1`, which is
# `-3.6e-14` at `n = 4096, T = 110`; that is a measured identity here, and it
# is why `sum P - 1` is one of the three terms in the floor below.

#: The sizes the `sec:rv-addstrong` figure is drawn on.
#:
#: `4, 6, 10, 12` were added on 2026-08-31 at the user's request.  They are the
#: sizes at which `ADDSTRONG_GATE_SIZES` verifies the label claim, so they are
#: the only points on the panel where the recorded value IS `additive_strong`
#: rather than a lower bound on it -- the load-bearing points, not the small-n
#: decoration.  Cost: `0.02 s` for all four together.
#: `80` added 2026-08-31 (night), for the reason `RELSTRONG_SIZES` gives: it
#: is the top of the range on which this curve IS `additive_strong` rather
#: than a lower bound on it, and the grid jumped `64 -> 96` straight over it.
#: `20, 28, 40` join it in the same pass: they are inside the verified band
#: and the grid sampled it at `16, 24, 32, 48`, so three of the sizes we can
#: vouch for had no plottable point.  `88` and `100` join it too and are
#: NOT verified -- the cross-sector step has no same-sign value there -- but
#: they are sizes with real data and a pale marker at a size we computed is
#: better than no marker at a size we computed.
ADDSTRONG_SIZES = (4, 6, 8, 10, 12, 14, 16, 20, 24, 28, 32, 40, 48, 64, 80,
                   88, 96, 100, 128, 192, 256, 384, 512, 768, 1024, 2048,
                   4096)

#: The two deliverable targets, as in every other section-2 panel.
ADDSTRONG_EPSS = (1e-2, 1e-4)

#: The eps sweep.  Its point is that the residual against
#: `eq:rv-addstrongdepth` PLATEAUS IN `n` AND KEEPS MOVING IN `eps`, so the
#: three sizes are there only to show the plateau and the nine targets are the
#: object.  `1e-9` is the smallest target that clears the measured floor at
#: `n = 4096` by the margin below (411x, against a 50x refusal band).
ADDSTRONG_EPS_SIZES = (256, 1024, 4096)
ADDSTRONG_EPS_TARGETS = tuple(10.0**-k for k in range(1, 10))

#: Depths to propagate.  TWO requirements, and the second is the one a sweep
#: would drop: (a) reach the deepest crossing -- `48.1` layers at `n = 4096`,
#: `eps = 1e-9`, and the depth grows like `ln n` so this is flat across the
#: grid; (b) run far enough PAST it that the round-off floor is OBSERVED rather
#: than assumed absent.  Measured `floored_from` over `n = 8..4096`: 53 to 66.
#: 110 leaves >= 44 depths of plateau at every size, and the stage asserts that
#: the floor was in fact observed.
ADDSTRONG_SMAX = 110

#: Depths past `floored_from` averaged into the observed floor.  A window, not
#: the whole tail: past the floor the positive-part readout keeps drifting
#: downwards with `sum P - 1` (measured, `n = 1024`: `1.71e-14` at `T = 61`,
#: `8.6e-15` at `T = 156`), so `max` over the whole tail would report the
#: transient rather than the floor.
FLOOR_WINDOW = 20

#: A crossing is REFUSED unless its target clears the measured floor by this
#: factor.  `PATTERN.md` 0.6 item 6.  Measured margins at the tightest cell
#: (`n = 4096`, `eps = 1e-9`): 411x.  Nothing in either stage is refused; the
#: floor probe control below exists so that the refusal is DEMONSTRATED rather
#: than asserted.
FLOOR_MARGIN = 50.0

#: `reference/all_notions.json`'s `additive_strong` at five cells, copied out
#: as literals.  The full 60-row gate reads that file (a different route --
#: `dense_2n` / `dense_2n_recursive + sn_rows` -- so it IS an external
#: reference), and these five are the tripwire for the file itself being
#: regenerated by something broken.
ADDSTRONG_QUOTED = {(8, 1): 1.9973449301899757,
                    (4, 12): 0.0019315241654703809,
                    (6, 12): 0.008109388188702186,
                    (8, 12): 0.016172352300410836,
                    (14, 6): 0.9080281933505654,
                    (14, 12): 0.045203451655020904}

#: The sizes at which the `2^n` route recorded `additive_strong`, hence the
#: sizes the gate can run at, hence the verified range of the label claim.
#: `n = 2` is in the file and is EXCLUDED from the relative gate because the
#: recorded value is exactly `0.0` there; it is gated as an exact zero instead.
#:
#: `n = 10, 12` were ADDED on 2026-08-31.  They were never missing from the
#: `2^n` route's REACH -- `all_notions.STAGES['sweep_fast']` has always been
#: `sizes=(10, 12)` -- they were missing from the FILE, because that stage
#: replaced the whole `sweep_fast` section instead of merging, so running
#: `sweep_fast_n14` erased them.  `all_notions._merge_fast` is the fix; this
#: list is the consequence, and the label claim's verified range grew from
#: 4 sizes to 6 without any new physics.
ADDSTRONG_GATE_SIZES = (4, 6, 8, 10, 12, 14)

#: Detailed-balance tolerance for this route, WIDENED from the `1e-12` the
#: relative-strong route uses, and the widening is measured rather than
#: chosen.  The clean residual of `marked_layer_matrix` degrades with `n` --
#: `1.4e-15` at `n=64`, `1.9e-14` at `256`, `3.7e-14` at `1024`, `9.8e-14` at
#: `2048`, then a STEP to `1.7e-12` at `3072` and `2.1e-12` at `4096`, with
#: `weight_layer_matrix` degrading identically, so it is the shared
#: `cross_pair_law` / `_touched_law` log-recursion and not the marking.  What
#: the guard exists to catch is a class multiplicity in the wrong place
#: (`PATTERN.md` 0.6 item 3), and that corruption reads `0.857`--`1.000`:
#: measured here, on both directions of it (reference in density coordinates,
#: and the multiplicity applied twice), at `n = 8, 64, 256, 1024`.  So a
#: tolerance anywhere between `1e-11` and `1e-2` catches the failure mode
#: identically and `1e-10` gives the construction room without giving the
#: guard any.  The residual itself is recorded on every row, so a reader sees
#: the value rather than the pass.
ADDSTRONG_DB_TOL = 1e-10

#: `chi^2` bridge (`PATTERN.md` section C Phase 1b).  Run at four small sizes
#: only, and the reason is a finding rather than a budget: in the MIXED sector
#: `chi^2` grows like `q^{2n}` while the TVD does not, so the bridge's slack
#: grows without bound -- measured `2.40x` at `n = 8`, `1.09e4` at `n = 32`,
#: `8.0e30` at `n = 128`, `4.5e141` at `n = 512`.  It is a real assertion at
#: `n = 8` and VACUOUS above about `n = 32`.  `PATTERN.md` C Phase 1b's own
#: rule applies: a one-sided assertion with slack that drifts this way will
#: never fire, so it is recorded with its slack and is not credited as a guard
#: at large `n`.
ADDSTRONG_BRIDGE_SIZES = (8, 16, 24, 32)


def assert_marked_reference(n, q, Pi=None):
    """ The reference of the `(k, s)` chain, as a KNOWN VALUE of the object.

    Three clauses, each of which has a named failure mode behind it:

    * `sum_C Pi[C] = 1` -- the normalisation IN MASS COORDINATES
      (`PATTERN.md` 0.6 item 3).  `sum_C m(C) Pi[C]` is the other coordinate's
      form and would read `!= 1` on correct data here.
    * `Pi[(0,0)] = 0` exactly.  `(0,0)` is the all-ones label, the identity
      Pauli, which is the OTHER closed class (`A7`).  A route that gave it the
      support measure would be wrong by exactly 1.0 (`PATTERN.md` 0.6 item 5).
    * the class size: `sum_{k>=1} C(n-1, k-s) = 2^n - 1`, the number of
      non-identity mixed labels.  This is `PATTERN.md` 0.6 item 2's positive
      gate in the lumped coordinate.  Exact big-integer arithmetic, so it
      fails loudly at any `n` rather than only where a tolerance starts biting;
      restricted to `n <= 128` because the bigint sum is `O(n^2)` digit-ops and
      the identity it checks is `n`-independent.
    """
    if Pi is None:
        Pi, _ = marked_reference(n, q)
    st = marked_states(n)
    if len(Pi) != 2*n:
        raise AssertionError(f'marked chain at n={n} has {len(Pi)} states, '
                             f'not 2n = {2*n}')
    if abs(float(Pi.sum()) - 1.0) > 1e-12:
        raise AssertionError(
            f'marked reference at n={n}: sum_C Pi[C] = {Pi.sum():.17g}, not 1. '
            f'THIS ROUTE IS IN MASS COORDINATES -- if you are checking '
            f'sum_C m(C) Pi[C] instead, that is the other coordinate and it is '
            f'the wrong check here (PATTERN.md 0.6 item 3).')
    if float(Pi[st.index((0, 0))]) != 0.0:
        raise AssertionError(
            f'marked reference at n={n} puts mass '
            f'{Pi[st.index((0, 0))]!r} on the all-ones label. That label is '
            f'the OTHER closed class (A7); its Haar row is delta_b, not the '
            f'support measure, and giving it mass here is wrong by 1.0.')
    if n <= 128:
        tot = sum(comb(n - 1, k - s) for (k, s) in st if k >= 1)
        if tot != 2**n - 1:
            raise AssertionError(
                f'the (k,s) class multiplicities at n={n} sum to {tot}, not '
                f'2^n - 1 = {2**n - 1}. The lumped route is not covering the '
                f'mixed sector; every number it reports is over a subset.')
    return True


def assert_additive_label_claim(sizes=ADDSTRONG_GATE_SIZES):
    """ The dominant-LABEL claim this route rests on, read out of
    `reference/all_notions.json` and RAISED ON, not remembered.

    Three things, all of which must hold for `2 TVD_b` on the weight-one Pauli
    to BE `additive_strong` rather than a lower bound on it:

    * the mixed sector's additive argmax has Pauli support `h = 1`;
    * its tie count is exactly `n` -- the whole weight-`(n-1)` label class ties
      and nothing else does, which is what makes the claim a claim about a
      CLASS (and is why the `S_{n-1}` lumping below loses nothing);
    * the strong max is attained in the MIXED sector, not the same-sign one.

    `PATTERN.md` section C 2.1: "the additive argmax is empirically a different
    label" from the relative one and "a dominant-label claim proved for
    `relative_weak` does not transfer".  So this reads the `arg_additive_mixed`
    / `ties_additive_mixed` / `strong_sector_additive` rows and NOT
    `extremal_row.json`, whose argmax is the relative-strong one.

    Returns the verified range as a dict.  `n = 2` is checked as the recorded
    EXCEPTION -- `h = 2` and the sectors tie -- because an exception asserted
    only in prose is an exception that quietly disappears.
    """
    blob = json.loads((HERE/'reference'/'all_notions.json').read_text())
    arg, ties, sec = {}, {}, {}
    for s in ('sweep', 'sweep_fast'):
        for r in blob[s]:
            if r['q'] != 2:
                continue
            k = (r['n'], r['T'])
            if r['notion'] == 'arg_additive_mixed':
                arg[k] = r['value']
            elif r['notion'] == 'ties_additive_mixed':
                ties[k] = r['value']
            elif r['notion'] == 'strong_sector_additive':
                sec[k] = r['value']
    seen = []
    for n in sizes:
        for T in range(1, 13):
            if (n, T) not in arg:
                raise AssertionError(
                    f'all_notions.json has no additive argmax at n={n}, T={T}; '
                    f'the label claim cannot be checked and must not be '
                    f'assumed')
            h = n - bin(arg[(n, T)]).count('1')
            if h != 1:
                raise AssertionError(
                    f'the mixed additive argmax at n={n}, T={T} has Pauli '
                    f'support h={h}, not 1. This route propagates the (1,1) '
                    f'state, i.e. h=1, so it is no longer computing the max.')
            if ties[(n, T)] != n:
                raise AssertionError(
                    f'the additive tie count at n={n}, T={T} is '
                    f'{ties[(n, T)]}, not n={n}. The claim is that the whole '
                    f'weight-(n-1) class ties; a different count is a '
                    f'different claim.')
            if sec[(n, T)] != 'mixed':
                raise AssertionError(
                    f'the strong additive max at n={n}, T={T} is attained in '
                    f'the {sec[(n, T)]!r} sector, not the mixed one. A mixed-'
                    f'sector route then under-reports, which is the direction '
                    f'that certifies a design that has not been certified.')
            seen.append((n, T))
    # the recorded exception, asserted in the direction that keeps it alive
    if (2, 4) in arg:
        h2 = 2 - bin(arg[(2, 4)]).count('1')
        if h2 == 1 and sec[(2, 4)] == 'mixed':
            raise AssertionError(
                'n=2 now looks like every other size (h=1, mixed). It is '
                'recorded as the exception (h=2, sectors tie); if that changed '
                'the range on this claim changed and must be remeasured, not '
                'widened.')
    return dict(sizes=tuple(sizes), depths=(1, 12), q=2, ties='n',
                exception='n=2: h=2 and the two sectors tie',
                count=len(seen))


def addstrong_curve(n, q=2, smax=ADDSTRONG_SMAX, transpose=False):
    """ `2 max_b TVD` on the weight-one Pauli, depth `1..smax`, with its floor.

    **DIRECTION.  `P = P @ M`, a ROW vector against a ROW-stochastic kernel.**
    `PATTERN.md` 0.6 item 1: the transpose propagates columns, which are not
    probability vectors, and a TVD taken against one is not inaccurate but
    meaningless.  Unlike the diagonal readout above, this one is NOT blind to
    it -- `sum P` leaves 1 immediately (`8.5e-4` after 12 layers at `n = 8`) --
    but `PATTERN.md` is equally explicit that a corruption sitting comfortably
    above the floor is the failure mode here, so the written-number gate is
    what the stage relies on and `transpose=True` exists to demonstrate it.

    **THE READOUT IS `2 sum_a (P - Pi)^+`**, the positive part, per section C
    Phase 1 -- so that no cancellation occurs in the accumulation.  The
    `sum |P - Pi|` form is returned beside it because the floor is read off
    THAT one: the positive-part curve keeps drifting after it floors (it
    inherits `sum P - 1`, which grows), while the absolute one settles.

    Returns a dict:

      `y`          `2 sum (P-Pi)^+`, linear, `s = 1..smax`   -- THE READOUT
      `y_abs`      `sum |P - Pi|`, same depths           -- the floor is read here
      `floored_from`  first `s` past saturation at which `y_abs` stops
                   decreasing.  `None` means the floor was NOT observed, which
                   the stage treats as a failure rather than as good news.
      `floor`      `max` of three MEASURED terms, none of them modelled:
                     `floor_stationarity` = `|Pi M - Pi|_1`, how far the exact
                        reference is from stationary for the float kernel;
                     `floor_drift` = `max_T |sum P - 1|`, the normalisation
                        drift, which is exactly the gap between the two
                        readouts above;
                     `floor_observed` = `max` of `y_abs` over `FLOOR_WINDOW`
                        depths from `floored_from`.
                   **An a-priori `(chain size) x 1e-16` floor is WRONG here and
                   was checked: it predicts a factor 4 between `n = 1024` and
                   `n = 4096` and the measured ratio is 88** (`2.76e-14` ->
                   `2.43e-12`), because the floor is dominated by the accuracy
                   of `cross_pair_law`'s ratio recursion, not by the reduction
                   width.  Measure it; do not model it.
    """
    M = marked_layer_matrix(n, q)
    Pi, _ = marked_reference(n, q)
    assert_marked_reference(n, q, Pi)
    db = assert_detailed_balance(M[1:, 1:], Pi[1:], tol=ADDSTRONG_DB_TOL,
                                 what='mixed marked chain')
    A = M.T if transpose else M
    i11 = marked_states(n).index((1, 1))
    stat = float(np.abs(Pi @ M - Pi).sum())
    P = np.zeros(len(Pi))
    P[i11] = 1.0
    y = np.empty(smax)
    ya = np.empty(smax)
    drift = 0.0
    for s in range(smax):
        P = P @ A
        d = P - Pi
        y[s] = 2.0*float(np.maximum(d, 0.0).sum())
        ya[s] = float(np.abs(d).sum())
        drift = max(drift, abs(float(P.sum()) - 1.0))
    head = int(np.argmax(ya < 1e-8)) if (ya < 1e-8).any() else smax
    floored = None
    for i in range(head + 1, smax):
        if ya[i] >= ya[i - 1]:
            floored = i + 1
            break
    obs = float(ya[floored - 1:floored - 1 + FLOOR_WINDOW].max()) \
        if floored is not None else 0.0
    return dict(n=n, q=q, smax=smax, y=y, y_abs=ya, floored_from=floored,
                floor_observed=obs, floor_stationarity=stat, floor_drift=drift,
                floor=max(obs, stat, drift), detailed_balance=db)


def _log10_curve(y):
    """ `log10` of a linear curve, with exact zeros sent to `-inf` rather than
    to a warning.  `crossing_log10` reads `log10` curves because the
    relative-strong route cannot represent its own in linear eps; this one can,
    and passes through the same crossing code so the two stages cannot drift
    apart in how a crossing is defined. """
    out = np.full(len(y), -np.inf)
    m = np.asarray(y) > 0
    out[m] = np.log10(np.asarray(y)[m])
    return out


def addstrong_crossing(cur, eps):
    """ `(depth, status, why)` for one target on one curve.

    THE REFUSAL, and it has two independent branches.  A number is returned
    only if the crossing exists, sits strictly before `floored_from`, AND the
    target clears the measured floor by `FLOOR_MARGIN`.  The second branch is
    the one `relative_strong` did not need: there the readout is a ratio and
    the gauge visibly stops moving, here it is an `l1` sum with cancellation in
    every term and the crossing can be a smooth, plausible number computed from
    noise.
    """
    t = crossing_log10(_log10_curve(cur['y']), eps)
    fl, floor = cur['floored_from'], cur['floor']
    if t is None:
        return None, '[R] refused: no crossing within smax', None
    if fl is not None and t >= fl:
        return None, (f'[R] refused: at or past the round-off floor '
                      f'(s={fl})'), None
    if eps < FLOOR_MARGIN*floor:
        return None, (f'[R] refused: target {eps:g} is within '
                      f'{FLOOR_MARGIN:g}x of the measured floor '
                      f'{floor:.3e}'), None
    return float(t), '[V]', eps/floor


def _addstrong_gate_reference(tol=1e-11):
    """ GATE 1, and it is the one that matters: the curve against every
    `additive_strong` value `reference/all_notions.json` records.

    72 cells -- `sweep` at `n = 4, 6, 8` and `sweep_fast` at `n = 10, 12, 14`,
    all `T = 1..12` -- produced by the `dense_2n` / `dense_2n_recursive + sn_rows`
    routes, which share with this one only the definition of the object.  Plus
    `n = 2`, gated as an EXACT ZERO because the recorded value there is `0.0`
    and a relative test on it does not denote.

    Measured worst relative discrepancy `1.38e-13` (at `n = 10`, `T = 12`);
    the gate is at `1e-11`, two decades of headroom.  It was `1.12e-13` at
    `n = 8` before `n = 10, 12` were persisted -- adding sizes moved the worst
    cell, which is what widening a gate is supposed to be able to do.
    """
    blob = json.loads((HERE/'reference'/'all_notions.json').read_text())
    rec = {(r['n'], r['T']): r['value']
           for s in ('sweep', 'sweep_fast') for r in blob[s]
           if r['notion'] == 'additive_strong' and r['q'] == 2}
    meas = {(r['n'], r['T']): r['value']
            for s in ('sweep', 'sweep_fast') for r in blob[s]
            if r['notion'] == 'measurable_strong' and r['q'] == 2}
    for k, v in ADDSTRONG_QUOTED.items():
        if rec.get(k) != v:
            raise AssertionError(
                f'all_notions.json additive_strong at n={k[0]}, T={k[1]} is '
                f'{rec.get(k)!r}, not the literal {v!r} this module carries. '
                f'The external reference itself moved -- check what '
                f'regenerated it before touching anything here.')
    # prop:meas, as a gate rather than as a sentence
    for k in rec:
        if k in meas and rec[k] != meas[k]:
            raise AssertionError(
                f'measurable_strong != additive_strong at n={k[0]}, T={k[1]}: '
                f'{meas[k]!r} vs {rec[k]!r}. prop:meas says these are equal at '
                f'k=2, bitwise; recording the second as its own rows is only '
                f'honest while that holds.')
    worst, where, zeros = 0.0, None, 0
    for n in (2,) + ADDSTRONG_GATE_SIZES:
        cur = addstrong_curve(n, 2, smax=12)
        for T in range(1, 13):
            if (n, T) not in rec:
                continue
            v, got = rec[(n, T)], float(cur['y'][T - 1])
            if v == 0.0:
                zeros += 1
                if got != 0.0:
                    raise AssertionError(
                        f'n={n}, T={T}: the 2^n route records exactly 0.0 and '
                        f'this route gives {got!r}')
                continue
            d = abs(got - v)/abs(v)
            if d > worst:
                worst, where = d, (n, T, got, v)
    if worst > tol:
        raise AssertionError(
            f'the marked-chain additive_strong misses the 2^n route by '
            f'{worst:.3e} relative at n={where[0]}, T={where[1]} '
            f'({where[2]!r} vs {where[3]!r}), against a {tol:g} gate. '
            f'THE FIRST THINGS TO CHECK: the applier direction (P @ M, not '
            f'P @ M.T), and that the readout is the POSITIVE PART times 2 in '
            f'MASS coordinates.')
    return worst, where, zeros


def _addstrong_gate_bridge(sizes=ADDSTRONG_BRIDGE_SIZES):
    """ GATE 2 -- the `chi^2` bridge of `PATTERN.md` section C Phase 1b:
    `eps_a(T) <= sqrt(eps_r^diag(2T))`, both sides out of the same chain.

    Returns `{n: (holds, tightest_slack, at_depth)}`.  **Read the slack, not
    the pass.**  It is `2.4x` at `n = 8` and `1.1e4` at `n = 32`; in the mixed
    sector `chi^2 ~ q^{2n}` while the TVD is `O(1)`, so the bound is a real
    constraint only at the smallest sizes and is vacuous above them.  That is
    exactly the case `PATTERN.md` C Phase 1b warns about -- an assertion whose
    slack drifts with `n` will never fire -- so it is recorded and not counted
    as a guard at large `n`.
    """
    out = {}
    for n in sizes:
        cur = addstrong_curve(n, 2)
        M = marked_layer_matrix(n, 2)
        Pi, lg = marked_reference(n, 2)
        i11 = marked_states(n).index((1, 1))
        chi, _ = diagonal_curve(M, Pi, lg, i11, 2*cur['smax'])
        holds, worst, at = True, None, None
        for T in range(1, cur['smax'] + 1):
            if cur['y'][T - 1] < 50*cur['floor']:
                break
            lhs = log10(cur['y'][T - 1])
            rhs = 0.5*chi[2*T - 1]
            if lhs > rhs:
                holds = False
            s = 10.0**(rhs - lhs)
            if worst is None or s < worst:
                worst, at = s, T
        if not holds:
            raise AssertionError(
                f'the chi^2 bridge FAILS at n={n}: eps_a(T) > '
                f'sqrt(eps_r_diag(2T)) somewhere above the floor. '
                f'PATTERN.md section C Phase 1b: "if it fails: you have a '
                f'transposed applier. That is the whole list."')
        out[n] = (holds, worst, at)
    return out


def _addstrong_gate_multiplicity(n=64, q=2):
    """ GATE 3 -- the detailed-balance guard, SHOWN TO FIRE.

    `ADDSTRONG_DB_TOL` is `1e-10`, two decades looser than the relative-strong
    route's, so the widening has to be paid for with a demonstration rather
    than with a sentence (`CONVENTIONS.md`, "a gate never shown to fail").
    Both directions of `PATTERN.md` 0.6 item 3's density-vs-mass collapse are
    planted:

      `density`  the reference divided by `m(k,s) = C(n-1, k-s)` and
                 renormalised -- per-representative coordinates;
      `double`   the multiplicity applied a second time, so the mass is
                 counted twice.

    Returns `{name: residual}`.  Measured `0.857`-`1.000`, against a clean
    `1.4e-15` at this `n`: the guard has nine decades of margin over the
    tolerance it is set at, which is the argument for the widening.
    """
    M = marked_layer_matrix(n, q)
    Pi, _ = marked_reference(n, q)
    m = np.array([float(comb(n - 1, k - s)) if k >= 1 else 0.0
                  for (k, s) in marked_states(n)])
    out = {}
    for name, bad in (('density', np.where(m > 0, Pi/np.maximum(m, 1), 0.0)),
                      ('double', Pi*m)):
        bad = bad/bad.sum()
        F = bad[1:, None]*M[1:, 1:]
        out[name] = float(np.abs(F - F.T).max()/np.abs(F).max())
    clean = assert_detailed_balance(M[1:, 1:], Pi[1:], tol=ADDSTRONG_DB_TOL,
                                    what='mixed marked chain')
    out['clean'] = clean
    if min(out['density'], out['double']) < 1e6*max(clean, ADDSTRONG_DB_TOL):
        raise AssertionError(
            f'a planted multiplicity corruption at n={n} gives a detailed-'
            f'balance residual of only '
            f'{min(out["density"], out["double"]):.3e} '
            f'against a tolerance of {ADDSTRONG_DB_TOL:g}. The guard no longer '
            f'has the margin the widened tolerance was justified by.')
    return out


def _addstrong_rows(rows, cur, epss, section_note):
    """ The result rows for one size: two notions x every target, plus the
    floor terms on each.  `measurable_strong` is recorded as ITS OWN rows and
    not implied -- `prop:meas` makes it the same number, and the gate above
    checks that equality bitwise on the external reference, but a reader
    counting rows should find it rather than infer it. """
    n = cur['n']
    for eps in epss:
        t, status, margin = addstrong_crossing(cur, eps)
        for notion in ('additive_strong', 'measurable_strong'):
            record(rows, n=n, notion=notion, value=t, eps=eps,
                   unit=LAYERS, eps_unit=ADDITIVE_UNIT,
                   route='mixed_marked_chain/addstrong_curve',
                   readout='depth_to_reach_exact',
                   label='weight-one mixed Pauli, (k,s) = (1,1)',
                   floored_from=cur['floored_from'],
                   floor=cur['floor'],
                   floor_stationarity=cur['floor_stationarity'],
                   floor_drift=cur['floor_drift'],
                   floor_observed=cur['floor_observed'],
                   detailed_balance=cur['detailed_balance'],
                   floor_margin=margin, smax=cur['smax'],
                   status=status if notion == 'additive_strong'
                   else status + ' (= additive_strong by prop:meas at k=2)',
                   tolerance=eps, note=section_note)


def stage_additive_strong(ns=ADDSTRONG_SIZES, q=2, epss=ADDSTRONG_EPSS):
    """ **Depth-to-reach `eps` for `additive_strong` and `measurable_strong`**
    on 16 sizes `n = 8..4096` -- the data behind `theory_revised.tex`
    `sec:rv-addstrong`, which until now had none: `sec:f-addstrong` says "our
    own mixed-sector computation reaches `n <= 8`" and asks whoever gets past
    it to re-quote the row signed and at two targets.  This is that.

    WHAT IS GATED, in the order the stage runs it.

    1. `assert_additive_label_claim` -- the argmax, the tie count and the
       winning sector, out of `reference/all_notions.json`.  Without it this
       route computes `2 TVD` at ONE label, which is a lower bound.
    2. `assert_marked_reference` + `assert_detailed_balance`, per size.
    3. `_addstrong_gate_reference` -- 60 recorded values from the `2^n` route,
       worst measured `1.12e-13`, gated at `1e-11`.
    4. `_addstrong_gate_bridge` -- the `chi^2` bridge, with its slack recorded
       and its vacuity above `n ~ 32` stated rather than papered over.
    5. The floor, per size, measured three ways, with a refusal band at
       `FLOOR_MARGIN` x it -- and a PROBE that is deliberately inside the band,
       so the refusal is shown to fire.
    6. The transposed applier, recorded as a control.
    """
    E.assert_series_covers_label_claim(ns, 'mixed_chain.stage_additive_strong (additive_strong / measurable_strong depth series)')
    # 45 s, MEASURED (44.7 s on this grid).  25 s of it is the 16 curves at
    # smax=110, of which the n=4096 build alone is 12.5 s; the four gates and
    # the two controls (which rebuild n=4096 once and n=128 twice) are the
    # rest.  The build is O(n^2) float work and the propagation O(n^2) per
    # depth, so n=4096 is over half the stage.
    tok = cap.predict(f'additive_strong depth-to-reach, {len(ns)} sizes, '
                      f'{len(epss)} targets, two notions', 45.0, ns=ns[-1])
    cap.predict_bytes(f'marked chain at n={ns[-1]}',
                      8*(2*ns[-1])**2 + 8*ns[-1]**2, ns=ns[-1])
    claim = assert_additive_label_claim()
    print(f'label claim: mixed argmax has Pauli support 1, ties = n, mixed '
          f'sector wins -- verified at q=2, n={claim["sizes"]}, T=1..12 '
          f'({claim["count"]} cells); exception {claim["exception"]}')
    worst, where, zeros = _addstrong_gate_reference()
    print(f'gate 1 -- vs the 2^n route in reference/all_notions.json: worst '
          f'relative {worst:.3e} at n={where[0]}, T={where[1]} '
          f'({zeros} exact-zero cells checked separately), gate 1e-11')
    bridge = _addstrong_gate_bridge()
    print('gate 2 -- chi^2 bridge eps_a(T) <= sqrt(eps_r_diag(2T)): ' +
          ', '.join(f'n={n} holds, tightest slack {w:.3g}x at T={a}'
                    for n, (h, w, a) in sorted(bridge.items())))
    mult = _addstrong_gate_multiplicity()
    print(f'gate 3 -- detailed balance, tolerance {ADDSTRONG_DB_TOL:g}: clean '
          f'{mult["clean"]:.2e}; planted density coordinates '
          f'{mult["density"]:.3f}, doubled mass {mult["double"]:.3f}')

    note = ('exact 2*max_b TVD at the weight-one mixed Pauli; equals '
            'additive_strong within the label claim\'s verified range '
            '(q=2, n in {4,6,8,10,12,14}, T<=12) and is a LOWER BOUND on it '
            'outside')
    rows = []
    for name in ('density', 'double'):
        record(rows, n=64, notion='additive_strong', value=mult[name], eps=None,
               unit='detailed-balance residual (unitless)', eps_unit=None,
               route='mixed_marked_chain/assert_detailed_balance',
               readout='detailed_balance_residual', tolerance=ADDSTRONG_DB_TOL,
               corruption=f'class multiplicity in {name} coordinates',
               status='[X] deliberate corruption, recorded as a control -- '
                      'NOT a result',
               note=f'clean residual {mult["clean"]:.3e} at the same n; this '
                    f'is what justifies ADDSTRONG_DB_TOL being 1e-10')
    for n, (h, w, a) in sorted(bridge.items()):
        record(rows, n=n, notion='additive_strong', value=w, eps=None,
               unit='slack ratio (unitless)', eps_unit=None,
               route='mixed_marked_chain/addstrong_curve + diagonal_curve',
               readout='chi2_bridge_slack', tolerance=None,
               status='[V] the bound holds; the SLACK is the datum',
               note=f'tightest slack over depths above 50x the floor, at T={a}'
                    f' -- vacuous above n~32 (chi^2 ~ q^{{2n}} in this sector)')
    print(f'\n{"n":>5} {"floor":>10} {"fl_from":>7} ' +
          ' '.join(f'{f"eps={e:g}":>13}' for e in epss) + f' {"margin":>10}')
    for n in ns:
        t0 = time.time()
        cur = addstrong_curve(n, q)
        cost = round(time.time() - t0, 3)
        if cur['floored_from'] is None:
            raise AssertionError(
                f'n={n}: the round-off floor was NOT observed within '
                f'smax={cur["smax"]}. A floor that is assumed absent is not a '
                f'floor; raise ADDSTRONG_SMAX rather than recording numbers '
                f'whose accuracy has not been bounded.')
        _addstrong_rows(rows, cur, epss, note)
        for r in rows[-2*len(epss):]:
            r['cost_seconds'] = cost
        vals = {e: addstrong_crossing(cur, e)[0] for e in epss}
        print(f'{n:5d} {cur["floor"]:10.2e} {cur["floored_from"]:7d} ' +
              ' '.join(('%13s' % 'refused') if vals[e] is None
                       else f'{vals[e]:13.5f}' for e in epss) +
              f' {min(e/cur["floor"] for e in epss):10.1e}')

    # ---- control A: the floor probe, so the refusal is DEMONSTRATED --------
    nb = ns[-1]
    cur = addstrong_curve(nb, q)
    probe = 10.0*cur['floor']
    t, status, _ = addstrong_crossing(cur, probe)
    print(f'\ncontrol A -- floor probe at n={nb}, target {probe:.3e} = 10x the '
          f'measured floor: {status}')
    if t is not None:
        raise AssertionError(
            f'a target at 10x the floor was ACCEPTED ({t} layers). The '
            f'refusal band is {FLOOR_MARGIN}x, so this stage has not shown '
            f'that its floor guard can fire.')
    record(rows, n=nb, notion='additive_strong', value=None, eps=probe,
           unit=LAYERS, eps_unit=ADDITIVE_UNIT,
           route='mixed_marked_chain/addstrong_curve',
           readout='depth_to_reach_exact', floored_from=cur['floored_from'],
           floor=cur['floor'], floor_stationarity=cur['floor_stationarity'],
           floor_drift=cur['floor_drift'], floor_observed=cur['floor_observed'],
           floor_margin=10.0, smax=cur['smax'], tolerance=probe,
           control='FLOOR PROBE: a target deliberately inside the refusal '
                   'band, recorded so the refusal is demonstrated',
           status='[X] control, NOT a result -- ' + status)

    # ---- control B: the transposed applier --------------------------------
    nc = 128 if 128 in ns else ns[len(ns)//2]
    good = addstrong_curve(nc, q)
    bad = addstrong_curve(nc, q, transpose=True)
    # The direct form first: the transpose against a WRITTEN number.  At
    # n=128 the transposed curve happens to be refused by the floor guard,
    # which is a pass but not a separation, so the separation is shown where
    # an external value exists to show it against.
    b8 = addstrong_curve(8, q, smax=12, transpose=True)
    v8 = ADDSTRONG_QUOTED[(8, 1)]
    rel8 = abs(float(b8['y'][0]) - v8)/v8
    print(f'control B -- TRANSPOSED applier (P @ M.T):')
    print(f'   n=8, T=1: {b8["y"][0]:.6e} against the recorded {v8:.6e} '
          f'-- {rel8:.3f} relative, gate 1 fires')
    if rel8 < 0.1:
        raise AssertionError(
            f'the transposed applier at n=8, T=1 is within {rel8:.3e} relative '
            f'of the correct value, so gate 1 would pass it. The control did '
            f'not separate and this stage has NOT demonstrated that its '
            f'direction is checked.')
    for eps in epss:
        tg = addstrong_crossing(good, eps)[0]
        tb, st_b, _ = addstrong_crossing(bad, eps)
        print(f'   n={nc}, eps={eps:g}: {tb if tb is not None else st_b} '
              f'against the correct {tg:.5f}')
        if tb is not None and abs(tb - tg) < 1.0:
            raise AssertionError(
                f'the transposed applier at n={nc}, eps={eps} returned {tb}, '
                f'within 1 layer of the correct {tg}. The control did not '
                f'separate, so this stage has NOT demonstrated that its '
                f'direction is checked.')
        record(rows, n=nc, notion='additive_strong', value=tb, eps=eps,
               unit=LAYERS, eps_unit=ADDITIVE_UNIT,
               route='mixed_marked_chain/addstrong_curve',
               readout='depth_to_reach_exact', floored_from=bad['floored_from'],
               floor=bad['floor'], floor_stationarity=bad['floor_stationarity'],
               floor_drift=bad['floor_drift'],
               floor_observed=bad['floor_observed'], floor_margin=None,
               smax=bad['smax'], tolerance=eps,
               corruption='TRANSPOSED applier (P @ M.T)',
               status='[X] deliberate corruption, recorded as a control -- '
                      'NOT a result',
               note=f'under the transpose sum P leaves 1 at once, so the '
                    f'floor\'s DRIFT term reaches 1.0 and every target is '
                    f'refused -- unlike the relative-strong route, where the '
                    f'transposed answer sits BELOW its own floor and only the '
                    f'written-number gate catches it. Both gates are kept: '
                    f'the n=8 comparison above is the one that does not '
                    f'depend on this readout happening to be drift-sensitive')
    cap.check(tok)
    write(rows, 'additive_strong')


def stage_additive_strong_eps(ns=ADDSTRONG_EPS_SIZES, q=2,
                              epss=ADDSTRONG_EPS_TARGETS):
    """ **The `eps` sweep** -- the same depths at nine targets `1e-1 .. 1e-9`
    and three sizes, because that is the axis the residual against
    `eq:rv-addstrongdepth` moves on.

    WHAT THIS IS FOR, stated so the numbers are not over-read.  The residual
    `T_form - T_exact` PLATEAUS IN `n` and KEEPS MOVING IN `eps`: at `n = 4096`
    it runs `-1.311, -1.848, -2.195, -2.450, -2.655, -2.826, -2.972, -3.100,
    -3.211` over `eps = 1e-1 .. 1e-9`, a spread of `1.90` layers over eight
    decades, while the same target moves by at most `0.18` layers from
    `n = 256` to `n = 4096`.

    **The spread does not settle over the measured range. That is the claim,
    and it is the whole claim.**  It is NOT a measurement of divergence: a
    convergent 3-parameter fit matches these nine points as well as a divergent
    2-parameter one (rms `0.0256` against `0.0247`), so the data does not
    discriminate between the two and any prose that says "divergent" is
    reporting a fit choice as a finding.

    `sec:f-addstrong` already records the same phenomenon from upstream at
    three targets (`+1.225, +1.761, +2.104` layers at `n = 8192` for
    `eps = 0.1, 0.01, 0.001`) and says one constant `kappa` "provably cannot
    represent it".  These are our own numbers for it, at nine targets, signed,
    and reproducible from the repo.
    """
    # 18 s, MEASURED (16.3 s: 13.3 s of build, of which n=4096 is 12.5 s).
    tok = cap.predict(f'additive_strong eps sweep, {len(ns)} sizes, '
                      f'{len(epss)} targets, two notions', 18.0, ns=ns[-1])
    cap.predict_bytes(f'marked chain at n={ns[-1]}',
                      8*(2*ns[-1])**2 + 8*ns[-1]**2, ns=ns[-1])
    claim = assert_additive_label_claim()
    print(f'label claim verified at n={claim["sizes"]}, T=1..12')
    note = ('exact 2*max_b TVD at the weight-one mixed Pauli; the eps axis of '
            'sec:rv-addstrong\'s residual. The spread over eps DOES NOT SETTLE '
            'over the measured range -- that is NOT a measurement of '
            'divergence')
    rows = []
    print(f'{"n":>5} {"floor":>10} {"fl_from":>7} ' +
          ' '.join(f'{f"1e-{k}":>9}' for k in range(1, len(epss) + 1)))
    for n in ns:
        t0 = time.time()
        cur = addstrong_curve(n, q)
        cost = round(time.time() - t0, 3)
        if cur['floored_from'] is None:
            raise AssertionError(
                f'n={n}: the round-off floor was not observed within '
                f'smax={cur["smax"]}')
        _addstrong_rows(rows, cur, epss, note)
        for r in rows[-2*len(epss):]:
            r['cost_seconds'] = cost
        vals = {e: addstrong_crossing(cur, e)[0] for e in epss}
        print(f'{n:5d} {cur["floor"]:10.2e} {cur["floored_from"]:7d} ' +
              ' '.join(('%9s' % 'ref') if vals[e] is None
                       else f'{vals[e]:9.4f}' for e in epss))
    nref = [r for r in rows if r['notion'] == 'additive_strong'
            and r['n'] == ns[-1]]
    got = [r['value'] for r in sorted(nref, key=lambda r: -r['eps'])]
    if any(v is None for v in got):
        raise AssertionError(
            f'a target was refused at n={ns[-1]}. The stage is designed so '
            f'that the smallest target clears the floor by ~411x; a refusal '
            f'means the floor moved and the sweep must be re-cut, not widened.')
    cap.check(tok)
    write(rows, 'additive_strong_eps')


STAGES = {'relative_strong': stage_relative_strong,
          'additive_strong': stage_additive_strong,
          'additive_strong_eps': stage_additive_strong_eps}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: mixed_chain.py <{"|".join(STAGES)}>')
    cap.hard_cap()
    STAGES[sys.argv[1]]()
