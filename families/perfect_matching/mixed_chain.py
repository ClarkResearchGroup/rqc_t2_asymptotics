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
    (`theory.tex`, eq. meanmap).  Equal to `2*w1` -- the probability that a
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
    """ `log10` of a Python int of arbitrary size. """
    d = len(str(x))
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
#: The 15 sizes `theory_revised.tex` `sec:rv-relstrong`'s figure is drawn on.
RELSTRONG_SIZES = (8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512,
                   768, 1024)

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


def record(rows, **kw):
    row = dict(family='perfect_matching', notion='relative_strong',
               sector='mixed', q=2, n=None, T=None, value=None, route=None,
               status='[V]', tolerance=None, cost_seconds=None,
               generated_by=GENERATED_BY, code_version=CODE_VERSION)
    row.update(kw)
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
    every target for `n >= 24`, and differ by `5.1e-3 / 1.7e-4 / 5.4e-6`
    layers at `eps = 1` for `n = 8 / 12 / 16`.  That is the transient, not the
    amplitude -- the curves themselves differ by up to `2.1` decades at small
    `s` -- and the gap shrinks exponentially in `n` because the crossing depth
    grows linearly while the transient decays geometrically.  **So the "both
    coordinates agree" claim holds on `n >= 24` and is FALSE at `n = 8` at the
    tolerance one would naively use; the range is part of the claim.**
    """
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


STAGES = {'relative_strong': stage_relative_strong}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: mixed_chain.py <{"|".join(STAGES)}>')
    cap.hard_cap()
    STAGES[sys.argv[1]]()
