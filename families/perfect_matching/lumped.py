#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 1.3 for `perfect_matching`: the genuine state-space lumping.

TWO CHAINS, ONE FILE.

    pair chain   O(n^2) states, one chain per query-row weight `h`; gives the
                 EXACT weak relative error for that row, hence (maxing over
                 `h`) the exact `eps_r`.  Reaches `n ~ 40`.
    shell chain  O(n) states, the `h = 0` / `h = n` extremal row only.  Reaches
                 `n` in the hundreds.  Built from a SECOND, independent
                 derivation (matching counts + a binomial), not as a special
                 case of the pair chain -- see `shell_layer_matrix`.

WHY IT LUMPS AT ALL.  One PM layer is a uniform mixture over all `(n-1)!!`
matchings of `K_n`, so the label kernel commutes with every site permutation:
`K(sigma a, sigma a') = K(a, a')`.  Fix a query row `b` with `|b| = h`.  Its
stabiliser `S_h x S_{n-h}` acts transitively on

    C(j, k) = { a : |a AND b| = j, |a AND NOT b| = k },

so `sum_{a' in C'} K(a, a')` is constant over `a in C`.  That is Kemeny--Snell
strong lumpability, EXACTLY -- not an approximation, and no error term.  The
initial condition `delta_b` is the singleton class `C(h, 0)`, and the reference
`pi_b(a)` depends on `a` only through `|a| = j + k`, so it is constant on
classes too.  Both facts are needed; lumpability of the kernel alone would not
let you read a relative error off the lumped chain.

THE TRAP THIS FILE IS BUILT AROUND -- `PATTERN.md` section 0.6 item 3, and the
correctness auditor's Class 1.  A lumped route that drops the class
multiplicity `m(C) = C(h,j) C(n-h,k)` reports a number that is positive, decays
geometrically, and fits an exponential.  Dropping `m` always UNDER-reports a
TVD, so **no upper-bound assertion can catch it** and no plausibility check
will either.

The fix upstream states is MASS COORDINATES, and it is the reason this file
never carries a per-representative density:

    P[C] = sum_{a in C} R_b(a)        carried; row-stochastic transitions
    Pi[C] = m(C) * pi_b(j + k)        reference; the ONLY place `m` appears

    TVD   = (1/2) sum_C |P[C] - Pi[C]|          no multiplicities
    eps_r = max_C |P[C]/Pi[C] - 1|              no multiplicities

`m` enters exactly once, in `Pi`, and `Pi` is a probability vector -- so a
dropped multiplicity moves `sum_C Pi[C]` off `1` and `assert_lumping` fires.

**That guard is not sufficient on its own, and this file says so rather than
leaning on it.**  The auditor's note is explicit: on a RATIO route the
multiplicities cancel between numerator and denominator, so an implementer who
drops `m` from `Pi` and then renormalises `Pi` to sum to `1` gets past the
normalisation guard with a wrong number.  Three further guards exist for that
case and each is demonstrated firing in `phase13.py::teeth`:

    sum_C m(C) == 2^(n-1)      the classes cover the parity block, no orbit
                               dropped or double counted (2^(n-1), not 2^n:
                               one parity block, see PARITY below)
    Pi L == Pi                 the reference is the chain's own stationary law
    Pi[C] L[C,C'] symmetric    detailed balance -- the check that survives a
                               renormalised wrong `Pi`
    full-space overlap gate    `phase13.py::gate`, n = 4, 6, 8, all rows, and
                               asserted NON-EMPTY in code

PARITY.  An equal pair goes to `00` or `11` and an unequal pair stays unequal,
so `|a| mod 2` is conserved by every layer.  The chain therefore lives on one
parity block, `pi_b` is that block's stationary measure (`A7` -- there are two
and the bare phrase does not denote), and the class count is `2^(n-1)`.

GAUGE.  This file carries the RATIO gauge `u = P/Pi - 1`, not the additive one.
That is a real difference from `deviation.py`, which carries the additive gauge
because `shared.kernels.apply_layer` only propagates rows and there is no
`direction='function'` applier.  Here the transition is an explicit small
matrix, so `u -> L u` (the function direction) costs nothing -- and the ratio
gauge's floor is `~eps_mach` independent of `n`, where the additive gauge's is
`eps_mach * Pi_max/Pi_min`.  Measured on the shell chain at `n = 24` that ratio
is `5e13`, i.e. an additive-gauge floor of `1e-2`, ABOVE the `1e-3` level
`PATTERN.md` section 1.1 asks for a depth-to-reach at.  The additive gauge does
not reach `n = 24` here; the ratio gauge does.  `u' = L u` is legitimate because
the lumped chain is reversible (asserted), which makes `L` its own
time-reversal.

REPROJECTION.  `<Pi, u> = 0` exactly; `u -= Pi.dot(u)` every step
(`PATTERN.md` section 0.6 item 6).  `run` returns the PRE-projection drift
alongside the curve, because after projecting, `sum_C P[C] = 1` is an identity
and the auditor's normalisation guard would be vacuous at depth -- the drift is
what still carries information.

    sum_C P[C] - 1   (after the projection)  ==  (sum_C Pi[C] - 1)(1 - <Pi,u>)

verified to `3.3e-16`, audit C18/F32.  `assert_no_drift` is the guard that
consumes the pre-projection number; before C18 `run` computed it and every
caller discarded it, which reads as though the check existed.
"""

from math import comb, factorial

import numpy as np

from shared import kernels as K_

#: classes of site, in the DP's fixed order.  A = in b and a=1, B0 = in b and
#: a=0, C = outside b and a=1, D = outside b and a=0.  `x < 2` means "inside
#: b"; `x % 2 == 0` means "carries a one".
_A, _B0, _C, _D = 0, 1, 2, 3


def _contrib(x, y, p, r):
    """ What one gate on a pair of sites of classes `(x, y)` adds to `(j', k')`.

    The same-sign edge kernel (`shared.kernels.edge_kernel`) says: a pair whose
    two labels AGREE is refreshed to `00` with weight `p` and `11` with weight
    `r`; a pair whose labels DISAGREE stays disagreeing, with the single `1`
    landing on either site with probability `1/2`.  `j'` counts ones landing
    inside `b`, `k'` ones landing outside.
    """
    bx, vx = x < 2, x % 2 == 0
    by, vy = y < 2, y % 2 == 0
    if bx and by:                      # both sites inside b
        return ((0, 0, p), (2, 0, r)) if vx == vy else ((1, 0, 1.0),)
    if not bx and not by:              # both outside
        return ((0, 0, p), (0, 2, r)) if vx == vy else ((0, 1, 1.0),)
    return ((0, 0, p), (1, 1, r)) if vx == vy else ((1, 0, 0.5), (0, 1, 0.5))


def _level(m):
    """ Every `(nA, nB0, nC, nD)` summing to `m`. """
    for a in range(m + 1):
        for b in range(m - a + 1):
            for c in range(m - a - b + 1):
                yield (a, b, c, m - a - b - c)


def matching_dp(n, q):
    """ `f[(nA, nB0, nC, nD)][dj, dk]`, for every count vector summing to `n`.

    `f` is the distribution of `(j', k')` produced by ONE layer acting on a
    label with `nA` ones inside `b`, `nB0` zeros inside `b`, `nC` ones outside
    and `nD` zeros outside.  It is a property of the counts alone, so ONE DP
    serves every query-row weight `h` -- `f(j, h-j, k, n-h-k)` is the row of
    the pair chain for class `(j, k)`.

    HOW THE AVERAGE OVER `(n-1)!!` MATCHINGS IS TAKEN WITHOUT ENUMERATING THEM.
    Fix any one site; in a uniform random perfect matching its partner is
    uniform over the other `m - 1` sites, and conditionally the rest is a
    uniform random perfect matching of what remains.  So pick the first
    non-empty class, branch on its partner's class with probability
    `count_Y / (m - 1)`, and recurse.  Exact, and `O(n^4)` states rather than
    `O((n-1)!!)` matchings.

    Sites within a class are exchangeable, which is what lets the state be four
    counts rather than four sets -- the same symmetry that licenses the lumping
    in the first place, used a second time.
    """
    p, r = K_.gate_weights(q)
    levels = {0: {(0, 0, 0, 0): np.ones((1, 1))}}
    for m in range(2, n + 1, 2):
        sub, cur = levels[m - 2], {}
        for cnt in _level(m):
            nA, nB0, nC, nD = cnt
            x = 0 if nA else 1 if nB0 else 2 if nC else 3
            c1 = list(cnt)
            c1[x] -= 1
            out = np.zeros((nA + nB0 + 1, nC + nD + 1))
            for y in range(4):
                if c1[y] == 0:
                    continue
                c2 = list(c1)
                c2[y] -= 1
                s = sub[tuple(c2)]
                w0 = c1[y]/(m - 1.0)
                for dj, dk, w in _contrib(x, y, p, r):
                    out[dj:dj + s.shape[0], dk:dk + s.shape[1]] += (w0*w)*s
            cur[cnt] = out
        levels[m] = cur
        del levels[m - 2]
    return levels[n]


# --------------------------------------------------------------- the reference
def pi_label(n, q, parity):
    """ `pi(a)` as a function of `|a| = w` alone, length `n+1`, PER LABEL.

    `pi(a) = (q+1)^(n-w) (q-1)^w / Z`, `Z = ((2q)^n +/- 2^n)/2` for even/odd
    parity -- the closed form of `shared.kernels.stationary(n, q, 'same',
    parity)`, which is asserted entrywise in `phase13.py::gate`.  Entries off
    the parity block are exactly `0.0`, not `1e-17`: a computed reference
    places its zeros at roundoff and a bare `> 0` support test then admits them
    (`PATTERN.md` section 0.6 item 2).  Closed forms have exact zeros; this is
    one, on purpose.

    Exact integer arithmetic then one correctly-rounded division, because the
    numerator and `Z` are both `~q^(2n)` and the float versions overflow around
    `n = 530` at `q = 2` while the integers do not.
    """
    Z = ((2*q)**n + (2**n if parity == 0 else -2**n))//2
    out = np.zeros(n + 1)
    for w in range(n + 1):
        if w % 2 == parity % 2:
            out[w] = ((q + 1)**(n - w)*(q - 1)**w)/Z
    return out


def classes(n, h, drop=None):
    """ `(js, ks, mult)`: the parity block's classes and their multiplicities.

    Only classes with `j + k = h (mod 2)` exist -- parity is conserved, see the
    module docstring.  `mult[C] = C(h,j) C(n-h,k)`, the number of labels in the
    class, and `sum_C mult = 2^(n-1)`.

    `drop` omits the class with that `(j, k)` and is the third Class-1
    corruption: a DROPPED ORBIT, which the auditor's note separates from a
    dropped multiplicity because it is a different bug needing a different
    gate.  It is what `sum_C m(C) == 2^(n-1)` exists to catch.
    """
    g = n - h
    js, ks, mult = [], [], []
    for j in range(h + 1):
        for k in range(g + 1):
            if (j + k - h) % 2 == 0 and (j, k) != drop:
                js.append(j)
                ks.append(k)
                mult.append(comb(h, j)*comb(g, k))
    return np.array(js), np.array(ks), np.array(mult, dtype=float)


def reference(n, q, h, multiplicity=True, renormalise=False, drop=None):
    """ `Pi[C] = m(C) pi(j+k)`: the Haar reference in MASS coordinates.

    The multiplicity appears here and nowhere else in the pipeline, which is
    the whole design (module docstring).  `multiplicity=False` is the
    deliberate Class-1 corruption and exists so `phase13.py::teeth` can watch
    the guards fire on it; `renormalise=True` is the NASTIER corruption, which
    survives the normalisation guard and is caught only by detailed balance and
    the full-space gate.
    """
    js, ks, mult = classes(n, h, drop=drop)
    pi = pi_label(n, q, h % 2)
    Pi = pi[js + ks]*(mult if multiplicity else 1.0)
    if renormalise:
        Pi = Pi/Pi.sum()
    return Pi


# ------------------------------------------------------------- the pair chain
def pair_layer_matrix(n, q, h, dp=None, per_class_density=False, drop=None):
    """ `L[C, C']` for query-row weight `h`: the lumped one-layer kernel.

    Row-stochastic on the parity block, `(h+1)(n-h+1)/2`-ish states.  `dp` is
    `matching_dp(n, q)`, passed in because one DP serves every `h`.

    `per_class_density=True` is the second Class-1 corruption -- it divides
    each entry by the destination multiplicity, i.e. reports the per-label
    density where the mass belongs.  Row sums then leave `1` and
    `assert_lumping` fires at once.
    """
    if dp is None:
        dp = matching_dp(n, q)
    g = n - h
    js, ks, mult = classes(n, h, drop=drop)
    idx = {(int(j), int(k)): i for i, (j, k) in enumerate(zip(js, ks))}
    L = np.zeros((len(js), len(js)))
    for i, (j, k) in enumerate(zip(js, ks)):
        f = dp[(int(j), h - int(j), int(k), g - int(k))]
        for jp in range(f.shape[0]):
            for kp in range(f.shape[1]):
                t = idx.get((jp, kp))
                if t is not None and f[jp, kp] != 0.0:
                    L[i, t] = f[jp, kp]
    if per_class_density:
        L = L/mult[None, :]
    return L


# ------------------------------------------------------------ the shell chain
def _dfact(k):
    """ `k!!` for odd `k`, with `(-1)!! = 1`.  Exact integer. """
    if k <= 0:
        return 1
    out = 1
    for i in range(k, 0, -2):
        out *= i
    return out


def shell_layer_matrix(n, q):
    """ `W[h, h']`: the `(n+1)`-state weight chain, from a SECOND derivation.

    This is the `h = 0` pair chain -- for the extremal row `b = 0` the
    stabiliser is all of `S_n`, the classes collapse to `|a|` alone, and the
    chain is `O(n)` states.  It is NOT computed that way here, deliberately.
    `PATTERN.md` section 1.3's "agreement on an empty overlap is not agreement"
    has a sibling: agreement between two names for one computation is not
    agreement either.  So:

        u = number of pairs of the matching whose two sites disagree.  It is
        conserved by the layer, and every OTHER pair is refreshed to `11` with
        probability `r`.  Hence  h' = u + 2 Binom(n/2 - u, r).

        P(u | h) = C(h,u) C(n-h,u) u! (h-u-1)!! (n-h-u-1)!! / (n-1)!!

    -- choose which `u` ones and which `u` zeros are in disagreeing pairs,
    match them, and pair the rest within their own value.  Exact integers, one
    correctly-rounded division; `sum_u P(u|h) = 1` is asserted, which is a real
    check on the count and not a tautology.

    Nothing here mentions `(j, k)`, the DP, or `_contrib`.  The two routes
    share `gate_weights` and nothing else, so `phase13.py::shell` comparing
    them is a genuine cross-check of the combinatorics.
    """
    from scipy.stats import binom
    p, r = K_.gate_weights(q)
    tot = _dfact(n - 1)
    W = np.zeros((n + 1, n + 1))
    for h in range(n + 1):
        g = n - h
        pu = np.zeros(min(h, g) + 1)
        for u in range(min(h, g) + 1):
            if (h - u) % 2:
                continue
            pu[u] = (comb(h, u)*comb(g, u)*factorial(u)
                     * _dfact(h - u - 1)*_dfact(g - u - 1))/tot
        if abs(pu.sum() - 1.0) > 1e-12:
            raise AssertionError(
                f'the disagreeing-pair counts at n={n}, h={h} sum to '
                f'{pu.sum():.16g}, not 1 -- the matching count is wrong')
        for u, w in enumerate(pu):
            if w == 0.0:
                continue
            m = n//2 - u
            i = np.arange(m + 1)
            W[h, u + 2*i] += w*binom.pmf(i, m, r)
    return W


#: The largest `n` at which `shell_reference` returns EVERY even class as a
#: positive float64.  Measured (`support_audit.py::stage_shell`): the first
#: class is lost at `n = 538`, and by `n = 1024` only 422 of 513 survive.  Past
#: this size `Pi[k]` for the largest `k` is genuinely below the double range --
#: `Pi[n] = 1/Z ~ 2 q^{-2n}` -- so this is a REPRESENTATION ceiling, not a
#: formation bug, and it cannot be fixed by reordering.  What CAN be fixed by
#: reordering is everything below it; see the docstring.
SHELL_REFERENCE_COMPLETE_TO = 536


def shell_reference(n, q, multiplicity=True, renormalise=False):
    """ `Pi[k] = C(n,k) pi(k)` on the even-parity block.  `b = 0` has `|b| = 0`,
    so the block is the even one; the odd block is a different chain with a
    different reference (`A7`).

    **FORMED AS ONE BIG-INTEGER DIVISION, NOT AS A PRODUCT OF TWO FLOATS**, and
    the difference is 216 classes at `n = 1024`.  `Pi[k]` is a probability over
    `k` and is `O(1/n)` near its mode; its FACTOR `pi(k) = (q+1)^(n-k)(q-1)^k/Z`
    is a per-label probability and is `~q^{-2n}`.  So `pi` underflows float64
    hundreds of sizes before `Pi` does, and multiplying an underflowed `pi` by
    `C(n,k)` gives `0.0` for a class whose true mass is `1e-3`.  Measured on the
    superseded formation at `n = 1024`: 307 of 513 even classes returned exactly
    `0.0`, and the 206 survivors carried up to **11% relative error** from
    subnormal `pi`.  `shell_curve`'s `keep = Pi > 0` then silently drops the
    zeros -- the same shape as audit F30 in `shared/`, arriving from underflow
    rather than from a tolerance, in this family's own code.

    **No published number moved.**  `support_audit.py::stage_shell` re-runs the
    anticoncentration curve at `n = 200, 512, 1024` under both formations and
    they agree to `2.2e-16` over `T <= 40`: the dropped classes sit `11`
    standard deviations out in the equilibrium weight distribution and carry
    `e^-60` of the dynamics, and the readout is at `k = 0`, far from them.  That
    is a MEASUREMENT, not a reassurance -- it licenses the `k = 0` readout and
    nothing else.  **Any readout that maxes over classes** (`eps_r` on this
    chain) **is not licensed above `SHELL_REFERENCE_COMPLETE_TO`**, because a max
    over a silently truncated class set is the F30 failure exactly; call
    `assert_shell_reference_complete` there.

    `multiplicity=False` is the deliberate Class-1 corruption `phase13.py::teeth`
    watches the guards fire on, and is left on the superseded formation on
    purpose: a corruption that also changed the arithmetic would be testing two
    things.
    """
    if not multiplicity:
        pi = pi_label(n, q, 0)
        mult = np.array([1.0 if k % 2 == 0 else 0.0 for k in range(n + 1)])
        Pi = pi*mult
    else:
        Z = ((2*q)**n + 2**n)//2          # the even block's normaliser
        Pi = np.zeros(n + 1)
        for k in range(0, n + 1, 2):
            Pi[k] = (comb(n, k)*(q + 1)**(n - k)*(q - 1)**k)/Z
    if renormalise:
        Pi = Pi/Pi.sum()
    return Pi


def assert_shell_reference_complete(n, Pi, what='shell chain'):
    """ Every even class is present, or refuse.

    `CONVENTIONS.md` section 6: validity is a code state, and a route outside
    its declared range raises.  The declared range here is
    `SHELL_REFERENCE_COMPLETE_TO`, measured rather than derived, and this is the
    gate for the readouts that need it -- anything taking a max or an argmax
    over classes.  It is NOT called by `shell_curve`, which reads `k = 0` only
    and is verified unaffected at `n = 1024`.
    """
    want = n//2 + 1
    got = int(np.count_nonzero(np.asarray(Pi, float) > 0.0))
    if got < want:
        raise AssertionError(
            f'the {what} reference at n={n} has {got} positive classes out of '
            f'{want}: {want - got} have underflowed float64 and `Pi > 0` will '
            f'drop them. A max over classes is then a max over a SUBSET, and '
            f'the classes lost are the smallest-pi ones -- where the ratio is '
            f'largest. This route is complete only to '
            f'n = {SHELL_REFERENCE_COMPLETE_TO}.')
    return got


# ------------------------------------------------------------------- the gates
def assert_lumping(L, Pi, mult, n, tol=1e-12, what='pair chain'):
    """ The four structural guards, run before any number is read off `L`.

    Each is here because it catches something the others do not; the pairing of
    guard to failure is recorded in `phase13.py::teeth`, which corrupts the
    route on purpose and reports which guard fires.

      1. `sum_C m(C) == 2^(n-1)`  -- the classes tile the parity block.  Catches
         a dropped or double-counted orbit, which is a DIFFERENT bug from a
         dropped multiplicity (auditor Class 1).
      2. `L 1 == 1`               -- mass coordinates.  Catches a per-class
         DENSITY transition standing in for a mass one.
      3. `sum_C Pi[C] == 1`       -- catches a reference built without `m`.
      4. `Pi L == Pi` and detailed balance `Pi[C] L[C,C'] = Pi[C'] L[C',C]`
                                  -- the only guards that survive a wrong `Pi`
         that has been renormalised to sum to 1, which is the corruption the
         normalisation check cannot see.
    """
    fails = []
    if abs(mult.sum() - 2.0**(n - 1)) > 1e-6*2.0**(n - 1):
        fails.append(f'sum_C m(C) = {mult.sum():.10g}, want 2^(n-1) = '
                     f'{2.0**(n-1):.10g}')
    d = float(np.abs(L.sum(axis=1) - 1.0).max())
    if d > tol:
        fails.append(f'row sums of L off 1 by {d:.3e}')
    d = float(abs(Pi.sum() - 1.0))
    if d > tol:
        fails.append(f'sum_C Pi[C] off 1 by {d:.3e}')
    d = float(np.abs(Pi @ L - Pi).max()/Pi.max())
    if d > tol:
        fails.append(f'Pi is not stationary for L: rel {d:.3e}')
    F = Pi[:, None]*L
    d = float(np.abs(F - F.T).max()/np.abs(F).max())
    if d > tol:
        fails.append(f'detailed balance fails: rel {d:.3e}')
    if fails:
        raise AssertionError(f'{what} (n={n}): ' + '; '.join(fails))
    return True


def lumping_residuals(L, Pi, mult, n):
    """ The same five quantities as numbers rather than an exception, so a
    corruption run can report WHICH guard fired and by how much. """
    F = Pi[:, None]*L
    return dict(cover=float(mult.sum()/2.0**(n - 1) - 1.0),
                rowsum=float(np.abs(L.sum(axis=1) - 1.0).max()),
                pisum=float(abs(Pi.sum() - 1.0)),
                stationary=float(np.abs(Pi @ L - Pi).max()/Pi.max()),
                balance=float(np.abs(F - F.T).max()/max(np.abs(F).max(),
                                                        1e-300)))


#: Both drift forms are compared against this.  It is the same `1e-12` as
#: `assert_lumping`'s and that is deliberate: the drift is not a new property,
#: it is guards 3 and 4 read in a different norm (see `assert_no_drift`), so a
#: different constant would be a second opinion about the same thing.
DRIFT_TOL = 1e-12


def drift_residuals(drift, curve, depths):
    """ `(abs, rel)`: the two forms of the pre-projection drift, worst over
    depth.  `curve[i] = max_C |u|` at `depths[i]`, which `pair_curve` already
    has, so this costs nothing.

    THEY ARE NOT INTERCHANGEABLE AND THE MANAGER'S BRIEF FOR C18 ASSUMED THEY
    WERE -- my own report put the two facts in adjacent bullets and invited it.
    Measured, `n = 8`, `q = 2`, same-sign:

      abs = max_T |<Pi,u_T>|          amplified by `1/Pi[start]` relative to
                                      `lumping_residuals['stationary']`, which
                                      divides by `Pi.max()`.  DECAYS with the
                                      deviation: `8.0e-1` at `T=1` on C3,
                                      `8.5e-13` by `T=49`.  Meaningful only if
                                      the depth set reaches shallow depth --
                                      which is why it is taken as a max over
                                      the depths run, not per depth.
      rel = max_T |<Pi,u_T>|/max|u_T| flat on a GROSS corruption (C3: `8.6e-1`
                                      at `T=1`, `3.6e-1` at `T=80`) and merely
                                      slow-decaying on a small one (a factor
                                      `60` over 120 depths where `abs` falls by
                                      `5.7e11`), so it is the form that still
                                      works for a route reading only deep
                                      depths.  It gives up part of the
                                      `1/Pi[start]` amplification in exchange.

    So they are sensitive in complementary depth windows and both are returned.
    `tests/test_drift_guard.py::test_neither_drift_form_can_replace_the_other`
    pins one case of each direction -- an `eps` only `abs` sees, and a depth at
    which only `rel` is still above tolerance -- with a clean control for both.
    """
    a = r = 0.0
    for i, T in enumerate(depths):
        d = abs(float(drift[T]))
        a = max(a, d)
        m = abs(float(curve[i]))
        r = max(r, d/m if m > 0.0 else 0.0)
    return a, r


def assert_no_drift(drift, curve, depths, what='pair chain', tol=DRIFT_TOL):
    """ The propagated-mass normalisation guard, taken where it is still alive.

    WHAT THIS CAN FIRE ON, measured rather than asserted (`PATTERN.md` 0.8
    rule 4; audit C18/F32/F33).  `n = 8`, `q = 2`, same-sign, worst over query
    rows `h = 0..8` and `T = 1..80`, on `phase13.stage_teeth`'s own corruptions:

      | case                                   |   abs   |   rel   |
      | C0 clean (THE CONTROL)                 | 7.8e-16 | 6.3e-16 |
      | C1 reference without `m(C)`            | 4.4e-01 | 2.8e-01 |
      | C2 per-class density transition        | 8.5e-01 | 3.0e-01 |
      | C3 `m(C)` dropped AND renormalised     | 8.0e-01 | 8.6e-01 |
      | C4 one orbit dropped                   | 4.9e-01 | 1.9e-01 |

    and a planted stationarity violation of size `eps` moved onto the start
    class at `h = 8` (`Pi[start] = 3.04e-5`, `Pi.max() = 6.21e-1`), where the
    point is the NORM and not the property:

      | eps   | stationary | balance |  abs    |  rel    |
      | 1e-6  |  4.9e-11   | 6.7e-11 | 1.0e-06 | 4.3e-07 |
      | 1e-9  |  4.9e-14 * | 6.7e-14 *| 1.0e-09 | 4.4e-10 |     * PASSES 1e-12

    WHAT IT CANNOT FIRE ON, by construction, so nobody reads its silence as
    more than it is.  `<Pi, u_0> = 1 - sum_C Pi[C]` and
    `<Pi, L^t u_0> = <Pi L^t, u_0>`, so this is identically zero whenever
    `sum_C Pi[C] = 1` (guard 3) and `Pi L = Pi` (guard 4) hold EXACTLY.  It is
    those two guards read dynamically and weighted by `1/Pi[start]`; it adds a
    norm, not a property.  Taken AFTER the reprojection it adds neither --
    there it is `(sum_C Pi[C] - 1)(1 - <Pi,u>)`, which is guard 3 rescaled.

    THE FALSE-ALARM CONTROL, because a guard that fires on a correct route at
    a size nobody has tried is the other way to lose.  Clean pair chain, worst
    over every query-row weight, `T = 1..16`, at the sizes `anticon.py` runs:

      | n  | drift_abs | drift_rel |
      | 16 |  1.8e-15  |  1.7e-16  |
      | 32 |  3.9e-15  |  1.6e-16  |
      | 64 |  7.5e-15  |  1.5e-16  |

    `drift_abs` grows about linearly (`~1.2e-16 * n`), `drift_rel` does not.
    Extrapolated, `abs` reaches `1e-12` near `n ~ 8500` -- so the tolerance has
    roughly a factor 8 of headroom at `n = 1024` and IS NOT VERIFIED above
    `n = 64`.  If a route ever takes the pair chain past that, re-measure this
    column before trusting the pass; `rel` is the form that does not care.

    Verified range: `n = 8` for the corruption and planted tables, `q = 2`,
    same-sign, `T <= 80`, plus `T <= 600` for the clean control at `n = 8`
    (where `max|u|` reaches `5.9e-145` without a roundoff floor, so `rel` stays
    at `~1e-16`; this gauge has no additive floor because nothing is subtracted
    after the initial condition) and `n <= 64` for the table just above.
    Nothing here is checked at another `q` or in the mixed sector.
    """
    a, r = drift_residuals(drift, curve, depths)
    if max(a, r) > tol:
        raise AssertionError(
            f'{what}: the propagated mass leaves 1 before the reprojection -- '
            f'max_T |<Pi,u>| = {a:.3e}, max_T |<Pi,u>|/max|u| = {r:.3e}, '
            f'tolerance {tol:.1e}. `<Pi,u>` is identically zero when '
            f'sum_C Pi[C] = 1 and Pi L = Pi, so one of those is false in the '
            f'norm this readout actually uses -- which is 1/Pi[start] times '
            f'sharper than the Pi.max()-relative residual `assert_lumping` '
            f'checks. Do NOT take this sum after the reprojection: there it is '
            f'(sum_C Pi[C] - 1)(1 - <Pi,u>) and cannot fail (audit C18/F32).')
    return a, r


# ------------------------------------------------------------------- the run
def run(L, Pi, start, depths, reproject=True):
    """ `{T: u}` in the RATIO gauge, plus the pre-projection drift.

    `u[C] = P[C]/Pi[C] - 1`, propagated as `u <- L u`.  That is the FUNCTION
    direction and it is legitimate here only because the chain is reversible
    (guard 4 above): `P' = P L` with `P = Pi(1+u)` gives
    `u' = (Pi L)^-1-weighted ... = L u` exactly when `Pi[C] L[C,C'] =
    Pi[C'] L[C',C]`.  Read that as a dependency, not a convenience -- on a
    non-reversible lumped chain this line is wrong and nothing in the output
    says so.

    Returns `(curves, drift)` where `drift[T]` is `<Pi, u>` BEFORE the
    projection at depth `T`.  That number is the auditor's `sum_C P[C] = 1`
    guard: after projecting it is identically zero and tells you nothing, so it
    is reported from the one place it still carries information.
    """
    depths = sorted(set(int(t) for t in depths))
    u = -np.ones(len(Pi))
    u[start] += 1.0/Pi[start]
    out, drift = {}, {}
    for t in range(1, depths[-1] + 1):
        u = L @ u
        drift[t] = float(Pi @ u)
        if reproject:
            u = u - (Pi @ u)
        if t in depths:
            out[t] = u.copy()
    return out, drift
