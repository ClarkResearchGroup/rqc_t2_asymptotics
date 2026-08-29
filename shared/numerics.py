#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Family-independent numerics: arithmetic that is delicate for reasons having
nothing to do with which circuit family is being studied.

Four things so far, and they are four answers to one problem: **these quantities
span hundreds of nats**.  The mixed sector's stationary measure underflows
float64 above n ~ 530, the all-zeros overlap is `e^{-O(N)}`, and the amplitude a
label reads sits O(N) nats below the top of its own row.

    log_matmul               carry the history in logs
    symmetrise_reversible    build the symmetrised gauge without ever forming
                             the ratio of two such numbers
    kolmogorov_residual      is this chain reversible, exactly, without pi
    amplitude_bound          may this entry of an eigenvector be believed

Done naively, the first is either 50x too slow or quietly wrong and the second
multiplies each entry's absolute error by up to 1e38.  Both failure modes are
documented below rather than left for the next person to rediscover.

WHY THIS IS SHARED CODE AND NOT PM CODE.  Upstream it is a private helper
`_log_matmul` inside `tools/fast_architectures.py`, a 1165-line module about the
three "fast" architectures (PCG, PB, PBFE) whose docstring is entirely about
perfect matchings.  Nothing in the function knows what a matching is: it is
`log(exp(A) @ exp(B))` with an underflow guard.  Leaving it there would mean
every later family re-deriving the balancing step -- which is the step that is
easy to omit and impossible to notice omitting.  `CONVENTIONS.md` section 2
lists this as one of three imports that need surgery on the way in; this module
is that surgery.

WHAT IS DELIBERATELY NOT HERE.  Upstream's neighbouring `_log_double_factorial`
is the log of `(n-1)!!`, the count of perfect matchings -- that is the PM
family's combinatorics wearing a numerics costume, and it belongs in
`families/perfect_matching/`.  Sharing a file upstream is not evidence of a
shared concern.

THREE HAZARDS THIS MODULE EXISTS TO DOCUMENT, all of them measured upstream and
all of them producing *plausible* wrong numbers rather than errors:

1. **Balancing is not optional** -- see `log_matmul`.  Omitting it moved a
   measured curve by 2e-6 at N=2000 while every value still looked reasonable.
2. **A cell that underflows is lost, not merely imprecise.**  `log_matmul`
   raises rather than returning a quietly-wrong matrix; `log_matmul_exact` is
   the slow route the caller falls back to.
3. **Reducing along axis 0 of a C-ordered array is the slow axis**, where numpy
   sums naively rather than pairwise.  In float32 that loses ~n_terms*eps --
   measured 8e-3 relative at N=16 and 0.25 at N=20, *moving a threshold
   crossing by 20 layers while every value still looked entirely plausible*.
   This is a property of numpy's reduction order, not of the mathematics, so it
   reappears in any port that reads a symmetrised basis at reduced precision.
   Hence the float64 requirement below: it is a guard, not fastidiousness.

A FOURTH, for anyone who adds a convolution here: use **direct** convolution,
not FFT.  An FFT convolution sprays roundoff at 1e-15 across the whole plane,
and in a log-domain setting that is indistinguishable from a genuine tiny
coefficient -- the exact thing these routines are built to preserve.

PROVENANCE.  `log_matmul` is adapted from `_log_matmul` in
`tools/fast_architectures.py` and `symmetrise_reversible` from the `symmetrise`
step of `strong_pcg/fastchains.py`, both in `graph_t2_simplified` (read-only).
Adapted, not copied: both are lifted out of family-specific modules; the
`log_matmul` raise now has a working fallback in the same file instead of a
docstring telling the caller to write one; the dtype guard is new here (upstream
carries the float32 measurement in a test file that the function never sees);
and `symmetrise_reversible` checks reversibility -- Kolmogorov's criterion via
a spanning-forest potential -- which upstream assumes from context that does not
travel.  `kolmogorov_residual`, `amplitude_bound` and `assert_row_is_a_measure`
are not from upstream at all: they are this repo's correctness audit, and all
three are validated in the refuted direction by `tests/test_numerics.py`
(a cyclic-bias chain and a birth--death surrogate, both the auditor's).
"""

import numpy as np

#: Default underflow guard, in nats.  A cell whose inner sum underflowed is
#: tolerated only if it provably sits at least this far below its own row's
#: maximum, where the next log-sum-exp discards it regardless.  700 is roughly
#: the float64 exponent range, so this says "harmless by a full dynamic range".
GUARD_NATS = 700.0

#: log(smallest positive float64) ~ -708.  The point below which exp() is zero.
_LOG_TINY = np.log(np.finfo(float).tiny)


def _require_float64(name, A):
    """ Reject reduced precision at the door.

    Not fastidiousness: hazard 3 of the module docstring is a float32 reduction
    that moved a threshold crossing by 20 layers while every intermediate value
    looked plausible.  A caller who genuinely wants float32 can say so by
    casting up and back, which at least leaves a mark in the diff.
    """
    A = np.asarray(A)
    if A.dtype != np.float64:
        raise TypeError(
            f'{name} is {A.dtype}, and this module is float64-only. Naive '
            'reduction along a C-ordered slow axis in float32 loses '
            '~n_terms*eps -- measured 8e-3 relative at N=16 and 0.25 at N=20, '
            'which moved a threshold crossing by 20 layers with every value '
            'still looking plausible. Cast explicitly if you mean it.')
    return A


def logsumexp(A, axis=None):
    """ log(sum(exp(A))), all-`-inf` slices included, in pure numpy.

    Exists so this module has no scipy dependency in its inner loop and so the
    all-`-inf` case is handled once.  A slice that is entirely `-inf` is an
    impossible transition, and the answer is `-inf`; the naive `max`-shift
    formula returns `nan` there, which then poisons every neighbour it touches.
    """
    A = _require_float64('logsumexp input', A)
    m = np.max(np.where(np.isfinite(A), A, -np.inf), axis=axis, keepdims=True)
    m0 = np.where(np.isfinite(m), m, 0.0)
    with np.errstate(invalid='ignore'):
        s = np.sum(np.where(np.isfinite(A), np.exp(A - m0), 0.0), axis=axis,
                   keepdims=True)
    # An all-`-inf` slice contributes nothing to `s`, so `s` is exactly 0 and
    # `log(0) + 0` is `-inf`.  No special case is needed, and adding one would
    # hide the fact that the shift is what makes it work.
    with np.errstate(divide='ignore'):
        out = np.log(s) + m0
    if axis is None:
        return float(out.reshape(()))
    return np.squeeze(out, axis=axis)


def log_matmul_exact(A, B):
    """ `log(exp(A) @ exp(B))` by a per-cell log-sum-exp. The reference route.

    O(n^3) calls to `exp` and `log`, which is what makes it the *reference*
    rather than the production path: upstream measured one PCG layer at N=2000
    taking 34 s this way, against ~50x faster for `log_matmul`.  Its virtue is
    that it has no underflow story at all -- each cell is shifted against its
    own maximum -- so it is both the fallback when `log_matmul` refuses and the
    oracle `log_matmul` is tested against.

    Forbidden transitions arrive as `-inf` and must leave as `-inf` without
    poisoning their neighbours; that is `logsumexp`'s job here.
    """
    A = _require_float64('A', A)
    B = _require_float64('B', B)
    if A.shape[1] != B.shape[0]:
        raise ValueError(f'shapes {A.shape} and {B.shape} do not contract')
    out = np.empty((A.shape[0], B.shape[1]))
    for i in range(A.shape[0]):
        out[i] = logsumexp(A[i][:, None] + B, axis=0)
    return out


def log_matmul(A, B, guard=GUARD_NATS, fallback=False):
    """ `log(exp(A) @ exp(B))`, i.e. `out[i,k] = logsumexp_j (A[i,j]+B[j,k])`,
    as ONE BLAS product instead of one log-sum-exp per cell.

    Factoring the row maxima out of `A` and the column maxima out of `B` leaves
    two matrices whose entries are all <= 1, so the O(n^3) part becomes a GEMM
    and only O(n^2) exponentials remain.  Measured ~50x at N >= 1000.

    **BALANCING IS NOT OPTIONAL.**  `A[i,j] + B[j,k]` is invariant under
    `A[i,j] += s[j]`, `B[j,k] -= s[j]`, and without choosing `s` the two factors
    peak at different `j`: every term of the inner sum is then small and the
    sub-dominant ones underflow.  Measured at N=2000, unbalanced loses entries
    outright and moves the curve by 2e-6; balanced holds it to 1e-13.  This is
    the line that is easy to drop and impossible to notice having dropped --
    the result stays smooth, stays monotone, and is wrong in the sixth digit.

    **THE GUARD.**  A cell whose scaled sum underflows to zero is not merely
    imprecise, it is *lost* -- and losing far-down entries has broken a PCG
    chain before, because row 0 sits O(N) nats below the top and still feeds the
    tracked amplitude.  Every term of the inner sum is <= 1, so such a cell is
    bounded above by `a[i] + b[k] + log(n_j) - 708`; this asserts that bound
    lies at least `guard` nats below the row's own maximum, where the next
    log-sum-exp discards it anyway.  If it does not, this raises rather than
    returning a quietly wrong matrix.

    `fallback=True` reroutes a refused product through `log_matmul_exact`
    instead of raising.  It is **opt-in on purpose**: the fallback is ~50x
    slower, so silently taking it turns a 2-second sweep into a 100-second one
    and the 120s cap into a mystery.  Say `fallback=True` when correctness at
    unknown cost is what you want.

    Parameters
    ----------
    A, B : float64 arrays, `-inf` allowed (a forbidden transition).
    guard : nats of slack demanded of any underflowed cell.
    fallback : reroute through the exact route instead of raising.
    """
    A = _require_float64('A', A)
    B = _require_float64('B', B)
    if A.shape[1] != B.shape[0]:
        raise ValueError(f'shapes {A.shape} and {B.shape} do not contract')

    fa, fb = np.isfinite(A), np.isfinite(B)
    # Balance the j-dependent split BEFORE taking any maxima.  See above.
    with np.errstate(invalid='ignore'):
        amax_j = np.where(fa, A, -np.inf).max(axis=0)
        bmax_j = np.where(fb, B, -np.inf).max(axis=1)
    shift = np.where(np.isfinite(amax_j) & np.isfinite(bmax_j),
                     (bmax_j - amax_j)/2, 0.0)
    A = A + shift[None, :]
    B = B - shift[:, None]

    a = np.where(fa, A, -np.inf).max(axis=1)      # per row of A
    b = np.where(fb, B, -np.inf).max(axis=0)      # per column of B
    a0 = np.where(np.isfinite(a), a, 0.0)
    b0 = np.where(np.isfinite(b), b, 0.0)
    At = np.where(fa, np.exp(A - a0[:, None]), 0.0)
    Bt = np.where(fb, np.exp(B - b0[None, :]), 0.0)

    P = At @ Bt
    with np.errstate(divide='ignore', invalid='ignore'):
        out = np.log(P) + a0[:, None] + b0[None, :]
    dead = ~np.isfinite(a)[:, None] | ~np.isfinite(b)[None, :]
    out[~(P > 0)] = -np.inf
    out[dead] = -np.inf

    # Every term of the inner sum that underflowed contributed at most `tiny`,
    # so the absolute error in P is at most n_j*tiny.  A cell is suspect when
    # that could move it by more than ~1e-9 relative -- which covers cells lost
    # outright (P == 0) AND cells that merely shed sub-dominant terms.  The
    # second kind is why a dead-cell-only check is not enough: at N=2000 those
    # differ from the exact route by up to 1.2 nats.
    n_j = max(A.shape[1], 1)
    suspect = (P <= n_j*np.finfo(float).tiny/1e-9) & ~dead
    if suspect.any():
        rowmax = np.where(np.isfinite(out), out, -np.inf).max(axis=1)
        ceiling = np.where(P > 0, out,
                           a0[:, None] + b0[None, :] + np.log(n_j) + _LOG_TINY)
        slack = (rowmax[:, None] - ceiling)[suspect]
        worst = float(slack.min()) if slack.size else np.inf
        if not (worst > guard):
            if fallback:
                return log_matmul_exact(A - shift[None, :], B + shift[:, None])
            raise ArithmeticError(
                f'log_matmul: a cell whose inner sum underflowed could sit '
                f'only {worst:.1f} nats below its row maximum, inside the '
                f'{guard:.0f}-nat guard -- the balanced GEMM is not safe here. '
                f'Pass fallback=True for the exact per-cell route (~50x '
                f'slower), or use log_matmul_exact directly.')
    return out


def log_matpow(A, t, guard=GUARD_NATS, fallback=False):
    """ `log(exp(A)**t)` for integer `t >= 1`, by repeated `log_matmul`.

    Deliberately NOT binary exponentiation.  Squaring reaches depth t in
    log2(t) products, but every depth history this project draws needs the
    intermediate depths anyway -- the deliverable is a curve against depth, not
    a single endpoint -- so the linear route is what the callers want and the
    squared one would be recomputed.  Kept as a loop so `t` steps cost `t`
    products and nothing is hidden.
    """
    if t < 1:
        raise ValueError('t must be >= 1; depth 0 is the identity, and its '
                         'log has -inf off the diagonal -- construct it '
                         'explicitly if that is what you want')
    out = _require_float64('A', A)
    for _ in range(t - 1):
        out = log_matmul(out, A, guard=guard, fallback=fallback)
    return out


# --------------------------------------------------------------- the gauges
def kolmogorov_residual(K, tol=1e-12):
    """ How far `K` is from reversible, in nats.  Exact, `O(n^2)`, no `pi`.

    Detailed balance `pi_i K_ij = pi_j K_ji` says exactly that
    `l_ij := log K_ij - log K_ji` is a **potential difference**
    `phi_j - phi_i` on the support graph, with `phi = log pi` up to one additive
    constant per connected component.  So: fix `phi` by a spanning forest (one
    pass, each edge used once), then measure `max |l_ij - (phi_j - phi_i)|` over
    EVERY supported pair.  Zero iff reversible.  This is Kolmogorov's cycle
    criterion -- a cycle's log-product is the sum of `l` around it, which
    telescopes to zero exactly when `l` is a gradient -- checked on all cycles
    at once by checking the non-tree edges.

    Note what the potential is: **`phi` is `log pi`, obtained without ever
    forming `pi`.** That is the same trick as `symmetrise_reversible` itself,
    for the same reason -- `pi` spans hundreds of nats and its ratios do not
    survive being formed.

    Returns `inf` when the SUPPORT pattern is already asymmetric: no potential
    exists there at all, and the residual would be `inf` termwise.

    WHY THIS AND NOT THE SUPPORT PATTERN.  The support check that used to stand
    here accepts every non-reversible chain whose support is symmetric, i.e.
    the generic one (correctness audit F16).  See
    `tests/test_numerics.py::test_symmetrise_refuses_a_cyclic_bias_chain` for
    the counterexample that was passing.
    """
    K = _asarray_square(K)
    live = K > tol
    if (live != live.T).any():
        return np.inf
    if not live.any():
        return 0.0
    with np.errstate(divide='ignore'):
        L = np.where(live, np.log(np.where(live, K, 1.0))
                     - np.log(np.where(live, K.T, 1.0)), 0.0)

    n = K.shape[0]
    phi = np.full(n, np.nan)
    for root in range(n):
        if not np.isnan(phi[root]):
            continue
        phi[root] = 0.0
        stack = [root]
        while stack:                       # spanning forest over the support
            i = stack.pop()
            nxt = np.flatnonzero(live[i] & np.isnan(phi))
            if nxt.size:
                phi[nxt] = phi[i] + L[i, nxt]
                stack.extend(nxt.tolist())
    return float(np.abs(L - (phi[None, :] - phi[:, None]))[live].max())


def _asarray_square(K):
    K = np.asarray(K, float)
    if K.ndim != 2 or K.shape[0] != K.shape[1]:
        raise ValueError('K must be square')
    return K


def symmetrise_reversible(K, tol=1e-12, rev_tol=1e-9):
    """ `S_ij = sqrt(K_ij K_ji)`: the symmetrised gauge, built WITHOUT `pi`.

    For a chain reversible against `pi`, the usual symmetrisation is
    `S = D^{1/2} K D^{-1/2}` with `D = diag(pi)`, and detailed balance
    (`pi_i K_ij = pi_j K_ji`) makes that exactly the geometric mean above.  The
    two are the same matrix and are not the same computation.

    WHY THE GEOMETRIC MEAN AND NOT `pi`.  `pi` spans `e^{-177}` at n=128, so
    forming `sqrt(pi_i/pi_j)` explicitly multiplies each entry's ABSOLUTE error
    by up to 1e38.  The condition number of the similarity is `e^{O(N)}`, and
    past `N ~ 200` a dense non-symmetric solve returns pure noise in the
    eigenvector tails -- which is exactly the part of the eigenvector that label
    amplitudes read.  A geometric mean of two probabilities cannot blow up, and
    `eigh` on the result is backward-stable.  So this is the constructive
    counterpart to the conditioning argument in `theory/numerics.tex`: that says
    the symmetrised form is ill-conditioned to *reach*; this is how to build it
    anyway.

    The other remedy for the same disease, for when the matrix is too big to
    form at all, is subspace iteration with Rayleigh-Ritz in the stationary
    inner product -- never forming the symmetrised matrix.  That one is a solver
    and belongs in `shared/solvers.py`.

    REVERSIBILITY IS CHECKED, not assumed -- and what is checked is
    **Kolmogorov's criterion** (`kolmogorov_residual`), not the support
    pattern.  If it does not hold, the geometric mean is still symmetric and is
    similar to nothing: its spectrum is simply a different set of numbers, and
    nothing downstream announces that.  The gate is validated in the refuted
    direction against a 4-state cyclic-bias chain from the correctness audit
    (F16), whose gap reads `0.4928` against a true `0.6` and whose top
    eigenvalue reads `0.8928` against a true `1`.

    `rev_tol` is in **nats** -- it bounds the residual of `log(K_ij/K_ji)`
    against a potential, so it is a relative tolerance on the transition
    probabilities.  `tol` is the separate question of which entries count as
    support at all.
    """
    K = _asarray_square(K)
    live, liveT = K > tol, K.T > tol
    if (live != liveT).any():
        i, j = np.argwhere(live != liveT)[0]
        raise ValueError(
            f'K is not reversible: K[{i},{j}] = {K[i, j]:.3e} but '
            f'K[{j},{i}] = {K[j, i]:.3e}. The geometric mean would still '
            f'return a symmetric matrix, and its spectrum would not be K\'s.')
    resid = kolmogorov_residual(K, tol=tol)
    if not (resid <= rev_tol):
        raise ValueError(
            f'K is not reversible: Kolmogorov residual {resid:.3e} nats '
            f'exceeds {rev_tol:.1e}. Its support is symmetric, so it looks '
            f'fine entry by entry, but log(K_ij/K_ji) is not a potential '
            f'difference and sqrt(K_ij K_ji) is therefore NOT similar to K. '
            f'A measured instance (audit F16) moves the spectral gap from '
            f'0.6 to 0.4928 and the top eigenvalue from 1 to 0.8928.')
    return np.sqrt(np.maximum(K*K.T, 0.0))


def amplitude_bound(u, i):
    """ `2 eps ||u|| / |u_i|`: the relative-error floor on entry `i` of a vector
    read out of the symmetrised gauge.  **A GATE, NEVER AN ERROR ESTIMATE.**

    `eigh` is backward-stable, so the computed top eigenvector carries an
    absolute perturbation of order `eps*||u||` spread over every entry.  An
    entry sitting `O(N)` nats below the vector's own norm is therefore read at
    relative accuracy `eps*||u||/|u_i|` -- nothing about the matrix is needed,
    only the vector that came back.  That is why this replaces a remembered
    per-family size ceiling: it needs nothing remembered and it is per-entry,
    which is the granularity the phenomenon actually has.

    VALIDATED, by the correctness audit (F17), on a reversible birth--death
    surrogate with `pi_h ~ C(N,h) 3^{N-h}` -- the same shape as a lumped shell
    chain and needing no family data.  Against the measured relative error at
    the extreme label it is within a factor 2.4 at `N = 60`, 4.6 at `N = 200`,
    1.8 at `N = 300`, and it refuses at `N = 400`.

    **Where the value it reports is worthless, and this is the whole caveat.**
    At `N = 400` it reports `7.4` where the truth is `3.4e17`, because `u_i` is
    itself noise there and the formula divides by it.  As a refusal that is
    harmless -- `7.4` is above every tolerance anyone would ask for -- and as an
    error bar it is wrong by seventeen orders of magnitude.  Use it only as
    `assert_amplitude_certified` uses it.

    TWO THINGS THE SAME EXPERIMENT SETTLED, because the older framing in this
    repo mis-locates the risk.  (1) The failure is in the **spectral** route,
    not the gauge: a propagated row `K^T(b,.)` through the same symmetrised
    gauge is accurate to `5.6e-17` at every size tested, at a bulk `b` and at
    the extreme one.  Only an eigenvector reads entries `O(N)` nats below its
    own norm.  (2) The recorded crossover `N ~ 200` is a property of **which
    entry is read**, not of `N`: the degradation is smooth and predicted
    entirely by `sqrt(pi_a)` against `eps*||u||`.
    """
    u = np.asarray(u, float)
    ui = abs(float(u[i]))
    if ui == 0.0:
        return np.inf
    return 2.0*np.finfo(float).eps*float(np.linalg.norm(u))/ui


def assert_amplitude_certified(u, i, rtol=1e-6):
    """ Refuse to report entry `i` of `u` when `amplitude_bound` exceeds `rtol`.

    Fails in the right direction: it declines to report an amplitude it cannot
    certify, rather than reporting one it cannot.  `rtol` is the accuracy the
    CALLER needs from that entry, so it belongs to the readout, not to this
    module -- there is deliberately no project-wide default beyond a loose one.
    """
    b = amplitude_bound(u, i)
    if not (b <= rtol):
        raise AssertionError(
            f'entry {i} of this eigenvector is certified only to relative '
            f'{b:.3e}, against the {rtol:.1e} asked for: it sits '
            f'{np.log(max(b, 1e-300)/(2*np.finfo(float).eps)):.0f} nats below '
            f'the vector\'s own norm, which is where eigh\'s backward-stable '
            f'perturbation lives. Read this amplitude by a history/propagation '
            f'route instead -- that one is exact to 5.6e-17 through the same '
            f'gauge (audit F17) -- or do not read it.')


def assert_row_is_a_measure(row, tol=1e-9):
    """ Non-negative and summing to one.  That is ALL this checks; see below.

    **RENAMED, and the old name was the bug.**  This was
    `assert_reconstructed_row`, proposed by the correctness audit as the
    positive companion to a measured size ceiling for a row coming back out of
    the symmetrised gauge.  The audit then validated it (F17) and found that on
    the natural reconstruction -- `pi = u^2` for the top eigenvector `u` of the
    symmetrised matrix -- **both clauses are identities**: `u^2 >= 0` by
    construction, and `eigh` returns `u` `l2`-normalised so `sum(u^2) = 1` by
    construction.  Measured at `N = 400` on the surrogate shell chain, the
    reconstructed amplitude at the extreme label was wrong by `3.4e17`, 172 of
    401 states were wrong by more than 1%, and this function passed.

    So it is not a weak guard against that route, it is a vacuous one, and the
    name `assert_reconstructed_row` promised a certificate it cannot supply.
    **The gate for the eigenvector route is `assert_amplitude_certified`.**

    Kept, under an honest name, because the two clauses do bind on routes that
    are not `u^2` -- a row assembled entrywise, a history propagated in the log
    domain and exponentiated, anything that renormalises at the end.  There a
    negative entry or lost mass is real evidence.
    """
    row = np.asarray(row, float)
    scale = float(np.max(np.abs(row)))
    if scale == 0.0:
        raise AssertionError('reconstructed row is identically zero')
    worst = float(row.min())
    if worst < -tol*scale:
        raise AssertionError(
            f'reconstructed row has a negative entry {worst:.3e} against scale '
            f'{scale:.3e}. A probability vector does not; sign-indefinite tail '
            f'noise from an ill-conditioned similarity does, and it is what '
            f'breaks first.')
    total = float(row.sum())
    if abs(total - 1.0) > tol:
        raise AssertionError(
            f'reconstructed row sums to {total!r}, not 1. The symmetrised '
            f'solve has lost mass; any amplitude read from it is not certified.')
