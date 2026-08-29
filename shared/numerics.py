#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Family-independent numerics: arithmetic that is delicate for reasons having
nothing to do with which circuit family is being studied.

Two things so far, and they are two answers to one problem: **these quantities
span hundreds of nats**.  The mixed sector's stationary measure underflows
float64 above n ~ 530, the all-zeros overlap is `e^{-O(N)}`, and the amplitude a
label reads sits O(N) nats below the top of its own row.

    log_matmul               carry the history in logs
    symmetrise_reversible    build the symmetrised gauge without ever forming
                             the ratio of two such numbers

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
and `symmetrise_reversible` checks reversibility, which upstream assumes from
context that does not travel.  `assert_reconstructed_row` is not from upstream
at all -- it is this repo's correctness audit, and it is unvalidated.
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
def symmetrise_reversible(K, tol=1e-12):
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

    REVERSIBILITY IS CHECKED, not assumed: if `K_ij > 0` while `K_ji = 0` the
    geometric mean silently returns a symmetric matrix that is not similar to
    `K`, and its spectrum is simply a different set of numbers.
    """
    K = np.asarray(K, float)
    if K.ndim != 2 or K.shape[0] != K.shape[1]:
        raise ValueError('K must be square')
    live, liveT = K > tol, K.T > tol
    if (live != liveT).any():
        i, j = np.argwhere(live != liveT)[0]
        raise ValueError(
            f'K is not reversible: K[{i},{j}] = {K[i, j]:.3e} but '
            f'K[{j},{i}] = {K[j, i]:.3e}. The geometric mean would still '
            f'return a symmetric matrix, and its spectrum would not be K\'s.')
    return np.sqrt(np.maximum(K*K.T, 0.0))


def assert_reconstructed_row(row, tol=1e-9):
    """ A row that came back from a symmetrised solve must still be a measure.

    The **positive** companion to a measured size ceiling, proposed by the
    correctness audit (Class 2).  A ceiling is a remembered number, stated per
    family, that goes stale when the readout changes; this needs nothing
    remembered.  Tail noise from an ill-conditioned similarity is
    sign-indefinite and does not sum to one, and both properties break before
    the value being read looks wrong.

    **Unvalidated.**  It has not yet been run against a case where the noise is
    known to appear, because the object that noise happens on -- a lumped size
    chain reaching `n ~ 200` -- does not exist in this repo yet; it is family
    code and is still to be ported.  Treat a pass as "not yet refuted".

    The third check the audit proposes -- that the tail amplitude sits above
    the induced floor `eps_mach * kappa(D^{1/2}) * ||row||`, computed from the
    *measured* dynamic range of the lumped measure -- is deliberately absent:
    it needs the lumped multiplicities, which are family data.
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
