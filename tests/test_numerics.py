"""
Tier-1 tests for `shared.numerics`: the log-domain matrix product.

The gate here is the same shape as `test_kernels.py`'s -- two INDEPENDENT
routes agreeing.  The fast balanced GEMM is checked against the per-cell
log-sum-exp, which has no underflow story at all, and against a plain product
in linear space where that is representable.

Three of these tests pin the failure modes rather than the values, because all
three produce plausible wrong numbers rather than errors: an unbalanced product
that silently loses sub-dominant terms, a `-inf` that poisons its neighbours,
and a float32 reduction along a C-ordered slow axis.  A suite that only checked
values would pass with any of them present.
"""

from math import lgamma

import numpy as np
import pytest

from shared import numerics as nm


def _random_log(rng, m, k, spread=1.0):
    return rng.normal(scale=spread, size=(m, k))


# ------------------------------------------------- the two routes agree
def test_matches_linear_space_product(rng, tol):
    """ Where `exp` is representable, this IS the ordinary matrix product. """
    A, B = _random_log(rng, 7, 5), _random_log(rng, 5, 6)
    want = np.log(np.exp(A) @ np.exp(B))
    assert np.abs(nm.log_matmul(A, B) - want).max() < tol['exact']


def test_matches_exact_route_over_a_huge_dynamic_range(rng):
    """ 600 nats of spread: the regime the linear-space product cannot reach.

    exp(A) here is `inf` and exp(B) is 0 in float64, so the only two routes
    that exist are the two being compared.
    """
    A, B = _random_log(rng, 9, 9, spread=200.0), _random_log(rng, 9, 9, 200.0)
    fast, slow = nm.log_matmul(A, B), nm.log_matmul_exact(A, B)
    assert np.abs(fast - slow).max() < 1e-9


# ------------------------------------------------------ the failure modes
def test_balancing_is_what_makes_it_work():
    """ Pin the reason `log_matmul` balances, in the refuted direction.

    Construct the case the docstring describes: the two factors peak at
    different `j`, so an unbalanced scaling makes every term of the inner sum
    small.  The unbalanced computation, written out here, loses the entry
    outright; the balanced one gets it.  This is the line that is easy to drop
    and impossible to notice having dropped.
    """
    A = np.array([[0.0, -800.0]])
    B = np.array([[-800.0], [0.0]])
    # Truth: logsumexp(0-800, -800+0) = log(2) - 800.  Both terms are e^-800,
    # which is zero in float64, so an unbalanced scaling loses the cell
    # entirely; balancing moves both factors to e^-400 and recovers it.
    want = np.log(2.0) - 800.0
    assert abs(float(nm.log_matmul(A, B)[0, 0]) - want) < 1e-9

    # The unbalanced route: shift by row/column maxima only.
    a, b = A.max(axis=1), B.max(axis=0)
    with np.errstate(divide='ignore'):     # the underflow IS the point here
        naive = np.log(np.exp(A - a[:, None]) @ np.exp(B - b[None, :])) + a + b
    assert not np.isfinite(naive[0, 0]), (
        'the unbalanced route was expected to underflow to -inf here; if it '
        'no longer does, this test no longer pins anything')


def test_forbidden_transitions_stay_forbidden(rng):
    """ `-inf` in, `-inf` out, and no `nan` sprayed on the neighbours. """
    A = _random_log(rng, 4, 4)
    A[1, :] = -np.inf                      # row 1 of exp(A) is all zeros
    B = _random_log(rng, 4, 4)
    B[:, 2] = -np.inf                      # column 2 of exp(B) is all zeros
    out = nm.log_matmul(A, B)
    assert np.all(out[1, :] == -np.inf)
    assert np.all(out[:, 2] == -np.inf)
    assert not np.isnan(out).any()
    assert np.abs(out[0, 0] - nm.log_matmul_exact(A, B)[0, 0]) < 1e-9


def test_all_minus_inf_row_is_minus_inf_not_nan():
    assert nm.logsumexp(np.full(5, -np.inf)) == -np.inf
    got = nm.logsumexp(np.array([[-np.inf, -np.inf], [0.0, 0.0]]), axis=1)
    assert got[0] == -np.inf and abs(got[1] - np.log(2.0)) < 1e-15


def test_float32_is_refused():
    """ The dtype guard, pinned: hazard 3 of the module docstring.

    A float32 reduction along a C-ordered slow axis lost 0.25 relative at
    N=20 upstream and moved a threshold crossing by 20 layers with every value
    still looking plausible.  Refusing at the door is cheap; detecting it
    afterwards is not possible from the output.
    """
    A = np.zeros((3, 3), dtype=np.float32)
    with pytest.raises(TypeError, match='float64-only'):
        nm.log_matmul(A, A)


# ------------------------------------------------------------- the guard
#: A product in which one cell's inner sum underflows outright.  The two
#: factors peak at DIFFERENT `j` for that cell, which is the one thing
#: balancing cannot fix -- balancing chooses a single `j`-dependent split for
#: the whole matrix, and here the two cells of a row want opposite splits.
_LOST_CELL = (np.array([[0.0, -1000.0], [-1000.0, 0.0]]),
              np.array([[-1000.0, 0.0], [0.0, -1000.0]]))


def test_guard_raises_rather_than_returning_a_wrong_matrix():
    """ A lost cell inside the guard band must raise, not be returned.

    Note what the default guard does with this input: it does NOT raise,
    correctly, because the lost cell's true value is ~707 nats below its row's
    maximum, where the next log-sum-exp would discard it anyway.  That is the
    guard working, not failing.  Tripping it with a *natural* matrix is hard
    precisely because balancing is effective, so the raise path is exercised by
    widening the band instead -- which is what the parameter is for.
    """
    A, B = _LOST_CELL
    nm.log_matmul(A, B)                    # the default band is quiet here
    with pytest.raises(ArithmeticError, match='guard'):
        nm.log_matmul(A, B, guard=1e6)


def test_the_lost_cell_is_genuinely_lost():
    """ The premise of the test above, checked rather than assumed.

    If a numpy or BLAS change ever made this cell survive, the guard test would
    pass vacuously.  This asserts the input still has the defect it is chosen
    for: the fast route returns `-inf` where the exact route returns a finite
    number near log(2) - 1000.
    """
    A, B = _LOST_CELL
    fast, slow = nm.log_matmul(A, B, guard=0.0), nm.log_matmul_exact(A, B)
    assert fast[0, 0] == -np.inf
    assert abs(slow[0, 0] - (np.log(2.0) - 1000.0)) < 1e-9


def test_fallback_is_opt_in_and_correct():
    A, B = _LOST_CELL
    got = nm.log_matmul(A, B, guard=1e6, fallback=True)
    assert np.abs(got - nm.log_matmul_exact(A, B)).max() < 1e-9


# -------------------------------------------------------------- log_matpow
def test_matpow_is_repeated_multiplication(rng, tol):
    A = _random_log(rng, 5, 5)
    got = nm.log_matpow(A, 4)
    want = np.log(np.linalg.matrix_power(np.exp(A), 4))
    assert np.abs(got - want).max() < 1e-9
    assert np.abs(nm.log_matpow(A, 1) - A).max() < tol['exact']


def test_matpow_rejects_depth_zero():
    with pytest.raises(ValueError, match='depth 0'):
        nm.log_matpow(np.zeros((2, 2)), 0)


# ------------------------------------------------------------- the gauges
def _pm_kernel(sector, n=4, q=2):
    """ A real reversible chain to symmetrise: one perfect-matching layer. """
    from shared import kernels as K_
    N = 1 << n
    S = np.zeros((2,)*n + (N,))
    for b in range(N):
        S[tuple((b >> (n - 1 - i)) & 1 for i in range(n)) + (b,)] = 1.0
    S = K_.apply_layer(S, [[(0, 1), (2, 3)], [(0, 2), (1, 3)],
                           [(0, 3), (1, 2)]], q, sector)
    out = np.zeros((N, N))
    for a in range(N):
        out[:, a] = S[tuple((a >> (n - 1 - i)) & 1 for i in range(n))]
    return out


@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_symmetrised_gauge_preserves_the_spectrum(sector):
    """ `sqrt(K_ij K_ji)` IS `D^{1/2} K D^{-1/2}`, without touching `pi`.

    The check that matters is the spectrum, because the whole reason to
    symmetrise is to reach it with `eigh` instead of `eig`.
    """
    K = _pm_kernel(sector)
    S = nm.symmetrise_reversible(K)
    assert np.abs(S - S.T).max() == 0.0
    ev_sym = np.sort(np.linalg.eigvalsh(S))
    ev_raw = np.sort(np.linalg.eigvals(K).real)
    assert np.abs(ev_sym - ev_raw).max() < 1e-12


def test_symmetrise_refuses_a_one_way_transition():
    """ The geometric mean of a one-way transition is still symmetric -- and is
    then similar to nothing.  Silence is the whole risk, so it raises.

    This is the SUPPORT half of the check.  It is necessary and it is not
    sufficient; the next test is the case it used to miss.
    """
    K = np.array([[0.5, 0.5], [0.0, 1.0]])
    with pytest.raises(ValueError, match='not reversible'):
        nm.symmetrise_reversible(K)


#: Adam Auditor's F16 counterexample: a 4-state chain with full support and a
#: cyclic bias.  Row-stochastic, positive everywhere, and grossly
#: non-reversible -- Kolmogorov around `0 -> 1 -> 2 -> 0` gives 0.0360 forward
#: against 0.0040 backward.  The support pattern is symmetric, so the guard
#: that used to stand in `symmetrise_reversible` accepted it.
_CYCLIC_BIAS = np.array([[.10, .60, .10, .20],
                         [.20, .10, .60, .10],
                         [.10, .20, .10, .60],
                         [.60, .10, .20, .10]])


def test_the_cyclic_bias_chain_is_genuinely_non_reversible():
    """ The premise, checked rather than assumed -- and the reason the FIRST
    counterexample built for this failed to prove anything.

    Adam built a non-reversible BIRTH--DEATH chain first and got no spectral
    discrepancy at all, because a tridiagonal support graph is a TREE: it
    carries no cycle, so `log(K_ij/K_ji)` is a potential difference
    automatically and every such chain is reversible whatever its rates.  The
    property he wanted to violate was unreachable in the structure he chose.
    A counterexample needs a cycle of length >= 3.

    Standing lesson (his): after building a counterexample, verify it violates
    the hypothesis AND that the conclusion could have differed in the structure
    chosen.  A counterexample that passes is ambiguous between "the claim is
    true" and "this object could never have refuted it".
    """
    K = _CYCLIC_BIAS
    assert np.abs(K.sum(axis=1) - 1).max() < 1e-15 and K.min() > 0
    fwd = K[0, 1]*K[1, 2]*K[2, 0]
    bwd = K[0, 2]*K[2, 1]*K[1, 0]
    assert abs(fwd - 0.0360) < 1e-12 and abs(bwd - 0.0040) < 1e-12
    assert nm.kolmogorov_residual(K) > 2.0          # ~ log(9) nats around it

    # The tree case, pinned so nobody rebuilds the useless counterexample: a
    # birth--death chain is reversible no matter how asymmetric its rates are.
    bd = np.array([[0.1, 0.9, 0.0], [0.7, 0.1, 0.2], [0.0, 0.5, 0.5]])
    assert nm.kolmogorov_residual(bd) < 1e-14


def test_symmetrise_refuses_a_cyclic_bias_chain():
    """ The guard firing on the input that used to pass it (audit F16).

    Pinned with the spectra, because the point is not that a check now raises
    but that what it was letting through was WRONG: `sqrt(K.K^T)` is not
    similar to `K` here, and the numbers it returns are a plausible spectrum
    for a different chain.  The gap reads 0.4928 against a true 0.6, and even
    the top eigenvalue reads 0.8928 against a true 1 -- so a "spectral gap"
    read off it is not a spectral gap of anything.
    """
    K = _CYCLIC_BIAS
    with pytest.raises(ValueError, match='Kolmogorov residual'):
        nm.symmetrise_reversible(K)

    ev_raw = np.sort(np.abs(np.linalg.eigvals(K)))[::-1]
    ev_sym = np.sort(np.abs(np.linalg.eigvalsh(np.sqrt(K*K.T))))[::-1]
    assert abs(ev_raw[0] - 1.0) < 1e-12 and abs(ev_raw[1] - 0.6) < 1e-12
    assert abs(ev_sym[0] - 0.89282) < 1e-4 and abs(ev_sym[1] - 0.49282) < 1e-4


def test_row_is_a_measure_catches_noise_but_not_a_measure():
    nm.assert_row_is_a_measure(np.array([0.5, 0.25, 0.25]))
    with pytest.raises(AssertionError, match='negative entry'):
        nm.assert_row_is_a_measure(np.array([1.2, -0.2]))
    with pytest.raises(AssertionError, match='sums to'):
        nm.assert_row_is_a_measure(np.array([0.5, 0.4]))


# ------------------------------------------- Class 2: the eigenvector route
def shell_chain(N, r=3.0):
    """ Adam Auditor's F17 surrogate: a reversible birth--death chain on
    `h = 0..N` with `pi_h ~ C(N,h) r^{N-h}`.

    WHY THIS OBJECT AND NOT FAMILY DATA.  The symmetrised-gauge failure was
    recorded on the PM lumped shell chain, which does not exist in this repo,
    and two tasks were blocked waiting for it to be ported.  They were blocked
    on the wrong object: what the phenomenon needs is a lumped chain whose
    stationary measure spans `e^{-O(N)}` nats, and that is three lines of
    binomial coefficients.  Porting family code to validate a shared check is
    the wrong dependency direction.

    Transitions are Metropolis on nearest neighbours, so detailed balance holds
    by construction and the chain is exactly reversible -- `kolmogorov_residual`
    is asserted below at `1.1e-16`, which is also a live check that the F16
    gate does not false-positive on a real chain.
    """
    h = np.arange(N + 1)
    logpi = np.array([lgamma(N + 1) - lgamma(k + 1) - lgamma(N - k + 1)
                      + (N - k)*np.log(r) for k in h])
    K = np.zeros((N + 1, N + 1))
    for i in range(N + 1):
        for j in (i - 1, i + 1):
            if 0 <= j <= N:
                K[i, j] = 0.5*min(1.0, np.exp(logpi[j] - logpi[i]))
        K[i, i] = 1.0 - K[i].sum()
    pi = np.exp(logpi - logpi.max())
    return K, pi/pi.sum(), logpi


#: Sizes, and what the eigenvector route does at each.  The middle column is
#: the audit's F17 measurement of the relative error at `h = 0`; the last is
#: `amplitude_bound` there.
#:
#:      N      audit's rel. err     re-run here      bound (both)
#:     60          1.05e-12           9.03e-13        2.487e-12
#:    120          1.47e-10           3.27e-09        1.392e-08
#:    200          3.00e-04           1.17e-04        1.385e-03
#:    300          1.20e+02           1.24e+04        2.2e+02 / 2.2e+01
#:    400          3.44e+17           3.29e+16        7.4e+00 / 2.4e+01
#:
#: THE LAST TWO ROWS DO NOT REPRODUCE, and that is a finding rather than a
#: nuisance: the audit built `log C(N,h)` with `scipy.special.gammaln` and this
#: file uses `math.lgamma`, a last-ulp difference, and past the crossover both
#: the error and the bound move by orders of magnitude.  Where `u_0` is signal
#: the bound is reproducible to every digit; where `u_0` is noise, nothing about
#: it is.  So these tests assert PROPERTIES, not values -- above all the one
#: property a gate must have, that it never certifies an entry that is wrong.
_SIZES = (60, 120, 200, 300, 400)


def _reconstruction(N):
    K, pi, logpi = shell_chain(N)
    u = np.linalg.eigh(nm.symmetrise_reversible(K))[1][:, -1]
    rec = u**2/np.sum(u**2)
    return K, pi, logpi, u, rec


def test_the_surrogate_is_reversible_and_spans_hundreds_of_nats():
    """ The premises of everything below, and a live check that F16's new gate
    does not false-positive on a real reversible chain.

    The Kolmogorov residual accumulates along the spanning path, so it grows
    like `N*eps` -- 3.6e-15 at `N = 60`, 2.8e-14 at `N = 400`.  That is four
    to five orders of magnitude below `symmetrise_reversible`'s `rev_tol` and
    fourteen below the 2.2 nats of the cyclic-bias chain above, which is what
    makes the default tolerance a real separation rather than a fitted one.
    """
    for N in _SIZES:
        K, _, logpi = shell_chain(N)
        assert nm.kolmogorov_residual(K) < 1e-12, N
        assert logpi.max() - logpi.min() > 1.3*N, 'pi must span e^{-O(N)}'


def test_the_reconstruction_really_does_go_wrong():
    """ The premise, checked rather than assumed: `pi = u^2` out of the
    symmetrised gauge is accurate at `N = 60` and wrong by more than ten orders
    of magnitude at `N = 400`.

    Without this the next two tests are ambiguous between "the gate works" and
    "there was never anything to catch" -- the audit's own standing lesson,
    learned from a counterexample that could not have refuted anything.
    """
    bands = {60: (0, 1e-10), 120: (0, 1e-6), 200: (1e-8, 1e-2),
             300: (1.0, np.inf), 400: (1e10, np.inf)}
    for N in _SIZES:
        _, pi, _, _, rec = _reconstruction(N)
        got = abs(rec[0] - pi[0])/pi[0]
        lo, hi = bands[N]
        assert lo <= got <= hi, (N, got)


def test_row_is_a_measure_cannot_fire_on_the_eigenvector_route():
    """ F17's fifth shape: a guard whose clauses are IDENTITIES on the route
    that calls it, so it cannot fail on any input at all.

    `u**2` is non-negative by construction and `eigh` returns `u`
    `l2`-normalised, so both clauses hold whatever the numbers are.  Pinned in
    the direction that matters -- the check PASSES on a reconstruction that is
    wrong by sixteen orders of magnitude, with more than a quarter of the
    states wrong by over 1% -- so that nobody reads its old name
    (`assert_reconstructed_row`) as a certificate.  A guard that has never been
    seen to fire is not evidence of correctness.
    """
    _, pi, _, _, rec = _reconstruction(400)
    assert abs(rec[0] - pi[0])/pi[0] > 1e10
    assert np.count_nonzero(np.abs(rec - pi) > 0.01*pi) > 100
    nm.assert_row_is_a_measure(rec)                # ... and it passes anyway


def test_amplitude_bound_never_certifies_an_entry_that_is_wrong():
    """ The one property a GATE must have, at every size tested.

    `bound <= rtol` must imply `error <= rtol`.  It holds at all five sizes and
    at every tolerance swept, including the two where the bound's *value* is
    worthless (it reports ~1e1 where the truth is 1e4 and 1e16, because `u_0`
    is itself noise there and the formula divides by it).  As a refusal that is
    harmless -- anything above the tolerance means refuse, and 1e1 is above
    every tolerance anyone would ask for.  As an error bar it is catastrophic.
    **Record which of the two any bound is**; this test is the first and
    `test_amplitude_bound_is_an_estimate_only_below_the_crossover` is the
    second.
    """
    for N in _SIZES:
        _, pi, _, u, rec = _reconstruction(N)
        err = abs(rec[0] - pi[0])/pi[0]
        bound = nm.amplitude_bound(u, 0)
        for rtol in (1e-12, 1e-9, 1e-6, 1e-3, 1e-1):
            if bound <= rtol:
                assert err <= rtol, (N, rtol, err, bound)
                nm.assert_amplitude_certified(u, 0, rtol=rtol)
            else:
                with pytest.raises(AssertionError, match='certified only to'):
                    nm.assert_amplitude_certified(u, 0, rtol=rtol)


def test_amplitude_bound_is_an_estimate_only_below_the_crossover():
    """ Where it bounds, it bounds tightly; where it does not, it does not
    bound at all.  Both halves, so the caveat is pinned and not just written.
    """
    for N in (60, 120, 200):
        _, pi, _, u, rec = _reconstruction(N)
        err = abs(rec[0] - pi[0])/pi[0]
        bound = nm.amplitude_bound(u, 0)
        assert err <= bound <= 100*err, (N, err, bound)   # a genuine bound
    for N in (300, 400):
        _, pi, _, u, rec = _reconstruction(N)
        err = abs(rec[0] - pi[0])/pi[0]
        assert nm.amplitude_bound(u, 0) < err, (
            'past the crossover the bound is NOT a bound -- it under-reports '
            'by orders of magnitude, which is exactly why it may only ever be '
            'read as a refusal')


def test_the_failure_is_the_spectral_route_not_the_gauge():
    """ The correction F17 makes to this repo's recorded conditioning story.

    "The symmetrised gauge is dangerous past `N ~ 200`" is too broad and
    mis-locates the risk.  A PROPAGATED row `K^T(b,.)` carried through the same
    gauge and mapped back is accurate to `5.6e-17` at every size tested, at the
    extreme label `b = 0`.  Only an eigenvector reads entries `O(N)` nats below
    the vector's own norm, and that is the whole disease -- so a history route
    through this gauge is fine and a spectral route through it is not.

    The second correction, which no test can pin because it is about which
    number to quote: **`N ~ 200` is a property of WHICH ENTRY IS READ**, not of
    `N`.  Degradation is smooth and predicted by `sqrt(pi_a)` against
    `eps*||u||`.
    """
    for N in (60, 200, 400):
        K, _, logpi = shell_chain(N)
        S = nm.symmetrise_reversible(K)
        D = np.exp(0.5*(logpi - logpi.max()))
        through = np.linalg.matrix_power(S, 8)[0]*D/D[0]
        direct = np.linalg.matrix_power(K, 8)[0]
        assert np.abs(through - direct).max() < 1e-15, N
