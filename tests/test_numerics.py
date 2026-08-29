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


def test_symmetrise_refuses_a_non_reversible_chain():
    """ The geometric mean of a one-way transition is still symmetric -- and is
    then similar to nothing.  Silence is the whole risk, so it raises. """
    K = np.array([[0.5, 0.5], [0.0, 1.0]])
    with pytest.raises(ValueError, match='not reversible'):
        nm.symmetrise_reversible(K)


def test_reconstructed_row_check_catches_noise_but_not_a_measure():
    nm.assert_reconstructed_row(np.array([0.5, 0.25, 0.25]))
    with pytest.raises(AssertionError, match='negative entry'):
        nm.assert_reconstructed_row(np.array([1.2, -0.2]))
    with pytest.raises(AssertionError, match='sums to'):
        nm.assert_reconstructed_row(np.array([0.5, 0.4]))
