"""
Tier-1 tests for `shared.kernels`: the label kernel, its sectors, its Haar
reference rows and its assert-oracles.

Per `CONVENTIONS.md` Section 6 this is the bottom of the three-tier gate --
nothing else is trusted that is not gated against an exact route.  The
cross-check that earns its keep here is `edge_kernel` (closed form, any q)
against `edge_kernel_from_moments` (derived from the Haar 4-copy Weingarten
tensor, capped at q=3).  Two INDEPENDENT routes agreeing is a real check;
duplicating one route would not be.

Several tests below pin CONVENTIONS rather than values -- the row/column
stochastic direction, the absorbing label, the two same-sign stationary
measures.  Those are the things upstream records as easy to get wrong, and a
convention that is only in a docstring is one refactor from being lost.
"""

import numpy as np
import pytest

from shared import kernels as K


# ------------------------------------------------- the two routes agree
def test_closed_form_matches_moment_derivation(q, tol):
    """ The production closed form IS the Weingarten derivation.

    This is the check the whole module rests on: `edge_kernel` is used
    everywhere and is valid at any q, but it is only *pinned* where the
    moment-tensor route can also run.
    """
    for sector in K.SECTORS:
        a = K.edge_kernel(q, sector)
        b = K.edge_kernel_from_moments(q, sector)
        assert np.abs(a - b).max() < tol['exact'], sector


def test_rows_are_stochastic(q, tol):
    for sector in K.SECTORS:
        s = K.edge_kernel(q, sector).sum(axis=1)
        assert np.abs(s - 1).max() < tol['exact'], sector


def test_kernels_are_nonnegative(q):
    """ Entrywise non-negativity is what the numerically-safe story rests on.

    If this fails, the Hadamard-basis argument is gone and every downstream
    claim about states staying probability vectors goes with it.
    """
    for sector in K.SECTORS:
        assert K.edge_kernel(q, sector).min() >= 0.0, sector


# ------------------------------------------------------- known values
def test_known_values_at_q2():
    """ The two per-edge rules everyone quotes, pinned. """
    same = K.edge_kernel(2, 'same')
    assert np.allclose(same[0], [0.9, 0.0, 0.0, 0.1])
    assert np.allclose(K.gate_weights(2), (0.9, 0.1))

    mixed = K.edge_kernel(2, 'mixed')
    assert np.allclose(mixed[0], [0.6, 0.2, 0.2, 0.0])   # (3/5, 1/5, 1/5)


def test_same_sign_rows_00_and_11_are_identical(q):
    """ A site-covering layer sends a label and its complement to the SAME
    distribution.

    This is the edge-level origin of the rank collapse that gives the
    perfect-matching family its A(h) = A(N-h) label tie.  Pinned here because
    the tie is repeatedly mistaken for time-reversal symmetry -- it is not; see
    `theory/convergence_reductions.tex` A1'.
    """
    k = K.edge_kernel(q, 'same')
    assert np.allclose(k[0], k[3])


def test_mixed_all_ones_label_is_absorbing(q):
    """ The identity Pauli. Every unitary channel fixes it. """
    k = K.edge_kernel(q, 'mixed')
    assert np.allclose(k[3], [0.0, 0.0, 0.0, 1.0])


# ------------------------------------------------------ the assert-oracles
def test_conjugation_invariance_holds(q, tol):
    """ Assumption A4: (0,2) is a relabelling of (2,0), so two sectors suffice. """
    assert K.assert_conjugation_invariance(q) < tol['exact']


@pytest.mark.parametrize('q', [2, pytest.param(3, marks=pytest.mark.slow)])
def test_inter_layer_local_invariance_holds(q, tol):
    """ Assumption A5: K^T = (K)^T, i.e. depth is a power.

    q=3 IS MARKED SLOW, and this is about when it runs, not whether. The check
    is what licenses composing layers at all -- that the label process is
    Markov -- and it is exercised in full at q=2 on every run. The q=3 case is
    a SIZE check on that same property: `d**4 = 6561`, so it is two 6561x6561
    matmuls, ~94 s under load against 0.12 s at q=2. It changes rarely and
    every agent pays it on every suite invocation, which under contention can
    push an otherwise-compliant run past the 120 s cap and send someone hunting
    a performance problem in their own code that does not exist. Run it with
    `--runslow` when `kernels.py`'s moment route changes.
    """
    for sector in K.SECTORS:
        left, right = K.assert_inter_layer_local_invariance(q, sector)
        assert max(left, right) < tol['exact'], sector


def test_reversibility_holds(q, tol):
    """ Detailed balance against the stationary measure.

    Relied on by the symmetrised eigensolve routes and every real-spectrum
    argument, and nowhere checked upstream.
    """
    assert K.assert_reversible(q, 'mixed') < tol['exact']
    for parity in (0, 1):
        assert K.assert_reversible(q, 'same', parity) < tol['exact']


def test_structural_checks_raise_above_the_cap():
    """ NEGATIVE TEST. Above the moment-tensor cap the oracles must RAISE.

    A structural check that quietly no-ops when it gets expensive is worse than
    no check, because every caller then believes it ran.
    """
    with pytest.raises(NotImplementedError):
        K.assert_conjugation_invariance(K.MOMENT_MAX_Q + 1)
    with pytest.raises(NotImplementedError):
        K.assert_inter_layer_local_invariance(K.MOMENT_MAX_Q + 1, 'same')


def test_conj_sector_has_no_closed_form():
    """ NEGATIVE TEST. `edge_kernel` must refuse 'conj'.

    Returning the same array as 'same' would make `conjugation_residual`
    vacuous -- it would be checking a closed form against itself.
    """
    with pytest.raises(ValueError):
        K.edge_kernel(2, 'conj')


# ---------------------------------------------------- stationary / Haar rows
def test_stationary_is_normalised_and_invariant(q, tol):
    """ CAUTION, AND IT IS THE POINT OF THE FIRST TWO LINES.

    `stationary(..., 'mixed')` ends in `row/row.sum()`, so `abs(pi.sum() - 1)`
    is `O(eps_mach)` for ANY row it could possibly build -- the clause that used
    to stand here could not fail, on any input, ever (audit C18).  A check whose
    result something upstream has already guaranteed is not a check.

    So the mixed sector is pinned against the normaliser its own docstring
    states, `q^(2n) - 1`, which is an INDEPENDENT statement of the same fact.
    Demonstrated firing: drop the `row[N-1] = 0` line (i.e. let the identity
    Pauli into the measure, `PATTERN.md` 0.6 item 5, a recorded upstream
    failure) and the sum-to-one clause still reports exactly `0.0` while this
    one reports `6.25e-2` at q=2, n=2.

    The same-sign clause below was live already: it divides by a closed-form
    `D(D+/-1)/2` rather than by its own sum, so asserting the sum is a real
    check on that normaliser.
    """
    n = 2
    pi = K.stationary(n, q, 'mixed')
    k = K.edge_kernel(q, 'mixed')
    w = np.array([bin(a).count('1') for a in range(1 << n)])
    want = np.where(w < n, (q*q - 1.0)**(n - w), 0.0)/(q**(2*n) - 1.0)
    assert np.abs(pi - want).max() < tol['exact']
    assert abs(pi.sum() - 1) < tol['exact']
    assert np.abs(pi @ k - pi).max() < tol['exact']

    for parity in (0, 1):
        pis = K.stationary(2, q, 'same', parity)
        ks = K.edge_kernel(q, 'same')
        assert abs(pis.sum() - 1) < tol['exact']
        assert np.abs(pis @ ks - pis).max() < tol['exact']


def test_same_sign_has_two_stationary_measures(q):
    """ CONVENTION. Not one measure -- one per parity block.

    Reaching for "the" stationary measure in the same-sign sector is the error
    this pins.  The two are supported on disjoint label sets.
    """
    even = K.stationary(3, q, 'same', 0)
    odd = K.stationary(3, q, 'same', 1)
    assert np.all(even * odd == 0.0)
    assert not np.allclose(even, odd)


def test_same_sign_stationary_rejects_bad_parity(q):
    with pytest.raises(ValueError):
        K.stationary(3, q, 'same', parity=2)


def test_haar_row_of_the_identity_pauli_is_a_delta(q):
    """ The absorbing row's Haar reference is delta_b, NOT the stationary
    measure -- returning the latter there is wrong by exactly 1.0.
    """
    n = 3
    row = K.haar_row(n, q, 'mixed', (1 << n) - 1)
    expected = np.zeros(1 << n)
    expected[-1] = 1.0
    assert np.allclose(row, expected)


def test_valid_rows_drops_only_the_absorbing_label():
    n = 4
    assert len(K.valid_rows(n, 'mixed')) == (1 << n) - 1
    assert len(K.valid_rows(n, 'same')) == (1 << n)


# --------------------------------------------------------------- the applier
@pytest.mark.parametrize('sector', K.SECTORS)
def test_rows_stay_probability_vectors_and_converge_to_haar(sector, tol):
    """ End-to-end on the complete graph at n=4, q=2.

    Two things at once: a row stays a non-negative probability vector at every
    depth (the Hadamard-basis guarantee), and the chain's fixed point IS the
    Haar reference row -- i.e. the exact 2-design is the chain's equilibrium.
    """
    n, q = 4, 2
    N = 1 << n
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]

    S = np.zeros((2,) * n + (N,))
    for b in range(N):
        idx = tuple((b >> (n - 1 - i)) & 1 for i in range(n))
        S[idx + (b,)] = 1.0

    for _ in range(60):
        S = K.apply_row_transfer(S, edges, q, sector)

    # CONVENTION: one COLUMN per label, so the row R_b is column b.
    rows = S.reshape(N, N).T
    assert np.abs(rows.sum(axis=1) - 1).max() < tol['linalg']
    assert rows.min() > -1e-15

    href = K.haar_kernel(n, q, sector)
    vr = K.valid_rows(n, sector)
    assert np.abs(rows[vr] - href[vr]).max() < tol['converged']
