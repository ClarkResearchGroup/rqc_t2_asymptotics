"""
Tier-1 tests for `shared.notions`: the nine convergence-notion readouts.

The exact oracle used here is the smallest one available and it is a strong
one: **at n=2 a single Haar two-site gate IS an exact 2-design**, so the depth-1
label kernel equals the Haar reference to machine precision in both sectors and
every one of the nine notions must be exactly zero.  That single case pins the
support-mask trap that upstream shipped -- a bare `H > 0` mask admits numerical
zeros and returned a relative error of 1.078 at exactly this point.

Everything else here pins a failure mode rather than a value, because the
failure modes in this material all return plausible numbers: a strong notion
maximised over a subset of the sectors, a subdominant eigenvalue that is
actually 1, a Haar reference that is the stationary measure where the truth is
a point mass, and an argmax read off a tie.

`dense_kernel` below is a test utility, not a shared route.  When
`shared/solvers.py` lands it should move there and this file should import it;
it lives here for now because `shared/notions.py` deliberately does not build
kernels (that separation is the whole point of the module) and a test needs one
from somewhere.
"""

from itertools import combinations

import numpy as np
import pytest

from shared import kernels as K_
from shared import notions as NO


def dense_kernel(n, q, sector, edges, depth=1):
    """ The dense 2^n x 2^n depth-`depth` label kernel, ROW convention.

    Built by pushing one delta per label through `kernels.apply_row_transfer`,
    which is the row direction: column `b` starts as the delta at `b` and is
    `K^t(b, .)` afterwards.  Site 0 is the leading axis, i.e. the most
    significant bit, matching `shared/kernels.py`.
    """
    N = 1 << n
    S = np.zeros((2,)*n + (N,))
    for b in range(N):
        S[tuple((b >> (n - 1 - i)) & 1 for i in range(n)) + (b,)] = 1.0
    for _ in range(depth):
        S = K_.apply_row_transfer(S, edges, q, sector)
    out = np.zeros((N, N))
    for a in range(N):
        out[:, a] = S[tuple((a >> (n - 1 - i)) & 1 for i in range(n))]
    return out


def complete_edges(n):
    """ Every pair: the edge-averaged layer rule on the complete graph.

    NOT the perfect-matching family -- one uniformly random edge per layer, not
    a site-covering matching.  Used here because it is the cheapest nontrivial
    kernel available without a family module, and because notions are supposed
    not to care which family produced their argument.
    """
    return list(combinations(range(n), 2))


# ------------------------------------------------- the exact-oracle gate
def test_two_sites_one_layer_is_exactly_haar(q):
    """ The premise of the next test, checked rather than assumed. """
    for s in K_.SECTORS:
        K = dense_kernel(2, q, s, [(0, 1)])
        assert np.abs(K - K_.haar_kernel(2, q, s)).max() < 1e-15, s


def test_every_notion_is_zero_at_an_exact_two_design(q):
    """ All nine notions vanish where the ensemble is exactly Haar.

    THE SUPPORT-MASK TRAP LIVES HERE.  `relative_*` divides by the reference,
    and with a bare `H > 0` mask the structural zeros of the same-sign sector
    (the wrong parity block) enter the ratio as numerical noise.  Upstream that
    returned 1.078 for a quantity that is exactly 0.  A tolerance mask returns
    0, and this test is what keeps it a tolerance.
    """
    Ks = {s: dense_kernel(2, q, s, [(0, 1)]) for s in K_.SECTORS}
    got = NO.notions_at_depth(Ks, 2, q, period_kernels=Ks)
    for key in ('anticoncentration', 'additive_weak', 'additive_strong',
                'relative_weak', 'relative_strong', 'measurable_weak',
                'measurable_strong'):
        assert abs(got[key]) < 1e-12, (key, got[key])


def test_depth_zero_matches_the_definition(q):
    """ At depth 0 the kernel is the identity and the TVD is computable by hand.

    `TVD(delta_b, H_b) = 1 - H[b,b]`, so the additive error is
    `2 max_b (1 - H[b,b])`.  A closed form checked against the implementation is
    the second independent route this tier asks for.
    """
    n = 4
    N = 1 << n
    Ks = {s: np.eye(N) for s in K_.SECTORS}
    got = NO.notions_at_depth(Ks, n, q)
    H = K_.haar_kernel(n, q, 'same')
    want = 2.0*max(1.0 - H[b, b] for b in K_.valid_rows(n, 'same'))
    assert abs(got['additive_weak'] - want) < 1e-12


# ------------------------------------------------------ the failure modes
def test_strong_notions_refuse_a_missing_sector(q):
    """ A supremum over a subset is not a supremum, and does not look wrong.

    Same shape as the missing `(0,2)` sector that
    `kernels.assert_sectors_complete` rules out: the answer stays a plausible
    error curve and is simply too small.
    """
    Ks = {'same': dense_kernel(2, q, 'same', [(0, 1)])}
    with pytest.raises(ValueError, match='maximum over sectors'):
        NO.notions_at_depth(Ks, 2, q, check=False)


def test_subdominant_modulus_drops_every_near_unit_eigenvalue(q):
    """ Both sectors carry more than one stationary mode.

    Measured at n=2: the two largest eigenvalue moduli are 1 and 1 in BOTH
    sectors -- the same-sign sector's two parity blocks, and the mixed sector's
    stationary measure plus its absorbing identity-Pauli row.  "Sort and take
    the second" returns 1 here, which reads as a chain that never converges.
    """
    for s in K_.SECTORS:
        K = dense_kernel(2, q, s, [(0, 1)])
        ev = np.sort(np.abs(np.linalg.eigvals(K)))[::-1]
        assert ev[1] > 1 - 1e-9, 'the premise: the second eigenvalue IS 1'
        assert NO.subdominant_modulus(K) < 1e-9


def test_assert_haar_reference_catches_the_absorbing_row(q):
    """ The specific wrong reference upstream shipped, pinned in the refuted
    direction: the mixed all-ones row as the stationary measure, not delta. """
    n = 3
    H = K_.haar_kernel(n, q, 'mixed')
    NO.assert_haar_reference(H, n, 'mixed')            # the right one passes
    H_bad = H.copy()
    H_bad[-1] = K_.stationary(n, q, 'mixed')
    with pytest.raises(AssertionError, match='identity Pauli'):
        NO.assert_haar_reference(H_bad, n, 'mixed')


def test_leakage_off_the_reference_support_is_caught(q):
    """ Mass where the reference has none is an INFINITE relative error, and
    the pair-ratio mask would report it as zero. """
    n = 3
    H = K_.haar_kernel(n, q, 'same')
    K = H.copy()
    off = np.argwhere(H[0] == 0.0)[0, 0]               # a wrong-parity column
    K[0, off] = 0.1
    with pytest.raises(AssertionError, match='no\\s+support'):
        NO.assert_no_leakage_off_support(K, H)


def test_ties_are_reported_and_are_real(q):
    """ An argmax over a tie is arbitrary, so the count is returned with it.

    Upstream read "the optimal label is the collision one" off exactly such a
    tie: two of its modules report all-zeros and all-ones respectively, from
    the same numbers, because they iterate in different index order.
    """
    n = 4
    Ks = {s: dense_kernel(n, q, s, complete_edges(n), depth=2)
          for s in K_.SECTORS}
    got = NO.notions_at_depth(Ks, n, q)
    assert got['ties_additive_mixed'] > 1, 'expected a tie in the mixed sector'
    tvd, _, _ = NO.row_functionals(Ks['mixed'], K_.haar_kernel(n, q, 'mixed'))
    rows = K_.valid_rows(n, 'mixed')
    top = tvd[rows].max()
    counted = int(np.count_nonzero(tvd[rows] >= top - NO.TIE_TOL*max(top, 1)))
    assert counted == got['ties_additive_mixed']


# --------------------------------------------------------- structural facts
def test_measurable_equals_additive_at_k_two(q):
    """ Proposition 3, applied in exactly one place.  A k=2 accident: it fails
    at k >= 3, and this test is the marker for whoever gets there. """
    n = 4
    Ks = {s: dense_kernel(n, q, s, complete_edges(n), depth=3)
          for s in K_.SECTORS}
    got = NO.notions_at_depth(Ks, n, q)
    assert got['measurable_weak'] == got['additive_weak']
    assert got['measurable_strong'] == got['additive_strong']


def test_the_two_sectors_share_a_spectrum(q):
    """ The label kernels of the two sectors are conjugate, so the decay rate
    is one number and `spectral_gap_strong` differs from the weak one only
    through the amplitudes, never through the rate. """
    n = 4
    P = {s: dense_kernel(n, q, s, complete_edges(n)) for s in K_.SECTORS}
    gaps = [NO.subdominant_modulus(P[s]) for s in K_.SECTORS]
    assert abs(gaps[0] - gaps[1]) < 1e-10


def test_additive_error_decays_with_depth(q):
    n = 4
    prev = np.inf
    for T in (1, 2, 4, 8):
        Ks = {s: dense_kernel(n, q, s, complete_edges(n), depth=T)
              for s in K_.SECTORS}
        got = NO.notions_at_depth(Ks, n, q)
        assert 0.0 <= got['additive_strong'] < prev
        assert got['additive_strong'] >= got['additive_weak']
        prev = got['additive_strong']
