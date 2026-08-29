"""
The layer-rule axis, pinned: `graphs/complete` and `perfect_matching` share a
connectivity and differ exactly here.

This file exists because of correctness-audit finding F3.  `apply_row_transfer`
implemented the edge-averaged rule only, while `shared/registry.py` declares
three, and **the wrong operator is numerically silent**: a mixture over the
edges of a matching is row-stochastic, non-negative, and converges to the same
Haar rows as the product over that matching's gates, so every assert-oracle in
`shared/kernels.py` passes on it.  What differs is the decay RATE.

The regression numbers below were computed independently by the correctness
auditor before `apply_layer` existed, and are reproduced here to seven digits by
a different implementation.  That agreement is the point: they are an external
oracle, not a snapshot of our own output.
"""

import numpy as np
import pytest

from shared import kernels as K_
from shared import notions as NO

N_SITES, Q = 4, 2

#: The three perfect matchings of four sites.  Written out rather than
#: generated: this is a test fixture, and the generator is family code that
#: belongs in `families/perfect_matching/` when it lands.
MATCHINGS = [[(0, 1), (2, 3)], [(0, 2), (1, 3)], [(0, 3), (1, 2)]]

#: The same six edges as a MIXTURE -- the edge-averaged rule on the same graph.
MIXTURE = [[e] for m in MATCHINGS for e in m]

#: Additive error `2 max_b TVD` for the perfect-matching layer rule at
#: n=4, q=2, from the correctness audit (F3).
PM_ADDITIVE = {
    'same': {2: 3.603712e-01, 4: 1.076949e-01, 6: 3.218404e-02},
    'mixed': {2: 8.103529e-01, 4: 2.421695e-01, 6: 7.237100e-02},
}

#: `||K_matching - K_mixture||_max` after one layer, same audit.
DELTA_MAX = {'same': 0.81, 'mixed': 0.40}


def dense_kernel(gatesets, sector, depth=1, n=N_SITES, q=Q):
    N = 1 << n
    S = np.zeros((2,)*n + (N,))
    for b in range(N):
        S[tuple((b >> (n - 1 - i)) & 1 for i in range(n)) + (b,)] = 1.0
    for _ in range(depth):
        S = K_.apply_layer(S, gatesets, q, sector)
    out = np.zeros((N, N))
    for a in range(N):
        out[:, a] = S[tuple((a >> (n - 1 - i)) & 1 for i in range(n))]
    return out


# ------------------------------------------- the two rules are different
@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_matching_and_mixture_are_different_operators(sector):
    """ Same graph, same edges, different layer rule, different kernel. """
    pm = dense_kernel(MATCHINGS, sector)
    mix = dense_kernel(MIXTURE, sector)
    assert abs(np.abs(pm - mix).max() - DELTA_MAX[sector]) < 5e-3


@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_the_wrong_rule_passes_every_oracle(sector):
    """ Why F3 was silent, pinned so nobody re-derives it the hard way.

    The mixture kernel is stochastic, non-negative, and has the same Haar
    limit.  Every structural check we own is satisfied by the wrong operator;
    only a value comparison distinguishes them.
    """
    mix = dense_kernel(MIXTURE, sector, depth=200)
    assert np.abs(mix.sum(axis=1) - 1).max() < 1e-12
    assert mix.min() > -1e-15
    H = K_.haar_kernel(N_SITES, Q, sector)
    rows = K_.valid_rows(N_SITES, sector)
    assert np.abs(mix[rows] - H[rows]).max() < 1e-9      # same limit


# ------------------------------------------------ the external regression
@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_perfect_matching_additive_error_matches_the_audit(sector):
    """ Seven digits, both sectors, against numbers computed by another agent
    with an independent implementation. """
    for T, want in PM_ADDITIVE[sector].items():
        K = dense_kernel(MATCHINGS, sector, depth=T)
        H = K_.haar_kernel(N_SITES, Q, sector)
        tvd, _, _ = NO.row_functionals(K, H)
        got = 2*tvd[K_.valid_rows(N_SITES, sector)].max()
        # the audit quotes seven significant figures, so compare relatively
        assert abs(got - want) < 1e-6*want, (sector, T, got, want)


# ---------------------------------------------------------- the guards
def test_apply_row_transfer_refuses_a_matching():
    """ `[(0,1), (2,3)]` is a plausible argument for either reading, and the
    wrong one is silent, so the ambiguous case raises. """
    S = np.zeros((2,)*N_SITES + (1,))
    S[(0,)*N_SITES + (0,)] = 1.0
    with pytest.raises(ValueError, match='is a MATCHING'):
        K_.apply_row_transfer(S, MATCHINGS[0], Q, 'same')


def test_a_single_edge_is_still_allowed():
    """ One edge covers two sites and is unambiguous -- the n=2 exact oracle in
    `test_notions.py` depends on this staying allowed. """
    S = np.zeros((2, 2, 1))
    S[0, 0, 0] = 1.0
    K_.apply_row_transfer(S, [(0, 1)], Q, 'same')


def test_a_gate_set_must_be_disjoint():
    S = np.zeros((2,)*N_SITES + (1,))
    S[(0,)*N_SITES + (0,)] = 1.0
    with pytest.raises(ValueError, match='disjoint'):
        K_.apply_layer(S, [[(0, 1), (1, 2)]], Q, 'same')


def test_edge_averaged_wrapper_agrees_with_the_general_applier():
    edges = [(0, 1), (1, 2), (2, 3), (0, 2)]      # not a matching
    S = np.zeros((2,)*N_SITES + (1,))
    S[(0,)*N_SITES + (0,)] = 1.0
    a = K_.apply_row_transfer(S, edges, Q, 'mixed')
    b = K_.apply_layer(S, [[e] for e in edges], Q, 'mixed')
    assert np.abs(a - b).max() < 1e-15
