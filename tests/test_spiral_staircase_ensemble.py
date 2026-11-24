"""
Tests for `families/spiral_staircase/ensemble.py`: the star whose spokes are
swept in fixed cyclic order (registry cell `('star', 'alternating_disjoint')`).

Covers structure, the swap-absorption fact, the two exact identities (helix
equivalence and the co-moving per-gate operator), a negative test against the
random star, an independent-oracle agreement at n=4 and the registry load.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

from shared import kernels as K
from families.spiral_staircase import ensemble as E
from families.graphs.star import ensemble as STAR

sys.path.insert(0, str(Path(__file__).resolve().parent))

SECTORS = ('same', 'mixed')
TOL = 1e-12


def ident(n):
    """ Row-carrying identity state: column b is the delta at label b. """
    return np.eye(2**n).reshape((2,)*n + (2**n,))


# ---------------------------------------------------------------- structure
@pytest.mark.parametrize('n', range(3, 10))
def test_layers_shape_and_period(n):
    cyc = E.layers(n)
    assert len(cyc) == E.period(n) == n - 1
    assert cyc == [[[(0, k)]] for k in range(1, n)]
    assert E.edges(n) == [(0, k) for k in range(1, n)]
    assert E.gates_per_layer(n) == (1, 1, 1.0)
    assert E.LAYER_RULE == 'alternating_disjoint'


def test_small_n_raises():
    with pytest.raises(ValueError):
        E.period(2)


def test_routes_declared():
    r = E.routes()
    for name in ('dense_2n', 'matrix_free_2n', 'helix'):
        assert name in r
    for v in r.values():
        assert {'what', 'valid_n', 'exact', 'note'} <= set(v)


def test_apply_gates_matches_apply_cycle():
    from families.brickwork import cycle_driver as drv
    n = 5
    for sector in SECTORS:
        a = E.apply_gates(ident(n), 0, 7, 2, sector)
        b = drv.apply_cycle(ident(n), E.layers(n), 2, sector, 7)
        assert abs(a - b).max() < TOL
        # t0 offset composes
        c = E.apply_gates(E.apply_gates(ident(n), 0, 3, 2, sector), 3, 7, 2,
                          sector)
        assert abs(a - c).max() < TOL


# ----------------------------------------------------------- swap absorption
@pytest.mark.parametrize('sector', SECTORS)
def test_edge_kernel_absorbs_swap(sector):
    """ G[sigma b, a] = G[b, a] = G[b, sigma a], sigma = swap of the two
    sites (label bits 01 <-> 10). """
    G = K.edge_kernel(2, sector)
    sig = [0, 2, 1, 3]
    assert abs(G[sig, :] - G).max() == 0.0
    assert abs(G[:, sig] - G).max() == 0.0


# ------------------------------------------------------- (a) helix identity
@pytest.mark.parametrize('sector', SECTORS)
@pytest.mark.parametrize('n', (4, 5, 6, 7))
def test_helix_equivalence_all_depths(n, sector):
    sp = ident(n)
    hx = ident(n)
    worst = 0.0
    for t in range(0, 2*(n - 1)*n + 1):
        if t > 0:
            sp = E.apply_gates(sp, t - 1, t, 2, sector)
            hx = E.helix_apply_gates(hx, t - 1, t, 2, sector)
        worst = max(worst, abs(E.apply_helix_relabeling(sp, t) - hx).max())
    assert worst < TOL


def test_helix_relabeling_is_not_trivial():
    """ Without the relabeling the two kernels differ (so the test above has
    content). """
    n, sector = 5, 'same'
    sp = E.apply_gates(ident(n), 0, 6, 2, sector)
    hx = E.helix_apply_gates(ident(n), 0, 6, 2, sector)
    assert abs(sp - hx).max() > 1e-3


# ------------------------------------------------- (b) co-moving operator
@pytest.mark.parametrize('sector', SECTORS)
@pytest.mark.parametrize('n', (4, 5, 6, 7))
def test_comoving_operator(n, sector):
    Z = ident(n)
    sp = ident(n)
    worst = 0.0
    for t in range(1, 2*(n - 1)*n + 1):
        Z = E.comoving_step(Z, 2, sector)
        sp = E.apply_gates(sp, t - 1, t, 2, sector)
        worst = max(worst, abs(E.leaf_rotate(Z, t) - sp).max())
    assert worst < TOL


@pytest.mark.parametrize('sector', SECTORS)
def test_comoving_period_operator(sector):
    """ K^(n-1) is the period kernel (R^(n-1) = 1). """
    n = 5
    Z = ident(n)
    for _ in range(n - 1):
        Z = E.comoving_step(Z, 2, sector)
    assert abs(Z - E.apply_gates(ident(n), 0, n - 1, 2, sector)).max() < TOL


def test_opposite_rotation_fails():
    """ The direction of R is fixed: shift +1 is wrong. """
    n, sector = 5, 'same'
    Z = ident(n)
    for _ in range(3):
        Z = K.apply_layer(Z, [[(0, 1)]], 2, sector)
        Z = E.leaf_rotate(Z, 1)
    assert abs(E.leaf_rotate(Z, -3) - E.apply_gates(ident(n), 0, 3, 2,
                                                     sector)).max() > 1e-3


# ------------------------------------------------------ negative vs random star
@pytest.mark.parametrize('sector', SECTORS)
def test_differs_from_random_star(sector):
    n = 5
    T = n - 1
    sp = E.apply_gates(ident(n), 0, T, 2, sector)
    rs = ident(n)
    for _ in range(T):
        rs = K.apply_layer(rs, STAR.layers(n), 2, sector)
    assert abs(sp - rs).max() > 1e-3


# ------------------------------------------------------------ independent oracle
@pytest.mark.parametrize('sector', SECTORS)
def test_matches_definitions_oracle_n4(sector):
    import test_independent_kernel as oracle
    n, q, T = 4, 2, 5
    cyc = E.layers(n)
    N = 1 << n
    P = [oracle.projector(n, q, sector, a) for a in range(N)]
    dense = E.apply_gates(ident(n), 0, T, q, sector).reshape(N, N).T  # [b, a]
    for b in (0, 5, 15):
        Y = P[b]
        trb = oracle.trace(Y, n)
        for t in range(T):
            Y = oracle.apply_layer(Y, n, cyc[t % len(cyc)], q, sector)
        row = np.array([oracle.trace_product(P[a], Y, n)/trb
                        for a in range(N)])
        assert abs(row - dense[b]).max() < 1e-10


# ---------------------------------------------------------------- registry
def test_registry_cell_loads():
    from shared import registry as R
    cell = ('star', 'alternating_disjoint')
    mod = R.load(cell)
    assert mod.LAYER_RULE == 'alternating_disjoint'
    assert mod.layers(5) == [[[(0, k)]] for k in range(1, 5)]
    assert R.translate('spiral_staircase') == cell
    assert R.translate('star_sweep') == cell
    assert cell in R.ACTIVE
