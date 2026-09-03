"""
`shared.kernels_numba.apply_layer_numba` against `shared.kernels.apply_layer`:
the exactness gate the module's own docstring promises before any caller may
turn `parallel=True` on, or before `shared.kernels.apply_layer` may dispatch
to this module at all (see `families/graphs/random_regular/optimizations.md`,
"numba integration" -- this test is the gate named there).

Covers the three ensembles the speed audit's profile and this module's scope
were both drawn from: `graphs/random_regular` (d=3, seed=0 -- the seed run in
progress; this test only READS `families/graphs/random_regular/ensemble.py`,
never `shared/kernels.py` or `shared/solvers.py`), `graphs/path`,
`graphs/hypercube`. Both sectors, both a random state and a `delta_b - pi`
deviation-gauge state (the shape production code actually propagates), single
column and the `maxsite_row` batched shape.
"""

import numpy as np
import pytest

from shared import kernels as K
from shared import kernels_numba as KN
from families.graphs.random_regular import ensemble as rr_ensemble
from families.graphs.path import ensemble as path_ensemble
from families.graphs.hypercube import ensemble as hyper_ensemble

Q = 2
REL_TOL = 1e-14


def _edges_for(family, n):
    if family == 'random_regular':
        return rr_ensemble.edges(n, d=3, seed=0)
    if family == 'path':
        return path_ensemble.edges(n)
    if family == 'hypercube':
        return hyper_ensemble.edges(n)
    raise ValueError(family)


def _gatesets(edges):
    return [[e] for e in edges]


def _rel_diff(a, b):
    """ max abs diff over the vector, divided by max abs -- exactly the norm
    named in the task: not a plain allclose, and not scaled per-entry
    (which would blow up on the near-zero entries every deviation row has). """
    diff = np.abs(a - b).max()
    denom = max(np.abs(a).max(), np.abs(b).max(), 1e-300)
    return diff / denom


def _random_state(n, rng):
    S = rng.random((2,) * n)
    return S


def _deviation_state(n, q, sector, rng):
    """ `delta_b - pi`: the shape `exact_row`/`maxsite_row` actually
    propagate, reshaped to `(2,)*n`. """
    N = 1 << n
    b = int(rng.integers(0, N))
    if sector == 'same':
        pi = K.stationary(n, q, 'same', bin(b).count('1') & 1)
    else:
        pi = K.stationary(n, q, 'mixed')
        if pi[b] <= 0:
            b = N - 1
    S = -pi.copy()
    S[b] += 1.0
    return S.reshape((2,) * n)


FAMILIES_NS = [
    ('random_regular', 8), ('random_regular', 12), ('random_regular', 16),
    ('path', 8),
    ('hypercube', 8),
]


@pytest.mark.parametrize('family,n', FAMILIES_NS)
@pytest.mark.parametrize('sector', K.SECTORS)
@pytest.mark.parametrize('gauge', ['random', 'deviation'])
def test_single_column_matches(family, n, sector, gauge):
    rng = np.random.default_rng(0)
    edges = _edges_for(family, n)
    gatesets = _gatesets(edges)
    S = (_random_state(n, rng) if gauge == 'random'
         else _deviation_state(n, Q, sector, rng))

    expected = K.apply_layer(S, gatesets, Q, sector)
    got = KN.apply_layer_numba(S, gatesets, Q, sector)
    assert got.shape == expected.shape
    assert _rel_diff(got, expected) < REL_TOL, (family, n, sector, gauge)

    got_parallel = KN.apply_layer_numba(S, gatesets, Q, sector, parallel=True)
    assert _rel_diff(got_parallel, expected) < REL_TOL, \
        (family, n, sector, gauge, 'parallel')


@pytest.mark.parametrize('family,n', FAMILIES_NS)
@pytest.mark.parametrize('sector', K.SECTORS)
def test_batched_matches(family, n, sector):
    """ The `maxsite_row` shape: `(2,)*n + (L,)`, `L` independent columns,
    each an n-site single-zero-label deviation row (the SAME operator per
    column, only the initial condition differs). """
    rng = np.random.default_rng(1)
    edges = _edges_for(family, n)
    gatesets = _gatesets(edges)
    N = 1 << n

    if sector == 'same':
        pi = K.stationary(n, Q, 'same', (n - 1) & 1)
    else:
        pi = K.stationary(n, Q, 'mixed')
    live = pi > 0
    b_list = np.array([((1 << n) - 1) ^ (1 << site) for site in range(n)],
                      dtype=np.int64)
    if not np.all(pi[b_list] > 0):
        pytest.skip(f'{family} n={n} {sector}: a single-zero label is dead')

    L = n
    S = np.zeros((N, L))
    S[b_list, np.arange(L)] = 1.0
    S -= pi[:, None]
    S = S.reshape((2,) * n + (L,))

    expected = K.apply_layer(S, gatesets, Q, sector)
    got = KN.apply_layer_numba(S, gatesets, Q, sector)
    assert got.shape == expected.shape
    assert _rel_diff(got, expected) < REL_TOL, (family, n, sector, 'batched')

    got_parallel = KN.apply_layer_numba(S, gatesets, Q, sector, parallel=True)
    assert _rel_diff(got_parallel, expected) < REL_TOL, \
        (family, n, sector, 'batched', 'parallel')


def test_rejects_multi_edge_gateset():
    """ Out of scope by design (module docstring): a multi-edge gate set
    needs `_spread`'s scratch-buffer product, not this module's fused loop.
    Must raise, not silently mis-sum. """
    with pytest.raises(ValueError, match='edge-averaged'):
        KN.apply_layer_numba(np.zeros((2, 2, 2, 2)), [[(0, 1), (2, 3)]],
                              Q, 'same')


def test_rejects_aliased_out():
    S = np.zeros((2,) * 4)
    with pytest.raises(ValueError, match='out is S'):
        KN.apply_layer_numba(S, [[(0, 1)]], Q, 'same', out=S)


# ------------------------------------------------------- apply_layer dispatch
#
# `shared.kernels.apply_layer`'s `USE_NUMBA` flag (added alongside this
# module's integration): the edge-averaged, single-edge, uniformly-mixed
# shape must dispatch to `apply_layer_numba` and agree with the `_spread`
# path to < 1e-14; anything else (a multi-edge gate set) must still take
# `_spread`, regardless of the flag.

@pytest.mark.parametrize('family,n', [('random_regular', 12), ('path', 8)])
@pytest.mark.parametrize('sector', K.SECTORS)
def test_apply_layer_dispatch_matches_spread(family, n, sector, monkeypatch):
    rng = np.random.default_rng(2)
    edges = _edges_for(family, n)
    gatesets = _gatesets(edges)
    S = _deviation_state(n, Q, sector, rng)

    monkeypatch.setattr(K, 'USE_NUMBA', False)
    off = K.apply_layer(S, gatesets, Q, sector)

    monkeypatch.setattr(K, 'USE_NUMBA', True)
    on = K.apply_layer(S, gatesets, Q, sector)

    assert _rel_diff(on, off) < REL_TOL, (family, n, sector)


def test_apply_layer_multi_edge_gateset_ignores_numba_flag(monkeypatch):
    """ A `brickwork`-style gate set (one gate set with more than one
    disjoint edge, applied simultaneously) is out of `apply_layer_numba`'s
    scope -- `apply_layer` must still route it through `_spread`, whether
    `USE_NUMBA` is on or off, and both must agree. """
    n = 4
    rng = np.random.default_rng(3)
    S = rng.random((2,) * n)
    gatesets = [[(0, 1), (2, 3)]]  # ONE gate set, two disjoint edges: a product

    monkeypatch.setattr(K, 'USE_NUMBA', False)
    off = K.apply_layer(S, gatesets, Q, 'same')

    monkeypatch.setattr(K, 'USE_NUMBA', True)
    on = K.apply_layer(S, gatesets, Q, 'same')

    assert _rel_diff(on, off) < REL_TOL
    assert not K._uniform_single_edge_layer(gatesets, np.array([1.0]))
