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


# ------------------------------------------------ rank-2 edge-outer fast path
#
# `apply_layer_numba(..., fast=True)` (rank-2 butterfly derived by
# `transfer_factors`) against (a) the dense kernels it replaces
# (`fast=False`, the oracle), and (b) the pure-numpy `_spread` route
# (`apply_layer` with `USE_NUMBA=False`).  Relative 1e-13.

FAST_TOL = 1e-13


def _graph_edges(kind, n):
    if kind == 'tree':                          # binary heap tree, (parent, child)
        return [((c - 1) // 2, c) for c in range(1, n)]
    if kind == 'cycle':                         # includes edge (0, n-1): bit 0 and top bit
        return [(i, (i + 1) % n) for i in range(n)]
    if kind == 'complete':
        return [(i, j) for i in range(n) for j in range(i + 1, n)]
    if kind == 'rr3':
        return rr_ensemble.edges(n, d=3, seed=0)
    if kind == 'reversed':                      # i > j orientation, shuffled order
        e = [(j, i) for i in range(n) for j in range(i)]
        np.random.default_rng(5).shuffle(e)
        return [tuple(x) for x in e]
    raise ValueError(kind)


FAST_CASES = [(k, n) for k in ('tree', 'cycle', 'complete', 'reversed')
              for n in (4, 5, 7, 10, 14)] + \
             [('rr3', n) for n in (4, 6, 10, 14)]


@pytest.mark.parametrize('kind,n', FAST_CASES)
@pytest.mark.parametrize('sector', K.SECTORS)
@pytest.mark.parametrize('L', [None, 1, 2, 3, 5])
@pytest.mark.parametrize('parallel', [False, True])
def test_fast_matches_old_and_spread(kind, n, sector, L, parallel, monkeypatch):
    rng = np.random.default_rng(10 + n)
    gatesets = _gatesets(_graph_edges(kind, n))
    shape = (2,) * n + (() if L is None else (L,))
    S = rng.standard_normal(shape)
    new = KN.apply_layer_numba(S, gatesets, Q, sector, parallel=parallel,
                               fast=True)
    old = KN.apply_layer_numba(S, gatesets, Q, sector, parallel=parallel,
                               fast=False)
    monkeypatch.setattr(K, 'USE_NUMBA', False)
    ref = K.apply_layer(S, gatesets, Q, sector)
    assert _rel_diff(new, old) < FAST_TOL
    assert _rel_diff(new, ref) < FAST_TOL


@pytest.mark.parametrize('q', [2, 3, 4, 5, 7])
@pytest.mark.parametrize('sector', K.SECTORS)
def test_fast_other_q(q, sector, monkeypatch):
    n = 8
    rng = np.random.default_rng(q)
    gatesets = _gatesets(_graph_edges('rr3', n))
    S = rng.standard_normal((2,) * n + (3,))
    new = KN.apply_layer_numba(S, gatesets, q, sector, fast=True)
    monkeypatch.setattr(K, 'USE_NUMBA', False)
    ref = K.apply_layer(S, gatesets, q, sector)
    assert _rel_diff(new, ref) < FAST_TOL


def test_fast_noncontiguous_and_out_buffer(monkeypatch):
    n = 9
    rng = np.random.default_rng(7)
    gatesets = _gatesets(_graph_edges('cycle', n))
    big = rng.standard_normal((2,) * n + (6,))
    S = big[..., ::2]                                # non-contiguous batch view
    assert not S.flags['C_CONTIGUOUS']
    out = np.full(S.shape, np.nan)                   # kernel must overwrite, not accumulate
    got = KN.apply_layer_numba(S, gatesets, Q, 'same', out=out, fast=True)
    assert got is out
    monkeypatch.setattr(K, 'USE_NUMBA', False)
    ref = K.apply_layer(S, gatesets, Q, 'same')
    assert _rel_diff(got, ref) < FAST_TOL
    # Fortran-ordered single column
    v = np.asfortranarray(rng.standard_normal((2,) * n))
    assert _rel_diff(KN.apply_layer_numba(v, gatesets, Q, 'mixed', fast=True),
                     K.apply_layer(v, gatesets, Q, 'mixed')) < FAST_TOL


def test_env_switch_forces_old_kernel(monkeypatch):
    gatesets = _gatesets(_graph_edges('tree', 6))
    S = np.random.default_rng(0).standard_normal((2,) * 6)
    calls = []
    for name in ('_layer_single_r2', '_kernel_single'):
        real = getattr(KN, name)

        class Spy:
            def __init__(self, real, name):
                self.real, self.name = real, name

            def __call__(self, *a):
                calls.append(self.name)
                return self.real(*a)
        monkeypatch.setattr(KN, name, Spy(real, name))
    monkeypatch.setenv('RQC_NUMBA_KERNEL', 'old')
    KN.apply_layer_numba(S, gatesets, Q, 'same')
    monkeypatch.setenv('RQC_NUMBA_KERNEL', 'fast')
    KN.apply_layer_numba(S, gatesets, Q, 'same')
    assert calls == ['_kernel_single', '_layer_single_r2']


def test_closed_form_factors_match_transfer():
    for q in (2, 3, 4, 5, 7, 11, 16):
        for sector in K.SECTORS:
            A, B = KN.transfer_factors(q, sector)   # raises on mismatch
            assert A.shape == (3, 2) and B.shape == (2, 3)
            T = K.edge_transfer(q, sector)
            Cmap = np.array([[1., 0, 0, 0], [0, 1, 1, 0], [0, 0, 0, 1]])
            assert np.abs((A @ B @ Cmap)[[0, 1, 1, 2]] - T).max() <= 1e-14


def test_closed_form_mismatch_raises(monkeypatch):
    T = np.random.default_rng(0).random((4, 4))
    monkeypatch.setattr(K, 'edge_transfer', lambda q, sector: T)
    with pytest.raises(AssertionError):
        KN.transfer_factors(Q, 'same')
