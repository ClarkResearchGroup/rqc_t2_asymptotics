"""
Tests for `families/graphs/random_regular/ensemble.py`: the random `d`-regular
Ramanujan-conditioned instance sampler, its `edge_averaged` layer, and the
registry cell.

Covers `n in (6, 8, 12, 16)` at `d = 3, seed = 0` (the default instance): `n`
vertices, `3`-regularity, connectivity, the Ramanujan bound `2*sqrt(d-1)` on
every nontrivial eigenvalue, determinism (same seed -> same edges), and that
different seeds give different edge sets at `n = 16`. `layers()`'s shape is
checked against `edges()` the same way `path`/`cycle`/`lps`/`hypercube`/
`prism`/`cayley`'s own tests do. `shared.registry.load(('random_regular',
'edge_averaged'))` is checked to resolve.

Runtime: `random_regular_graph` + `eigvalsh` at `n <= 16` is milliseconds per
instance; the whole file is well under the 60s budget.
"""

import numpy as np
import pytest

from families.graphs.random_regular import ensemble as E
from shared import registry as R

NS = (6, 8, 12, 16)


def _bfs_connected(n, edges):
    adj = [[] for _ in range(n)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    seen = {0}
    frontier = [0]
    while frontier:
        nxt = []
        for u in frontier:
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    nxt.append(v)
        frontier = nxt
    return len(seen) == n


# --------------------------------------------------------------- structural
@pytest.mark.parametrize('n', NS)
def test_vertex_count_and_regularity(n):
    edges = E.edges(n)
    deg = [0] * n
    for i, j in edges:
        assert 0 <= i < j < n
        deg[i] += 1
        deg[j] += 1
    assert deg == [3] * n
    assert len(edges) == 3 * n // 2


@pytest.mark.parametrize('n', NS)
def test_graph_is_connected(n):
    assert _bfs_connected(n, E.edges(n))


@pytest.mark.parametrize('n', NS)
def test_ramanujan_bound_holds_on_nontrivial_eigenvalues(n):
    d = 3
    info = E.instance_info(n)
    assert info['satisfies_ramanujan_bound']
    assert info['second_largest_abs_eigenvalue'] <= 2 * np.sqrt(d - 1) + 1e-9

    # cross-check the bound directly off the adjacency matrix, independent
    # of instance_info's own bookkeeping.
    A = np.zeros((n, n))
    for i, j in E.edges(n):
        A[i, j] = A[j, i] = 1.0
    w = np.linalg.eigvalsh(A)
    nontrivial = w[np.abs(np.abs(w) - d) > 1e-9]
    if nontrivial.size:
        assert np.all(np.abs(nontrivial) <= 2 * np.sqrt(d - 1) + 1e-9)


# --------------------------------------------------------------- determinism
@pytest.mark.parametrize('n', NS)
def test_same_seed_gives_same_edges(n):
    assert E.edges(n, seed=0) == E.edges(n, seed=0)
    a = E.edges(n, seed=0)
    b = E.edges(n, seed=0)
    assert a == b and a is not None


def test_different_seeds_give_different_edge_sets_at_n16():
    assert E.edges(16, seed=0) != E.edges(16, seed=1)


def test_default_d_and_seed_are_looked_up_at_call_time():
    """ `DEFAULT_D`/`DEFAULT_SEED` are read inside the function body, not
    bound as literal defaults at import -- so a driver with no other way to
    plumb a seed through (module docstring) can select an instance by
    assigning to these module attributes before calling `layers(n)` with
    only `n`. """
    try:
        assert E.edges(16) == E.edges(16, d=3, seed=0)
        E.DEFAULT_SEED = 1
        assert E.edges(16) == E.edges(16, d=3, seed=1)
        assert E.edges(16) != E.edges(16, d=3, seed=0)
    finally:
        E.DEFAULT_SEED = 0


# ------------------------------------------------------------------ layers
@pytest.mark.parametrize('n', NS)
def test_layers_are_edge_averaged_singletons(n):
    """ `edge_averaged` (`LAYER_RULE`): the outer list is a MIXTURE over
    exactly the edge set, one edge per inner list -- same shape path's,
    cycle's, lps's, hypercube's, prism's and cayley's own `layers()`
    produce, `[[e] for e in edges]`. """
    assert E.LAYER_RULE == 'edge_averaged'
    layers = E.layers(n)
    edges = E.edges(n)
    assert layers == [[e] for e in edges]
    assert all(len(gate_set) == 1 for gate_set in layers)


# ------------------------------------------------------------------ routes
def test_routes_declares_dense_2n_over_the_even_n_grid():
    routes = E.routes()
    assert 'dense_2n' in routes
    assert routes['dense_2n']['valid_n'] == tuple(range(6, 23, 2))


# ------------------------------------------------------------------- info
def test_instance_info_fields():
    info = E.instance_info(8)
    for key in ('n', 'd', 'seed', 'girth', 'second_largest_abs_eigenvalue',
               'ramanujan_bound', 'satisfies_ramanujan_bound', 'bipartite',
               'attempts', 'diameter', 'networkx_version'):
        assert key in info
    assert info['n'] == 8 and info['d'] == 3 and info['seed'] == 0
    assert info['attempts'] >= 1
    assert info['girth'] >= 3
    assert isinstance(info['networkx_version'], str) and info['networkx_version']


# ------------------------------------------------------- determinism (F-rr-1)
def test_n8_d3_seed0_edges_match_stored_fingerprint():
    """ F-rr-1 (correctness audit, 2026-09-02): `ensemble.py` now passes an
    explicit `seed=random.Random(seed)` to `networkx.random_regular_graph`
    instead of relying on global `random` state. That switch was verified,
    by hand, to reproduce the SAME edge lists as the prior global-seed
    approach for every (n, d, seed) triple in
    `results/exact_addstrong.json` -- see `auditor_suggestions.md` F-rr-1.
    This test pins the n=8, d=3, seed=0 edge list (as drawn today, by the
    explicit-seed path) as a fingerprint, so a future networkx upgrade that
    silently changes the Steger-Wormald draw sequence is CAUGHT here rather
    than only suspected. If this ever legitimately needs to change (a
    networkx upgrade that changes the algorithm), update the fingerprint
    deliberately and note the networkx version bump in
    `auditor_suggestions.md`, not silently. """
    expected = [(0, 1), (0, 6), (0, 7), (1, 3), (1, 7), (2, 4), (2, 5),
                (2, 7), (3, 4), (3, 6), (4, 5), (5, 6)]
    assert E.edges(8, d=3, seed=0) == expected


# ---------------------------------------------------------------- registry
def test_registry_resolves_random_regular():
    cell = ('random_regular', 'edge_averaged')
    assert R.translate('random_regular') == cell
    mod = R.load(cell)
    assert mod is E
    assert mod.LAYER_RULE == 'edge_averaged'
