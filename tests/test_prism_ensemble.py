"""
Tests for `families/graphs/prism/ensemble.py`: the prism graph `Y_m`
(circular ladder, `n = 2m` qubits) itself, its `edge_averaged` layer, and its
automorphism generators.

Covers `n in (6, 8, 10, 12, 16)` (`m = 3, 4, 5, 6, 8`), promoting the module
docstring's claims -- cubic, connected, bipartite iff `m` even, and
`|Aut(Y_m)| = 4m` (except `m = 4`, the cube `Q_3`, order 48) -- to checked-in
tests rather than leaving them as asserted-but-unverified prose.

Mirrors `tests/test_hypercube_ensemble.py`'s structure and its independent
(not `ensemble`-derived) BFS connectivity/bipartiteness check and group-closure
helper.
"""

import pytest

from families.graphs.prism import ensemble as E

NS = (6, 8, 10, 12, 16)


def _bfs_connected_and_bipartite(n, edges):
    adj = [[] for _ in range(n)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    color = [-1] * n
    color[0] = 0
    frontier = [0]
    seen = 1
    is_bip = True
    while frontier:
        nxt = []
        for u in frontier:
            for v in adj[u]:
                if color[v] == -1:
                    color[v] = 1 - color[u]
                    seen += 1
                    nxt.append(v)
                elif color[v] == color[u]:
                    is_bip = False
        frontier = nxt
    return seen == n, is_bip


def _permutation_is_automorphism(n, edges, perm):
    edge_set = {(min(i, j), max(i, j)) for i, j in edges}
    mapped = {(min(perm[i], perm[j]), max(perm[i], perm[j]))
              for i, j in edges}
    return mapped == edge_set


def _group_closure(n, gens):
    identity = tuple(range(n))
    seen = {identity}
    frontier = [identity]
    gens = [tuple(g) for g in gens]
    while frontier:
        nxt = []
        for perm in frontier:
            for g in gens:
                composed = tuple(g[perm[v]] for v in range(n))
                if composed not in seen:
                    seen.add(composed)
                    nxt.append(composed)
        frontier = nxt
    return seen


# --------------------------------------------------------------- structural
@pytest.mark.parametrize('n', NS)
def test_m_of_and_vertex_count(n):
    m = E.m_of(n)
    assert 2 * m == n


def test_m_of_rejects_odd_n_and_n_below_6():
    with pytest.raises(ValueError):
        E.m_of(7)
    with pytest.raises(ValueError):
        E.m_of(4)
    with pytest.raises(ValueError):
        E.m_of(2)


@pytest.mark.parametrize('n', NS)
def test_graph_is_cubic(n):
    deg = [0] * n
    edges = E.edges(n)
    for i, j in edges:
        deg[i] += 1
        deg[j] += 1
    assert deg == [3] * n
    m = E.m_of(n)
    assert len(edges) == 3 * m


@pytest.mark.parametrize('n', NS)
def test_graph_is_connected_and_bipartite_iff_m_even(n):
    m = E.m_of(n)
    connected, is_bip = _bfs_connected_and_bipartite(n, E.edges(n))
    assert connected
    assert is_bip == (m % 2 == 0)


# ------------------------------------------------------------------ layers
@pytest.mark.parametrize('n', NS)
def test_layers_are_edge_averaged_singletons(n):
    """`edge_averaged` (`LAYER_RULE`): the outer list is a MIXTURE over
    exactly the edge set, one edge per inner list -- same shape path's,
    cycle's, hypercube's and lps's `layers()` produce, `[[e] for e in
    edges]`."""
    assert E.LAYER_RULE == 'edge_averaged'
    layers = E.layers(n)
    edges = E.edges(n)
    assert layers == [[e] for e in edges]
    assert all(len(gate_set) == 1 for gate_set in layers)


# ------------------------------------------------------------- automorphisms
@pytest.mark.parametrize('n', NS)
def test_generators_are_graph_automorphisms(n):
    edges = E.edges(n)
    for perm in E.automorphism_generators(n):
        assert len(perm) == n
        assert sorted(perm) == list(range(n))
        assert _permutation_is_automorphism(n, edges, perm)


@pytest.mark.parametrize('n', NS)
def test_generators_produce_the_full_automorphism_group_order(n):
    """`|Aut(Y_m)| = 4m` (`D_m x Z_2`), except `m = 4` (`n = 8`): the prism
    coincides with the cube graph `Q_3` there, whose automorphism group is
    larger, order 48 -- the module docstring's special case, checked here
    rather than left as prose."""
    m = E.m_of(n)
    expected_order = 48 if m == 4 else 4 * m
    group = _group_closure(n, E.automorphism_generators(n))
    assert len(group) == expected_order


def test_routes_declares_dense_2n_with_even_n_grid():
    routes = E.routes()
    assert 'dense_2n' in routes
    valid_n = routes['dense_2n']['valid_n']
    assert all(v % 2 == 0 for v in valid_n)
    assert set(NS) <= set(valid_n)
