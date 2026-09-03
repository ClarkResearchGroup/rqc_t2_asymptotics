"""
Tests for `families/graphs/tree/ensemble.py`: the incomplete `d`-ary tree
(BFS fill, root `0`), its `edge_averaged` layer, and its per-instance
diagnostics.

Covers `n in 4..16` (default `d=2`): `n` vertices means `n-1` edges,
connected and acyclic (a tree, checked independently of `_build`'s own
bookkeeping via a from-scratch BFS/union-find pass over the edge list), max
degree `<= d+1 = 3`, and height `== floor(log2(n))` (the closed form for a
BFS-filled binary tree). Also pins the hand-checked `n=7` construction from
the task brief and a `routes()`/registry smoke test.
"""

import math

import pytest

from families.graphs.tree import ensemble as E

NS = tuple(range(4, 17))


def _bfs_connected_and_acyclic(n, edges):
    """ Independent structural check: `n` vertices, `n-1` edges, connected,
    no cycle -- the standard "tree" characterization, verified by BFS/degree
    count rather than trusted from `_build`'s own construction. """
    assert len(edges) == n - 1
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
    connected = len(seen) == n
    # n vertices, n-1 edges, connected together imply acyclic (a connected
    # graph with exactly n-1 edges on n vertices is a tree by the standard
    # graph-theory characterization -- no separate cycle search needed).
    return connected


# --------------------------------------------------------------- structural
@pytest.mark.parametrize('n', NS)
def test_n_vertices_n_minus_1_edges_connected(n):
    edges = E.edges(n)
    assert _bfs_connected_and_acyclic(n, edges)


@pytest.mark.parametrize('n', NS)
def test_edges_are_within_range_and_no_self_loops(n):
    edges = E.edges(n)
    for i, j in edges:
        assert 0 <= i < n and 0 <= j < n
        assert i != j


@pytest.mark.parametrize('n', NS)
def test_max_degree_at_most_d_plus_1(n):
    info = E.instance_info(n)
    assert info['max_degree'] <= E.DEFAULT_D + 1


@pytest.mark.parametrize('n', NS)
def test_height_equals_floor_log2_n_for_d_2(n):
    info = E.instance_info(n)
    assert info['depth'] == math.floor(math.log2(n))


@pytest.mark.parametrize('n', NS)
def test_diameter_at_least_height_and_finite(n):
    info = E.instance_info(n)
    assert info['diameter'] >= info['depth']
    assert info['diameter'] <= 2 * info['depth']


@pytest.mark.parametrize('n', NS)
def test_leaves_plus_internal_equals_n(n):
    info = E.instance_info(n)
    edges = E.edges(n)
    parents = {i for i, j in edges}
    n_internal = len(parents)
    assert info['n_leaves'] == n - n_internal


def test_n_below_2_raises():
    with pytest.raises(ValueError):
        E.edges(1)
    with pytest.raises(ValueError):
        E.edges(0)


def test_d_below_1_raises():
    with pytest.raises(ValueError):
        E.edges(5, d=0)


# ------------------------------------------------ hand-checked construction
def test_n_7_matches_hand_checked_construction():
    """ Task brief's own hand check: `incomplete_tree(7, 2)` gives edges
    `(0,1),(0,2),(1,3),(1,4),(2,5),(2,6)` in exactly this order. """
    assert E.edges(7) == [(0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (2, 6)]


def test_n_7_instance_info():
    info = E.instance_info(7)
    assert info == dict(n=7, d=2, max_degree=3, n_leaves=4, depth=2,
                         diameter=4)


# --------------------------------------------------------------------- d=3
def test_ternary_tree_max_degree():
    """ `d=3`: max degree `<= 4`, still a tree (n-1 edges, connected). """
    n = 13
    edges = E.edges(n, d=3)
    assert _bfs_connected_and_acyclic(n, edges)
    info = E.instance_info(n, d=3)
    assert info['max_degree'] <= 4


# ---------------------------------------------------------------- layers()
@pytest.mark.parametrize('n', (4, 7, 10, 16))
def test_layers_shape(n):
    spec = E.layers(n)
    edges = E.edges(n)
    assert len(spec) == len(edges) == n - 1
    for gate_set in spec:
        assert len(gate_set) == 1
    flat = [gs[0] for gs in spec]
    assert flat == edges


# ------------------------------------------------------------ site_roles()
def test_site_roles_n_7():
    roles = E.site_roles(7)
    assert roles[0]['role'] == 'root' and roles[0]['depth'] == 0
    for v in (3, 4, 5, 6):
        assert roles[v]['role'] == 'leaf' and roles[v]['depth'] == 2
    for v in (1, 2):
        assert roles[v]['role'] == 'internal' and roles[v]['depth'] == 1


@pytest.mark.parametrize('n', NS)
def test_site_roles_cover_every_vertex_exactly_once(n):
    roles = E.site_roles(n)
    assert set(roles) == set(range(n))
    assert sum(1 for r in roles.values() if r['role'] == 'leaf') == \
        E.instance_info(n)['n_leaves']


# ---------------------------------------------------------------- routes()
def test_routes_declares_dense_2n():
    routes = E.routes()
    assert 'dense_2n' in routes
    assert routes['dense_2n']['valid_n'] == tuple(range(4, 23))
    assert routes['dense_2n']['exact'] is True


# --------------------------------------------------------------- registry
def test_registry_cell_loads():
    from shared import registry as R
    mod = R.load(('tree', 'edge_averaged'))
    assert mod.LAYER_RULE == 'edge_averaged'
    assert mod.edges(7) == [(0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (2, 6)]
