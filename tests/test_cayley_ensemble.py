"""
Tests for `families/graphs/cayley/ensemble.py`: the generic `Cay(G, S)`
construction, its three `S_m`-tower instances (`sym_tc`, `sym_star`,
`sym_bubble`), its `edge_averaged` layer, and its automorphism generators.

`sym_tc` at `n = 6` (`m=3`) and `n = 24` (`m=4`); `sym_star`/`sym_bubble` only
at `n = 24` (`m=4`), per the handover.  Structural facts below (bipartiteness,
girth, diameter) are COMPUTED here and asserted, not assumed -- documented
inline with why each comes out the way it does.

BIPARTITENESS FLIPS BETWEEN `m=3` AND `m=4` FOR `sym_tc`.  A Cayley graph
`Cay(G, S)` is bipartite whenever every generator in `S` is an ODD
permutation (sign is then a graph 2-colouring homomorphism `G -> Z_2`).
`sym_tc`'s generators are `t` (a transposition, always odd) and `c` (the
`m`-cycle, parity `(-1)^{m-1}`): at `m=3`, `c` is a 3-cycle, EVEN, so `S` is
mixed-parity and the graph need not be (and is not) bipartite; at `m=4`, `c`
is a 4-cycle, ODD, so all of `S` is odd and the graph IS bipartite.
`sym_star`/`sym_bubble` at `m=4` generate purely from transpositions (always
odd), so both are bipartite there too.

TIMING.  `close_group`/edge/automorphism construction at `n=24` (`|G|=24`) is
milliseconds; `networkx` cross-checks of `|Aut|` (up to 144) by enumerating
self-isomorphisms of a 24-vertex graph take well under a second. The whole
file runs in a few seconds, comfortably under the 60s budget.
"""

from math import factorial

import networkx as nx
import pytest

from families.graphs.cayley import ensemble as E


def _dense_edges_as_nx(n, instance):
    edges = E.edges(n, instance)
    g = nx.Graph()
    g.add_nodes_from(range(n))
    g.add_edges_from(edges)
    return g, edges


def _permutation_is_automorphism(edges, perm):
    edge_set = {(min(i, j), max(i, j)) for i, j in edges}
    mapped = {(min(perm[i], perm[j]), max(perm[i], perm[j])) for i, j in edges}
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
@pytest.mark.parametrize('n', (6, 24))
def test_sym_tc_vertex_count_and_regularity(n):
    m = E.m_of(n, 'sym_tc')
    assert factorial(m) == n
    edges = E.edges(n, 'sym_tc')
    deg = [0] * n
    for i, j in edges:
        deg[i] += 1
        deg[j] += 1
    assert deg == [3] * n
    assert len(edges) == 3 * n // 2


@pytest.mark.parametrize('n', (6, 24))
def test_sym_tc_connected(n):
    g, _ = _dense_edges_as_nx(n, 'sym_tc')
    assert nx.is_connected(g)


def test_sym_tc_bipartiteness_flips_with_m():
    """ m=3 (n=6): mixed-parity generators, NOT bipartite. m=4 (n=24): every
    generator odd, bipartite. See module docstring. """
    g6, _ = _dense_edges_as_nx(6, 'sym_tc')
    g24, _ = _dense_edges_as_nx(24, 'sym_tc')
    assert nx.is_bipartite(g6) is False
    assert nx.is_bipartite(g24) is True


# ------------------------------------------------------------------ layers
@pytest.mark.parametrize('n', (6, 24))
def test_sym_tc_layers_are_edge_averaged_singletons(n):
    assert E.LAYER_RULE == 'edge_averaged'
    layers = E.layers(n, 'sym_tc')
    edges = E.edges(n, 'sym_tc')
    assert layers == [[e] for e in edges]
    assert all(len(gate_set) == 1 for gate_set in layers)


# ------------------------------------------------------------- automorphisms
@pytest.mark.parametrize('n', (6, 24))
def test_sym_tc_generators_are_graph_automorphisms(n):
    edges = E.edges(n, 'sym_tc')
    for perm in E.automorphism_generators(n, 'sym_tc'):
        assert len(perm) == n
        assert sorted(perm) == list(range(n))
        assert _permutation_is_automorphism(edges, perm)


@pytest.mark.parametrize('n,expected_order', [(6, 12), (24, 48)])
def test_sym_tc_automorphism_group_order(n, expected_order):
    """ Closure of `automorphism_generators` has this order (translations by
    the 3 generators of S, plus conjugation by the normalising elements found
    by brute force), pinned and cross-checked against `networkx`'s own
    self-isomorphism count of the same graph. """
    gens = E.automorphism_generators(n, 'sym_tc')
    group = _group_closure(n, gens)
    assert len(group) == expected_order

    g, _ = _dense_edges_as_nx(n, 'sym_tc')
    gm = nx.algorithms.isomorphism.GraphMatcher(g, g)
    nx_count = sum(1 for _ in gm.isomorphisms_iter())
    assert nx_count == expected_order


# ----------------------------------------------------------- sym_star / bubble
@pytest.mark.parametrize('instance', ('sym_star', 'sym_bubble'))
def test_star_and_bubble_degree_at_n24(instance):
    m = E.m_of(24, instance)
    assert m == 4
    edges = E.edges(24, instance)
    deg = [0] * 24
    for i, j in edges:
        deg[i] += 1
        deg[j] += 1
    assert deg == [m - 1] * 24  # m - 1 = 3 for m = 4


def test_sym_star_girth_and_diameter_at_n24():
    """ Per the survey cited in the handover: sym_star (star transpositions,
    m=4) has girth 6, diameter 4. """
    g, _ = _dense_edges_as_nx(24, 'sym_star')
    assert nx.is_connected(g)
    assert nx.girth(g) == 6
    assert nx.diameter(g) == 4


# ----------------------------------------------------------------- routes()
def test_routes_declares_dense_2n_for_n6_and_n24():
    routes = E.routes()
    assert 'dense_2n' in routes
    assert routes['dense_2n']['valid_n'] == (6, 24)
    assert routes['dense_2n']['exact'] is True
