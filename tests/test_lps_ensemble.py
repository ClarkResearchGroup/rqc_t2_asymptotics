"""
Tests for `families/graphs/lps/ensemble.py`: the LPS Cayley graph `X^{p,r}`
itself, and its `edge_averaged` layer.

Promotes the "VERIFIED, not just implemented" ad hoc claim in the module
docstring to a checked-in test (`PATTERN.md`'s do-not-let-a-claim-stay-a-
docstring rule).  Covers the `(p,r)` pairs `(13,5), (5,13), (5,17), (13,17)`
(all `r = 1 mod 4`) plus `(5,3)` (`r = 3 mod 4`, exercising the general
quaternion-algebra generator embedding in `_generator_matrices`) with
everything the docstring measures: vertex count, regularity, connectivity,
bipartiteness tied to `group_kind`, and the Ramanujan bound
`|lambda| <= 2 sqrt(p)` on every non-trivial adjacency eigenvalue.  Also
covers `(13,3)`, which raises `ValueError` rather than a wrong graph: `p+1=14`
generators is too many to stay collision-free on the `|PSL(2,3)|=12`-element
group.

TIMING.  Dense `eigvalsh` on the two largest instances here (`n=2184` for
`(5,13)`, `n=2448` for `(13,17)`, `n=4896` for `(5,17)`) is the only
non-trivial cost; measured on this machine, build + dense eigh for all four
pairs combined is ~24s, comfortably inside the 120s per-script cap and this
file's own 60s budget.  If that measurement stops holding on some other
machine, drop the spectral check on `(5,17)` (the largest instance) first --
its regularity/connectivity/bipartiteness checks are cheap and stay.
"""

import numpy as np
import pytest

from families.graphs.lps import ensemble as E

PAIRS = [(13, 5), (5, 13), (5, 17), (13, 17), (5, 3)]


def _dense_adjacency(p, r):
    n = E.n_qubits(p, r)
    A = np.zeros((n, n))
    for i, j in E.edges(p, r):
        A[i, j] = 1.0
        A[j, i] = 1.0
    return A


def _bfs_connected_and_bipartite(n, edges):
    """Independent (not `ensemble`-derived) BFS check: connectivity, and
    2-colourability, i.e. bipartiteness read off the edge list directly
    rather than by calling `E.is_bipartite`."""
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


# --------------------------------------------------------------- structural
@pytest.mark.parametrize('p,r', PAIRS)
def test_vertex_count_matches_the_group_order_formula(p, r):
    kind = E.group_kind(p, r)
    n = E.n_qubits(p, r)
    if kind == 'PSL':
        assert n == r * (r * r - 1) // 2
    else:
        assert n == r * (r * r - 1)


@pytest.mark.parametrize('p,r', PAIRS)
def test_graph_is_p_plus_1_regular(p, r):
    n = E.n_qubits(p, r)
    deg = [0] * n
    for i, j in E.edges(p, r):
        deg[i] += 1
        deg[j] += 1
    assert deg == [p + 1] * n


@pytest.mark.parametrize('p,r', PAIRS)
def test_graph_is_connected(p, r):
    n = E.n_qubits(p, r)
    connected, _ = _bfs_connected_and_bipartite(n, E.edges(p, r))
    assert connected


@pytest.mark.parametrize('p,r', PAIRS)
def test_bipartite_iff_group_kind_is_pgl(p, r):
    n = E.n_qubits(p, r)
    _, is_bip = _bfs_connected_and_bipartite(n, E.edges(p, r))
    assert is_bip == (E.group_kind(p, r) == 'PGL')
    assert is_bip == E.is_bipartite(p, r)


# ------------------------------------------------------------------ layers
@pytest.mark.parametrize('p,r', PAIRS)
def test_layers_are_edge_averaged_singletons(p, r):
    """`edge_averaged` (`LAYER_RULE`): the outer list is a MIXTURE over
    exactly the edge set, one edge per inner list -- same shape path's and
    cycle's `layers()` produce, `[[e] for e in edges]`."""
    assert E.LAYER_RULE == 'edge_averaged'
    layers = E.layers(p, r)
    edges = E.edges(p, r)
    assert layers == [[e] for e in edges]
    assert all(len(gate_set) == 1 for gate_set in layers)
    assert len(layers) == len(edges) == (p + 1) * E.n_qubits(p, r) // 2


# ------------------------------------------------------- Ramanujan spectrum
@pytest.mark.parametrize('p,r', PAIRS)
def test_ramanujan_bound_on_nontrivial_eigenvalues(p, r):
    A = _dense_adjacency(p, r)
    w = np.linalg.eigvalsh(A)
    bipartite = E.is_bipartite(p, r)
    tol = 1e-8

    # the trivial +(p+1) eigenvalue: exactly one, connectedness
    top = np.isclose(w, p + 1, atol=tol)
    assert top.sum() == 1

    if bipartite:
        # connected bipartite d-regular graphs also have -(p+1), once
        bottom = np.isclose(w, -(p + 1), atol=tol)
        assert bottom.sum() == 1
        rest = w[~(top | bottom)]
    else:
        # non-bipartite: -(p+1) must NOT appear
        assert not np.isclose(w, -(p + 1), atol=tol).any()
        rest = w[~top]

    bound = 2 * np.sqrt(p)
    assert np.abs(rest).max() <= bound + tol


# ------------------------------------------------------ r = 3 mod 4 (new)
def test_r_3_mod_4_generators_are_the_general_quaternion_embedding():
    """`(5,3)`: the smallest LPS member once `r = 1 mod 4` is no longer
    required (README's "n-resolution" section).  `n=24`, `PGL(2,3)=S4`,
    6-regular, connected, bipartite; also pins the diameter and girth a
    previous agent computed by an independent networkx build."""
    p, r = 5, 3
    assert E.group_kind(p, r) == 'PGL'
    assert E.n_qubits(p, r) == 24
    n = E.n_qubits(p, r)
    edges = E.edges(p, r)
    connected, is_bip = _bfs_connected_and_bipartite(n, edges)
    assert connected
    assert is_bip
    deg = [0] * n
    for i, j in edges:
        deg[i] += 1
        deg[j] += 1
    assert deg == [6] * n

    import networkx as nx
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(edges)
    assert nx.diameter(G) == 3
    assert nx.girth(G) == 4


def test_p_13_r_3_raises_valueerror_on_generator_collision():
    """`p+1=14` generators cannot stay collision-free on the 12-element
    `PSL(2,3)`: `_build` must refuse to silently return a wrong (non-14-
    regular) graph."""
    with pytest.raises(ValueError):
        E._build(13, 3)
