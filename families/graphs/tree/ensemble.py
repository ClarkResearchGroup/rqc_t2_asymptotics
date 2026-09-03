#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The incomplete `d`-ary tree ensemble: what one depth step is, and the graph
itself.

Ported from the user's `graph_convergence.py` (`incomplete_tree(N, d)`): BFS
FILL.  Root `0`.  A queue of parents, starting with just the root.  Pop a
parent, give it `min(d, remaining)` children, numbered consecutively from the
next unused id (`remaining = n - next_id`, so the LAST parent touched may get
fewer than `d` children if `n` runs out first); each new child is pushed onto
the queue so it can later receive its own children, but ONLY WHILE nodes
remain to be handed out -- once `next_id == n` no further parent is popped,
even if the queue is nonempty. Returns the edge list `[(parent, child)]`.

Default `d = 2` (binary). Every `n >= 2` is valid (`n = 1` is a single node,
no edges, degenerate for the additive_strong query rows this repo studies,
so `edges`/`layers` reject it below the ensemble's own natural floor;
`routes()`'s `valid_n` is the narrower range actually driven, `4..22`).

MOTIVATION (why this family, on top of the ones already in `graphs/`).  A
lightcone argument says the CIRCUIT DEPTH needed for `additive_strong`
convergence must be at least enough for information to reach every pair of
sites -- i.e. at least the graph's diameter, in the `edge_averaged` layer
rule's own units (one random edge per layer). That makes "how small can the
lightcone-forcing depth be while the graph still has an EXPONENTIALLY LARGE
lightcone at fixed depth" a live question, and this family sits at one
extreme of it: bounded degree (max degree `<= d+1 = 3` for the default
binary tree -- degree does not grow with `n`, unlike `star` or `complete`),
diameter `~ 2*log2(n)` (a genuine SMALL-WORLD graph: depth logarithmic in
size, unlike `path`/`cycle`'s linear diameter), a point constructible at
EVERY `n >= 2` (unlike `prism`'s even-only or `hypercube`'s powers-of-2), and
fully DETERMINISTIC -- one specific graph at each `n`, no instance averaging
(unlike `random_regular`'s seeded draws). Where `random_regular` gets bounded
degree AND small-world diameter by RANDOM construction, this family gets
both from a single deterministic, maximally regular combinatorial rule: as
local as a graph can be (bounded degree) while still growing its lightcone
exponentially with depth.

`n` VS `N`.  The ported function's own signature is `incomplete_tree(N, d)`;
every function below takes `n`, matching the project-wide convention
(`README.md`, and every other `graphs/*` cell) that `n` names the qubit
count. `N` never appears as a parameter name here.

NOT VERTEX-TRANSITIVE.  Unlike `path`/`cycle`/`complete`/`star`/`prism`/
`hypercube`/`cayley` (each vertex-transitive, or -- `lps`/`random_regular` --
at least usually close to it), a tree's root, internal and leaf sites are
structurally different: the root has no parent, an internal (non-root,
non-leaf) node has both a parent and `<= d` children, and a leaf has a parent
and no children. So which site an `additive_strong` query probe sits on
matters here exactly as it does for `random_regular` -- see
`exact_addstrong.py`'s per-site sweep and the site's ROLE (root / internal /
leaf) recorded alongside every `T_reach`.

THE RULE IS `edge_averaged`, same convention as every other `graphs/*` cell:
the outer list `layers()` returns is a MIXTURE (averaged uniformly over the
`n-1` edges), the inner list is a PRODUCT of simultaneous disjoint gates, and
every inner list here has exactly one edge. ONE LAYER IS ONE GATE
(`PATTERN.md` section 0.7): `s` and `T` coincide, no gates-per-layer factor
to reconcile.
"""

#: Axis 2 of the registry grid. Required, no default: a family that has not
#: declared its rule fails to resolve rather than quietly receiving the
#: wrong one, and receiving the wrong one is numerically silent.
LAYER_RULE = 'edge_averaged'

#: Module-level default, matching `random_regular.ensemble`'s
#: `DEFAULT_D`/`DEFAULT_SEED` convention (looked up at call time inside each
#: function body, not bound as a literal parameter default) so an external
#: driver that calls `layers(n)` with no `d` of its own still gets a
#: consistent, overridable choice.
DEFAULT_D = 2


def _resolve_d(d):
    return DEFAULT_D if d is None else d


def _build(n, d):
    """ The user's `incomplete_tree(N, d)`, BFS fill, module docstring above.
    Returns `(edge_list, children_of, parent_of)`: `children_of[v]` is the
    (possibly empty) list of `v`'s children in construction order,
    `parent_of[v]` is `v`'s parent (`None` for the root). """
    if n < 2:
        raise ValueError(f'tree needs n >= 2, got n={n}')
    if d < 1:
        raise ValueError(f'tree needs d >= 1, got d={d}')

    edge_list = []
    children_of = {v: [] for v in range(n)}
    parent_of = {0: None}
    queue = [0]
    qi = 0
    next_id = 1
    while next_id < n and qi < len(queue):
        parent = queue[qi]
        qi += 1
        remaining = n - next_id
        k = min(d, remaining)
        for _ in range(k):
            child = next_id
            edge_list.append((parent, child))
            children_of[parent].append(child)
            parent_of[child] = parent
            queue.append(child)
            next_id += 1
        if next_id >= n:
            break
    return edge_list, children_of, parent_of


def edges(n, d=None):
    """ The `n-1` edges of the incomplete `d`-ary tree on `n` nodes, as
    `(parent, child)` pairs in BFS-fill construction order (NOT sorted
    ascending by convention -- `parent < child` always holds here since
    children are numbered strictly after their parent, so this order already
    satisfies `i < j` on every pair; unlike `random_regular`/`prism`, which
    sort explicitly, no sort is needed). """
    d = _resolve_d(d)
    edge_list, _, _ = _build(n, d)
    return edge_list


def layers(n, d=None):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: `[[e] for e in edges]`, the same shape every other `graphs/*` cell
    produces. """
    return [[e] for e in edges(n, d)]


def _bfs_depths(n, children_of):
    """ Depth of every vertex from the root (root depth 0), by BFS over the
    already-built parent/child structure -- independent of `edges()`'s own
    list order, so this is a genuine second check of connectivity/acyclicity
    rather than trusting the construction. """
    depth = {0: 0}
    frontier = [0]
    while frontier:
        nxt = []
        for u in frontier:
            for v in children_of[u]:
                depth[v] = depth[u] + 1
                nxt.append(v)
        frontier = nxt
    return depth


def _diameter(n, edges_list):
    """ Tree diameter by the standard two-BFS algorithm (exact for trees:
    BFS from any vertex to find a farthest vertex `u`, then BFS from `u`;
    the farthest vertex from `u` is at distance = the diameter). """
    adj = [[] for _ in range(n)]
    for i, j in edges_list:
        adj[i].append(j)
        adj[j].append(i)

    def bfs(src):
        dist = {src: 0}
        frontier = [src]
        while frontier:
            nxt = []
            for u in frontier:
                for v in adj[u]:
                    if v not in dist:
                        dist[v] = dist[u] + 1
                        nxt.append(v)
            frontier = nxt
        far = max(dist, key=dist.get)
        return far, dist[far]

    u, _ = bfs(0)
    _, ecc_u = bfs(u)
    return ecc_u


def instance_info(n, d=None):
    """ Per-instance diagnostics: max degree, number of leaves, depth
    (height, i.e. the max root-to-vertex distance), and diameter. Every
    quantity is read off the actual constructed graph (BFS/degree-count),
    not a closed-form guess, so a construction bug shows up as a wrong
    number here rather than only in a hand-checked test case. """
    d = _resolve_d(d)
    edge_list, children_of, parent_of = _build(n, d)
    degree = [0] * n
    for i, j in edge_list:
        degree[i] += 1
        degree[j] += 1
    depths = _bfs_depths(n, children_of)
    n_leaves = sum(1 for v in range(n) if not children_of[v])
    height = max(depths.values())
    diameter = _diameter(n, edge_list)
    return dict(
        n=n, d=d,
        max_degree=max(degree),
        n_leaves=n_leaves,
        depth=height,
        diameter=diameter)


def site_roles(n, d=None):
    """ Per-vertex `dict(role=..., depth=...)` for every `v = 0..n-1`:
    `role` is `'root'` (`v == 0`), `'leaf'` (no children) or `'internal'`
    (has both a parent and at least one child); `depth` is the BFS distance
    from the root. Used by `exact_addstrong.py`/`rank8_maxsite.py` to
    annotate a query site with WHAT it structurally is, since this family is
    not vertex-transitive (module docstring) and the site matters. """
    d = _resolve_d(d)
    edge_list, children_of, parent_of = _build(n, d)
    depths = _bfs_depths(n, children_of)
    out = {}
    for v in range(n):
        if v == 0:
            role = 'root'
        elif not children_of[v]:
            role = 'leaf'
        else:
            role = 'internal'
        out[v] = dict(role=role, depth=depths[v])
    return out


def routes():
    """ The named routes producing a number for this family, with the `n`
    range each is valid on (`CONVENTIONS.md` section 3). Mirrors
    `graphs/prism.routes()`'s `dense_2n` entry.

    `valid_n = tuple(range(4, 23))`: the ensemble itself is constructible at
    every `n >= 2` (module docstring), but this is the range actually driven
    by this family's numerical campaigns -- see `README.md`/`working_notes.md`
    for what is on disk within it. """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'the n-1 edges of the incomplete d-ary tree on n nodes '
                    '(BFS fill, root 0, d=2 default)',
            'valid_n': tuple(range(4, 23)),
            'exact': True,
            'note': 'cost is (n-1) * 2^n per depth -- linear in the '
                    'mixture size, same as path/cycle/prism/hypercube/lps/'
                    'cayley/random_regular. The wall is 2^n memory, not the '
                    'mixture. NOT vertex-transitive (root/internal/leaf '
                    'sites differ), so which site the query probe sits on '
                    'matters -- see exact_addstrong.py\'s per-site sweep.',
        },
    }
