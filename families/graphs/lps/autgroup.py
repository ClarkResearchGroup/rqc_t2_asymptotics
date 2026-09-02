#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`Aut(X^{p,r})` as site permutations, by the Cayley structure rather than by a
generic graph-isomorphism search.

Why this module exists: the first attempt at the `n=24` lumped run reached for
`networkx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter()` and
was still inside VF2 after 15 minutes of wall time on `X^{5,3}` (24 vertices,
72 edges), producing nothing -- recorded in `working_notes.md`.  A Cayley graph
carries its own automorphisms explicitly, so no search is needed; the whole
group drops out of the group law in well under a second.

THE CONSTRUCTION.  `X^{p,r} = Cay(G, S)` with `G` one of `PSL(2,r)`/`PGL(2,r)`
and `S` the `p+1` reduced Lipschitz generators (`ensemble._generator_matrices`),
edges `v ~ v g` for `g in S`.  Three families of maps preserve that edge set:

  * LEFT translations `lam_h: v -> h v`.  Always automorphisms:
    `(h v) g = h (v g)`, so an edge maps to an edge for every `h in G`.
    `|G|` of them.
  * RIGHT translations `rho_h: v -> v h`.  An automorphism iff
    `h^{-1} S h = S`, i.e. iff `h` is in the SETWISE NORMALISER of `S` under
    conjugation: the edge `{v, v s}` maps to `{v h, v s h} = {v h, (v h)(h^{-1}
    s h)}`.  When `S` is a union of conjugacy classes -- which it is for
    `(p,r) = (5,3)` -- the normaliser is all of `G` and there are `|G|` of them.
  * The INVERSION map `iota: v -> v^{-1}`.  The edge `{v, v s}` maps to
    `{v^{-1}, s^{-1} v^{-1}} = {v^{-1}, v^{-1} (v s^{-1} v^{-1})}`, an edge iff
    `v s^{-1} v^{-1} in S` for every `v` and `s`, i.e. iff `S` is closed under
    both inversion and conjugation.  `S` is always closed under inversion (it
    is a symmetric generating set); conjugation-closure is family-dependent, so
    `iota` is TESTED, not assumed.

SOUNDNESS vs COMPLETENESS.  Every map this module returns is verified
edge-preserving before it is returned (`_is_automorphism`), so the group is
always a genuine SUBGROUP of `Aut`.  That is all the lumping route needs:
lumping by any subgroup of `Aut` is exact (`lem:equivariance` asks only that
the group preserve the layer ensemble), a smaller group merely lumps less.
Whether the subgroup is ALL of `Aut` is a separate question, settled here for
small graphs by `exhaustive_automorphisms` -- an independent, exhaustive
backtracking search over distance-preserving bijections, which is an upper
bound on `Aut` because every automorphism preserves distances.  For `X^{5,3}`
the two routes agree exactly at order 1152, so 1152 is `|Aut(X^{5,3})|`
outright, not a lower bound (`tests/test_lps_autgroup.py` pins this).

`|Aut(X^{5,3})| = 1152`, NOT 48.  The 48 that appears in this family's earlier
notes is the `n=8` hypercube fixture's group order, transcribed by mistake; it
was never measured on an LPS graph (the measurement stalled).  The correction
matters numerically, not just bibliographically: `Stab(b=0)` is the whole of
`Aut`, so the `b=0` label chain has 18685 orbits (exact, by Burnside over the
1152 elements) rather than the ~350000 that `2^24/48` predicted.
"""

import numpy as np

from families.graphs.lps import ensemble as _ens


# ------------------------------------------------------------ group plumbing
def _group_law(p, r):
    """ `(verts, index, mul, inv, identity)` for the Cayley group of `X^{p,r}`.

    `verts` is `ensemble._build`'s vertex list in ITS order, so `index[v]` is
    exactly the site number the edge list uses -- the permutations this module
    returns are site permutations in the family's own site numbering, ready to
    hand to `shared.orbits`.

    `inv` is the modular adjugate, `O(1)` per element: for `(a,b,c,d)` with
    `det != 0 mod r` the inverse class is `(d, -b, -c, a)` (the `1/det` scalar
    is projectively irrelevant, but is applied anyway before canonicalising so
    the `PSL` branch still sees a determinant-1 matrix).  Written this way
    rather than as an `O(|G|^2)` lookup table because `|G| = r(r^2-1)` is 2184
    already at `r = 13`.
    """
    verts, _edges = _ens._build(p, r)
    kind = _ens.group_kind(p, r)
    canon = _ens._canonical_psl if kind == 'PSL' else _ens._canonical_pgl
    index = {v: i for i, v in enumerate(verts)}

    def mul(x, y):
        return canon(_ens._matmul(x, y, r), r)

    def inv(x):
        a, b, c, d = x
        det = (a * d - b * c) % r
        if det == 0:
            raise ValueError(f'{x} is singular mod {r}')
        s = _ens._mod_inverse(det, r)
        return canon(((d * s) % r, (-b * s) % r,
                      (-c * s) % r, (a * s) % r), r)

    identity = canon((1, 0, 0, 1), r)
    return verts, index, mul, inv, identity


def _generating_set(p, r):
    """ `S` as canonical group elements, exactly the set `ensemble._build` uses
    to lay down edges (including `PSL`'s `1/sqrt(p)` rescale). """
    kind = _ens.group_kind(p, r)
    if kind == 'PSL':
        from sympy.ntheory.residue_ntheory import sqrt_mod
        s_inv = _ens._mod_inverse(sqrt_mod(p % r, r, all_roots=True)[0], r)
        gens = [tuple((x * s_inv) % r for x in g)
                for g in _ens._generator_matrices(p, r)]
        canon = _ens._canonical_psl
    else:
        gens = _ens._generator_matrices(p, r)
        canon = _ens._canonical_pgl
    return sorted({canon(g, r) for g in gens})


def _is_automorphism(perm, edges, adjacency):
    """ Does the site permutation `perm` map every edge to an edge? """
    for i, j in edges:
        if int(perm[j]) not in adjacency[int(perm[i])]:
            return False
    return True


def _adjacency(n, edges):
    adj = [set() for _ in range(n)]
    for i, j in edges:
        adj[int(i)].add(int(j))
        adj[int(j)].add(int(i))
    return adj


# ------------------------------------------------------- the structural route
def automorphism_generators(p, r, verify=True):
    """ A SMALL set of site permutations generating the Cayley-structure
    subgroup of `Aut(X^{p,r})`; a list of length-`n` int64 index arrays
    (`perm[i]` = image of site `i`), suitable to hand straight to
    `shared.orbits.stab_orbits` / `stabilizer` / `canonical_labels`.

    At most `2(p+1) + 1` elements, and independent of `|G|`: `S` generates `G`,
    so left translations by `S` generate ALL `|G|` left translations without
    ever enumerating them, and the same holds on the right.  That matters --
    `|G| = r(r^2-1)` is 2184 at `r=13` and 6:1e5 at `r=61`, so anything that
    materialises one permutation per group element does not survive past the
    smallest member of the family.

    Which seeds are taken:
      * `lam_s: v -> s v` for every `s in S`.  Unconditional.
      * `rho_s: v -> v s` for every `s in S` that normalises `S`
        (`s^{-1} S s == S`).  If `S` is a union of conjugacy classes -- as it
        is for `(p,r) = (5,3)`, where `S` is the class of the six elements of
        order 4 in `PGL(2,3) ~= S4` -- every `s` qualifies and these generate
        all right translations.
      * `iota: v -> v^{-1}`, iff it is edge-preserving.

    VERIFICATION AND SOUNDNESS.  With `verify=True` every SEED is checked
    edge-preserving.  That is enough for the whole generated group: `Aut` is
    closed under composition, so a group generated by verified automorphisms
    consists entirely of automorphisms.  Checking the seeds is `O(p |E|)`;
    checking the closure would be `O(|Aut| |E|)`, which is the thing this
    module exists to avoid.

    The result is therefore always a certified SUBGROUP of `Aut`, which is all
    the lumping route needs (`lem:equivariance` asks the group to preserve the
    layer ensemble, nothing more; a smaller group lumps less, never wrongly).
    Whether it is ALL of `Aut` is checked separately, and only for small
    graphs, by `exhaustive_automorphisms`.
    """
    verts, edges = _ens._build(p, r)
    n = len(verts)
    adj = _adjacency(n, edges)
    _v, index, mul, inv, _identity = _group_law(p, r)
    S = _generating_set(p, r)

    seeds, seen = [], set()

    def add(perm, what):
        key = tuple(int(x) for x in perm)
        if key in seen:
            return
        if verify and not _is_automorphism(perm, edges, adj):
            raise AssertionError(
                f'automorphism_generators({p}, {r}): the candidate {what} is '
                f'not edge-preserving -- the Cayley reasoning in this module '
                f'does not hold for this (p, r); do not lump by this group')
        seen.add(key)
        seeds.append(np.asarray(perm, dtype=np.int64))

    for s in S:
        add([index[mul(s, v)] for v in verts], f'left translation by {s}')

    for s in S:
        si = inv(s)
        if sorted({mul(mul(si, t), s) for t in S}) == S:
            add([index[mul(v, s)] for v in verts],
                f'right translation by {s}')

    iota = [index[inv(v)] for v in verts]
    if _is_automorphism(iota, edges, adj):
        add(iota, 'inversion v -> v^{-1}')

    return seeds


def structural_automorphisms(p, r):
    """ The full element list of the group `automorphism_generators(p, r)`
    generates, as a `(|H|, n)` int64 array.

    Only sensible when that group is small enough to enumerate -- it has order
    up to `2 |G|^2 / |Z(G)|`, i.e. 1152 at `(5,3)` but ~9.5e6 at `(5,13)`.
    Callers that only need to LUMP should use `automorphism_generators`
    directly and let `shared.orbits` close whatever it needs.
    """
    from shared.orbits import close_group
    gens = automorphism_generators(p, r)
    return close_group(gens, gens[0].shape[0])


# ---------------------------------------------------- the independent checker
def exhaustive_automorphisms(n, edges, cap=200000):
    """ ALL automorphisms of the graph `(n, edges)`, by exhaustive backtracking
    over distance-preserving bijections.  Independent of everything above: it
    knows nothing about Cayley structure, only the edge list.

    Every automorphism preserves graph distance, so the distance-preserving
    bijections are a superset of `Aut`; each candidate found is then checked
    edge-preserving, and only survivors are returned.  The result is therefore
    `Aut` EXACTLY -- not a lower bound -- which is what makes it a usable
    completeness check on `structural_automorphisms`.

    Exponential in the worst case.  Intended for `n` in the tens (`n=24` runs
    in well under a second because the all-pairs distance constraint prunes
    almost immediately); `cap` raises rather than silently truncating, so a
    graph with a huge automorphism group cannot quietly return a partial group.
    """
    edges = [(int(i), int(j)) for i, j in edges]
    adj = _adjacency(n, edges)

    INF = n + 1
    dist = np.full((n, n), INF, dtype=np.int64)
    for s in range(n):
        dist[s, s] = 0
        frontier, d = [s], 0
        while frontier:
            d += 1
            nxt = []
            for u in frontier:
                for w in adj[u]:
                    if dist[s, w] == INF:
                        dist[s, w] = d
                        nxt.append(w)
            frontier = nxt
    if (dist == INF).any():
        raise ValueError('exhaustive_automorphisms needs a connected graph')

    # BFS order, so every newly assigned vertex is already constrained by an
    # assigned neighbour rather than only by far-away vertices
    order, seen, qi = [0], {0}, 0
    while qi < len(order):
        u = order[qi]
        qi += 1
        for w in sorted(adj[u]):
            if w not in seen:
                seen.add(w)
                order.append(w)
    assert len(order) == n

    sols = []
    img = [-1] * n
    used = [False] * n

    def bt(k):
        if len(sols) > cap:
            raise RuntimeError(
                f'exhaustive_automorphisms: more than {cap} automorphisms; '
                f'raise `cap` deliberately rather than trusting a truncation')
        if k == n:
            sols.append(list(img))
            return
        u = order[k]
        for c in range(n):
            if used[c]:
                continue
            ok = True
            for m in range(k):
                v = order[m]
                if dist[u, v] != dist[c, img[v]]:
                    ok = False
                    break
            if ok:
                img[u] = c
                used[c] = True
                bt(k + 1)
                used[c] = False
                img[u] = -1

    bt(0)
    group = np.array(sorted(tuple(s) for s in sols), dtype=np.int64)
    keep = [g for g in group if _is_automorphism(g, edges, adj)]
    return np.stack(keep, axis=0).astype(np.int64)


# --------------------------------------------------------------- convenience
def automorphism_order(p, r):
    """ `|structural_automorphisms(p, r)|`.  Enumerates the group; see that
    function's note on when that is affordable. """
    return int(structural_automorphisms(p, r).shape[0])


if __name__ == '__main__':
    import time
    # (5,3) only: it is the sole LPS graph with n < 2184, and both routes here
    # enumerate a group of order up to 2|G|^2, which is ~9.5e6 already at
    # (5,13).  Adding a bigger (p,r) to this demo is not a small change.
    p, r = 5, 3
    n = _ens.n_qubits(p, r)
    _verts, edges = _ens._build(p, r)

    t0 = time.time()
    gens = automorphism_generators(p, r)
    t_g = time.time() - t0
    print(f'X^{{{p},{r}}}: n={n}, |E|={len(edges)}, '
          f'{len(gens)} verified seed generators ({t_g:.2f}s)')

    t0 = time.time()
    G = structural_automorphisms(p, r)
    t_s = time.time() - t0
    print(f'  structural closure: |Aut| >= {G.shape[0]} ({t_s:.2f}s)')

    t0 = time.time()
    H = exhaustive_automorphisms(n, edges)
    t_e = time.time() - t0
    same = ({tuple(int(x) for x in g) for g in G}
            == {tuple(int(x) for x in g) for g in H})
    print(f'  exhaustive search:  |Aut|  = {H.shape[0]} ({t_e:.2f}s)')
    print(f'  the two routes agree exactly: {same}')

    from shared.orbits import reduce_generators
    small = reduce_generators(G, n)
    print(f'  a minimal-ish generating set has {len(small)} elements')
