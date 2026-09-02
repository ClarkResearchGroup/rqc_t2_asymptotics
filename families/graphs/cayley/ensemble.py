#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The generic Cayley-graph ensemble: `Cay(G, S)` for a finite group `G` given as
permutations and a symmetric generating set `S`, with the group and `S`
PLUGGABLE through a small named-instance registry (`INSTANCES`).

VERTICES are elements of `G`.  EDGES are `g ~ g s` for `s in S`, i.e.
**right multiplication** -- `Cay(G, S)` in the convention where `S` generates
the RIGHT translates of the identity's neighbourhood.  `S = S^{-1}` (closed
under inverse, without the identity) makes this undirected: if `h = g s` then
`g = h s^{-1}` and `s^{-1} in S`, so the edge relation is symmetric.

GROUP-ELEMENT REPRESENTATION.  `G` is a group of permutations of the `m`
points `0, ..., m-1`, each element a length-`m` tuple `g` with `g[i]` the
image of point `i`.  Group multiplication is ordinary function composition,
`(g h)(x) = g(h(x))`, i.e. as arrays `(g h)[i] = g[h[i]]` -- "apply `h`, then
`g`" -- the SAME convention `shared/orbits.py`'s `_compose` uses for site
permutations (not a coincidence: both are composing permutations of a finite
set, just of different things -- points `0..m-1` here, qubit sites there).
`g s` (right multiplication by a generator) is therefore `compose(g, s) =
g[s]`, array-indexed: `(g s)[i] = g[s[i]]`.

`G` IS BUILT BY CLOSURE FROM `S` ITSELF (BFS, `shared.orbits.close_group`,
which operates on index arrays regardless of what they represent -- reused
verbatim, not reimplemented), and its order is asserted against the expected
`|G|` for the instance (`m!` for every instance here, since every `S` below
generates the full symmetric group `S_m`).  Vertices are then `G`'s elements
sorted lexicographically as tuples and indexed `0 .. |G|-1` -- a canonical,
reproducible-across-runs ordering (the identity `(0, 1, ..., m-1)` is the
lexicographically smallest permutation of `range(m)`, so it always lands at
vertex index 0).

DEFAULT INSTANCE FAMILY: bounded-degree Cayley graphs of the symmetric
groups `S_m`.  Three named instances, all on `G = S_m`, `n = |G| = m!`:

  `sym_tc`     (DEFAULT) `S = {t, c, c^{-1}}`, `t = (0 1)` the transposition
               of the first two points, `c` the `m`-cycle `i -> (i+1) mod m`.
               Degree 3 for `m >= 3` (`c != c^{-1}` once `m > 2`); `m < 3`
               excluded -- `m=2` gives `S_2`, order 2, degree 1, already
               `graphs/path` at `n=2`.  `n = 6, 24, 120, 720` for
               `m = 3, 4, 5, 6`.
  `sym_star`   star transpositions `S = {(0 i) : i = 1 .. m-1}`, degree
               `m - 1`. `n = m!`.
  `sym_bubble` adjacent transpositions `S = {(i, i+1) : i = 0 .. m-2}`,
               degree `m - 1`. `n = m!`.

Members within numerical reach (dense `2^n`-state propagation): `n = 6`
(`m=3`) and `n = 24` (`m=4`). `n = 120` (`m=5`) is out of dense reach --
`routes()` notes it needs a lumping/orbit-reduction route, per
`families/graphs/lps`'s pattern, not attempted here.

THE RULE IS `edge_averaged`, same convention as `complete`/`star`/`path`/
`cycle`/`prism`/`lps`/`hypercube`: one layer draws a single edge uniformly
from `Cay(G, S)`'s edge set and applies one Haar two-site gate to it. `layers`
returns `[[e] for e in edges]`.

AUTOMORPHISMS.  `Aut(Cay(G, S)) >= G_L x_| Aut(G, S)`, the semidirect product
of the LEFT-translation subgroup (`L_h(g) = h g`, always an automorphism:
`L_h(g s) = h g s = L_h(g) s`, an edge maps to an edge) with `Aut(G, S) =
{automorphisms of G fixing S setwise}`.  This module supplies generators of
BOTH pieces, not the full semidirect-product structure:

  - left translations by every generator in `S` (translation is a group
    homomorphism `h -> L_h`, so translating by a GENERATING set of `G`
    already generates the full translation subgroup `G_L`, order `|G|`);
  - CONJUGATION automorphisms `g -> x g x^{-1}` for every `x in G` found by
    BRUTE FORCE (over the `|G| <= 120` group elements in numerical reach) to
    NORMALISE `S`, i.e. `x S x^{-1} = S` setwise.  Conjugation by `x` is an
    inner automorphism of `G`; it fixes `S` setwise exactly when `x` is found
    to normalise it, and `Aut(S_m) = Inn(S_m)` for every `m` in reach here
    except `m = 6` (the one exceptional outer-automorphism case, `n = 720`,
    out of dense reach anyway) -- so brute-forcing conjugations covers all of
    `Aut(G, S)` on every instance this module actually builds.

`|Aut|` found by closing these generators (`shared.orbits.close_group`) is
reported per instance in `README.md` and pinned in
`tests/test_cayley_ensemble.py`, cross-checked against `networkx`'s own
automorphism count at `n = 6, 24` (small enough for VF2 to enumerate
directly).
"""

from math import factorial

from shared.orbits import close_group

#: Axis 2 of the registry grid.  Required, no default.
LAYER_RULE = 'edge_averaged'


def _transposition(m, i, j):
    p = list(range(m))
    p[i], p[j] = p[j], p[i]
    return tuple(p)


def _cycle(m):
    return tuple((i + 1) % m for i in range(m))


def _invert(p):
    r = [0] * len(p)
    for i, v in enumerate(p):
        r[v] = i
    return tuple(r)


def _sym_tc(m):
    if m < 3:
        raise ValueError(
            f"sym_tc needs m >= 3 (m=2 is S_2, order 2, degree 1, already "
            f"graphs/path at n=2), got m={m}")
    t = _transposition(m, 0, 1)
    c = _cycle(m)
    return (t, c, _invert(c))


def _sym_star(m):
    if m < 2:
        raise ValueError(f"sym_star needs m >= 2, got m={m}")
    return tuple(_transposition(m, 0, i) for i in range(1, m))


def _sym_bubble(m):
    if m < 2:
        raise ValueError(f"sym_bubble needs m >= 2, got m={m}")
    return tuple(_transposition(m, i, i + 1) for i in range(m - 1))


#: `instance name -> generating-set builder`, `S(m)` as a tuple of length-`m`
#: permutation tuples. Every instance here is on `G = S_m` (`n = m!`); a
#: future instance on a different group would add a row, not change this
#: table's shape.
INSTANCES = {
    'sym_tc': _sym_tc,
    'sym_star': _sym_star,
    'sym_bubble': _sym_bubble,
}

DEFAULT_INSTANCE = 'sym_tc'

#: `_build` is the only place the group is actually closed; cached so that
#: `edges`, `layers`, `automorphism_generators` calling it repeatedly (once
#: per test, once per sweep row) each pay the BFS closure at most once per
#: `(m, instance)`. Small tables (at most a handful of `m` x 3 instances ever
#: touched), so an unbounded dict is fine.
_CACHE = {}


def _build(m, instance):
    key = (m, instance)
    if key in _CACHE:
        return _CACHE[key]
    if instance not in INSTANCES:
        raise KeyError(
            f"unknown cayley instance {instance!r}; known: "
            f"{sorted(INSTANCES)}")
    S = INSTANCES[instance](m)
    group = close_group([list(s) for s in S], m)
    expected = factorial(m)
    if group.shape[0] != expected:
        raise AssertionError(
            f"cayley/{instance} m={m}: closure of S has order "
            f"{group.shape[0]}, expected m!={expected}")
    elements = sorted(tuple(int(x) for x in row) for row in group)
    index = {g: i for i, g in enumerate(elements)}
    result = (S, elements, index)
    _CACHE[key] = result
    return result


def m_of(n, instance=DEFAULT_INSTANCE):
    """ The point count `m` with `n = m!` for this instance's group `S_m`.

    Raises if `n` is not exactly `m!` for some `m`, or if that `m` is below
    the instance's minimum (`m>=3` for `sym_tc`, `m>=2` for the other two --
    see each builder's own docstring).
    """
    if n < 1:
        raise ValueError(f'cayley needs n >= 1, got n={n}')
    m = 1
    f = 1
    while f < n:
        m += 1
        f *= m
    if f != n:
        raise ValueError(
            f'cayley/{instance} needs n = m! for some m, got n={n}')
    if instance not in INSTANCES:
        raise KeyError(
            f"unknown cayley instance {instance!r}; known: "
            f"{sorted(INSTANCES)}")
    INSTANCES[instance](m)  # raises if m is below the instance's minimum
    return m


def edges(n, instance=DEFAULT_INSTANCE):
    """ The `|G| * |S| / 2` edges of `Cay(G, S)`, as `(i, j)` with `i < j`,
    vertex indices into the canonical (lexicographic) ordering of `G`.

    Each vertex `g` connects to `g s` for every `s in S`; since `S = S^{-1}`
    every such pair is found twice (once from each endpoint) and deduplicated
    here via a set.
    """
    m = m_of(n, instance)
    S, elements, index = _build(m, instance)
    seen = set()
    for g in elements:
        gi = index[g]
        for s in S:
            gs = tuple(g[s[k]] for k in range(m))
            gsi = index[gs]
            if gi != gsi:
                seen.add((min(gi, gsi), max(gi, gsi)))
    return sorted(seen)


def layers(n, instance=DEFAULT_INSTANCE):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: `[[e] for e in edges]`, same shape `path`/`cycle`/`lps`/`hypercube`
    produce. """
    return [[e] for e in edges(n, instance)]


def automorphism_generators(n, instance=DEFAULT_INSTANCE):
    """ Generators of `Aut(Cay(G, S))` found by this module (module docstring
    section AUTOMORPHISMS): left translations by every `s in S`, plus
    conjugation-by-`x` for every `x in G` brute-forced to normalise `S`.
    Each generator is a length-`n` vertex-index array, `perm[i]` the image of
    vertex `i`.

    NOT claimed to be a complete generating set of the full automorphism
    group in general -- only that these two families of maps ARE
    automorphisms (checked in `tests/test_cayley_ensemble.py` against the
    edge set directly) and that their closure's order is reported, not
    assumed, and cross-checked against `networkx` at `n = 6, 24`.
    """
    m = m_of(n, instance)
    S, elements, index = _build(m, instance)
    n_v = len(elements)

    def compose_m(p, q):
        return tuple(p[q[k]] for k in range(m))

    gens = []
    for h in S:
        gens.append([index[compose_m(h, g)] for g in elements])

    identity_m = tuple(range(m))
    S_set = set(S)
    for x in elements:
        if x == identity_m:
            continue
        xi = _invert(x)
        if all(compose_m(x, compose_m(s, xi)) in S_set for s in S):
            gens.append([index[compose_m(x, compose_m(g, xi))]
                         for g in elements])

    for perm in gens:
        assert len(perm) == n_v and sorted(perm) == list(range(n_v))
    return gens


def routes():
    """ The named routes producing a number for this family, with the `n`
    range each is valid on (`CONVENTIONS.md` section 3). Mirrors
    `graphs/hypercube.routes()`'s `dense_2n` entry. """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'the |G|*|S|/2 edges of Cay(G, S)',
            'valid_n': (6, 24),
            'exact': True,
            'note': "n=120 (m=5, sym_tc) is out of dense reach (2^120 "
                    "states); it needs an orbit-lumped route, following "
                    "families/graphs/lps's pattern, not attempted here. "
                    "n=6 and n=24 are the two members within numerical "
                    "reach for the default instance.",
        },
    }
