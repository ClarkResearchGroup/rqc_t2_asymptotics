#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The "row of cliques" ensemble: `m` cliques of size `k`, consecutive cliques
joined by a complete bipartite graph -- the blow-up of the path `P_m` by
`K_k`.  `n = m*k` qubits, one per vertex.

WHY THIS FAMILY.  `families/README.md`'s degree x locality 2x2 has three
corners filled (`complete`/`star`: high degree, not local; `path`/`cycle`:
low degree, local; `hypercube`/`lps`/`random_regular`: high degree, not
geometrically local).  This is the fourth: **high degree but geometrically
local** -- a 1D chain of `m` mean-field blocks, each of size `k`, coupled only
to its immediate neighbours.  Taking `k -> infinity` at fixed `m` gives a
chain of complete graphs; taking `m -> infinity` at fixed `k` gives a path of
mean-field patches.  It is also the natural high-degree foil to the
low-degree, deep-lightcone question `graphs/tree` is studying: both are
"local" in the graph-distance sense, but this family's blocks let a single
layer move an extensive amount of mass in one gate.

GRAPH.  Vertices `0 .. n-1`, clique `c` (`c = 0 .. m-1`) owning sites
`c*k .. c*k+k-1`.  Edges: `m` cliques, each complete on its `k` sites
(`C(k,2)` edges); `m-1` bipartite blocks, each complete between clique `c`'s
`k` sites and clique `c+1`'s `k` sites (`k^2` edges).  Total
`|E| = m*C(k,2) + (m-1)*k^2`.  Degree: `k-1` (intra) plus `k` per
neighbouring clique -- `2k-1` at the two end cliques, `3k-1` in the interior.

LAYER RULE is `edge_averaged`, same convention as `path`/`cycle`/`complete`/
`star`/`hypercube`/`prism`/`lps`/`cayley`/`random_regular`: one layer draws a
single edge uniformly from `|E|` and applies one Haar two-site gate to it.
ONE LAYER IS ONE GATE (`PATTERN.md` section 0.7): `s` and `T` coincide.

`n` VS `(m, k)`.  Per `README.md`'s project-wide convention every function
here takes `n` (the qubit count), resolving an `(m, k)` pair from it via a
DECLARED GRID (`_resolve`, below) when `m`/`k` are not given explicitly:
default `k = round(sqrt(n))`, `m = n/k` when that divides evenly, otherwise
the divisor pair of `n` whose `k` is closest to `round(sqrt(n))` (ties broken
toward the larger `k`).  This exists so `layers(n)` alone (the interface
`shared.registry` calls) lands on ONE canonical instance per `n`; callers
that want a specific aspect ratio -- e.g. `(2,4)` and `(4,2)` share `n=8` and
are DIFFERENT graphs -- pass `m=`/`k=` explicitly rather than relying on the
default.

SYMMETRY -- THE REASON THIS FAMILY IS TRACTABLE AT LARGE `n`.  The edge-set is
invariant under the direct product `S_k^m` (independently permute the `k`
sites within each clique): every generator only ever swaps two sites inside
one clique, and both the intra-clique edges (complete, so symmetric) and the
inter-clique edges (complete bipartite to each neighbour, so every site of a
clique already connects to every site of each neighbouring clique) survive
that swap unchanged.  `sk_generators` returns adjacent transpositions inside
each clique -- `m*(k-1)` generators, closing to the full `(k!)^m`-element
group.  Per `theory/convergence_reductions.tex` lem:equivariance item 3, the
one-layer kernel commutes with this symmetry, so the row from a query label
`b` invariant under `Stab_{S_k^m}(b)` lumps onto that stabiliser's label
orbits.  For the two label families this project's additive_strong reach uses
(`PATTERN.md` item 10):

  - `b = 0` (all-zeros): `Stab(b) = S_k^m` itself, and its orbits are exactly
    the per-clique WEIGHT VECTORS `(w_0, ..., w_{m-1})`, `0 <= w_c <= k` --
    `(k+1)^m` states, independent of `n`.
  - `b` a single-zero label in clique `j` (all-ones except one site of clique
    `j`): `Stab(b) = S_{k-1} x S_1` in clique `j` (the special zero site fixed,
    the other `k-1` sites of clique `j` permuted among themselves) times `S_k`
    in every other clique.  Orbits: `(w_c)_{c != j}` times `(s_j, w_j')` --
    the special site's own bit `s_j in {0,1}` and the weight `w_j'` of the
    remaining `k-1` sites of clique `j` -- `(k+1)^{m-1} * 2k` states.

Both orbit counts are POLYNOMIAL in `n` (they never see `2^n`), which is what
`lumped.py`'s direct tensor-contraction route exploits to reach every `(m,k)`
in `routes()`, including `(7,7)` (`n=49`), without ever enumerating a label.

Aliases: "blow-up of the path by a clique", "clique chain", "path of complete
graphs".  Not to be confused with `graphs/complete` (`m=1`) or `graphs/path`
(`k=1`, both degenerate cases `m_of`/`k_of` below refuse for the reasons
`graphs/prism.m_of` refuses `m<3`: an existing family already owns each
degeneracy under its own name).
"""

from math import isqrt

#: Axis 2 of the registry grid.  Required, no default: a family that has not
#: declared its rule fails to resolve rather than quietly receiving the wrong
#: one, and receiving the wrong one is numerically silent.
LAYER_RULE = 'edge_averaged'


def _divisors(n):
    """ All positive divisors of `n`, ascending. """
    out = []
    i = 1
    while i * i <= n:
        if n % i == 0:
            out.append(i)
            if i != n // i:
                out.append(n // i)
        i += 1
    return sorted(out)


def resolve(n, m=None, k=None):
    """ `(m, k)` with `m*k == n`.

    Both given: checked and returned as-is.  One given: the other is forced
    (`n` must divide evenly).  Neither given: the DECLARED DEFAULT GRID --
    `k0 = round(sqrt(n))`, then the divisor `k` of `n` closest to `k0` (ties
    broken toward the LARGER `k`, i.e. the smaller `m`), `m = n // k`.

    Raises if `m < 2` or `k < 2`: `m=1` is `graphs/complete` under another
    name, `k=1` is `graphs/path` under another name, and both families already
    exist (see the module docstring's "not to be confused with").
    """
    if n < 4:
        raise ValueError(f'clique_path needs n >= 4 (m>=2, k>=2), got n={n}')
    if m is not None and k is not None:
        if m * k != n:
            raise ValueError(f'm*k = {m}*{k} = {m*k} != n={n}')
    elif m is not None:
        if n % m != 0:
            raise ValueError(f'clique_path: m={m} does not divide n={n}')
        k = n // m
    elif k is not None:
        if n % k != 0:
            raise ValueError(f'clique_path: k={k} does not divide n={n}')
        m = n // k
    else:
        k0 = max(1, round(isqrt(n) if isqrt(n) * isqrt(n) == n
                           else n ** 0.5))
        divs = _divisors(n)
        k = min(divs, key=lambda d: (abs(d - k0), -d))
        m = n // k
    if m < 2 or k < 2:
        raise ValueError(
            f'clique_path needs m>=2 and k>=2 (n={n} resolved to m={m}, '
            f'k={k}): m=1 is graphs/complete, k=1 is graphs/path, both '
            f'already own that degeneracy under their own name.')
    return m, k


def m_of(n):
    """ `m` from the default `(m, k)` resolution at qubit count `n`. """
    return resolve(n)[0]


def k_of(n):
    """ `k` from the default `(m, k)` resolution at qubit count `n`. """
    return resolve(n)[1]


def n_qubits(m, k):
    return m * k


def edges(n, m=None, k=None):
    """ The `m*C(k,2) + (m-1)*k^2` edges, as ascending integer pairs.

    Clique `c` owns sites `c*k .. c*k+k-1`.  Intra-clique edges first (clique
    by clique), then inter-clique (bipartite) blocks, in clique order --
    `sk_generators`/`lumped.py` do not depend on this order, but keeping it
    fixed makes `layers(n)` reproducible test-to-test.
    """
    m, k = resolve(n, m, k)
    out = []
    for c in range(m):
        base = c * k
        for i in range(k):
            for j in range(i + 1, k):
                out.append((base + i, base + j))
    for c in range(m - 1):
        left = c * k
        right = (c + 1) * k
        for i in range(k):
            for j in range(k):
                out.append((left + i, right + j))
    return out


def layers(n, m=None, k=None):
    """ One depth step: the `|E|` single-edge gate sets, mixed uniformly --
    the same shape `path`/`cycle`/`hypercube`/`prism`/`lps` produce. """
    return [[e] for e in edges(n, m, k)]


def sk_generators(n, m=None, k=None):
    """ Generators of `S_k^m <= Aut`: adjacent transpositions inside each
    clique, `m*(k-1)` of them (`k-1` inside each of the `m` cliques,
    identity everywhere else), closing to the full `(k!)^m`-element group.

    Each generator is a length-`n` index array, `perm[i]` the image of site
    `i` -- `shared.orbits`'s convention.  Verified against the edge set (every
    generator maps `edges(n)` to itself) and against the closed group order
    in `tests/test_clique_path_ensemble.py`, not merely asserted here.
    """
    m, k = resolve(n, m, k)
    gens = []
    for c in range(m):
        base = c * k
        for i in range(k - 1):
            perm = list(range(n))
            perm[base + i], perm[base + i + 1] = perm[base + i + 1], perm[base + i]
            gens.append(perm)
    return gens


def routes():
    """ Named routes producing a number for this family, with the `(m, k)`
    instances each is valid on -- `CONVENTIONS.md` section 3. """
    instances = [(2, 2), (3, 3), (4, 4), (5, 5), (6, 6), (7, 7),
                 (2, 4), (4, 2), (3, 5), (5, 3), (2, 8), (8, 2)]
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'the m*C(k,2) + (m-1)*k^2 edges of the row-of-cliques '
                    'graph',
            'valid_n': tuple(sorted({m * k for m, k in instances
                                     if m * k <= 20})),
            'exact': True,
            'note': 'reference route only, cost 2^n per depth -- used to '
                    'validate the lumped route, not for the reach itself.',
        },
        'stab_orbit_lumped_generic': {
            'what': 'shared.orbits.stab_orbits + build_lumped_chain on the '
                    'S_k^m generators, orbit discovery via canonical_labels '
                    '(enumerates 2^n labels)',
            'valid_n': tuple(sorted({m * k for m, k in instances
                                     if m * k <= 26})),
            'exact': True,
            'note': 'generic route, gated against dense_2n at (2,2),(3,3),'
                    '(2,4),(4,2). Infeasible past n~26 (2^n label '
                    'enumeration); superseded for the reach itself by '
                    'clique_path_direct below.',
        },
        'clique_path_direct': {
            'what': 'lumped.py: the two orbit chains (b=0 weight vectors, '
                    'b=single-zero-in-clique-j) built DIRECTLY as tensor '
                    'contractions on the (k+1)^m / (k+1)^(m-1)*2k orbit '
                    'coordinate -- no label enumeration, so the reach is '
                    'the same at every (m,k) in this table',
            'valid_n': tuple(sorted(m * k for m, k in instances)),
            'exact': True,
            'note': 'the production route for additive_strong on this '
                    'family; validated against dense_2n and against '
                    'stab_orbit_lumped_generic at (2,2),(3,3),(2,4),(4,2).',
        },
    }
