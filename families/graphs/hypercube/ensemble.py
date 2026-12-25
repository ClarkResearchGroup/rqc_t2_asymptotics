#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The hypercube-graph ensemble: what one depth step is, and the graph itself.

The `m`-dimensional hypercube `Q_m = Cay(Z_2^m, {e_1, ..., e_m})`: one vertex
per bit string of length `m` (`n = 2^m` qubits), edges between vertices at
Hamming distance 1 (i.e. `v` and `v XOR (1<<i)` for each coordinate `i`).
`m`-regular, diameter `m`, bipartite (by parity of the bit string), and
`|Aut(Q_m)| = 2^m * m!` -- the `2^m` coordinate-flip translations composed
with the `m!` coordinate permutations, i.e. `Aut(Q_m) = Z_2^m \\rtimes S_m`,
the hyperoctahedral group's action on the cube's vertices.

One layer draws a **single edge uniformly from the `m * 2^(m-1)` edges of
`Q_m`** and applies one Haar two-site gate to it.  Gates are drawn i.i.d.
across depth, so the depth-`T` kernel is the `T`-th power of the one-layer
kernel.

THE RULE IS `edge_averaged`, same convention as `complete`/`star`/`path`/
`cycle`/`prism`/`lps`.  ONE LAYER IS ONE GATE (`PATTERN.md` section 0.7): `s`
and `T` coincide.

`m` VS `n` -- READ THIS BEFORE CALLING ANYTHING HERE.  Per `README.md`'s
project-wide convention, `n` is the qubit count.  This family's natural
parameter is the cube dimension `m`; `n = 2^m` falls out as the vertex count,
exposed here as `m_of(n)`.  `n` only takes the discrete values `4, 8, 16, 32`
(`m = 2, 3, 4, 5`) -- there is no `Q_m` at an arbitrary qubit count.  `n = 2`
(`m = 1`, a single edge) is EXCLUDED: `m_of` raises on it rather than
returning a degenerate one-edge "hypercube", since a single edge is already
covered by `graphs/path` at `n=2` and calling it `hypercube` would double an
existing family under a new name.

CLOSED-FORM ADJACENCY SPECTRUM.  `Q_m`'s adjacency matrix is the `m`-fold
graph tensor sum `A(Q_m) = sum_{i=1}^m I^{(i-1)} (x) A(K_2) (x) I^{(m-i)}`
(Cartesian product of `m` copies of the single edge `K_2`, whose own spectrum
is `{+1, -1}`).  Eigenvalues of a Cartesian graph product add over factors, so
`Q_m`'s eigenvalues are all sums of `m` terms each `+-1`: exactly `m - 2k` for
`k = 0, ..., m` (i.e. `k` of the `m` terms are `-1`), with multiplicity
`C(m, k)` -- the number of length-`m` sign strings with exactly `k` minus
signs, which is also, expanding via the bit-string eigenvector basis
`chi_S(v) = (-1)^{|S cap v|}` for `S subset {1..m}` (the Walsh--Hadamard
characters of `Z_2^m`, simultaneous eigenvectors of every coordinate-flip
adjacency term at once), the number of subsets `S` of size `k`.  Total
multiplicity check: `sum_k C(m,k) = 2^m = n`, matching the vertex count.

Aliases: `hypercube graph`, `n-cube`, `Q_n` (careful: literature's `n` is this
module's `m`), Cayley graph on `Z_2^m` with the standard basis generating set.
`Boolean hypercube` when the vertex set is read as `{0,1}^m` directly, which
is exactly the bit-string indexing used here.
"""

from math import comb

#: Axis 2 of the registry grid.  Required, no default: a family that has not
#: declared its rule fails to resolve rather than quietly receiving the wrong
#: one, and receiving the wrong one is numerically silent.
LAYER_RULE = 'edge_averaged'


def m_of(n):
    """ The cube dimension `m` with `n = 2^m`.

    Raises on anything that is not a power of two, and specifically on `n=2`
    (`m=1`): `Q_1` is a single edge, already `graphs/path` at `n=2` under a
    different name, and is excluded from this family rather than silently
    aliased to it.
    """
    if n < 1:
        raise ValueError(f'hypercube needs n >= 1, got n={n}')
    m = n.bit_length() - 1
    if (1 << m) != n:
        raise ValueError(f'hypercube needs n a power of two, got n={n}')
    if m < 2:
        raise ValueError(
            f'hypercube excludes m=1 (n=2): Q_1 is a single edge, already '
            f'covered by graphs/path at n=2. Use n in (4, 8, 16, 32).')
    return m


def edges(n):
    """ The `m * 2^(m-1)` edges of `Q_m`, as `(i, j)` with `i < j`, connecting
    vertices (bit strings `0 .. n-1`) at Hamming distance 1. """
    m = m_of(n)
    es = []
    for v in range(n):
        for i in range(m):
            w = v ^ (1 << i)
            if v < w:
                es.append((v, w))
    return es


def layers(n):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: one gate set per edge, averaged uniformly -- `[[e] for e in
    edges]`, the same shape `path`, `cycle`, `prism` and `lps` produce. """
    return [[e] for e in edges(n)]


def automorphism_generators(n):
    """ A generating set for `Aut(Q_m) = Z_2^m \\rtimes S_m`, `|Aut(Q_m)| =
    2^m * m!`, each generator returned as a vertex permutation: a length-`n`
    list `perm` with `perm[v]` the image of vertex `v`.

    Two kinds of generator, matching the semidirect product's two factors:

      - the `m` TRANSLATIONS `v -> v XOR (1 << i)` for `i = 0, ..., m-1`
        (the `Z_2^m` part -- flipping one fixed coordinate);
      - two COORDINATE-PERMUTATION generators of `S_m` acting on bit
        positions: a transposition swapping positions 0 and 1, and the
        `m`-cycle shifting every position by one.  A transposition of
        adjacent elements together with the full cycle is a classical
        generating pair for `S_m`, so these two plus the `m` translations
        together generate all of `Aut(Q_m)`.

    All generators are checked to be graph automorphisms (they map the edge
    set to itself) and to generate a group of the right order in
    `tests/test_hypercube_ensemble.py`, not merely asserted here.
    """
    m = m_of(n)
    gens = [[v ^ (1 << i) for v in range(n)] for i in range(m)]

    def bit_permutation(sigma):
        """ Vertex permutation induced by moving bit at position `i` to
        position `sigma[i]`, for a permutation `sigma` of `range(m)`. """
        perm = []
        for v in range(n):
            w = 0
            for i in range(m):
                w |= ((v >> i) & 1) << sigma[i]
            perm.append(w)
        return perm

    transposition = list(range(m))
    transposition[0], transposition[1] = transposition[1], transposition[0]
    gens.append(bit_permutation(transposition))

    cycle = [(i + 1) % m for i in range(m)]
    gens.append(bit_permutation(cycle))

    return gens


def adjacency_spectrum(n):
    """ The closed-form adjacency spectrum of `Q_m`, as a `{eigenvalue:
    multiplicity}` dict: eigenvalue `m - 2k` with multiplicity `C(m, k)` for
    `k = 0, ..., m` (module docstring derivation). """
    m = m_of(n)
    return {m - 2 * k: comb(m, k) for k in range(m + 1)}


def routes():
    """ The named routes producing a number for this family, with the `n`
    range each is valid on, so every recorded value says which route produced
    it by construction rather than by inspection (`CONVENTIONS.md` section 3).

    Mirrors `graphs/path.routes()`'s `dense_2n` entry. """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'the m * 2^(m-1) single edges of Q_m, m = log2(n)',
            'valid_n': (4, 8, 16, 32),
            'exact': True,
            'note': 'cost is (m * 2^(m-1)) * 2^n per depth -- linear in the '
                    'mixture size, unlike perfect_matching whose (n-1)!! is '
                    'what binds. The wall here is 2^n memory, not the layer, '
                    'same as path/cycle/lps.',
        },
    }
