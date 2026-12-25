#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The prism-graph ensemble: what one depth step is, and the graph itself.

The **`m`-prism graph** `Y_m = C_m [] K_2` (circular ladder, `GP(m,1)` --
see `README.md`): two labelled `m`-cycles, an outer ring `0 .. m-1` and an
inner ring `m .. 2m-1`, joined by `m` rungs `(i, m+i)`.  `n = 2m` qubits, one
per vertex.  Cubic (degree exactly 3 everywhere), vertex-transitive,
`Aut(Y_m) = D_m x Z_2` (order `4m`) except `m = 4`, the cube graph `Q_3`,
whose automorphism group is larger (order 48).

One layer draws a **single edge uniformly from the `3m` edges** and applies
one Haar two-site gate to it.  Gates are drawn i.i.d. across depth, so the
depth-`T` kernel is the `T`-th power of the one-layer kernel.

THE RULE IS `edge_averaged`, same convention as `complete`/`star`/`path`/
`cycle`/`hypercube`/`lps`: the outer list `layers()` returns is a MIXTURE
(averaged uniformly), the inner list is a PRODUCT of simultaneous disjoint
gates, and every inner list here has exactly one edge.  ONE LAYER IS ONE GATE
(`PATTERN.md` section 0.7): `s` and `T` coincide, no gates-per-layer factor to
reconcile.

WHAT MAKES THIS FAMILY DIFFERENT FROM EVERY OTHER `graphs/*` CELL: it is
**cubic** (degree exactly 3 at every vertex, every `m`).  `complete` and `star`
have degree scaling with `n`; `path` and `cycle` are degree 2.  This is the
first `graphs/*` family whose degree is a constant independent of size.

`n` VS `m` -- READ THIS BEFORE CALLING ANYTHING HERE WITH AN INTEGER.  Per
`README.md`'s project-wide resolution, `n` is reserved for the qubit count,
and every function below takes `n`, MATCHING `graphs/hypercube`'s convention
(`layers(n)` there, internally resolving `m = m_of(n)`) rather than the
inherited scaffold's `layers(m)` -- taking `m` directly broke the two pieces
of shared tooling that call every family's `layers` positionally with `n`
(`shared.registry`'s interface contract and
`families/graphs/lps/rank_r_sweep_local.py`'s `instances()`, which tries
`mod.layers(n_target)` before falling back to `routes()`).  `m = n // 2` is
exposed as `m_of(n)`, mirroring `hypercube.m_of`.  `n` must be even and
`>= 6` (`m >= 3`); there is no prism at odd or small qubit count.

Vertex indexing: outer ring `0 .. m-1`, inner ring `m .. 2m-1`, vertex `i` of
the outer ring paired by a rung with vertex `m+i` of the inner ring -- the
standard generalized-Petersen `GP(m,1)` indexing.

Aliases elsewhere: `circular ladder graph` `CL_m`; `GP(m,1)`.  See `README.md`
for why the Möbius ladder is a different graph despite matching degree and
vertex count.
"""

#: Axis 2 of the registry grid.  Required, no default: a family that has not
#: declared its rule fails to resolve rather than quietly receiving the wrong
#: one, and receiving the wrong one is numerically silent.
LAYER_RULE = 'edge_averaged'


def m_of(n):
    """ The ring size `m = n // 2` for qubit count `n`, mirroring
    `hypercube.m_of`.  Raises on odd `n` or `n < 6` (`m < 3`): at `m = 2` each
    ring's wraparound edge coincides with its other edge (a 2-cycle is a
    multigraph, not a graph), and at `m = 1` there is no ring at all -- same
    degeneracy `graphs/cycle.edges` excludes at `n < 3`. """
    if n < 0 or n % 2 != 0:
        raise ValueError(f'prism needs n even (n = 2m), got n={n}')
    m = n // 2
    if m < 3:
        raise ValueError(
            f'prism needs ring size m = n//2 >= 3, got n={n} (m={m}). At '
            f'm=2 each ring degenerates to a doubled edge, same failure as '
            f'graphs.cycle.edges at n=2; at m=1 there is no ring.')
    return m


def edges(n):
    """ The `3m` edges of the `m`-prism `Y_m` (`n = 2m`), as ascending
    integer pairs: the outer `m`-cycle (`0 .. m-1`), the inner `m`-cycle
    (`m .. 2m-1`), and the `m` rungs pairing them. """
    m = m_of(n)
    outer = [(i, i + 1) for i in range(m - 1)] + [(0, m - 1)]
    inner = [(m + i, m + i + 1) for i in range(m - 1)] + [(m, 2 * m - 1)]
    rungs = [(i, m + i) for i in range(m)]
    return outer + inner + rungs


def layers(n):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: `3m` gate sets, each a single edge, averaged uniformly -- the same
    shape `path`/`cycle`/`hypercube`/`lps` produce. """
    return [[e] for e in edges(n)]


def automorphism_generators(n):
    """ A generating set for `Aut(Y_m)`, each generator a vertex permutation:
    a length-`n` list `perm` with `perm[v]` the image of vertex `v`.

    Three generators cover the generic `D_m x Z_2` structure (order `4m`),
    present for every `m`:

      - ROTATION: shift both rings by one position (`D_m`'s order-`m`
        rotation subgroup);
      - REFLECTION: reverse the ring index (`D_m`'s order-2 reflection,
        completing the dihedral group);
      - SWAP: exchange the outer and inner ring pointwise (the extra `Z_2`
        factor, rung-preserving since rung `i` maps to itself).

    At `m = 4` the prism coincides with the cube graph `Q_3`
    (`README.md`), whose automorphism group `Z_2^3 \\rtimes S_3` (order 48)
    is strictly larger than `D_4 x Z_2` (order 16): the ring-rotation,
    -reflection and -swap generators above all fix the "ring axis" as a
    distinguished coordinate, and none of their products can permute it with
    either of the other two Hamming-cube coordinates.  A fourth generator is
    added ONLY at `m = 4` -- a coordinate transposition of the cube's other
    two axes -- built from the same Gray-code bit map `hypercube.ensemble`
    uses to name `Q_3`'s vertices as length-3 bit strings (`gray[k]` is the
    2-bit Gray code of ring position `k`, so that ring-adjacent positions are
    Hamming-adjacent bit pairs, matching the ring's own edges to Hamming-
    distance-1 edges of the cube).  Without it, closing the first three
    generators reaches only the order-16 subgroup that respects the ring
    axis, not the full order-48 group -- checked in
    `tests/test_prism_ensemble.py`, not merely asserted here.

    All returned generators are checked to be graph automorphisms (map the
    edge set to itself) and to generate a group of order `4m` (`48` at
    `m = 4`) in `tests/test_prism_ensemble.py`.
    """
    m = m_of(n)

    rotation = [(i + 1) % m for i in range(m)] + \
               [m + (i + 1) % m for i in range(m)]
    reflection = [(-i) % m for i in range(m)] + \
                 [m + (-i) % m for i in range(m)]
    swap = [m + i for i in range(m)] + [i for i in range(m)]

    gens = [rotation, reflection, swap]

    if m == 4:
        # Gray code of ring position k -> 2-bit value (a, b), a the MSB:
        # 0->00, 1->01, 2->11, 3->10, so consecutive (cyclically) positions
        # differ in exactly one bit, matching the ring's own C_4 edges.
        gray = [0b00, 0b01, 0b11, 0b10]
        inv_gray = {g: k for k, g in enumerate(gray)}

        def vertex_of(a, b, c):
            return inv_gray[(a << 1) | b] + 4 * c

        def bits_of(v):
            c, k = divmod(v, 4)
            g = gray[k]
            return (g >> 1) & 1, g & 1, c

        # Coordinate transposition (a, b, c) -> (a, c, b): swaps the ring's
        # own second bit-axis with the outer/inner (rung) axis, mixing what
        # ROTATION/REFLECTION/SWAP above always keep separate.
        axis_swap = []
        for v in range(n):
            a, b, c = bits_of(v)
            axis_swap.append(vertex_of(a, c, b))
        gens.append(axis_swap)

    return gens


def routes():
    """ The named routes producing a number for this family, with the `n`
    range each is valid on, so every recorded value says which route produced
    it by construction rather than by inspection (`CONVENTIONS.md` section 3).

    Mirrors `graphs/path.routes()`'s `dense_2n` entry. """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'the 3m single edges of the m-prism Y_m, m = n/2',
            'valid_n': tuple(range(6, 33, 2)),
            'exact': True,
            'note': 'cost is 3m * 2^n per depth -- linear in the mixture '
                    'size, unlike perfect_matching whose (n-1)!! is what '
                    'binds. The wall here is 2^n memory, not the layer, same '
                    'as path/cycle/hypercube/lps. n is even only (m >= 3): '
                    'there is no prism at odd n.',
        },
    }
