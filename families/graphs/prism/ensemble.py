#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The prism-graph ensemble: what one depth step is, and the graph itself.

One layer draws a **single edge uniformly from the `3m` edges of the `m`-prism**
`Y_m = C_m [] K_2` (two `m`-cycles joined by rungs -- see `README.md`) and
applies one Haar two-site gate to it.  Gates are drawn i.i.d. across depth, so
the depth-`T` kernel is the `T`-th power of the one-layer kernel.

THE RULE IS `edge_averaged`, same convention as `complete`/`star`/`path`/
`cycle`: the outer list `layers()` returns is a MIXTURE (averaged uniformly),
the inner list is a PRODUCT of simultaneous disjoint gates, and every inner
list here has exactly one edge.  ONE LAYER IS ONE GATE (`PATTERN.md` section
0.7): `s` and `T` coincide, no gates-per-layer factor to reconcile.

WHAT MAKES THIS FAMILY DIFFERENT FROM EVERY OTHER `graphs/*` CELL: it is
**cubic** (degree exactly 3 at every vertex, every `m`).  `complete` and `star`
have degree scaling with `n`; `path` and `cycle` are degree 2.  This is the
first `graphs/*` cell whose degree is a constant independent of size, which
also means it is the first with a fixed, finite generating-set-per-vertex
question rather than one that grows.

`n` VS `m` -- READ THIS BEFORE CALLING ANYTHING HERE WITH AN INTEGER.  Per
`README.md`'s resolution, `n` is reserved project-wide for the qubit count.
This graph's natural constructor parameter is the ring size `m`; the qubit
count is `n = 2m`, exposed here as `n_qubits(m)`.  Every function below takes
`m`, not `n` -- passing a qubit count where `m` is expected silently builds a
prism half the intended size.  `m` must be `>= 3`, so only even `n >= 6` are
realizable; there is no prism at odd qubit count.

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


def n_qubits(m):
    """ The reported qubit count `n = 2m` for ring size `m` -- see the module
    docstring's `n` vs `m` note. """
    return 2 * m


def edges(m):
    """ The `3m` edges of the `m`-prism `Y_m`, as ascending integer pairs:
    the outer `m`-cycle (`0 .. m-1`), the inner `m`-cycle (`m .. 2m-1`), and
    the `m` rungs pairing them.

    `m >= 3` is required, mirroring `graphs/cycle.edges`'s `n >= 3`: at
    `m = 2` each ring's wraparound edge coincides with its other edge (a
    2-cycle is a multigraph, not a graph), and at `m = 1` there is no ring at
    all.
    """
    if m < 3:
        raise ValueError(
            f'a prism needs ring size m >= 3, got m={m}. At m=2 each ring '
            f'degenerates to a doubled edge, same failure as graphs.cycle.'
            f'edges at n=2; at m=1 there is no ring.')
    outer = [(i, i + 1) for i in range(m - 1)] + [(0, m - 1)]
    inner = [(m + i, m + i + 1) for i in range(m - 1)] + [(m, 2 * m - 1)]
    rungs = [(i, m + i) for i in range(m)]
    return outer + inner + rungs


def layers(m):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: `3m` gate sets, each a single edge, averaged uniformly. """
    return [[e] for e in edges(m)]
