#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The star-graph ensemble: what one depth step is.

One layer draws a **single edge uniformly from the `n-1` spokes** of the star
`0 - i` for `i = 1 .. n-1` and applies one Haar two-site gate to it.  Site `0`
is the hub; sites `1 .. n-1` are leaves and are never coupled to each other.
Gates are drawn i.i.d. across depth, so the depth-`T` kernel is the `T`-th power
of the one-layer kernel.

THE RULE IS `edge_averaged`.  `families/README.md`'s grid has no
`alternating_disjoint` cell on the star connectivity, and that is a fact about
the star rather than an omission: a star has **matching number 1**, so an
"alternating disjoint layer" on it is a single deterministic gate and the two
rules degenerate onto the same one-gate-per-layer object differing only in
whether the edge is drawn at random.  See `phase0.py`, stage `teeth`, for the
corruption this family runs in place of Phase 0b's named one.

ONE LAYER IS ONE GATE HERE (`PATTERN.md` section 0.7): the paper's circuit-size
variable `s` and the layer count `T` coincide, and there is no factor of order
`n` to reconcile.  This is worth stating for the star specifically because the
plausible-looking alternative -- one *sweep* over all `n-1` spokes -- is a
different ensemble with `n-1` gates per layer, and it is the corruption
`phase0.py` uses.

WHAT MAKES THIS FAMILY DIFFERENT FROM THE OTHER THREE `graphs/*` CELLS.  Its
automorphism group is `S_1 x S_{n-1}` -- the hub is fixed, the leaves are freely
interchangeable.  That is a **non-trivial automorphism group that is not `S_n`**,
which no other family in the grid has: `complete` has all of `S_n`, `path` has
only a reflection, `cycle` a dihedral group whose point stabilisers are trivial
for generic labels.  Measured consequences (speed audit, 2026-08-30, n=6, q=2,
both sectors): the layer commutes with the full leaf symmetry to `3.3e-16`, rows
are constant on `Stab(b)`-orbits to `9.7e-17` after 5 layers, and the orbit count
at n=6 is 24 of 64 states.  The reduced state is a **4-index occupation grid**
(hub bit, leaf-population counts) rather than a weight chain, so this family is
NOT a rescaling of `perfect_matching`/`complete` -- it is a different reduction
of the same kind.

Aliases: upstream calls this family `star` too (`families/README.md`).
"""

#: Axis 2 of the registry grid.  Required, no default.
LAYER_RULE = 'edge_averaged'

#: The hub.  Fixed at site 0 by convention, and asserted rather than remembered
#: anywhere the reduction indexes sites.
HUB = 0


def edges(n):
    """ The `n-1` spokes `(0, i)`, `i = 1 .. n-1`, as ordered pairs.

    No leaf-leaf edge: adding one would make this a different connectivity.
    """
    if n < 2:
        raise ValueError(f'a star needs at least 2 sites, got n={n}')
    return [(HUB, i) for i in range(1, n)]


def layers(n):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: `n-1` gate sets, each a single spoke, averaged uniformly. """
    return [[e] for e in edges(n)]


def sweep_layers(n):
    """ NOT this family.  The `n-1` spokes applied as a sequential PRODUCT --
    one full sweep of the star per layer, `n-1` gates per layer.

    Kept here, named, because it is this family's live layer-rule confusion and
    `phase0.py` feeds it to the gate as a deliberate corruption.  It cannot be
    expressed as a `gatesets` argument at all: the spokes share the hub, so they
    are not a set of disjoint edges and `apply_layer` refuses them (correctly).
    `phase0.py` applies it by composing single-edge layers.
    """
    return [[e] for e in edges(n)]


def routes():
    """ The named routes producing a number for this family, with the `n` range
    each is valid on (`CONVENTIONS.md` section 3). """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'the n-1 spokes of the star',
            'valid_n': (2, 12),
            'exact': True,
            'note': 'cost is (n-1) * 2^n per depth. The wall is 2^n memory '
                    'for the kernel, not the layer.',
        },
        'matrix_free_2n': {
            'what': 'the same operator, never materialised: one row vector of '
                    '2^n floats, layer applied edge by edge. Feeds ARPACK for '
                    'the spectrum.',
            'valid_n': (2, 20),
            'exact': True,
            'note': 'nnz per column of the dense layer is |E|+1 = n exactly '
                    '(speed audit 2026-08-30), so A@v costs O(n 2^n) and the '
                    'dense layer is never the object. At n=20 the state is '
                    '8 MiB where the dense layer would be 8192 GiB.',
        },
        'stab_orbit_chain': {
            'what': 'the Stab(b) orbit chain of reduced.py: states (c, u, v) '
                    '= (hub bit, ones among b\'s h marked leaves, ones among '
                    'the other n-1-h), 2(h+1)(n-h) states, 2n distinct rows. '
                    'THE ROUTE EVERY PHASE 1 AND NINE-NOTION NUMBER COMES '
                    'FROM.',
            'valid_n': (2, 448),
            'exact': True,
            'note': 'legal for a RATIO readout, not only an additive one, '
                    'because pi is constant on orbits -- kernel lumpability '
                    'alone would give the class masses and not the per-label '
                    'pi the ratio needs (PATTERN.md 1.3). Gated entry by entry '
                    'against dense_2n by gate_reduced.py at n=6,8 and by '
                    'notions_all.py at n=6,8,10, both sectors. The wall is '
                    'float64 DYNAMIC RANGE, not time and not memory: the '
                    'smallest positive reference mass is 1.11e-308 at n=512, '
                    'and row_curve raises DynamicRangeExceeded below 1e-290. '
                    'Above n=60 the max over leaf weights is taken over a '
                    'documented h subset, recorded as h_set in every row.',
        },
        'lumped_2n_chain': {
            'what': 'the h=0 case of the above: (hub bit, leaf weight), 2n '
                    'states. This IS the trivial S_{n-1} isotypic block.',
            'valid_n': (2, 1024),
            'exact': True,
            'note': 'gives lambda_1 of the full block correctly and NOT '
                    'lambda_2: that level lives in the standard representation '
                    'and is invisible here. Do not read a rank off it.',
        },
        'definitions_oracle': {
            'what': 'K(b,a) = Tr[Pi_a Phi(Pi_b)]/Tr Pi_b propagated on the '
                    'full (q^2)^n two-copy operator, via the invariant-theory '
                    'twirl of tests/test_independent_kernel.py; shares no '
                    'closed form, no factorisation and no Haar reference with '
                    'the routes above',
            'valid_n': (2, 5),
            'exact': True,
            'note': 'the Phase 0 gate, per PATTERN.md section 0.1. Cost is '
                    'q^(4n) per label: 65 kB at n=4, 1 MB at n=5, 17 MB at '
                    'n=6, times 2^n labels.',
        },
    }
