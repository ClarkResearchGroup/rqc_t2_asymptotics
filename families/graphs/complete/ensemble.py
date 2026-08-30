#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The complete-graph ensemble: what one depth step is.

One layer draws a **single edge uniformly from the `C(n,2)` edges of `K_n`** and
applies one Haar two-site gate to it.  Gates are drawn i.i.d. across depth, so
the depth-`T` kernel is the `T`-th power of the one-layer kernel.

THE RULE IS `edge_averaged`, AND THE FAMILY IT IS NOT IS `perfect_matching`.
Those two cells of `families/README.md`'s grid sit on **the same connectivity**
-- both are `K_n` -- and are different ensembles: this one draws ONE edge per
layer, `perfect_matching` draws a whole matching and applies its `n/2` gates
together.  The difference is already measured in `shared/registry.py`: at
`n = 4`, `q = 2`, same six edges, `||dK||_max = 0.81` and the additive error
differs by a factor rising from 2.6 at `T = 2` to 64 at `T = 12`.  A different
decay rate, not a different constant, and every assert-oracle passes on either.
`phase0.py` stage `teeth` runs that substitution as a deliberate corruption and
records the margin.

Read `layers(n)` in the shape `shared.kernels.apply_layer` documents: the outer
list is a MIXTURE (averaged uniformly), the inner list is a PRODUCT of
simultaneous disjoint gates.  Here every inner list has exactly one edge, which
is what `edge_averaged` means.  `[[e] for e in edges]` and `[edges]` are
different operators and only the first is this family -- and on `K_n` the second
is not even well formed, since the edges are not disjoint.

ONE LAYER IS ONE GATE HERE (`PATTERN.md` section 0.7).  A perfect-matching layer
is `n/2` gates; a `graphs/*` layer is one.  So the paper's circuit-size variable
`s` and the layer count `T` coincide for this family and there is no factor of
order `n` to reconcile.  Any comparison against `perfect_matching` at equal `T`
is comparing `T` gates against `Tn/2` gates.

WHY THIS FAMILY IS CHEAP, WHICH IS THE ONE STRUCTURAL FACT TO KNOW BEFORE
WRITING ANY CODE HERE.  The layer is an average over *all* edges, so it commutes
with the full symmetric group `S_n` (measured: `||P^T A P - A|| <= 3.3e-16`).
Two consequences, both exploited in `chains.py`:

  * there are only `n+1` distinct rows -- one per Hamming weight of the query
    label `b` -- and every row is exactly constant on the orbits of `Stab(b)`;
  * the chain is strongly lumpable by Hamming weight, and per row it is lumpable
    to the `(h+1)(n-h+1)` orbits of `S_h x S_{n-h}`.

So the exact reach of this family is **polynomial**, not `2^n`.  The dense route
below exists to be obviously correct and to gate the reduced one; it is not the
production route and its `n` range is not this family's reach.

Aliases: upstream calls this family `complete` too (`families/README.md`), but
`figure_common.FIGURE_MAX_N['complete'] = 20` is **not** a reach -- it is where
an old cluster run stopped.  See `working_notes.md`.
"""

import itertools

#: Axis 2 of the registry grid.  Required, no default: a family that has not
#: declared its rule fails to resolve rather than quietly receiving the wrong
#: one, and receiving the wrong one is numerically silent.
LAYER_RULE = 'edge_averaged'


def edges(n):
    """ The `C(n,2)` edges of `K_n`, as `(i, j)` with `i < j`. """
    if n < 2:
        raise ValueError(f'K_n needs at least 2 sites, got n={n}')
    return [tuple(e) for e in itertools.combinations(range(n), 2)]


def layers(n):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: `C(n,2)` gate sets, each a single edge, averaged uniformly. """
    return [[e] for e in edges(n)]


def routes():
    """ The named routes producing a number for this family, with the `n` range
    each is valid on, so every recorded value says which route produced it by
    construction rather than by inspection (`CONVENTIONS.md` section 3). """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'the C(n,2) edges of K_n',
            'valid_n': (2, 12),
            'exact': True,
            'note': 'cost is C(n,2) * 2^n per depth. Present to gate the '
                    'reduced routes, not to produce numbers: this family is '
                    'not a 2^n family.',
        },
        'definitions_oracle': {
            'what': 'K(b,a) = Tr[Pi_a Phi(Pi_b)]/Tr Pi_b propagated on the '
                    'full (q^2)^n two-copy operator, via the invariant-theory '
                    'twirl of tests/test_independent_kernel.py; shares no '
                    'closed form, no factorisation and no Haar reference with '
                    'dense_2n',
            'valid_n': (2, 4),
            'exact': True,
            'note': 'the Phase 0 gate, per PATTERN.md section 0.1. Cost is '
                    'q^(4n) per label: 0.5 MB at n=4, 134 MB at n=6, times '
                    '2^n labels times C(n,2) edges per depth.',
        },
        'orbit_chain': {
            'what': 'per-query-row lumped chain on the (h+1)(n-h+1) orbits of '
                    'Stab(b) = S_h x S_{n-h}, carrying CLASS MASSES; one row '
                    'per Hamming weight h of b',
            'valid_n': (2, 400),
            'exact': True,
            'note': 'O(n^2) states per row, O(n^3) for all rows, per depth. '
                    'Exact by strong lumpability (gated against dense_2n at '
                    'n = 6, 8, both sectors, depths 1..6). This is the '
                    'max-over-labels route.',
        },
        'weight_chain': {
            'what': 'the h=0 (all-zeros query label) orbit chain, which '
                    'collapses to the n+1-state Hamming-weight chain: '
                    'tridiagonal in steps of 2 (same-sign) or 1 (mixed)',
            'valid_n': (2, 16384),
            'exact': True,
            'note': 'O(n) states per depth. This is the ANTICONCENTRATION / '
                    'single-label curve, NOT the max over labels. The '
                    'handover between the two is a claim with a verified '
                    'range -- see theory.tex.',
        },
    }
