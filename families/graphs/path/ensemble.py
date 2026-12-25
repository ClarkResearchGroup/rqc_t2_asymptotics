#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The path-graph ensemble: what one depth step is.

One layer draws a **single edge uniformly from the `n-1` edges of the open
chain** `0-1-2-...-(n-1)` and applies one Haar two-site gate to it.  Gates are
drawn i.i.d. across depth, so the depth-`T` kernel is the `T`-th power of the
one-layer kernel.

THE RULE IS `edge_averaged`, AND THE FAMILY IT IS NOT IS `brickwork/open_boundary`.
Those two families of `families/README.md`'s grid sit on **the same connectivity**
and are different ensembles: this one draws gates sequentially and i.i.d., the
brickwork family applies alternating disjoint layers.  Same row, different family,
and nothing weaker than a shared ensemble licenses reusing code across them.  The
difference is not small and it is not a constant: measured here at `n = 6`,
`q = 2`, `T = 6`, replacing this layer rule by the alternating-disjoint one over
the same edges moves the full kernel by `||dK||_max = 4.6e-1` (same-sign) --
see `phase0.py`, stage `teeth`, which runs that substitution as a deliberate
corruption and records the margin.

Read `layers(n)` in the shape `shared.kernels.apply_layer` documents: the outer
list is a MIXTURE (averaged uniformly), the inner list is a PRODUCT of
simultaneous disjoint gates.  Here every inner list has exactly one edge, which
is what `edge_averaged` means.  `[[e] for e in edges]` and `[edges]` are
different operators and only the first is this family.

ONE LAYER IS ONE GATE HERE, which matters for every normalisation statement
downstream (`PATTERN.md` section 0.7).  A perfect-matching layer is `n/2` gates
and a brickwork layer is `~n/2` gates; a `graphs/*` layer is one.  So for this
family the paper's circuit-size variable `s` and the layer count `T` coincide,
and there is no factor of order `n` to reconcile between them.

Aliases: this family is also called `linear` (`families/README.md`).  That
name is translated on import by `shared.registry.translate` and is
never propagated into code or filenames here.
"""

#: Axis 2 of the registry grid.  Required, no default: a family that has not
#: declared its rule fails to resolve rather than quietly receiving the wrong
#: one, and receiving the wrong one is numerically silent.
LAYER_RULE = 'edge_averaged'


def edges(n):
    """ The `n-1` edges of the open chain, as `(i, i+1)` with `i < i+1`.

    Open, not periodic: `(n-1, 0)` is absent, and adding it would make this
    `graphs/cycle`, a different family of the grid.
    """
    if n < 2:
        raise ValueError(f'a path needs at least 2 sites, got n={n}')
    return [(i, i + 1) for i in range(n - 1)]


def layers(n):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: `n-1` gate sets, each a single edge, averaged uniformly. """
    return [[e] for e in edges(n)]


def routes():
    """ The named routes producing a number for this family, with the `n` range
    each is valid on, so every recorded value says which route produced it by
    construction rather than by inspection (`CONVENTIONS.md` section 3). """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'the n-1 single edges of the open chain',
            'valid_n': (2, 12),
            'exact': True,
            'note': 'cost is (n-1) * 2^n per depth -- linear in the mixture '
                    'size, unlike perfect_matching whose (n-1)!! is what '
                    'binds. The wall here is 2^n memory, not the layer.',
        },
        'definitions_oracle': {
            'what': 'K(b,a) = Tr[Pi_a Phi(Pi_b)]/Tr Pi_b propagated on the '
                    'full (q^2)^n two-copy operator, via the invariant-theory '
                    'twirl of tests/test_independent_kernel.py; shares no '
                    'closed form, no factorisation and no Haar reference with '
                    'dense_2n',
            'valid_n': (2, 5),
            'exact': True,
            'note': 'the Phase 0 gate, per PATTERN.md section 0.1. Cost is '
                    'q^(4n) per label: 65 kB at n=4, 1 MB at n=5, 17 MB at '
                    'n=6 and 2^n of them.',
        },
    }
