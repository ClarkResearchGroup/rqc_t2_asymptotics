#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The cycle-graph ensemble: what one depth step is.

One layer draws a **single edge uniformly from the `n` edges of the closed ring**
`0-1-2-...-(n-1)-0` and applies one Haar two-site gate to it.  Gates are drawn
i.i.d. across depth, so the depth-`T` kernel is the `T`-th power of the one-layer
kernel.

THE RULE IS `edge_averaged`, AND THE FAMILY IT IS NOT IS
`brickwork/periodic_boundary`.  Those two families of `families/README.md`'s grid
sit on **the same connectivity** and are different ensembles: this one draws
gates sequentially and i.i.d., the brickwork family applies alternating disjoint
layers.  Same row of the grid, different family, and nothing weaker than a shared
ensemble licenses reusing code across them.  `phase0.py` stage `teeth` runs that
substitution as a deliberate corruption and records the margin, so the claim is
a number for this family and not an inherited warning.

THE WRAPAROUND EDGE IS THE ONLY DIFFERENCE FROM `graphs/path`, AND IT IS NOT A
SMALL ONE.  `edges(n)` here is `path`'s list plus `(n-1, 0)`, and the mixture is
over `n` edges rather than `n-1`.  Three properties of `graphs/path` are
**false** here as a result, measured (see `working_notes.md`):

  * its two same-sign parity blocks are NOT isospectral;
  * its free-fermion subset-sum spectrum FAILS -- there is no one-domain-wall
    sector on a ring, because walls have no ends to fall off and therefore come
    in even numbers;
  * its eigenvalue multiplicities are NOT all even, so `path`'s rule of thumb
    "a simple eigenvalue is a bug" is path-only and does not travel here.

So this family is `graphs/path`'s nearest neighbour on the grid and inherits
none of its machinery.  What it does share is the continuum at the top of the
same-sign spectrum (`g_out(1)` decaying like `n^-3`), which is a second data
point for a connectivity mechanism and not a law.

Read `layers(n)` in the shape `shared.kernels.apply_layer` documents: the outer
list is a MIXTURE (averaged uniformly), the inner list is a PRODUCT of
simultaneous disjoint gates.  Here every inner list has exactly one edge, which
is what `edge_averaged` means.  `[[e] for e in edges]` and `[edges]` are
different operators and only the first is this family.

ONE LAYER IS ONE GATE HERE, which matters for every normalisation statement
downstream (`PATTERN.md` section 0.7).  A perfect-matching layer is `n/2` gates
and a brickwork layer is `~n/2`; a `graphs/*` layer is one.  So for this family
the paper's circuit-size variable `s` and the layer count `T` coincide, and
there is no factor of order `n` to reconcile between them.  Note that this is
the only normalisation difference against `graphs/path` as well: both are
one-gate rules, but the path averages over `n-1` edges and the cycle over `n`,
so a layer of the cycle moves a given edge less often at the same `n`.

Aliases: this family is also called `circle` (`families/README.md`).  That
name is translated on import by `shared.registry.translate` and is
never propagated into code or filenames here.
"""

#: Axis 2 of the registry grid.  Required, no default: a family that has not
#: declared its rule fails to resolve rather than quietly receiving the wrong
#: one, and receiving the wrong one is numerically silent.
LAYER_RULE = 'edge_averaged'


def edges(n):
    """ The `n` edges of the closed ring, as sorted pairs.

    Periodic, not open: `(n-1, 0)` is present, and deleting it would make this
    `graphs/path`, a different family of the grid.

    `n >= 3` is required rather than `n >= 2`.  At `n = 2` the ring would list
    the edge `(0,1)` twice and the "mixture over `n` edges" would be a mixture
    over one edge counted twice -- arithmetically harmless, but it makes
    `len(edges(n)) == n` false as a statement about the ring and hides a
    genuine degeneracy (a 2-cycle is a multigraph, not a graph).  Refusing is
    cheaper than documenting the exception.
    """
    if n < 3:
        raise ValueError(
            f'a cycle needs at least 3 sites, got n={n}. At n=2 the ring '
            f'edge (1,0) coincides with (0,1) and the family degenerates to a '
            f'single-edge chain; use graphs/path if that is what you want.')
    return [(i, i + 1) for i in range(n - 1)] + [(0, n - 1)]


def layers(n):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: `n` gate sets, each a single edge, averaged uniformly. """
    return [[e] for e in edges(n)]


def routes():
    """ The named routes producing a number for this family, with the `n` range
    each is valid on, so every recorded value says which route produced it by
    construction rather than by inspection (`CONVENTIONS.md` section 3). """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'the n single edges of the closed ring',
            'valid_n': (3, 12),
            'exact': True,
            'note': 'cost is n * 2^n per depth -- linear in the mixture size. '
                    'The wall is 2^n memory, not the layer.',
        },
        'definitions_oracle': {
            'what': 'K(b,a) = Tr[Pi_a Phi(Pi_b)]/Tr Pi_b propagated on the '
                    'full (q^2)^n two-copy operator, via the invariant-theory '
                    'twirl of tests/test_independent_kernel.py; shares no '
                    'closed form, no factorisation and no Haar reference with '
                    'dense_2n',
            'valid_n': (3, 5),
            'exact': True,
            'note': 'the Phase 0 gate, per PATTERN.md section 0.1. Cost is '
                    'q^(4n) per label: 65 kB at n=4, 1 MB at n=5, 17 MB at '
                    'n=6, and 2^n of them.',
        },
        'parity_block_eigensolve': {
            'what': 'dense eigensolve of the same-sign kernel restricted to '
                    'one parity block of |b| (A7: the gap is IN-CLASS), giving '
                    'the spectral-gap notions and g_out(1)',
            'valid_n': (3, 14),
            'exact': True,
            'note': 'the two parity blocks are NOT isospectral here (unlike '
                    'graphs/path), so both must be solved and maximised over. '
                    'The mixed sector is free by the sector similarity (G2) '
                    'for the eigenVALUE only. SUPERSEDED for eigenvalues by '
                    'free_fermion_closed_form; kept because it is what gates '
                    'that closed form and it is the only route here that '
                    'produces an eigenVECTOR.',
        },
        'free_fermion_closed_form': {
            'what': 'lambda(W) = 1 - sum_{k in W} eps_k over even-size subsets '
                    'W of n levels eps_k = [1 + 2c cos(theta_k)]/n, momenta '
                    'periodic for one parity block and antiperiodic for the '
                    'other; see families/graphs/cycle/spectrum.py',
            'valid_n': (4, None),
            'exact': True,
            'note': 'no eigensolve at any n. VERIFIED eigenvalue by '
                    'eigenvalue against dense_2n at n=4..12, q=2 and q=3, '
                    'both blocks, worst deviation 7.1e-15. Gives every '
                    'eigenvalue and no eigenvector, so the spectral-gap '
                    'notions are closed form and the amplitude is not.',
        },
        'single_row_all_zeros': {
            'what': 'propagate the deviation of the ALL-ZEROS row only, '
                    'additive gauge with reprojection every step; see '
                    'families/graphs/cycle/amplitude.py',
            'valid_n': (4, 20),
            'exact': True,
            'note': 'this is anticoncentration exactly, at every n. It is '
                    'ALSO the max-over-labels weak relative error, but only '
                    'inside the recorded dominant-label claim (n = 7..10, '
                    'q = 2, T >= 3n); outside it the number is a LOWER BOUND '
                    'and must be labelled one. Reach is set by time, not '
                    'memory: the state is 8 MiB at n=20.',
        },
    }
