#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The periodic-boundary brickwork ensemble.

Same alternating rule as `brickwork/open_boundary`, on the RING instead of the
chain: the odd layer carries the wraparound bond `(0, n-1)`, so **both layers
are perfect matchings** and every site is busy at every depth.

    even bonds   (0,1) (2,3) ... (n-2,n-1)
    odd  bonds   (1,2) (3,4) ... (n-3,n-2) (0,n-1)

Depth `T` is the ordered product `... K_odd K_even K_odd K_even`, not a power of
anything -- see `families/brickwork/cycle_driver.py` and the open cell's
docstring, which states the alternation argument once and is not repeated here.

**ODD `n` IS REFUSED, AND THIS IS A DELIBERATE DIVERGENCE FROM UPSTREAM.**  A
periodic brickwork layer pair is a proper 2-edge-colouring of the cycle `C_n`,
which exists **iff `n` is even**.  Upstream's
`graph_t2_simplified/tools/eight_notions.py::brickwork_layers` guards the
wraparound with `if periodic and n > 2 and n % 2 == 0`, so at odd `n` it
silently returns the OPEN-boundary layers under the periodic name -- i.e. it
silently hands back the other cell of the grid.  That is the same-graph-
therefore-same-family error this repo's layer-rule axis exists to catch,
arriving through a boundary condition instead of a rule, so `layers()` raises
here rather than degenerating.  `n = 2` is refused for the same reason: the
"wraparound" `(0, 1)` is the even bond already, so the odd layer would repeat a
gate rather than being a second matching.

WHAT THIS FAMILY IS NOT: `graphs/cycle`.  Same connectivity, different rule --
that family draws one edge uniformly per layer.  `graphs/cycle`'s `phase0.py`
already uses this family's layer word as its live wrong-rule corruption and
records it caught at `1.7e-1` to `6.1e-1`, so the size of the difference is on
record from the other side of the boundary.

**UPSTREAM'S BARE `brickwork` IS THIS CELL**, not the open one: `periodic=True`
is its default and its `architectures()` calls it bare.  The Belkin paper's
50-qubit figure is the OPEN cell.  `shared.registry.translate('brickwork')`
refuses the bare name and that refusal is doing real work.

GATES PER LAYER (`PATTERN.md` section 0.7): exactly `n/2` in EVERY layer, both
parities of the period, with no averaging needed -- unlike the open cell, whose
two layers differ and average to `(n-1)/2`.  So `s = (n/2) T` here.

DEPTH PARITY, and the one place this cell differs from the open one in its
ASSUMPTIONS rather than its edges:

  * **`A1` is measured FALSE at EVEN depth here too.**  Both boundary
    conditions, `n = 4` and `n = 6`.
  * **But the consequence for `additive_strong` / `measurable_strong` does not
    bite here**, because this cell has a shift automorphism that makes the
    reversed kernel a *relabelling* of the forward one: individual rows move by
    up to `0.15` while the MAX over labels does not move at all.  That is a
    property of the FUNCTIONAL (a max over all labels) and not of the ensemble
    -- a future functional that is not such a max would not inherit it.
  * **`A1''` holds at ODD depth**, and `A6` (palindromic word) at odd depth.
    Different assumptions from `A1`, same safe half of the depths, which is
    exactly the coincidence that gets them conflated.  Kept as three separate
    predicates below.

**The shared API cannot currently express the second bullet**, and that is a
reportable defect rather than something to work around:
`shared.notions.notions_at_depth` takes one flag, `sector_collapse_licensed`,
documented as "does A1 hold?", and uses it to decide whether to compute the four
strong notions.  Here A1 is false at even depth and the strong notions are
nevertheless correct.  Answering the documented question honestly (`False`)
withholds numbers that are right; answering `True` declares an assumption that
is false.  This module answers the documented question -- `a1_holds(T)` is
`False` at even depth -- and `phase0.py` records the periodic rescue as a
separate measured field.  See `working_notes.md`.
"""

#: Axis 2 of the registry grid.  Required, no default.
LAYER_RULE = 'alternating_disjoint'

#: A brickwork period is TWO layers.  See the open cell's note on `PERIOD`.
PERIOD = 2


def _check_n(n):
    if n < 4 or n % 2:
        raise ValueError(
            f'periodic brickwork needs an EVEN n >= 4, got n={n}. A periodic '
            f'brickwork layer pair is a proper 2-edge-colouring of C_n, which '
            f'exists iff n is even; upstream silently returns the OPEN-'
            f'boundary layers here, i.e. a different cell of the grid under '
            f'this cell\'s name. Use families/brickwork/open_boundary for an '
            f'odd chain, or a 3-layer colouring -- which is a different '
            f'ensemble again and is not implemented.')


def even_bonds(n):
    """ `(0,1), (2,3), ..., (n-2,n-1)` -- a perfect matching. """
    _check_n(n)
    return [(i, i + 1) for i in range(0, n, 2)]


def odd_bonds(n):
    """ `(1,2), (3,4), ..., (n-3,n-2)` plus the wraparound `(0, n-1)`.

    The wraparound is what makes this a perfect matching too, and hence what
    makes EVERY layer of this family covering -- the structural fact behind the
    exact `2^(n/2)` state-space reduction, which re-applies after every layer
    here and does not obviously re-apply in the open cell.
    """
    _check_n(n)
    return [(i, i + 1) for i in range(1, n - 1, 2)] + [(0, n - 1)]


def layers(n):
    """ ONE PERIOD, as a layer CYCLE: `[[even], [odd]]`, nested three deep.

    See `families/brickwork/open_boundary/ensemble.layers` for the shape
    discipline and for why this family's `layers()` returns a cycle where every
    other family's returns a single layer.
    """
    return [[even_bonds(n)], [odd_bonds(n)]]


def gates_per_layer(n):
    """ `(even, odd, mean)` -- all three are `n/2`, unlike the open cell. """
    e, o = len(even_bonds(n)), len(odd_bonds(n))
    return e, o, (e + o)/2.0


def a1_holds(depth):
    """ **A1** (transposition invariance): FALSE at even depth, measured, both
    boundary conditions.  See the module docstring for why the consequence for
    the strong notions is nevertheless absent here, and why that cannot be
    expressed through this predicate. """
    return depth % 2 == 1 or depth == 0


def a1pp_holds(depth):
    """ **A1''** (PSD vectorization): TRUE at odd depth.  A DIFFERENT assumption
    from `a1_holds` with a different proof and a different consequence; kept
    separate because they agree on the safe half of the depths. """
    return depth % 2 == 1 or depth == 0


def a6_holds(depth):
    """ **A6**: is the depth-`depth` layer word a palindrome?  Odd depth only.
    A statement about the WORD, not about a vectorized operator. """
    return depth % 2 == 1 or depth == 0


def strong_notions_rescued_by_shift(depth):
    """ Is the max-over-labels strong readout correct despite `A1` failing?

    **`True` for this cell at every depth, `False` for the open one.**  The ring
    has a shift automorphism carrying the even layer to the odd one, so the
    reversed layer word is a RELABELLING of the forward word; a functional that
    is a max over all labels is therefore unchanged, though individual rows move
    by up to `0.15`.

    Deliberately NOT folded into `a1_holds`.  They answer different questions --
    "does the assumption hold" and "does this particular functional care" -- and
    folding them would be the conflation this family exists to expose.
    """
    del depth
    return True


def routes():
    """ Named routes with their valid `n` range (`CONVENTIONS.md` section 3). """
    return {
        'all_labels_cycle': {
            'what': 'full 2^n label kernel, alternating even/odd perfect-'
                    'matching layers driven by apply_cycle',
            'valid_n': (4, 12),
            'exact': True,
            'note': 'even n only. TIME binds, not memory: ~2.9 s at n=12, '
                    '14.5 s at n=13 (unreachable here -- odd), 101 s at n=14 '
                    'for T=8, all inside the 8 GiB ceiling. Opposite wall from '
                    'graphs/cycle, which shares the connectivity.',
        },
        'single_label_cycle': {
            'what': 'one label propagated by apply_cycle (L=1 column)',
            'valid_n': (4, 26),
            'exact': True,
            'note': 'even n only; 13.7 s at n=24, T=10.',
        },
        'definitions_oracle_cycle': {
            'what': 'K^T from the definitions on the full (q^2)^n two-copy '
                    'operator (tests/test_independent_kernel.py), driven around '
                    'the same alternating cycle',
            'valid_n': (4, 4),
            'exact': True,
            'note': 'the Phase 0 gate. State is q^(4n) float64 per label, so '
                    'n=4 q=2 is 0.5 MB and n=6 q=2 is 134 MB -- and the even-n '
                    'restriction means there is no cheap n=5 step between them. '
                    'That is a real gap in this cell relative to the open one, '
                    'where n=3 and n=5 are both available.',
        },
    }
