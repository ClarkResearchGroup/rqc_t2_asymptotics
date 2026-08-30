#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The open-boundary brickwork ensemble: what one depth step is, and why "one
depth step" is not enough information here.

THE LAYER IS A DETERMINISTIC ALTERNATING PAIR, NOT A MIXTURE.  Depth `t` applies
the **even-bond** layer for even `t` and the **odd-bond** layer for odd `t`:

    even bonds   (0,1) (2,3) (4,5) ...          a perfect matching iff n is even
    odd  bonds   (1,2) (3,4) (5,6) ...          sites 0 and n-1 are always IDLE

Every gate in a layer is applied SIMULTANEOUSLY (the layer is a product over
disjoint gates), and the two layers alternate ACROSS DEPTH.  So

    K^(T) = ... K_odd K_even K_odd K_even        (T factors)

is an ordered product, and **there is no single `K` whose `T`-th power it is.**
This family is the only one in `families/README.md`'s grid with that property;
every other cell's layer is a mixture and its depth-`T` kernel is a power.  The
consequence for shared code is `shared.registry.LAYER_RULE_APPLIERS
['alternating_disjoint'] is None` -- the operator is not missing, the depth
DRIVER is.  See `families/brickwork/cycle_driver.py`, which is a staging
location for a proposed `shared.kernels.apply_cycle`.

WHAT THIS FAMILY IS NOT: `graphs/path`.  Same connectivity -- the `n-1` bonds of
the open chain -- different cell, because that family draws ONE edge uniformly
per layer while this one applies a whole disjoint layer.  `graphs/path`'s own
`phase0.py` uses this family's layer word as its deliberate corruption and
records `||dK||_max = 4.6e-1` at `n = 6, q = 2, T = 6`, so the size of the
difference is on record from the other side of the boundary.

WHAT IT IS ALSO NOT: `brickwork/periodic_boundary`.  Upstream
(`graph_t2_simplified/tools/eight_notions.py`) has ONE function
`brickwork_layers(n, periodic=True)` for both, **defaulting to periodic**, and
its `architectures()` calls it bare -- so upstream's unqualified `'brickwork'`
is the *other* cell, while the Belkin paper's 50-qubit figure is this one.
`shared.registry.translate('brickwork')` refuses the bare name for exactly this
reason.

GATES PER LAYER, because `PATTERN.md` section 0.7 asks for the factor and it is
not `1` here and not `n/2` either.  An even layer applies `floor(n/2)` gates; an
odd layer applies `floor((n-1)/2)`.  Averaged over a period, a layer is
`(floor(n/2) + floor((n-1)/2))/2 = (n-1)/2` gates for both parities of `n`.  So
the paper's circuit-size variable `s` and the layer count `T` differ by a factor
`(n-1)/2` here, against `1` for the `graphs/*` families and `n/2` for
`perfect_matching`.  The idle boundary sites are the whole difference between
this cell and the periodic one, and they are why the factor is `(n-1)/2` rather
than `n/2`.

DEPTH PARITY IS LOAD-BEARING IN THIS FAMILY AND IN NO OTHER.  Two assumptions
are depth-dependent here, they are DIFFERENT assumptions, and they happen to
agree on which half of the depths is safe -- which is what will get them
conflated.  Keep them separately labelled:

  * **`A1` (transposition invariance) is measured FALSE at EVEN depth.**  It is
    what collapses the sixteen orientation words onto the two sectors, so
    without it a max over the two sectors is not a supremum.  Measured for THIS
    folder at `n = 4`, depth 2: two orientation words within the same-sign class
    give `eps_a = 0.8235` and `1.2706`.  The reduced number is the smaller one,
    so the error **under-reports** -- the direction that certifies a design
    which has not been certified.  `additive_strong` and `measurable_strong`
    must not be computed at even depth here.  (`brickwork/periodic_boundary` is
    rescued by its shift automorphism: A1 is false there too, but the MAX over
    labels does not move.  That is a property of the functional, not of the
    ensemble.)
  * **`A1''` (PSD vectorization) holds at ODD depth**, because the layer word is
    a mirror-square at odd length.  It is what licenses the diagonal collapse,
    the non-negativity of the truncated spectral sum, and `PATTERN.md`
    section 0.4's free sign check.
  * And `A6` (reversibility of the depth-`T` word) needs the word to be a
    palindrome, which a period-2 word is at odd length only -- so `A6` fails at
    even depth too, in both brickwork cells.

  The parity is OPPOSITE to the i.i.d. families', where `A1''` is free at even
  depth.  Carrying "odd depths only" off this row onto an i.i.d. family gets
  exactly the wrong half of the depths.
"""

#: Axis 2 of the registry grid.  Required, no default.
LAYER_RULE = 'alternating_disjoint'

#: How many layers make one period.  A brickwork period is TWO layers, and the
#: distinction from `1` is what `shared.notions.notions_at_depth`'s
#: `period_kernels` argument exists for: the spectral gap is a property of one
#: period, and reading it off `K^T` would return `lambda_1^T`.
PERIOD = 2


def even_bonds(n):
    """ `(0,1), (2,3), ...` -- a perfect matching iff `n` is even. """
    return [(i, i + 1) for i in range(0, n - 1, 2)]


def odd_bonds(n):
    """ `(1,2), (3,4), ...` -- sites `0` and `n-1` are idle when `n` is even.

    This is the entire difference between this cell and
    `brickwork/periodic_boundary`, which closes the chain by adding `(0, n-1)`
    here and thereby makes BOTH layers perfect matchings.  The consequence is
    not cosmetic: a covering layer is what the square-root state-space
    reduction needs, so the periodic cell gets it after every layer and this
    cell does not.
    """
    return [(i, i + 1) for i in range(1, n - 1, 2)]


def layers(n):
    """ ONE PERIOD, as a layer CYCLE: `[even_layer, odd_layer]`.

    Nested three deep on purpose -- `[[[e, ...]], [[e, ...]]]` -- cycle of
    layers, layer of gate sets, gate set of edges.  Each layer here is a
    ONE-element mixture whose single gate set is the whole half-layer, because
    the gates go on simultaneously.

    **This return value is a CYCLE, and every other family's `layers(n)` is a
    single LAYER.**  That is the one place the shared contract of
    `CONVENTIONS.md` section 3 is being read differently by this family, and it
    is unavoidable: a family whose depth-`T` kernel is not a power cannot
    describe a depth step with one layer.  Consumers must go through
    `families.brickwork.cycle_driver.apply_cycle` (proposed
    `shared.kernels.apply_cycle`), which indexes `t % len(cycle)`; feeding this
    value to `shared.kernels.apply_layer` directly raises, because a layer's
    elements must be gate sets and these are layers.

    `n = 2` has no odd bond at all, so the cycle degenerates to length 1 and
    the family coincides with `graphs/path` at `n = 2`.  Returned honestly as a
    1-cycle rather than padded with an empty layer: an empty gate set is not a
    no-op in `apply_layer`, it is a `ValueError`.
    """
    if n < 2:
        raise ValueError(f'a brickwork chain needs at least 2 sites, got n={n}')
    odd = odd_bonds(n)
    return [[even_bonds(n)], [odd]] if odd else [[even_bonds(n)]]


def gates_per_layer(n):
    """ The `PATTERN.md` section 0.7 normalisation factor, per layer of the
    period and averaged over it.  Returns `(even, odd, mean)`. """
    e, o = len(even_bonds(n)), len(odd_bonds(n))
    return e, o, (e + o)/2.0 if o else float(e)


def a1_holds(depth):
    """ Does **A1** (transposition invariance) hold for the depth-`depth` word?

    **FALSE AT EVEN DEPTH**, measured -- see the module docstring.  Exposed as a
    function rather than a constant because it is depth-dependent, and this is
    the only family in the grid where that is true.  Callers pass the result to
    `shared.notions.notions_at_depth(..., sector_collapse_licensed=...)`, which
    has no default.

    `depth = 0` is the identity, whose word is empty and trivially a
    palindrome; A1 holds vacuously and the notions are all zero.
    """
    return depth % 2 == 1 or depth == 0


def a1pp_holds(depth):
    """ Does **A1''** (PSD vectorization) hold for the depth-`depth` word?

    **TRUE AT ODD DEPTH** -- a period-2 word is a mirror-square at odd length.
    A DIFFERENT ASSUMPTION FROM `a1_holds` with a different proof, kept as a
    separate function precisely because the two agree on which depths are safe
    and would otherwise be conflated.  `a1_holds` gates the four strong notions;
    this one gates the diagonal collapse, the sign rule, and the non-negativity
    of a truncated spectral sum.
    """
    return depth % 2 == 1 or depth == 0


def a6_holds(depth):
    """ Is the depth-`depth` layer word a palindrome, hence `K^(T)` reversible?

    Same parity as `a1pp_holds` and, again, a different statement: this one is
    about the word, not about a vectorized operator.  It is what licenses the
    symmetrised gauge, the ratio-gauge deviation recursion and the `chi^2`
    bridge; where it fails, carry the ADDITIVE deviation gauge, which follows
    from `pi K = pi` alone.
    """
    return depth % 2 == 1 or depth == 0


def routes():
    """ The named routes producing a number for this family, with the `n` range
    each is valid on (`CONVENTIONS.md` section 3). """
    return {
        'all_labels_cycle': {
            'what': 'full 2^n label kernel, alternating even/odd disjoint '
                    'layers driven by apply_cycle',
            'valid_n': (2, 13),
            'exact': True,
            'note': 'TIME binds, not memory -- measured 2.9 s at n=12, 14.5 s '
                    'at n=13 and 101 s at n=14 for T=8, all inside the 8 GiB '
                    'ceiling. This is the OPPOSITE wall from graphs/path, '
                    'which shares the connectivity and binds on memory. The '
                    'axis that decides it is the layer rule, not the graph.',
        },
        'single_label_cycle': {
            'what': 'one label propagated by apply_cycle (L=1 column), for the '
                    "paper's entangled-boundaries experiment a = [1 0 ... 0 1]",
            'valid_n': (2, 26),
            'exact': True,
            'note': 'measured 13.7 s at n=24, T=10; n=26 is inside even the '
                    '120 s cap. Gives anticoncentration-style single-label '
                    'curves and a LOWER bound on the relative error, never the '
                    'max over labels.',
        },
        'definitions_oracle_cycle': {
            'what': 'K^T(b,a) = Tr[Pi_a Phi^T(Pi_b)]/Tr Pi_b on the full '
                    '(q^2)^n two-copy operator, via the invariant-theory twirl '
                    'of tests/test_independent_kernel.py, driven around the '
                    'same alternating cycle; shares no closed form, no '
                    'factorisation and no Haar reference with the routes above',
            'valid_n': (2, 5),
            'exact': True,
            'note': 'the Phase 0 gate. State is q^(4n) float64 per label: '
                    '0.5 MB at n=4 q=2, 8 MB at n=5 q=2, 4.3 MB at n=3 q=3.',
        },
    }
