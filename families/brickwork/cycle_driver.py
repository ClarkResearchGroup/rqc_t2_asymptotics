#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The depth-cycle driver: `apply_cycle`.  **STAGING LOCATION, NOT ITS HOME.**

THIS FUNCTION IS PROPOSED FOR `shared/kernels.py`, BESIDE `apply_layer`.  It
lives here only because `shared/` is not the brickwork Implementer's to write
into.  When it lands there:

  * delete this file,
  * point `shared.registry.LAYER_RULE_APPLIERS['alternating_disjoint']` at
    `'shared.kernels.apply_cycle'` (it is `None` today, and its comment already
    names exactly this gap),
  * and rewrite the two `from families.brickwork.cycle_driver import ...` lines
    in `families/brickwork/*/phase0.py`.

It sits at `families/brickwork/` rather than in one of the two cells because
both cells need it and `CONVENTIONS.md` section 9 forbids duplicated
*infrastructure*.  Both cells are one owner's, so this is a staging directory
and not a cross-family dependency; the moment a third family wants a depth
cycle, this file has stopped being adequate and the promotion is overdue.

WHY IT IS NEEDED AT ALL, IN ONE SENTENCE.  Every other family in the grid has a
layer that is a *mixture*, so the depth-`T` kernel is the `T`-th power of one
operator; brickwork's layer is a deterministic alternating PAIR, so the depth-`T`
kernel is an ordered PRODUCT

    K^(T) = ... K_odd K_even K_odd K_even          (T factors, T-th from the right first)

and there is no single `K` to raise to a power.  Upstream reached the same
conclusion and pins it as a test whose last line is

    avg = 0.5*(K_even + K_odd);  assert not np.allclose(K_even @ K_odd, avg @ avg)

(`graph_t2_simplified/tests/test_eight_notions.py::
test_brickwork_is_an_alternating_product_not_a_power`).  That corruption --
average the two layers into one and take a power -- is the live wrong-layer-rule
corruption for this family, and `families/brickwork/*/phase0.py` runs it.

THE SHAPE DISCIPLINE, WHICH IS THE WHOLE GUARD.  There are now THREE nesting
levels and adjacent pairs of them are confusable:

    layer_cycle  = [layer, layer, ...]          <- averaged over DEPTH, in order
      layer      = [gateset, gateset, ...]      <- a MIXTURE, averaged at one depth
        gateset  = [(i, j), (k, l), ...]        <- a PRODUCT, applied simultaneously

For brickwork every layer is a one-element mixture: `[[even_edges]]`.  So the
2-cycle is `[[[even]], [[odd]]]` -- three brackets deep -- and the plausible
wrong spelling `[even, odd]` is a *layer* whose two gate sets get averaged,
i.e. exactly the corruption above wearing the right variable name.  `apply_cycle`
refuses that spelling rather than computing it (see `_check_cycle`), because the
wrong reading is numerically silent in every way this repo has measured: it is
row-stochastic, non-negative, and has the same Haar limit.
"""

import os
import sys

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                                    # noqa: E402


def _is_edge(x):
    """ True for a `(i, j)` pair of site indices. """
    return (isinstance(x, (tuple, list)) and len(x) == 2
            and all(isinstance(v, (int,)) and not isinstance(v, bool)
                    for v in x))


def _check_cycle(layer_cycle):
    """ Refuse a `layer_cycle` that is really a single layer.

    The error this catches is `apply_cycle(S, [even, odd], ...)` where `even`
    and `odd` are gate sets -- a list of two GATE SETS read as a list of two
    LAYERS.  Under the wrong reading each depth step applies one gate set as a
    one-element mixture, which is arithmetically identical to the correct
    2-cycle, so THAT spelling is harmless; the harmful one is the reverse,
    `apply_layer(S, [even, odd], ...)`, which averages them.  The check here is
    the cheap structural one: a cycle's elements must themselves be layers
    (lists of gate sets), never gate sets (lists of edges).
    """
    if not layer_cycle:
        raise ValueError('a layer cycle needs at least one layer')
    for i, layer in enumerate(layer_cycle):
        if _is_edge(layer):
            raise ValueError(
                f'layer_cycle[{i}] = {layer!r} is an EDGE, not a layer. A '
                f'layer cycle is nested three deep: '
                f'[ [ [(i,j), ...] ] , ... ] -- cycle of layers, layer of '
                f'gate sets, gate set of edges.')
        if not isinstance(layer, (list, tuple)) or not layer:
            raise ValueError(f'layer_cycle[{i}] = {layer!r} is not a layer')
        for g in layer:
            if _is_edge(g):
                raise ValueError(
                    f'layer_cycle[{i}] = {layer!r} looks like a GATE SET (a '
                    f'list of edges), not a layer (a list of gate sets). '
                    f'`apply_cycle(S, [even, odd], ...)` with gate sets '
                    f'`even`/`odd` is the confusable spelling; write '
                    f'`[[even], [odd]]`. The two readings differ by whether '
                    f'the two half-layers are ALTERNATED across depth or '
                    f'AVERAGED at one depth, and the wrong one is silent: it '
                    f'is row-stochastic, non-negative and has the same Haar '
                    f'limit.')


def apply_cycle(S, layer_cycle, q, sector, depth, t0=0, probs=None, out=None):
    """ `depth` steps of a DEPTH-DEPENDENT layer word, in the ROW direction.

    Step `t` applies `layer_cycle[(t0 + t) % len(layer_cycle)]` via
    `shared.kernels.apply_layer`, so the depth-`T` operator is the ordered
    product of the cycle's layers rather than a power of any one of them.  This
    is the `alternating_disjoint` half of `families/README.md`'s layer-rule
    axis; the other two rules have `len(layer_cycle) == 1` and reduce to
    `apply_layer` exactly.

    Parameters
    ----------
    S : array, shape `(2,)*n + (L,)`
        the state `apply_layer` documents: one column per label, sites leading.
        A column starting as the delta at `b` is the row `R_b = K^t(b, .)` after
        `t` steps, and is a probability vector at every step.
    layer_cycle : list of layers
        `[[[e, ...], ...], ...]`, three deep.  See `_check_cycle`.
    t0 : int
        the phase to start at.  Not decoration: the depth-`T` kernel and the
        one-PERIOD kernel are different objects for this family, and composing
        two segments correctly requires knowing where the second one starts.
        `apply_cycle(apply_cycle(S, C, .., 3), C, .., 2, t0=3)` equals
        `apply_cycle(S, C, .., 5)`; with `t0` left at 0 it does not.

    Returns a NEW array (or writes into `out` on the final step).  `depth = 0`
    returns a copy of `S`, which is the identity and is what a `T = 0` row of a
    depth sweep wants.
    """
    _check_cycle(layer_cycle)
    if depth < 0:
        raise ValueError(f'depth must be non-negative, got {depth}')
    cur = S.copy() if depth == 0 else S
    for t in range(depth):
        dst = out if t == depth - 1 else None
        cur = K.apply_layer(cur, layer_cycle[(t0 + t) % len(layer_cycle)],
                            q, sector, probs=probs, out=dst)
    return cur


def averaged_layer(layer_cycle):
    """ THE CORRUPTION, not a route: the cycle's layers flattened into one
    mixture, so that `apply_layer` on it and a power of the result stand in for
    the alternating product.

    This is `PATTERN.md` Phase 0b's "wrong layer rule" in the form that is live
    for brickwork.  `PATTERN.md` names one specific instance -- an edge-averaged
    mixture over the same edges -- which is inert on four of the seven cells
    (PLAN-D7); the general shape is *the layer rule from a different cell of the
    grid on the same connectivity*, and for brickwork that is precisely
    `graphs/path` / `graphs/cycle`'s `edge_averaged` rule reached by averaging.

    Returned as a LAYER (a mixture of gate sets), so the caller feeds it to
    `apply_layer` and takes a power -- which is the mistake being modelled.
    """
    _check_cycle(layer_cycle)
    return [g for layer in layer_cycle for g in layer]


def period_layer_cycle(layer_cycle, t0=0):
    """ The cycle re-phased to start at `t0`.

    Used for the ONE-PERIOD kernel `shared.notions.notions_at_depth` wants for
    the spectral gap: for this family a period is `len(layer_cycle)` layers, and
    reading a gap off `K^T` would return `lambda_1^T`.  The period operator
    depends on the starting phase (they are conjugate, hence isospectral, but
    they are not equal), so the phase is an argument.
    """
    _check_cycle(layer_cycle)
    L = len(layer_cycle)
    return [layer_cycle[(t0 + i) % L] for i in range(L)]
