#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The one-period layer kernel WITHOUT enumerating the `(n-1)!!` matchings.

    A_m[b, a] = (1/(m-1)) sum_{j=1..m-1} ek[b_0,b_j,a_0,a_j] * A_{m-2}[b~, a~]

`(n-1)!! * (n/2) * 4^n` becomes `O(n * 4^n)`.  Measured against the route it
replaces (`dense.layer_matrix` fed `ensemble.layers(n)`): 74x at `n = 8`,
~1000x at `n = 10`, and it puts `n = 12` and `n = 14` inside the 120 s cap for
the first time.  Speed-audit finding SF1.

THIS FILE IS FAMILY-SPECIFIC AND MUST STAY THAT WAY.  `dense.py` and
`deviation.py` next door carry a promotion marker; this one carries the
opposite.  The licence below is a property of the UNIFORM perfect-matching
measure and of nothing else, so there is no version of this function for
`graphs/*` or `brickwork/*` -- and per speed-audit SF6 those rules never
carried the cost anyway (`edge_averaged` is `O(|E| 4^n)`,
`alternating_disjoint` is `O(n 4^n)`; `(n-1)!!` was the grid's only
super-exponential prefactor).

THE LICENCE, stated where the step is.  A uniform random perfect matching of
`[m]` pairs site 0 with a UNIFORM `j` in `{1..m-1}`, and CONDITIONALLY ON `j`
the remainder is a uniform random perfect matching of the other `m-2` sites.
Three things follow, and all three are needed:

  1. the `{0,j}` gate and the layer on the rest act on DISJOINT tensor factors,
     so the conditional layer operator factorises as a tensor product;
  2. `A_{m-2}` is the SAME tensor for every `j`, by relabelling the remaining
     sites in increasing order -- which needs the edge kernel to be symmetric
     under swapping the two sites,
     `ek[b_i,b_j,a_i,a_j] == ek[b_j,b_i,a_j,a_i]` (asserted below, measured
     `0.0` exactly in both sectors at `q = 2, 3, 5`);
  3. the `j`-marginal is uniform, which is where `measure='uniform'` enters and
     is the ONLY place the ensemble is used.

WHAT IT GIVES UP -- read this before reusing the function.  **The measure.**
There is no argument here for a non-uniform mixture over the same `(n-1)!!`
matchings, and a caller who supplies one gets a kernel for a DIFFERENT
ensemble.  It is not a small difference and it is not a loud one: weighting the
matchings by `exp(-beta * span)` at `n = 8, beta = 1` moves the kernel by
`4.5e-1` on a `6.6e-1` scale, and the weighted kernel is row-stochastic,
non-negative, and converges to the SAME Haar rows -- so every structural oracle
in `shared/kernels.py` and `shared/notions.py` passes on either one.  That is
this family's own C-series lesson (an error in the OBJECT, invisible to every
check on the propagation) arriving in new code, so the measure is a required,
checked argument rather than a docstring sentence, and
`stage_teeth_recursion` in `phase0.py` demonstrates the guard rejecting the
weighted mixture and measures what it would have cost.

**Matrix-free application.**  There is none.  Each summand needs `A_{m-2}` on a
DIFFERENT site subset, so recursing on a vector re-expands to `(n-1)!!`
matchings.  `8 * 4^n` bytes is therefore unavoidable on this route -- 2.00 GiB
at `n = 14`, 32.0 GiB at `n = 16` -- and see `stage_reach` for why that makes
`n = 14` a MEMORY wall rather than a time one.

PRECISION: this is the better-conditioned route, not a trade.  Row-sum error of
the produced kernel (`max_b |sum_a K[b,a] - 1|`), measured, same-sign, `q = 2`:

    n        2      4      6      8     10     12     14
    enumerating   0.0  1.1e-16 2.2e-16 5.6e-16 1.1e-14  (over cap)  --
    recursive     0.0  1.1e-16 2.2e-16 2.2e-16 3.3e-16 4.4e-16 5.6e-16

The enumeration sums `(n-1)!!` kernels and its error grows with that count; the
recursion sums `m-1` terms per level and each level's rows sum to 1 by
construction.  Habit says a fast route loses precision; here it does not.
"""

import numpy as np

from shared import kernels as K_

#: Raised when the caller asks for a mixture this recursion cannot represent.
#: A distinct type, not a `ValueError`, because the whole point is that the
#: wrong answer would otherwise be silent -- a caller catching this must not
#: catch it by accident.
class NonUniformMeasure(Exception):
    pass


def matching_count(n):
    """ `(n-1)!!`, the number of perfect matchings of `K_n`, without building
    them.  Used only by the measure guard, which has to know how long a
    `probs` vector for the enumerating route would be. """
    if n % 2:
        raise ValueError(f'a perfect matching needs an even n, got {n}')
    out = 1
    for i in range(n - 1, 0, -2):
        out *= i
    return out


def assert_edge_kernel_site_symmetric(q, sector, tol=0.0):
    """ `ek[b_i,b_j,a_i,a_j] == ek[b_j,b_i,a_j,a_i]`.

    Step 2 of the licence: it is what makes `A_{m-2}` the same tensor for every
    `j`, i.e. what lets one sub-layer serve all `m-1` partners.  Without it the
    recursion would need a different sub-tensor per `j` and would not be a
    recursion at all.

    Asserted rather than remembered, and at `tol=0.0` because both closed forms
    in `shared.kernels.edge_kernel` are symmetric EXACTLY -- a tolerance here
    would accept a kernel that is merely nearly symmetric, which is not the
    hypothesis.  Measured `0.0` for `q = 2, 3, 5`, both sectors.
    """
    ek = np.asarray(K_.edge_kernel(q, sector)).reshape(2, 2, 2, 2)
    resid = float(np.abs(ek - ek.transpose(1, 0, 3, 2)).max())
    if resid > tol:
        raise AssertionError(
            f'edge kernel for q={q}, sector={sector!r} is not symmetric under '
            f'swapping the two sites: residual {resid:.3e} > {tol}. The '
            f'recursion in this module reuses ONE sub-layer tensor for all '
            f'm-1 partners of site 0, which is exactly this symmetry; without '
            f'it the sub-layer differs per partner and the recursion is '
            f'invalid.')
    return resid


def _check_measure(n, measure, probs):
    """ The guard.  Refuses anything that is not the uniform PM mixture.

    Two ways a caller can ask for the wrong ensemble and both are covered: by
    NAME (`measure='weighted'`) and by VALUE (a `probs` vector destined for
    `shared.kernels.apply_layer`).  The second is the one that would actually
    happen, because `probs` is already a parameter of the enumerating route and
    swapping routes is a one-line edit.
    """
    if measure != 'uniform':
        raise NonUniformMeasure(
            f'measure={measure!r}: this recursion can only ever be the UNIFORM '
            f'perfect-matching ensemble. Its licence is that site 0\'s partner '
            f'is uniform on {{1..m-1}} and that the rest is conditionally a '
            f'uniform PM of the remaining m-2 sites; a weighted mixture over '
            f'the same (n-1)!! matchings has neither property. Use '
            f'`dense.layer_matrix(..., probs=...)`, which enumerates and is '
            f'therefore correct for any mixture.')
    if probs is None:
        return
    p = np.asarray(probs, float)
    want = matching_count(n)
    if p.shape != (want,):
        raise NonUniformMeasure(
            f'probs has shape {p.shape}, not ({want},) = ((n-1)!!,). This '
            f'route takes a measure over MATCHINGS, so a vector of any other '
            f'length is not a measure over this ensemble at all.')
    dev = float(np.abs(p - 1.0/want).max())
    if dev > 1e-12:
        raise NonUniformMeasure(
            f'probs is not uniform (max deviation {dev:.3e} from 1/(n-1)!!). '
            f'Refusing rather than returning the uniform kernel under a '
            f'weighted request. The two differ by max|dK| = 4.5e-1 on a '
            f'max K = 6.6e-1 scale at n=8, beta=1 for an exp(-beta*span) '
            f'weighting -- and the weighted kernel is row-stochastic, '
            f'non-negative and has the SAME Haar rows, so no downstream oracle '
            f'would have caught the substitution.')


def layer_matrix_recursive(n, q, sector, measure='uniform', probs=None,
                           check=True):
    """ The ONE-PERIOD `2^n x 2^n` label kernel, row convention `K[b, a]`.

    Same object and same convention as `dense.layer_matrix(n, q, sector,
    ensemble.layers(n))`, and gated against it at `n = 4, 6, 8, 10` by
    `phase0.stage_gate_recursion`.  Row `b` is a probability vector; the
    transfer acts on the right.  Site 0 is the MOST significant bit of a label,
    matching `dense._bits` and `shared.kernels.two_site_projector`.

    `measure` and `probs` exist only to be refused: see `_check_measure` and
    the module docstring.  `check=False` skips the two assertions and is for
    the inner loop of a sweep that has already run them at that `(q, sector)`.
    """
    if n % 2:
        raise ValueError(f'a perfect matching needs an even n, got {n}')
    _check_measure(n, measure, probs)
    if check:
        assert_edge_kernel_site_symmetric(q, sector)

    ek = np.asarray(K_.edge_kernel(q, sector)).reshape(2, 2, 2, 2)
    # Nonzeros only: 8 of 16 terms same-sign, 9 mixed.  Each is one strided
    # add of a 4^(m-2) block, which is why `budget.hard_cap` bounds this route
    # tightly (SF7): the granularity is ~0.1 s at n=14, not one LAPACK call.
    nz = [(c0, cj, d0, dj, float(ek[c0, cj, d0, dj]))
          for c0 in range(2) for cj in range(2)
          for d0 in range(2) for dj in range(2) if ek[c0, cj, d0, dj] != 0.0]

    A = np.ones((), float)                      # A_0: the empty layer
    for m in range(2, n + 1, 2):
        out = np.zeros((2,)*(2*m))
        w = 1.0/(m - 1)                         # the uniform j-marginal
        for j in range(1, m):
            # Axes of `out` are (b_0..b_{m-1}, a_0..a_{m-1}).  `moveaxis`
            # preserves the relative order of the axes it does not move, so
            # the trailing axes of `V` are exactly (b_rest, a_rest) in
            # increasing site order -- which is the relabelling that makes
            # `A_{m-2}` the same tensor for every `j`.  `V` is a VIEW, so the
            # `+=` below writes into `out` and nothing of size 4^m is copied.
            V = np.moveaxis(out, (0, j, m, m + j), (0, 1, 2, 3))
            for c0, cj, d0, dj, v in nz:
                V[c0, cj, d0, dj] += (w*v)*A
        A = out
    return A.reshape(1 << n, 1 << n)
