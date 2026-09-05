#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The generic dense `2^n` route: the depth-`T` label kernel, by repeated
application of the layer.

**THIS FILE IS FAMILY-INDEPENDENT AND IS MARKED FOR PROMOTION TO
`shared/solvers.py`.**  It lives here only because `shared/solvers.py` does not
exist yet and `shared/` is not the Implementer's to write.  Nothing below
mentions perfect matchings: it takes a gate-set mixture and a depth and returns
a kernel, so `CONVENTIONS.md` section 1's second boundary test ("would a second
family re-implement it?") answers yes and the destination is settled.  Promoting
it should be a move, not a rewrite.  See `docs/working_notes.md`, 2026-08-29.

CONVENTION, and it is the one that produces wrong numbers silently.  `K[b, a]`
is the ROW convention: row `b` is a probability vector, the transfer acts on the
right, `R_{t+1} = R_t K`.  `shared.kernels.apply_layer` is the applier that
carries rows and this file does not transpose it.  Every diagonal readout is
blind to the difference (`diag(M^t) = diag((M^T)^t)`), so a transposed route
passes every relative-error check and then produces a meaningless TVD
(`PATTERN.md` section 0.6 item 1).

WHAT THIS ROUTE IS FOR.  It exists to be obviously correct, not fast: it
materialises all `2^n` columns and applies the layer literally.  `PATTERN.md`
section 1.1 puts its reach at `n ~ 12` for a general family; for this one the
binding cost is the `(n-1)!!` matchings in the mixture, not `2^n`.  It is the
Phase 0 subject, not a production route.

NOT THE DEVIATION ROUTE.  This propagates `R_b` directly, which is a
catastrophic cancellation for any deep-tail readout: `R_b` and `pi` agree to
`1e-12` by depth ~25, and the direct route dies near depth 35
(`PATTERN.md` section 0.6 item 6).  That is acceptable here and only here,
because Phase 0 compares whole kernels at depth <= 8 rather than reading an
amplitude out of a tail.  Phase 1 needs the deviation gauge with reprojection;
do not reach for this function there.
"""

import numpy as np

from shared import kernels as K_


def _bits(a, n):
    """ Label integer -> per-site bits, site 0 the MOST significant.

    Fixed here once because it is shared with `oracle.py` and with
    `shared.kernels.two_site_projector`, which reads a 2-site label as
    `(b >> 1, b & 1)`.  Two modules disagreeing about this would transpose the
    kernel in a way that survives every diagonal check.
    """
    return tuple((a >> (n - 1 - i)) & 1 for i in range(n))


def initial_rows(n):
    """ `S` with one column per label, column `b` the delta at `b`.

    Shape `(2,)*n + (2^n,)`: sites leading, site 0 the leading axis, the trailing
    axis indexing which row we are carrying.  Column `b` after `t` applications
    is `K^t(b, .)` and is a probability vector at every step.
    """
    N = 1 << n
    S = np.zeros((2,)*n + (N,))
    for b in range(N):
        S[_bits(b, n) + (b,)] = 1.0
    return S


def as_kernel(S, n):
    """ `S` -> the dense `2^n x 2^n` kernel `K[b, a]`, row convention. """
    N = 1 << n
    out = np.empty((N, N))
    for a in range(N):
        out[:, a] = S[_bits(a, n)]
    return out


def kernel_at_depths(n, q, sector, gatesets, depths, probs=None):
    """ `{T: K^T}` for every `T` in `depths`, one propagation.

    `gatesets` is the layer as `shared.kernels.apply_layer` wants it: the outer
    list is a MIXTURE, the inner list a SIMULTANEOUS product.  This function has
    no opinion about which; a family's `layers(n)` supplies it, and passing an
    edge list where a mixture-of-matchings is meant is the F3 error.

    Depths are collected in one pass rather than recomputed per depth: `K^T` is
    a power only because this family's layers are i.i.d. across depth, but the
    pass itself is valid whether or not that holds, since it applies the layer
    `T` times either way.
    """
    depths = sorted(set(int(t) for t in depths))
    if depths and depths[0] < 0:
        raise ValueError('depth must be non-negative')
    S = initial_rows(n)
    out = {}
    if depths and depths[0] == 0:
        out[0] = as_kernel(S, n)
    for t in range(1, (depths[-1] if depths else 0) + 1):
        S = K_.apply_layer(S, gatesets, q, sector, probs=probs)
        if t in depths:
            out[t] = as_kernel(S, n)
    return out


def kernel(n, q, sector, gatesets, depth, probs=None):
    """ `K^depth`, dense. """
    return kernel_at_depths(n, q, sector, gatesets, [depth], probs)[depth]


def layer_matrix(n, q, sector, gatesets, probs=None):
    """ The ONE-PERIOD kernel, i.e. `kernel(..., depth=1)`.

    Named separately because `shared.notions.notions_at_depth` wants it under
    its own argument: the spectral gap is a property of one period and reading
    it off `K^T` returns `lam_2^T`.  For this family a period is one layer; for
    an alternating family it is two, which is why the distinction is in the
    interface rather than in the caller's head.
    """
    return kernel(n, q, sector, gatesets, 1, probs)
