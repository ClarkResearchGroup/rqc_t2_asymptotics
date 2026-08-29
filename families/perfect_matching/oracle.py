#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The definitions-only oracle: `K(b,a) = Tr[Pi_a Phi(Pi_b)] / Tr Pi_b`, built on
the full two-replica operator space and never on labels.

**THIS IS THE PHASE 0 GATE, AND ITS ONLY JOB IS TO BE INDEPENDENT.**
`PATTERN.md` section 0.1: a bug in `K` is a bug in all nine notions at once and
in a *correlated* way, so cross-checking notions against each other certifies
almost nothing -- the kernel must be gated against a construction sharing none
of the closed forms, the factorisation, or the Haar reference.  Concretely, this
module does not use:

  - `kernels.edge_kernel` / `edge_transfer` -- the hard-coded 4x4 closed forms;
  - `kernels.apply_layer` / `_spread` -- and, more to the point, it does not
    assume the layer kernel FACTORISES over the matching's edges at all.  It
    applies the honest Haar-averaged channel to a full operator and only then
    asks what the answer is in the label basis.  If the label process were not
    Markov, this route would show it and the label route could not;
  - `kernels.haar_row` / `haar_kernel` / `stationary` -- the Haar reference is
    obtained here by running this same chain to its fixed point.

It DOES share `moment_tensor` / `sector_superoperator` / `site_projectors` with
the production path, and that sharing is not a defect: those three ARE the
definition.  `Phi` is the Haar average of one gate and `Pi` is the minimal
projector; an "independent" oracle that redefined them would be testing a
different physical object.  What is independent is everything built on top.

COST, and why `n = 4` is the working size.  The state is an operator on
`(C^q)^{(x)n} (x) (C^q)^{(x)n}`, i.e. `q^{4n}` reals: 65536 at `n=4, q=2`
(0.5 MB) and 16.7 M at `n=6` (134 MB).  Per gate the work is `q^{4n} * q^4`, so
one *label* at `n=6` costs ~45 gate applications per depth and lands at tens of
seconds; the full `n=6` sweep is far outside the 120 s cap.  So the exhaustive
gate runs at `n = 2` and `n = 4`, and `n = 6` is available one row at a time.
That is a real limit on the gate's reach and it is stated rather than hidden.

INDEX LAYOUT.  The state has `4n` axes of size `q`:

    [0 .. n-1]      replica-1 row index, per site
    [n .. 2n-1]     replica-2 row index, per site
    [2n .. 3n-1]    replica-1 column index, per site
    [3n .. 4n-1]    replica-2 column index, per site

which is the `n`-site generalisation of the `(copy1row, copy2row, copy1col,
copy2col)` order `kernels.two_site_projector` produces, chosen so the gate
tensor can be applied without re-deriving its convention.  Site 0 is the MOST
significant bit of a label, matching `dense.py` and matching
`two_site_projector`'s reading of a 2-site label as `(b >> 1, b & 1)`.
"""

import numpy as np

from shared import kernels as K_

from .dense import _bits


def site_projector_tensor(q, sector, bit):
    """ One site's `Pi_bit` as a `(q,q,q,q)` tensor `(r1, r2, c1, c2)`. """
    return K_.site_projectors(q, sector)[bit].reshape(q, q, q, q)


def label_projector(n, q, sector, b):
    """ `Pi_b = (x)_i Pi_{b_i}` in the `4n`-axis layout above. """
    bits = _bits(b, n)
    T = np.array(1.0)
    for i in range(n):
        T = np.multiply.outer(T, site_projector_tensor(q, sector, bits[i]))
    # currently (r1_0,r2_0,c1_0,c2_0, r1_1,r2_1,c1_1,c2_1, ...)
    order = ([4*i for i in range(n)] + [4*i + 1 for i in range(n)]
             + [4*i + 2 for i in range(n)] + [4*i + 3 for i in range(n)])
    return np.transpose(T, order)


def gate_matrix(q, sector):
    """ The one-gate Haar-averaged channel as a `(q^8, q^8)` matrix.

    `sector_superoperator(q*q, sector)` has shape `(d,)*8` with `d = q^2` the
    TWO-SITE space of one replica, read as
    `Phi[I1, I2, K1, K2, J1, J2, L1, L2]` = (out r1, out r2, out c1, out c2,
    in r1, in r2, in c1, in c2).  Flattening the first four and the last four in
    C order gives exactly the axis order
    `(i_r1, j_r1, i_r2, j_r2, i_c1, j_c1, i_c2, j_c2)` used below, because each
    `d`-index is itself `site_i * q + site_j`.
    """
    d = q*q
    return np.asarray(K_.sector_superoperator(d, sector)).reshape(d**4, d**4)


def apply_gate(X, n, i, j, G):
    """ Apply the two-site Haar channel on sites `(i, j)` to the operator `X`.

    The whole channel, on the full operator space -- no label projection, no
    assumption that `X` stays inside the commutant span.  That is what makes
    this route able to falsify the label picture rather than presuppose it.
    """
    q = X.shape[0]
    src = [i, j, n + i, n + j, 2*n + i, 2*n + j, 3*n + i, 3*n + j]
    dst = list(range(8))
    Y = np.moveaxis(X, src, dst)
    shape = Y.shape
    Y = (G @ Y.reshape(q**8, -1)).reshape(shape)
    return np.moveaxis(Y, dst, src)


def apply_layer_channel(X, n, q, sector, gatesets, G=None):
    """ One layer: the uniform mixture over `gatesets`, each a simultaneous
    product of disjoint two-site channels. """
    if G is None:
        G = gate_matrix(q, sector)
    acc = np.zeros_like(X)
    for g in gatesets:
        Y = X
        for (i, j) in g:
            Y = apply_gate(Y, n, i, j, G)
        acc += Y
    return acc/len(gatesets)


def trace(X, n):
    """ `Tr X` over both replicas, in the `4n`-axis layout. """
    q = X.shape[0]
    D = q**n
    return float(np.trace(X.reshape(D*D, D*D)))


def trace_product(A, B, n):
    """ `Tr[A B]` for two operators in the `4n`-axis layout. """
    q = A.shape[0]
    D = q**n
    Am = A.reshape(D*D, D*D)
    Bm = B.reshape(D*D, D*D)
    return float(np.einsum('ij,ji->', Am, Bm))


#: Hold the `2^n` label projectors in memory only while they fit in this many
#: bytes.  Each is `q^{4n}` float64: 0.5 MB at `n=4, q=2` (8 MB for all 16), but
#: 134 MB at `n=6` (8.6 GB for all 64).  Above the budget they are rebuilt on
#: demand, which is slower and is the only way `n=6` runs at all.
PROJECTOR_CACHE_BYTES = 1 << 30


def kernel_rows(n, q, sector, gatesets, depths, rows=None):
    """ `{T: {b: K^T(b, .)}}` straight from the definition.

    For each starting label `b`: build `Pi_b`, push it through the layer channel
    `T` times on the full operator space, and read
    `K^T(b, a) = Tr[Pi_a Phi^T(Pi_b)] / Tr Pi_b` for every `a`.
    """
    depths = sorted(set(int(t) for t in depths))
    N = 1 << n
    rows = range(N) if rows is None else list(rows)
    G = gate_matrix(q, sector)

    if N*(q**(4*n))*8 <= PROJECTOR_CACHE_BYTES:
        held = [label_projector(n, q, sector, a) for a in range(N)]
        proj = held.__getitem__
    else:
        def proj(a):
            return label_projector(n, q, sector, a)

    out = {t: {} for t in depths}
    for b in rows:
        X = proj(b)
        trb = trace(X, n)
        if 0 in depths:
            out[0][b] = np.array([trace_product(proj(a), X, n)/trb
                                  for a in range(N)])
        for t in range(1, depths[-1] + 1):
            X = apply_layer_channel(X, n, q, sector, gatesets, G)
            if t in depths:
                out[t][b] = np.array([trace_product(proj(a), X, n)/trb
                                      for a in range(N)])
    return out


def kernel(n, q, sector, gatesets, depth):
    """ The full dense `K^depth`, from the definition. """
    N = 1 << n
    r = kernel_rows(n, q, sector, gatesets, [depth])[depth]
    return np.stack([r[b] for b in range(N)])
