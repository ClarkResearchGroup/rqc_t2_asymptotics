#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The star's symmetry reduction (`PATTERN.md` section 1.3), and the one structural
fact that makes this family different from every other cell of the grid.

THE SYMMETRY IS `S_1 x S_{n-1}`, NOT `S_n` AND NOT TRIVIAL.  The hub is fixed;
the `n-1` leaves are freely interchangeable.  `PATTERN.md` section 1.3 offers
three reductions -- exchangeability (`S_n`), lumpability, and a conserved
statistic of a transformed coordinate -- and this family lands on the second in
a form the first does not cover: the chain is **strongly lumpable to
`(hub bit, leaf weight)`**, a `2n`-state chain, and that chain is exactly the
**trivial `S_{n-1}` isotypic block** of the `2^n` kernel.

WHY THAT IS NOT A DETAIL.  Under `S_n` exchangeability (the calibration family)
the lumped chain carries the whole spectrum that any label can see, because
every label's stabiliser orbit structure is the same.  Here it does not.
Measured, same-sign, even-parity block, `q=2`:

    n=12:  full block   lambda_1 = 0.93613400  lambda_2 = 0.92881032 (x10)
           lumped 2n    lambda_1 = 0.93613400  lambda_2 = 0.89065723 (x1)

`lambda_1` is the same number -- it lies in the trivial isotypic -- but
`lambda_2` is **not the same eigenvalue**: the full block's second level is an
`(n-2)`-fold multiplet living in the STANDARD representation of `S_{n-1}`, and a
leaf-symmetric label has exactly zero amplitude on it.  So

> **on this family the truncation rank is a property of the LABEL's stabiliser,
> not only of the sector.**

`PATTERN.md` section 2.4 asks for `r` "per family and per sector" and has no
slot for that.  Recorded as a playbook defect in `working_notes.md`.

LUMPABILITY IS NOT SUFFICIENT FOR A RELATIVE READOUT (section 1.3): it also
needs `pi` constant on classes.  It is here -- `pi(a) ~ s^{|a|}` in same-sign
depends on the label only through `|a| = c + w`, which the class determines --
so the relative notions survive the lumping for leaf-symmetric rows.  Asserted
in `assert_lumped`, not remembered.

CLASS MASSES, NOT PER-STATE PROBABILITIES.  The lumped state carries the mass
`P[C] = sum_{a in C} R_b(a)`, which is what `Q` propagates by construction.
Multiplying a per-state probability by a multiplicity is the failure mode of
`PATTERN.md` section 0.6 item 3 and it passes every upper-bound assertion; the
guard that catches it is detailed balance, which `assert_lumped` runs.
"""

import os
import sys

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                                    # noqa: E402


def edge_transition(q, sector):
    """ `T[src, dst]` for one two-site gate: the probability of the destination
    two-bit label given the source one, in the ROW direction.

    `shared.kernels.edge_transfer` is indexed `[dst, src]` because `_spread`
    accumulates into the destination; the transpose here is the *only* place
    that convention is reinterpreted, and it is reinterpreted once.  A
    transposed applier is invisible on a diagonal readout (`phase0.py` measures
    `0.0` for this family), so this line is gated by `assert_lumped` against the
    dense route rather than by inspection.
    """
    return np.asarray(K.edge_transfer(q, sector)).T


def state_index(n):
    """ `(c, w) -> c*n + w`, `c` the hub bit, `w` in `0..n-1` the leaf weight.
    `2n` states. """
    return lambda c, w: c*n + w


def lumped_chain(n, q, sector):
    """ The `2n x 2n` lumped layer, row direction: `Q[C, C']`.

    One layer picks a leaf uniformly from `n-1`.  Conditioned on the current
    leaf weight `w`, the picked leaf carries a `1` with probability `w/(n-1)`
    and a `0` otherwise; the gate then acts on `(hub bit, leaf bit)` and the new
    leaf weight is `w - leafbit + leafbit'`.  Nothing else about the
    configuration enters, which IS the lumpability.
    """
    if n < 2:
        raise ValueError('n >= 2')
    T = edge_transition(q, sector)          # T[src, dst], src = 2*hub + leaf
    m = n - 1
    Q = np.zeros((2*n, 2*n))
    for c in (0, 1):
        for w in range(n):
            if w > m:
                continue
            row = c*n + w
            for lb, p in ((1, w/m), (0, (m - w)/m)):
                if p == 0.0:
                    continue
                src = 2*c + lb
                for c2 in (0, 1):
                    for lb2 in (0, 1):
                        w2 = w - lb + lb2
                        if not 0 <= w2 <= m:
                            continue
                        Q[row, c2*n + w2] += p*T[src, 2*c2 + lb2]
    return Q


def lumped_stationary(n, q, sector):
    """ The class masses of the sector's stationary measure.

    same-sign: `pi(a) ~ s^{|a|}`, `s = (q-1)/(q+1)`, `|a| = c + w`, and the
    class `(c, w)` has `C(n-1, w)` members -- so the class MASS carries the
    binomial and the per-state probability does not.  That binomial is exactly
    the multiplicity `PATTERN.md` section 0.6 item 3 is about.
    """
    from math import comb
    m = n - 1
    if sector == 'same':
        s = (q - 1.0)/(q + 1.0)
        f = lambda c, w: comb(m, w)*s**(c + w)
    else:
        # mixed support measure: pi(a) ~ (q^2-1)^{#zeros} = (q^2-1)^{n-(c+w)}
        f = lambda c, w: comb(m, w)*(q*q - 1.0)**(n - c - w)
    v = np.array([f(c, w) for c in (0, 1) for w in range(n)], float)
    return v/v.sum()


def parity_mask(n):
    """ Hamming-weight parity `(c + w) % 2` of each lumped class.  Same-sign
    only: the mixed sector conserves no parity (`PATTERN.md` A G1). """
    return np.array([(c + w) % 2 for c in (0, 1) for w in range(n)])


def assert_lumped(n, q, sector, tol=1e-12):
    """ The reduction's own standing guards, run against the dense `2^n` route.

    Three, and they check different things:
      1. row-stochasticity of `Q` (cheap, catches an index slip);
      2. **detailed balance** of `Q` against the class masses -- the guard that
         catches a dropped multiplicity, per the speed audit.  A normalisation
         check does NOT catch it;
      3. strong lumpability of the dense kernel itself, i.e. that
         `sum_{a in C'} K(b, a)` does not depend on which `b in C` -- the
         hypothesis the whole reduction rests on.
    """
    Q = lumped_chain(n, q, sector)
    out = {'row_stochastic': float(np.abs(Q.sum(axis=1) - 1.0).max())}
    assert out['row_stochastic'] <= tol, out

    pi = lumped_stationary(n, q, sector)
    F = pi[:, None]*Q
    out['detailed_balance_rel'] = float(np.abs(F - F.T).max()/np.abs(F).max())
    assert out['detailed_balance_rel'] <= tol, out

    # 3: against the dense route.  Small n only -- this is the gate, not the
    # production path.
    L = 1 << n
    S = np.eye(L).reshape((2,)*n + (L,))
    from families.graphs.star import ensemble
    S = K.apply_layer(S, ensemble.layers(n), q, sector)
    M = S.reshape(L, L).T                       # M[b, a]
    hub = (np.arange(L) >> (n - 1)) & 1
    leaf = np.array([bin(int(x) & ((1 << (n - 1)) - 1)).count('1')
                     for x in range(L)])
    cls = hub*n + leaf
    A = np.stack([M[:, cls == c].sum(axis=1) for c in range(2*n)], axis=1)
    lump = 0.0
    Qd = np.zeros((2*n, 2*n))
    for c in range(2*n):
        rows = np.flatnonzero(cls == c)
        if rows.size == 0:
            continue
        lump = max(lump, float(np.abs(A[rows, :] - A[rows[0], :]).max()))
        Qd[c, :] = A[rows[0], :]
    out['strong_lumpability'] = lump
    out['vs_dense'] = float(np.abs(Q - Qd).max())
    assert lump <= tol and out['vs_dense'] <= tol, out
    return out
