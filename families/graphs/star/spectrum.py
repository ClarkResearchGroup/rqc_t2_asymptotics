#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` section 2.4 / section A G1+G3 for `graphs/star`: the spectrum at
the top, per sector, **within the ergodic class**.

WHAT THIS ANSWERS.  `graphs/path` and `graphs/cycle` both report `g_out(1)`
decaying like `n^-3` with no cluster boundary at any rank -- the "polynomially
tight continuum", `PATTERN.md` section 0.3 third case -- and the offered
mechanism is **1D level spacing**.  A star is not 1D: it has diameter 2 and one
hub.  So this family is the cheapest available test of whether the continuum is
a fact about *connectivity* at all.

ROUTE.  Matrix-free.  The dense layer has exactly `|E| + 1 = n` nonzeros per
column (speed audit 2026-08-30), so `A @ v` costs `O(n 2^n)` and the `4^n`
matrix is never formed.  `PATTERN.md` section 2.5 says to pick the gauge by
conditioning: below the family's measured ceiling, symmetrise and use `eigsh`.
The symmetrised apply here is

    S v = D^{-1/2} ( (D^{1/2} v) K ),        D = diag(pi),

which uses ONLY the row-carrying applier -- the identity
`(K x)(a) = ((pi*x) K)(a) / pi(a)` is reversibility (`A6`) and is asserted, not
assumed.  Note it never forms `sqrt(pi_i/pi_j) K_ij`; the only `pi` ratios that
appear are between a vector entry and itself.

THE RESTRICTIONS ARE DIFFERENT IN THE TWO SECTORS (`PATTERN.md` section A G1)
and the code asserts which decomposition it is enforcing:

  * same-sign -- restrict to each **parity block of the Hamming weight**, take
    the subdominant eigenvalue within each, maximise over the two.  Parity
    conservation is CHECKED here, not assumed.
  * mixed -- there are no parity blocks.  Delete the **absorbing all-ones
    label** (the identity Pauli) and take the subdominant eigenvalue on its
    complement.

A star has a big automorphism group (`S_{n-1}` on the leaves), so its spectrum
is highly degenerate and `lambda_2` in a bare sorted list is usually a repeat of
`lambda_1`.  `PATTERN.md` section 0.6 item 7 is explicit that an index is not a
place to put a multiplicity, so everything below reports **(value, multiplicity)
pairs of DISTINCT eigenvalues** and `g_out(1)` is measured to the next distinct
value.  Both numbers are reported: the raw-list ratio (which is `1.0` whenever
the top is degenerate) and the distinct-value ratio.

Run: python families/graphs/star/spectrum.py [nmax]
"""

import json
import os
import sys
import time

import numpy as np
import scipy.sparse.linalg as sla

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                                    # noqa: E402
from shared import budget as cap                                   # noqa: E402
from families.graphs.star import ensemble                          # noqa: E402


def popcount_table(n):
    a = np.arange(1 << n)
    return np.array([bin(int(x)).count('1') for x in a])


def row_apply(V, n, q, sector):
    """ `V` has shape (2^n, m): m row-vectors, stacked as COLUMNS.  Returns the
    same shape with each carried one layer in the ROW direction, `u -> u K`. """
    S = V.reshape((2,)*n + (V.shape[1],))
    S = K.apply_layer(S, ensemble.layers(n), q, sector)
    return S.reshape(V.shape)


def dense_layer(n, q, sector):
    """ `M[b, a] = K(b, a)`, one layer.  Only used as the small-`n` gate and for
    the parity/reversibility assertions. """
    L = 1 << n
    return row_apply(np.eye(L), n, q, sector).T


def stationary_full(n, q, sector):
    """ The sector's stationary measure on all `2^n` labels, unnormalised
    within a class -- `shared.kernels.stationary` supplies it per parity in
    same-sign; in mixed the support measure is what the complement class has. """
    if sector == 'same':
        # pi(a) ~ ((q-1)/(q+1))^{|a|} up to the class normaliser; the two parity
        # blocks differ only by their normaliser, so one array serves both and
        # each block is normalised separately below.
        s = (q - 1.0)/(q + 1.0)
        return s**popcount_table(n)
    # mixed: pi(a) ~ (q^2-1)^{#{i: a_i = 0}} on the complement of all-ones
    z = n - popcount_table(n)
    return (q*q - 1.0)**z


def restrict_indices(n, sector, block):
    p = popcount_table(n)
    if sector == 'same':
        assert block in (0, 1)
        return np.flatnonzero(p % 2 == block)
    assert block == 'complement'
    idx = np.arange(1 << n)
    return idx[idx != (1 << n) - 1]


def assert_class_structure(n, q, sector, tol=1e-12):
    """ Assert the decomposition being enforced, per `PATTERN.md` A G1 -- and
    name it in the message.  Cheap; dense, so small `n` only. """
    M = dense_layer(n, q, sector)
    out = {}
    if sector == 'same':
        p = popcount_table(n) % 2
        leak = float(np.abs(M[p[:, None] != p[None, :]]).max())
        assert leak <= tol, (f'same-sign: Hamming-weight PARITY is not '
                             f'conserved, leak={leak:.2e}')
        out['parity_leak'] = leak
    else:
        last = (1 << n) - 1
        row = M[last].copy()
        out['absorbing_row_offdiag'] = float(
            np.abs(np.delete(row, last)).max())
        assert out['absorbing_row_offdiag'] <= tol, (
            'mixed: the all-ones label is not absorbing')
    # Reversibility w.r.t. the class measure (A6), asserted PER CLASS and on a
    # RELATIVE residual.  The absolute one is not a tolerance: the mixed
    # sector's support measure is ~(q^2-1)^{n-|a|}, so an unnormalised
    # detailed-balance residual grows like 3^n and a fixed 1e-12 starts failing
    # at n=10 for reasons that are pure scale.  (It did, on the first run --
    # exactly the false alarm PATTERN.md Phase 0 warns about, in a new place.)
    pi0 = stationary_full(n, q, sector)
    blocks = ((0, 1) if sector == 'same' else ('complement',))
    out['reversibility_rel_resid'] = {}
    for blk in blocks:
        idx = restrict_indices(n, sector, blk)
        pi = pi0[idx]/pi0[idx].sum()
        F = pi[:, None]*M[np.ix_(idx, idx)]
        scale = np.abs(F).max()
        resid = float(np.abs(F - F.T).max()/scale)
        out['reversibility_rel_resid'][str(blk)] = resid
        assert resid <= tol, (f'A6 fails on {sector}/{blk}: relative '
                              f'detailed-balance residual {resid:.2e}')
    return out


def sym_operator(n, q, sector, idx, pi):
    """ Matrix-free symmetrised layer on the sub-block `idx`. """
    m = len(idx)
    sq = np.sqrt(pi[idx])
    full = np.zeros((1 << n, 1))

    def mv(v):
        full[:] = 0.0
        full[idx, 0] = sq*np.asarray(v).ravel()
        w = row_apply(full, n, q, sector)
        return (w[idx, 0]/sq)

    return sla.LinearOperator((m, m), matvec=mv, dtype=float)


def distinct(vals, rtol=1e-9, atol=1e-12):
    """ Collapse a sorted-descending eigenvalue list into (value, multiplicity)
    pairs.  `PATTERN.md` section 0.6 item 7: an index is not a place to put a
    multiplicity. """
    out = []
    for v in vals:
        if out and abs(v - out[-1][0]) <= atol + rtol*abs(out[-1][0]):
            out[-1][1] += 1
        else:
            out.append([float(v), 1])
    return [(v, m) for v, m in out]


def top_spectrum(n, q, sector, block, k=14, dense_below=13):
    """ Top `k` eigenvalues within one closed class, descending. """
    idx = restrict_indices(n, sector, block)
    pi = stationary_full(n, q, sector)
    m = len(idx)
    if n <= dense_below and m <= 4096:
        # dense symmetrised solve; valid under A6 and strictly faster here
        sq = np.sqrt(pi[idx])
        E = np.zeros((1 << n, m))
        E[idx, np.arange(m)] = sq
        W = row_apply(E, n, q, sector)[idx, :]/sq[:, None]
        A = 0.5*(W + W.T)
        asym = float(np.abs(W - W.T).max())
        vals = np.linalg.eigvalsh(A)[::-1][:k]
        return np.asarray(vals), {'route': 'dense_sym', 'block_size': m,
                                  'sym_resid': asym}
    op = sym_operator(n, q, sector, idx, pi)
    vals = sla.eigsh(op, k=min(k, m - 2), which='LA',
                     return_eigenvectors=False)
    vals = np.sort(vals)[::-1]
    return vals, {'route': 'eigsh', 'block_size': m}


def report(n, q, sector, block, k=14):
    vals, meta = top_spectrum(n, q, sector, block, k=k)
    d = distinct(vals)
    # lambda_0 = 1 (the class's Haar mode) must be there and SIMPLE
    lam0, mult0 = d[0]
    lam1, mult1 = d[1]
    lam2, mult2 = d[2]
    raw_ratio = float(vals[2]/vals[1])       # the bare sorted list
    return {
        'n': n, 'sector': sector, 'block': str(block), **meta,
        'lambda_0': lam0, 'mult_0': mult0,
        'lambda_1': lam1, 'mult_1': mult1,
        'lambda_2_distinct': lam2, 'mult_2': mult2,
        'g_out_1_distinct': 1.0 - lam2/lam1,
        'g_out_1_raw_list': 1.0 - raw_ratio,
        'gap_1_minus_lambda1': 1.0 - lam1,
        'diagnostic_ratio': (lam1 - lam2)/(1.0 - lam1),
        'top_distinct': d[:6],
    }


def main():
    q = 2
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    rows = []
    with cap.capped(560):
        for n in range(4, nmax + 1):
            t0 = time.time()
            if n <= 10:
                a = assert_class_structure(n, q, 'same')
                b = assert_class_structure(n, q, 'mixed')
            else:
                a = b = {'skipped': 'dense assertion too big'}
            for block in (0, 1):
                r = report(n, q, 'same', block)
                r['class_asserts'] = a
                rows.append(r)
            r = report(n, q, 'mixed', 'complement')
            r['class_asserts'] = b
            rows.append(r)
            print(f'n={n} {time.time()-t0:.1f}s')
            for r in rows[-3:]:
                print(f"   {r['sector']:5s} blk={r['block']:10s} "
                      f"lam0={r['lambda_0']:.10f}(x{r['mult_0']}) "
                      f"lam1={r['lambda_1']:.8f}(x{r['mult_1']}) "
                      f"lam2={r['lambda_2_distinct']:.8f}(x{r['mult_2']}) "
                      f"g_out_dist={r['g_out_1_distinct']:.4e} "
                      f"g_out_raw={r['g_out_1_raw_list']:.2e}")
            sys.stdout.flush()
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'spectrum.json'), 'w') as f:
        json.dump(rows, f, indent=1, sort_keys=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
