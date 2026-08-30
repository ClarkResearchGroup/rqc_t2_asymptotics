#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` section A (G1, G3) for `graphs/complete`: the subdominant
eigenvalue **within each ergodic class**, and the number the rest of the
pipeline actually needs, `g_out(1) = 1 - lambda_2/lambda_1`.

THE WHOLE `2^n` SPECTRUM COMES OFF ONE `O(n^2)` MATRIX, and this is the
structural claim of the file.  `K` commutes with `S_n`, and the label space
`{0,1}^n` as an `S_n`-set is the disjoint union of the weight orbits, so as a
permutation module it is `(+)_h M^{(n-h,h)}` -- **only two-row irreps appear**.
`S^{(n-j,j)}` occurs in `M^{(n-h,h)}` exactly when `j <= min(h, n-h)`, and
`(S_n, S_h x S_{n-h})` is a Gelfand pair, so it occurs with multiplicity one
there.  Consequently:

  * the `Stab(b)`-invariant subspace `W_b` (`|b| = h`) is `K`-invariant, and
  * `spec(K|W_b) = union over j <= min(h,n-h) of spec(B_j)`, each eigenvalue of
    each block appearing exactly once.

So at `h = floor(n/2)` every distinct eigenvalue of the `2^n` kernel appears in
an orbit chain of `(h+1)(n-h+1) ~ n^2/4` states.  **Multiplicities are lost and
the distinct values are not**, which is the right trade here -- `PATTERN.md` 0.6
item 7 asks for `(value, multiplicity)` pairs, so the multiplicity is recovered
from the branching rule and reported rather than dropped silently.

`stage_gate` checks that claim against the dense `2^n` spectrum at `n = 6, 8`,
both sectors.  It is a claim about representation theory being right, not about
this file being right, so it gets a measurement.

A7 IS THE STEP, NOT A FOOTNOTE.  Both sectors have two closed classes and the
subdominant eigenvalue of the UNRESTRICTED kernel is `1` in both.  Here:
  * same-sign: the two parity blocks of `|a|`.  In orbit coordinates `|a| = k+l`
    and the chain moves it by 0 or +-2, so the restriction is a mask, asserted.
  * mixed: the absorbing all-ones label and its complement.  In orbit
    coordinates all-ones is the single orbit `(h, n-h)`; the restriction deletes
    that one row and column.  **There is no parity decomposition in this sector**
    and applying the same-sign recipe here silently returns `lambda_1 = 1`.

GAUGE.  The lumped chain is reversible (`gate.py` measures detailed balance at
`<= 1.7e-16`), so the symmetrised gauge is valid and `eigh` is faster and
better-conditioned than a general solve.  `S_ij = sqrt(W_ij W_ji)` is built
**from the kernel, never from `pi`** (`PATTERN.md` 2.5): the two agree in exact
arithmetic and not in floating point, and the literal `sqrt(pi_i/pi_j) W_ij`
form multiplies entries by ratios that are exponentially large in `n` while
leaving the matrix entirely plausible.  `stage_gauge` measures the `n` at which
the symmetrised and stochastic solves part company rather than remembering a
ceiling.
"""

import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sla

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import budget as cap                                   # noqa: E402
from families.graphs.complete import chains                        # noqa: E402
from families.graphs.complete import phase0                        # noqa: E402


def class_masks(n, h, sector):
    """ The ergodic-class restrictions, per sector, as boolean masks on the
    orbit grid.  Named for the decomposition each enforces (G1). """
    ks, ls = chains.orbit_states(n, h)
    w = ks + ls
    if sector == 'same':
        return {'parity_block_even': (w & 1) == 0,
                'parity_block_odd': (w & 1) == 1}
    if sector == 'mixed':
        return {'complement_of_absorbing_label': ~((ks == h) & (ls == n - h))}
    raise ValueError(sector)


def symmetrised(W):
    """ `S_ij = sqrt(W_ij W_ji)`, from the kernel and not from `pi`. """
    S = np.sqrt(np.maximum(W*W.T, 0.0))
    return np.where(W >= 0, S, -S)


def class_spectrum(n, h, q, sector, mask, symmetric=True, k=None):
    """ Eigenvalues of the lumped chain restricted to one ergodic class,
    sorted by decreasing modulus.  Index 0 is the Haar mode (`PATTERN.md` 0.6
    item 7: `1 = lambda_0 >= lambda_1 >= ...`), so `lambda_1` -- the
    deliverable -- is `out[1]`. """
    W = chains.orbit_transition(n, h, q, sector)
    M = W[np.ix_(mask, mask)]
    ev = (sla.eigh(symmetrised(M), eigvals_only=True) if symmetric
          else sla.eigvals(M).real)
    ev = np.sort(np.asarray(ev, dtype=float))[::-1]
    return ev if k is None else ev[:k]


def stage_gate(verbose=True):
    """ The representation-theory claim, measured: does the `h = floor(n/2)`
    orbit chain carry every distinct eigenvalue of the `2^n` kernel? """
    out = []
    for n in (6, 8):
        q = 2
        h = n//2
        for sector in ('same', 'mixed'):
            Kd = phase0.production_kernel(n, q, sector)
            dense = np.sort(np.unique(np.round(sla.eigvals(Kd).real, 10)))[::-1]
            W = chains.orbit_transition(n, h, q, sector)
            red = np.sort(np.unique(np.round(sla.eigvals(W).real, 10)))[::-1]
            miss = float(max(np.abs(dense[:, None] - red[None, :]).min(axis=1)))
            extra = float(max(np.abs(red[:, None] - dense[None, :]).min(axis=1)))
            rec = dict(n=n, q=q, sector=sector, h=h,
                       dense_distinct=int(dense.size),
                       reduced_distinct=int(red.size),
                       orbit_states=int((h + 1)*(n - h + 1)),
                       dense_size=1 << n,
                       max_dense_value_missing_from_reduced=miss,
                       max_reduced_value_absent_from_dense=extra)
            out.append(rec)
            if verbose:
                print(f'  n={n} {sector:>5}: dense 2^n={1 << n} has '
                      f'{dense.size} distinct eigenvalues; the h={h} orbit '
                      f'chain has {(h+1)*(n-h+1)} states and {red.size} '
                      f'distinct; worst mismatch {max(miss, extra):.1e}')
            assert max(miss, extra) < 1e-9, \
                'the orbit chain does not carry the whole distinct spectrum'
    return out


def stage_gauge(verbose=True):
    """ Measure the `n` at which the symmetrised solve parts company with the
    stochastic one, rather than remembering a ceiling (audit C1 Class 2). """
    out = []
    q = 2
    for n in (8, 16, 32, 64, 128, 256):
        h = n//2
        for sector in ('same', 'mixed'):
            for name, mask in class_masks(n, h, sector).items():
                a = class_spectrum(n, h, q, sector, mask, symmetric=True, k=4)
                b = class_spectrum(n, h, q, sector, mask, symmetric=False, k=4)
                d = float(np.abs(a - b).max())
                out.append(dict(n=n, q=q, sector=sector, restriction=name,
                                top4_symmetrised=[float(x) for x in a],
                                top4_stochastic=[float(x) for x in b],
                                d_top4=d))
                if verbose and name.endswith(('even', 'label')):
                    print(f'  n={n} {sector:>5} {name}: |sym - stoch| on the '
                          f'top 4 = {d:.1e}')
    return out


def stage_gaps(ns, verbose=True):
    """ G1 + G3: `lambda_1`, `lambda_2`, `g_out(1)`, per class, per sector. """
    out = []
    q = 2
    for n in ns:
        h = n//2
        for sector in ('same', 'mixed'):
            for name, mask in class_masks(n, h, sector).items():
                ev = class_spectrum(n, h, q, sector, mask, k=4)
                lam0, lam1, lam2 = ev[0], ev[1], ev[2]
                rec = dict(n=n, q=q, sector=sector, restriction=name,
                           lambda_0=float(lam0), lambda_1=float(lam1),
                           lambda_2=float(lam2),
                           gap=float(1 - lam1),
                           g_out_1=float(1 - lam2/lam1),
                           per_relaxation=float((lam1 - lam2)/(1 - lam1)),
                           states=int(mask.sum()))
                out.append(rec)
                assert abs(lam0 - 1.0) < 1e-10, \
                    (f'lambda_0 = {lam0}: the restriction did not isolate one '
                     f'closed class')
                assert lam1 < 1 - 1e-12, \
                    (f'lambda_1 = {lam1} ~ 1: a second unit eigenvalue survived '
                     f'-- the restriction is wrong for this sector (G1)')
                if verbose:
                    print(f'  n={n:>4} {sector:>5} {name:<32} '
                          f'lam_1 {lam1:.6f}  lam_2 {lam2:.6f}  '
                          f'g_out(1) {rec["g_out_1"]:.4f}  '
                          f'(lam1-lam2)/(1-lam1) {rec["per_relaxation"]:.3f}')
    return out


def main():
    t0 = time.time()
    ns = [int(x) for x in (sys.argv[1:] or
                           ['4', '6', '8', '10', '12', '16', '20', '24', '32',
                            '40', '48', '64'])]
    print('PREDICT: the orbit chain at h=n/2 has (n/2+1)^2 states; the '
          f'largest here is n={max(ns)} -> {(max(ns)//2+1)**2} states, one '
          'eigh per class per sector. Cubic in the state count, so '
          f'~{((max(ns)//2+1)**2/1000)**3*1.0:.2f} s for the largest solve.')
    with cap.capped():
        print('\nGATE: does the h=n/2 orbit chain carry the whole spectrum?')
        gate = stage_gate()
        print('\nGAUGE: symmetrised vs stochastic solve')
        gauge = stage_gauge()
        print('\nG1 + G3: gaps within each ergodic class')
        gaps = stage_gaps(ns)
    rec = dict(family='graphs/complete', q=2,
               generated_by='families/graphs/complete/spectral.py',
               cost_seconds=round(time.time() - t0, 2),
               spectrum_gate=gate, gauge=gauge, gaps=gaps)
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, 'reference'), exist_ok=True)
    path = os.path.join(here, 'reference', 'spectral.json')
    with open(path, 'w') as f:
        json.dump(rec, f, indent=1)
    print(f'\nwrote {path}  ({rec["cost_seconds"]} s)')


if __name__ == '__main__':
    main()
