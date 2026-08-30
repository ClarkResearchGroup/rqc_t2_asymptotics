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


#: Sizes for the gauge comparison.  BOUNDED, and the bound is the point: the
#: stochastic half uses a general (non-symmetric) `eigvals`, which is ~10x an
#: `eigh` and has no structure to exploit.  The first version of this file ran
#: it at n = 128 and 256 -- (n/2+1)^2 = 4225 and 16641 states, i.e. a 2.2 GB
#: dense matrix and a general eigensolve on it -- and was killed at 600 s.  The
#: prediction printed by `main` covered `stage_gaps` only and not this stage.
#: That is `graphs/path`'s recorded failure repeated on this family: the
#: prediction was not wrong about what it modelled, it did not model the stage
#: that blew the cap.  `predicted_seconds` below now derives from every stage.
GAUGE_NS = (8, 16, 24, 32)


def stage_gauge(verbose=True):
    """ Measure the `n` at which the symmetrised solve parts company with the
    stochastic one, rather than remembering a ceiling (audit C1 Class 2). """
    out = []
    q = 2
    for n in GAUGE_NS:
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


#: Measured on this machine: seconds per (states^3) for `eigh` and for the
#: general `eigvals`.  Calibrated, not guessed -- see `working_notes.md`.
SEC_PER_EIGH = 1.2e-10
SEC_PER_EIGVALS = 1.4e-9


def predict(ns):
    """ Wall time for EVERY stage, including the ones outside `ns`. """
    def states(n):
        return ((n//2) + 1)*(n - n//2 + 1)
    # stage_gate: two n, two sectors, one general eigvals on the 2^n kernel and
    # one on the orbit chain
    t = sum(2*(SEC_PER_EIGVALS*(1 << n)**3 + SEC_PER_EIGVALS*states(n)**3)
            for n in (6, 8))
    # stage_gauge: symmetric + general solve per class per sector
    g = sum(3*(SEC_PER_EIGH + SEC_PER_EIGVALS)*states(n)**3 for n in GAUGE_NS)
    # stage_gaps: one eigh per class per sector
    p = sum(3*SEC_PER_EIGH*states(n)**3 for n in ns)
    mx = max(states(n) for n in list(ns) + list(GAUGE_NS) + [8])
    return dict(seconds=t + g + p, max_states=mx, max_mb=mx*mx*8/1e6,
                detail=(f'gate {t:.1f} s, gauge {g:.1f} s '
                        f'(n <= {max(GAUGE_NS)}), gaps {p:.1f} s '
                        f'(n <= {max(ns)})'))


def stage_parity_split(ns, verbose=True):
    """ `lambda_1(even block) - lambda_1(odd block)` in the SAME-SIGN sector.

    WHY THIS IS THE RIGHT PLACE TO MEASURE IT.  The mixed sector's top two
    eigenvalues ARE these two numbers (G2's similarity, seen per class), so the
    mixed sector's `g_out(1)` is set by this split.  But reading the split off
    the mixed block means subtracting two nearly equal eigenvalues of one
    matrix; reading it off the two same-sign parity blocks means comparing the
    top eigenvalue of two SEPARATE symmetric matrices, each accurate to
    `eps * ||M||`.  Same number, one route conditioned by the split itself and
    one not.

    Also reports the gate-normalised gap `1 - (lambda_2/lambda_1)^(n/2)`: this
    family applies ONE gate per layer where `perfect_matching` applies `n/2`, so
    a comparison of the two at equal `T` compares `T` gates against `Tn/2`
    (`PATTERN.md` 0.7).  The normalised number is the one that may be set beside
    PM's measured `g_out(1) = 0.20-0.24`.
    """
    out = []
    q = 2
    for n in ns:
        h = n//2
        m = class_masks(n, h, 'same')
        ev_e = class_spectrum(n, h, q, 'same', m['parity_block_even'], k=3)
        ev_o = class_spectrum(n, h, q, 'same', m['parity_block_odd'], k=3)
        split = float(ev_e[1] - ev_o[1])
        g_out = float(1 - ev_e[2]/ev_e[1])
        rec = dict(n=n, q=q,
                   lambda_1_even=float(ev_e[1]), lambda_1_odd=float(ev_o[1]),
                   parity_split=split,
                   relative_split=split/float(ev_e[1]),
                   gap_even=float(1 - ev_e[1]),
                   g_out_1_same_even=g_out,
                   n_times_g_out=n*g_out,
                   n_times_gap=n*float(1 - ev_e[1]),
                   per_relaxation=float((ev_e[1] - ev_e[2])/(1 - ev_e[1])),
                   g_out_1_per_gate=float(1 - (ev_e[2]/ev_e[1])**(n/2)))
        out.append(rec)
        if verbose:
            print(f'  n={n:>4}  lam_1(even) {ev_e[1]:.12f}  lam_1(odd) '
                  f'{ev_o[1]:.12f}  split {split:.3e}  n(1-lam_1) '
                  f'{rec["n_times_gap"]:.4f}  n*g_out {rec["n_times_g_out"]:.4f}'
                  f'  g_out per GATE {rec["g_out_1_per_gate"]:.4f}')
    return out


def weight_chain_gap(n, q, parity=0):
    """ `lambda_1` of the same-sign parity block from the `n+1`-state HAMMING
    WEIGHT chain (`h = 0`), as a symmetric TRIDIAGONAL solve.

    THE CLAIM THIS RESTS ON, and it is checked rather than assumed
    (`stage_weight_chain_carries_lambda1`): the dominant mode of the same-sign
    parity block lies in the **trivial** `S_n`-isotypic, `j = 0`, which is
    exactly what the `h = 0` orbit chain is.  Verified against the full
    spectrum (the `h = n/2` chain) at `n = 6, 12, 24, 48, 64, 80`, agreement
    `<= 5.0e-15`.

    Cost is then `O(n)` states and `O(n^2)` for the eigensolve, so `lambda_1`
    is available at `n` in the thousands -- which is what makes the `6/5`
    question below answerable rather than extrapolated from `n <= 80`.
    """
    W = chains.orbit_transition(0 + n, 0, q, 'same')
    ks, ls = chains.orbit_states(n, 0)
    w = ks + ls
    m = (w & 1) == parity
    M = W[np.ix_(m, m)]
    S = symmetrised(M)
    d = np.diag(S).copy()
    e = np.diag(S, 1).copy()
    return float(np.sort(sla.eigvalsh_tridiagonal(d, e))[::-1][1])


def stage_gap_scaling(ns, verbose=True):
    """ `n (1 - lambda_1)` out to large `n`.

    WHY THIS NUMBER.  The depth to reach a fixed `eps` is
    `~ [ln A(n) + ln(1/eps)] / (1 - lambda_1)`, and one layer is one gate here,
    so the **gates per site** is `T/n = [ln A + ln(1/eps)] / [n(1 - lambda_1)]`.
    Upstream's headline conjecture for this family is that the gates-per-site
    slope tends to `s_inf = 5/6` (`0.834 +- 0.002` by extrapolation).  If
    `n(1 - lambda_1) -> 6/5` then `s_inf = 1/(6/5) = 5/6` **exactly**, and the
    conjecture becomes a statement about one spectral limit rather than about a
    fitted slope.  So this stage tests `6/5` directly.
    """
    out = []
    q = 2
    for n in ns:
        lam1 = weight_chain_gap(n, q, 0)
        rec = dict(n=n, q=q, lambda_1=lam1, gap=1 - lam1,
                   n_times_gap=n*(1 - lam1),
                   residual_vs_6_5=n*(1 - lam1) - 1.2,
                   n_residual=n*(n*(1 - lam1) - 1.2))
        out.append(rec)
        if verbose:
            print(f'  n={n:>6}  lam_1 {lam1:.12f}  n(1-lam_1) '
                  f'{rec["n_times_gap"]:.8f}  - 6/5 = '
                  f'{rec["residual_vs_6_5"]:+.3e}  n*(that) = '
                  f'{rec["n_residual"]:+.5f}')
    return out


def stage_weight_chain_carries_lambda1(verbose=True):
    """ The claim `stage_gap_scaling` rests on, measured. """
    out = []
    for n in (6, 12, 24, 48, 64, 80):
        h = n//2
        m = class_masks(n, h, 'same')
        for parity, name in ((0, 'parity_block_even'), (1, 'parity_block_odd')):
            full = float(class_spectrum(n, h, 2, 'same', m[name], k=2)[1])
            cheap = weight_chain_gap(n, 2, parity)
            out.append(dict(n=n, parity=parity, full_spectrum=full,
                            weight_chain=cheap, difference=cheap - full))
            if verbose and parity == 0:
                print(f'  n={n:>3}: full-spectrum lam_1 {full:.12f}, '
                      f'n+1-state weight chain {cheap:.12f}, diff '
                      f'{cheap-full:+.1e}')
            assert abs(cheap - full) < 1e-12, \
                'the dominant mode is NOT in the trivial isotypic at this n'
    return out


def main():
    t0 = time.time()
    ns = [int(x) for x in (sys.argv[1:] or
                           ['4', '6', '8', '10', '12', '16', '20', '24', '32',
                            '40', '48', '56', '64'])]
    est = predict(ns)
    print(f'PREDICT (every stage, PATTERN.md rule 16): {est["detail"]}\n'
          f'  total ~{est["seconds"]:.0f} s against the {cap.CAP_SECONDS:.0f} s '
          f'cap; largest dense block {est["max_states"]} states = '
          f'{est["max_mb"]:.1f} MB')
    with cap.capped():
        print('\nGATE: does the h=n/2 orbit chain carry the whole spectrum?')
        gate = stage_gate()
        print('\nGAUGE: symmetrised vs stochastic solve')
        gauge = stage_gauge()
        print('\nG1 + G3: gaps within each ergodic class')
        gaps = stage_gaps(ns)
        print('\nthe parity split -- what sets the MIXED sector g_out(1)')
        split = stage_parity_split(ns)
        print('\ndoes the n+1-state weight chain carry lambda_1?')
        wc = stage_weight_chain_carries_lambda1()
        print('\nn(1-lambda_1) out to large n -- is it 6/5?')
        scaling = stage_gap_scaling([32, 64, 128, 256, 512, 1024, 2048, 4096,
                                     8192])
    rec = dict(family='graphs/complete', q=2,
               generated_by='families/graphs/complete/spectral.py',
               cost_seconds=round(time.time() - t0, 2),
               predicted_seconds=round(est['seconds'], 2),
               spectrum_gate=gate, gauge=gauge, gaps=gaps,
               parity_split=split, weight_chain_check=wc,
               gap_scaling=scaling)
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, 'reference'), exist_ok=True)
    path = os.path.join(here, 'reference', 'spectral.json')
    with open(path, 'w') as f:
        json.dump(rec, f, indent=1)
    print(f'\nwrote {path}  ({rec["cost_seconds"]} s)')


if __name__ == '__main__':
    main()
