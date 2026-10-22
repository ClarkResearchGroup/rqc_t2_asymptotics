#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Spectral input for graphs/hypercube (Q_m, n = 2^m qubits, edge_averaged layer,
q = 2): the per-sector, per-parity spectrum of the ONE-LAYER label kernel K and
the spectral weight of each eigenspace at the argmax labels, for PATTERN 5-7 and
13-18.

CONVENTIONS (PATTERN 5).  K[b, a] = Prob(label b -> label a) after ONE layer
(= one uniformly random edge = one gate).  ROWS carry probability.  The
deviation row after T layers is  w_T = e_b K^T - pi_b  (a row vector times a
matrix power), and  L1(T) = sum_a |w_T(a)| = 2 TVD.  Label integer a: site i is
bit n-1-i (F117), matching shared.kernels.apply_layer.  The hypercube's qubits
ARE its vertices, so label bit n-1-v belongs to vertex v.

BLOCKS (PATTERN 6-7).  same-sign (2,0): two parity blocks (|a| even / odd),
each its own ergodic class with its own pi (unit eigenvalue once per block).
mixed (1,1): ONE block = every label except the absorbing all-ones label
(identity Pauli); unit eigenvalue once in the block, and once more from the
absorbing label itself, so exactly 2 in the whole sector.  By prop:mixedparity
the mixed block's spectrum is the two same-sign blocks stacked; that is CHECKED
here (stage small), not assumed.

SPECTRAL WEIGHTS.  K is reversible w.r.t. pi inside each block (CHECKED), so
S = D^{1/2} K D^{-1/2} (D = diag pi) is symmetric with orthonormal eigenvectors
v_i and real spectrum.  For eigenspace E (a cluster of equal eigenvalues) with
orthogonal projector P_E = sum_{i in E} v_i v_i^T, label b:

    c_E(b)   = (P_E)_{bb}                    sum_E c_E(b) = 1 (unit mode: pi(b))
    w_E(a)   = sqrt(pi(a)/pi(b)) (P_E)_{ab}  the E-part of the row,
                                             w_T = sum_{E non-unit} lam_E^T w_E
    A_diag   = c_E / pi(b)       coefficient of lam_E^T in diag(T) = |w_T(b)|/pi(b)
    A_L1     = sum_a |w_E(a)|    L1 norm of the E-part: the coefficient of
                                 lam_E^T in L1(T) when E is the only mode left
    A_rel    = max_a |w_E(a)|/pi(a)    same for rel(T) = max_a |w_T|/pi
All are basis-free (functions of P_E only), so safe inside a multiplet
(PATTERN 16).  An eigenspace with c_E ~ 1e-30 is NOT visible at b (not fixed by
Stab(b)); the visible/invisible split is reported with the gap between them.

ROUTES (every number carries one).
  'dense'    exact dense 2^n eigh of the pi-symmetrised block, n = 4, 8.
  'lumped'   exact dense eigh of the orbit chain under Stab_Aut(b) or Aut
             (lem:equivariance): exactly the modes visible at that label.
  'fourier'  exact: the Z_2^m translation group is abelian and commutes with K,
             so the 2^n parity block splits into 2^m momentum blocks (5 classes
             by |t| up to S_m); dense eigh of each, multiplicity C(m,|t|) x
             in-block multiplicity.  No truncation.  Gated against 'dense'.
  'arpack'   APPROXIMATE (Lanczos, residual reported): top eigenvalues of the
             full 2^16 block via shared.solvers.eigenpairs.

Stages (each writes/merges its key into results/spectrum.json; run separately
as  `python spectrum.py <stage> [--ns ...] [--k K]`, order: small, lumped,
fourier, arpack, summary).  Measured wall (4 threads, this laptop):
  small    0.4 s   n=4,8 dense blocks, labels, route overlap, similarity check,
                   n=4 cross-check against graphs/cycle's closed form, n=8
                   free-fermion-ansatz test
  lumped   0.4 s (n=4,8) / ~45 s (n=16): Aut(Q_m) at b=0, Stab(single-zero) at
                   the single-zero label, both sectors, 50-layer route-overlap
                   gate against dense propagation, spectral reconstruction gate
  fourier  ~16 s   exact global spectrum with multiplicity, n=4,8,16, same-sign
  arpack   ~12 s   top 40 of each 2^16 block, gated against fourier
  summary  0 s     compact tables from the other keys

NOT a PATTERN-derived number: AMP_REL_FLOOR (1e-6, taken from the tree family's
pattern_run.py), DEGEN_TOL (1e-9, sized by the spreads/gaps printed in the JSON),
VISIBLE_C (1e-20; at n=16 mixed single-zero the noise floor of c_E is ~1e-20 so
the visible/invisible split there is NOT clean -- D, kappa_C, lambda_next use
the amplitude floor instead).
"""

import argparse
import json
import os
import sys
import time

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS',
           'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS', 'RQC_NUMBA_THREADS'):
    os.environ.setdefault(_v, '4')

import numpy as np                                                  # noqa: E402
import scipy.sparse as sp                                           # noqa: E402

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                                     # noqa: E402
from shared import solvers as SV                                    # noqa: E402
from shared import orbits as OB                                     # noqa: E402
from families.graphs.hypercube import ensemble as E                 # noqa: E402

Q = 2
OUT = os.path.join(_HERE, 'results', 'spectrum.json')

#: Two levels closer than this are ONE eigenspace.  Measured, not assumed:
#: every stage records (max intra-cluster spread, min inter-cluster gap) over
#: the clusters it reports so the two sides can be read off the JSON.
DEGEN_TOL = 1e-9
UNIT_TOL = 1e-9
#: a cluster with c_E below this is not visible at the label (structural zero;
#: numerically ~1e-30).  The largest invisible and smallest visible c_E are
#: recorded next to each label.
VISIBLE_C = 1e-20


def single_zero(n):
    return (1 << n) - 2


def parity_of(labels):
    return (np.bitwise_count(np.asarray(labels, dtype=np.int64)) & 1).astype(int)


# --------------------------------------------------------------- the kernel
def dense_kernel(n, sector):
    """ K[b, a] via shared.kernels.apply_layer on the identity (ROW convention). """
    gs = E.layers(n)
    N = 1 << n
    S = np.zeros((2,) * n + (N,))
    for b in range(N):
        S[tuple((b >> (n - 1 - s)) & 1 for s in range(n)) + (b,)] = 1.0
    S = K.apply_layer(S, gs, Q, sector)
    out = np.zeros((N, N))
    for a in range(N):
        out[:, a] = S[tuple((a >> (n - 1 - s)) & 1 for s in range(n))]
    return out


def kernel_from_edge_table(n, sector):
    """ Independent construction of K from the 4x4 edge kernel (no apply_layer,
    no orbits): the route-overlap partner of `dense_kernel`. """
    N = 1 << n
    es = E.edges(n)
    ek = K.edge_kernel(Q, sector)
    out = np.zeros((N, N))
    for b in range(N):
        for (i, j) in es:
            pi_, pj = n - 1 - i, n - 1 - j
            row = (((b >> pi_) & 1) << 1) | ((b >> pj) & 1)
            base = b & ~((1 << pi_) | (1 << pj))
            for col in range(4):
                w = ek[row, col]
                if w != 0.0:
                    a = base | ((col >> 1) << pi_) | ((col & 1) << pj)
                    out[b, a] += w / len(es)
    return out


def block_defs(n, sector):
    """ [(name, label-index array, pi on the block)] """
    N = 1 << n
    if sector == 'same':
        par = parity_of(np.arange(N))
        return [(f'same_parity{p}', np.flatnonzero(par == p),
                 K.stationary(n, Q, 'same', p)[par == p]) for p in (0, 1)]
    if sector == 'mixed':
        return [('mixed', np.arange(N - 1), K.stationary(n, Q, 'mixed')[:N - 1])]
    raise ValueError(sector)


# --------------------------------------------------------- eigen-decomposition
def eigh_block(B, pi):
    """ Symmetrise a reversible row-stochastic block and diagonalise.

    S is built from the KERNEL (geometric mean sqrt(B_ij B_ji), PATTERN 2.5:
    no pi ratios) and cross-checked against D^{1/2} B D^{-1/2}.  Returns
    lam (descending), V (columns orthonormal, symmetrised gauge), diagnostics.
    """
    rowerr = float(np.abs(B.sum(1) - 1.0).max())
    F = pi[:, None] * B
    rev = float(np.abs(F - F.T).max())
    G = np.sqrt(np.maximum(B * B.T, 0.0))
    d = np.sqrt(pi)
    Spi = d[:, None] * B / d[None, :]
    geo_vs_pi = float(np.abs(G - Spi).max())
    lam, V = np.linalg.eigh(G)
    order = np.argsort(lam)[::-1]
    lam, V = lam[order], V[:, order]
    resid = float(np.abs(G @ V - V * lam).max())
    diag = dict(dim=int(B.shape[0]), row_sum_err=rowerr,
                detailed_balance_err=rev, geo_vs_pi_sym_err=geo_vs_pi,
                eigh_residual=resid,
                n_unit=int((lam > 1 - UNIT_TOL).sum()),
                max_eig_above_1=float(lam[0] - 1.0),
                min_eig=float(lam[-1]))
    return lam, V, diag


def clusters_of(lam, tol=DEGEN_TOL):
    """ Consecutive-gap clustering of a DESCENDING spectrum. """
    out = []
    s = 0
    for i in range(1, len(lam) + 1):
        if i == len(lam) or lam[i - 1] - lam[i] > tol:
            out.append(dict(lo=s, hi=i, mult=i - s, value=float(lam[s:i].mean()),
                            spread=float(lam[s] - lam[i - 1])))
            s = i
    for k, c in enumerate(out):
        c['gap_below'] = (float(lam[c['hi'] - 1] - lam[c['hi']])
                          if c['hi'] < len(lam) else None)
    return out


def cluster_table(lam, ntop=12, tol=DEGEN_TOL):
    """ Unit mode(s) + the top `ntop` distinct non-unit levels with multiplicity,
    and the separation record (max spread inside, min gap between). """
    cl = clusters_of(lam, tol)
    unit = [c for c in cl if c['value'] > 1 - UNIT_TOL]
    nonunit = [c for c in cl if c['value'] <= 1 - UNIT_TOL]
    top = nonunit[:ntop]
    gaps = [c['gap_below'] for c in top if c['gap_below'] is not None]
    return dict(n_unit=int(sum(c['mult'] for c in unit)),
                top=[dict(value=c['value'], mult=c['mult'], spread=c['spread'])
                     for c in top],
                max_spread_in_top=float(max([c['spread'] for c in top] + [0.0])),
                min_gap_between_top=float(min(gaps)) if gaps else None,
                n_distinct_nonunit=len(nonunit))


# ------------------------------------------------------- label amplitudes
def propagate_deviation(B, pi, bi, Tmax, normalise=False):
    """ w_0 = e_bi - pi ; w_{t+1} = w_t B ; reproject w -= sum(w) pi.
    Returns per-depth arrays L1, rel, diag (t = 1..Tmax) and the last w.
    With normalise=True the vector is rescaled to L1 = 1 every step so the
    curve can be followed past the float underflow; then `L1` holds the local
    ratio L1(t)/L1(t-1) (= the one-step decay factor) instead. """
    live = pi > 0
    w = -pi.copy()
    w[bi] += 1.0
    L1 = np.zeros(Tmax)
    rel = np.zeros(Tmax)
    dg = np.zeros(Tmax)
    for t in range(Tmax):
        w = w @ B
        w -= w.sum() * pi
        s = float(np.abs(w[live]).sum())
        if normalise:
            L1[t] = s
            w = w / s
            rel[t] = float(np.max(np.abs(w[live]) / pi[live]))
            dg[t] = abs(w[bi]) / pi[bi]
        else:
            L1[t] = s
            rel[t] = float(np.max(np.abs(w[live]) / pi[live]))
            dg[t] = abs(w[bi]) / pi[bi]
    return L1, rel, dg, w


def spectral_row(lam, V, pi, bi, T, modes=None):
    """ w_T = sqrt(pi/pi_b) * sum_{non-unit i} lam_i^T v_i(b) v_i . """
    nz = np.flatnonzero(lam <= 1 - UNIT_TOL) if modes is None else modes
    c = np.maximum(lam[nz], 0.0) ** T * V[bi, nz]
    return np.sqrt(pi / pi[bi]) * (V[:, nz] @ c)


#: PATTERN 15's amplitude floor, same value and meaning as
#: families/graphs/tree/pattern_run.AMP_REL_FLOOR: a mode "has amplitude at the
#: label" iff its L1 contribution at T=0 exceeds this fraction of L1(0).
AMP_REL_FLOOR = 1e-6


def analyze_label(lam, V, pi, bi, ntop=30, tol=DEGEN_TOL, Tref=None, Tref_rel=None):
    """ Per-eigenspace weights at the label with block index `bi`.

    Two notions of "has weight at the label", both reported:
      visible      c_E > VISIBLE_C  (structural: E meets the Stab(b)-fixed
                   subspace; invisible ones sit at ~1e-27..1e-32 numerically)
      significant  A_L1(E) > AMP_REL_FLOOR * L1(0)   (PATTERN 15's floor)
    lambda_1 is the top VISIBLE level; D(r) and lambda_next use the
    SIGNIFICANT ones, cut at cluster boundaries (PATTERN 16).
    """
    cl = clusters_of(lam, tol)
    sqp = np.sqrt(pi / pi[bi])
    L1_0 = 2.0 * (1.0 - pi[bi])
    rows = []
    for c in cl:
        if c['value'] > 1 - UNIT_TOL:
            continue
        Vc = V[:, c['lo']:c['hi']]
        p = Vc @ Vc[bi, :]
        cE = float(p[bi])
        wE = sqp * p
        rows.append(dict(value=c['value'], mult=c['mult'], c=cE, p=p,
                         A_L1=float(np.abs(wE).sum()),
                         A_rel=float(np.max(np.abs(wE) / np.where(pi > 0, pi, np.inf)))))
    vis = [r for r in rows if r['c'] > VISIBLE_C]
    inv = [r for r in rows if r['c'] <= VISIBLE_C]
    sig = [r for r in vis if r['A_L1'] > AMP_REL_FLOOR * L1_0]
    c_inv_max = max([abs(r['c']) for r in inv] + [0.0])
    c_vis_min = min([r['c'] for r in vis]) if vis else None

    def row_out(r):
        return dict(value=r['value'], mult_in_space=r['mult'], c=r['c'],
                    A_diag=r['c'] / pi[bi], A_L1=r['A_L1'], A_rel=r['A_rel'],
                    significant=bool(r['A_L1'] > AMP_REL_FLOOR * L1_0))

    top_global = [c for c in cl if c['value'] <= 1 - UNIT_TOL][:ntop]
    inv_above = [r['value'] for r in inv if vis and r['value'] > vis[0]['value'] + 1e-12]
    rec = dict(
        pi_b=float(pi[bi]), L1_at_0=L1_0,
        n_visible_clusters=len(vis), n_invisible_clusters=len(inv),
        n_significant_clusters=len(sig),
        c_invisible_max=c_inv_max, c_visible_min=c_vis_min,
        global_top=[dict(value=c['value'], mult=c['mult']) for c in top_global[:5]],
        invisible_above_top_visible=[float(v) for v in inv_above][:6],
        n_invisible_above_top_visible=len(inv_above),
        visible_top=[row_out(r) for r in vis[:ntop]],
    )
    if vis:
        l1v = vis[0]['value']
        rec['lambda1_visible'] = l1v
        rec['lambda1_visible_mult_in_space'] = vis[0]['mult']
        rec['lambda1_significant'] = sig[0]['value'] if sig else None
        Ds = {}
        for r_c in (1, 2, 3):
            if len(sig) > r_c and sig[r_c]['value'] > 1e-12:
                ln_ = sig[r_c]['value']
                Ds[str(r_c)] = dict(
                    lambda_next=ln_, mult_next_in_space=sig[r_c]['mult'],
                    D=float(np.log(sig[0]['value'] / ln_) / np.log(1.0 / sig[0]['value'])),
                    g_out=float(1 - ln_ / sig[0]['value']),
                    A_L1_next_over_top=float(sig[r_c]['A_L1'] / sig[0]['A_L1']))
        rec['D_by_cluster_cut'] = Ds
        # PATTERN 24 handover depth, as families/graphs/tree/pattern_run.handover_depth:
        # s = ln(R_r / eta) / ln(lambda_1 / lambda_{r+1}), R_r = A_L1 of the first
        # discarded cluster over the summed A_L1 of the kept ones, eta = 0.01.
        ho = {}
        for r_c in (1, 2, 3):
            if len(sig) > r_c and sig[r_c]['value'] > 1e-12 and sig[r_c]['value'] < sig[0]['value']:
                kept = sum(x['A_L1'] for x in sig[:r_c])
                R = sig[r_c]['A_L1'] / kept
                ho[str(r_c)] = dict(
                    R=float(R), eta=0.01,
                    s=float(np.log(R / 0.01) / np.log(sig[0]['value'] / sig[r_c]['value'])))
        rec['handover_depth_by_cluster_cut'] = ho
        if len(sig) >= 2:
            f_late = np.sign(sqp * sig[0]['p'])
            s_late = [float(np.sum(f_late * sqp * r['p'])) for r in sig[:4]]
            kl = {}
            for rc in (2, 3, 4):
                if len(s_late) >= rc and abs(sum(s_late[:rc])) > 0:
                    kl[str(rc)] = float(sum(abs(x) for x in s_late[:rc]) / abs(sum(s_late[:rc])))
            rec['kappa_C_L1_late'] = dict(
                note='f = sign(w_E1), the T -> infinity sign pattern: '
                     's_E = sum_a f(a) w_E(a); kappa_C over the first r significant clusters',
                s=s_late, kappa_C=kl)
        if Tref is not None and len(sig) >= 2:
            wT = spectral_row(lam, V, pi, bi, Tref)
            f = np.sign(wT)
            sgn = [float(np.sum(f * sqp * r['p'])) for r in sig[:4]]
            kap = {}
            for rc in (2, 3, 4):
                if len(sgn) >= rc and abs(sum(sgn[:rc])) > 0:
                    kap[str(rc)] = float(sum(abs(x) for x in sgn[:rc]) / abs(sum(sgn[:rc])))
            rec['kappa_C_L1'] = dict(
                note='signed coefficients s_E = sum_a f(a) w_E(a), f = sign(w_Tref), '
                     'Tref = T_reach_L1(1e-3); kappa_C = sum|s|/|sum s| over the '
                     'first r significant clusters (cluster cuts)',
                Tref=float(Tref), s=sgn, kappa_C=kap)
        if Tref_rel is not None and len(sig) >= 2:
            wT = spectral_row(lam, V, pi, bi, Tref_rel)
            ratio = np.abs(wT) / np.where(pi > 0, pi, np.inf)
            astar = int(np.argmax(ratio))
            sg = [float(sqp[astar] * r['p'][astar] / pi[astar]) for r in sig[:4]]
            kap = {}
            for rc in (2, 3, 4):
                if len(sg) >= rc and abs(sum(sg[:rc])) > 0:
                    kap[str(rc)] = float(sum(abs(x) for x in sg[:rc]) / abs(sum(sg[:rc])))
            rec['kappa_C_rel'] = dict(
                note='signed coefficients c_E = w_E(a*)/pi(a*) at a* = argmax of '
                     'rel at Tref_rel = T_reach_rel(1e-3)',
                Tref_rel=float(Tref_rel), a_star_block_index=astar, c=sg, kappa_C=kap)
        if len(sig) >= 2:
            w1 = sqp * sig[0]['p']
            w2 = sqp * sig[1]['p']
            n1 = float(np.abs(w1).sum())
            rec['top2_pointwise'] = dict(
                note='L1 distance between the two leading E-parts of the row, '
                     'relative to the first: ||w1+w2||/||w1|| small means the '
                     'pair nearly cancels POINTWISE (opposite-sign twins), '
                     '||w1-w2||/||w1|| small means near-equal twins',
                lam=[sig[0]['value'], sig[1]['value']],
                sum_over_top=float(np.abs(w1 + w2).sum() / n1),
                diff_over_top=float(np.abs(w1 - w2).sum() / n1),
                A_L1=[n1, float(np.abs(w2).sum())],
                c=[sig[0]['c'], sig[1]['c']])
        rec['kappa_C_diag'] = 1.0   # projector diagonal: sum of squares
    return rec


def free_fermion_ansatz(spectra, restarts=60):
    """ Does a parity block of the n=8 spectrum have the cycle's structure
    1 - lambda = sum_{k in W} eps_k, |W| even, over 8 single-particle levels?
    (graphs/cycle: yes, to 7e-15.)  Least-squares over eps (8 free levels, and the
    binomial-degenerate (1,3,3,1) restriction), `restarts` random starts; the
    max residual of the BEST fit is the verdict.  Tests this ansatz only. """
    import itertools
    from scipy.optimize import least_squares
    rng = np.random.default_rng(0)
    subsets = [W for r in range(0, 9, 2) for W in itertools.combinations(range(8), r)]
    Mx = np.zeros((len(subsets), 8))
    for i, W in enumerate(subsets):
        Mx[i, list(W)] = 1.0
    out = {}
    for name in ('same_parity0', 'same_parity1'):
        x = np.sort(1.0 - spectra[name])
        res = {}
        for tag, expand in (('free8', lambda p: p),
                            ('binomial_1331', lambda p: np.array([p[0]] + [p[1]] * 3 + [p[2]] * 3 + [p[3]]))):
            npar = 8 if tag == 'free8' else 4
            best = None
            for _ in range(restarts):
                p0 = np.sort(rng.uniform(0.02, 0.4, npar))
                r = least_squares(lambda p: np.sort(Mx @ expand(p)) - x, p0)
                if best is None or r.cost < best.cost:
                    best = r
            res[tag] = dict(max_abs_residual=float(np.abs(best.fun).max()),
                            eps=[float(v) for v in np.sort(expand(best.x))])
        out[name] = res
    out['note'] = ('cycle closed form fits to 7e-15; a residual >> 1e-10 means '
                   'this free-fermion subset-sum structure does NOT hold')
    return out


# ================================================================ STAGE small
def stage_small():
    res = {}
    for n in (4, 8):
        m = E.m_of(n)
        N = 1 << n
        rec = dict(n=n, m=m, n_edges=len(E.edges(n)), route='dense', exact=True,
                   exact_label='exact dense 2^n eigh of pi-symmetrised blocks '
                               '(kernel from shared.kernels.apply_layer)')
        sector_blocks = {}
        spectra = {}
        for sector in ('same', 'mixed'):
            Kf = dense_kernel(n, sector)
            if n <= 8:
                Kf2 = kernel_from_edge_table(n, sector)
                rec[f'route_overlap_{sector}_apply_layer_vs_edge_table'] = \
                    float(np.abs(Kf - Kf2).max())
            for name, idx, pi in block_defs(n, sector):
                B = Kf[np.ix_(idx, idx)]
                leak = float(np.abs(np.delete(Kf[idx, :], idx, axis=1)).max())
                lam, V, diag = eigh_block(B, pi)
                diag['leak_out_of_block'] = leak
                spectra[name] = lam
                sector_blocks[name] = (Kf, idx, pi, B, lam, V)
                rec[name] = dict(diag=diag, spectrum=cluster_table(lam, 12),
                                 lambda1=float(lam[1]),
                                 n_times_one_minus_lambda1=float(n * (1 - lam[1])))
                # full distinct spectrum (n=4,8 small enough)
                cl = clusters_of(lam)
                rec[name]['all_levels'] = [[c['value'], c['mult']] for c in cl]
        # sector similarity: mixed block + absorbing unit == even (+) odd
        stacked = np.sort(np.concatenate([spectra['same_parity0'],
                                          spectra['same_parity1']]))
        mixed_full = np.sort(np.concatenate([spectra['mixed'], [1.0]]))
        rec['similarity_mixed_vs_even_plus_odd_max_diff'] = \
            float(np.abs(stacked - mixed_full).max())
        rec['unit_eigenvalues'] = dict(
            same=int(rec['same_parity0']['diag']['n_unit']
                     + rec['same_parity1']['diag']['n_unit']),
            mixed=int(rec['mixed']['diag']['n_unit'] + 1),
            note='mixed: 1 in the non-absorbing block + the absorbing all-ones '
                 'label itself')
        # which mixed levels belong to which same-sign parity block
        ev = clusters_of(spectra['same_parity0'])
        od = clusters_of(spectra['same_parity1'])
        tag = []
        for c in clusters_of(spectra['mixed'])[:14]:
            me = sum(x['mult'] for x in ev if abs(x['value'] - c['value']) < 1e-9)
            mo = sum(x['mult'] for x in od if abs(x['value'] - c['value']) < 1e-9)
            tag.append(dict(value=c['value'], mult_mixed=c['mult'],
                            mult_even_block=me, mult_odd_block=mo))
        rec['mixed_levels_parity_content'] = tag
        rec['sector_lambda1'] = dict(
            same_even=float(spectra['same_parity0'][1]),
            same_odd=float(spectra['same_parity1'][1]),
            mixed=float(spectra['mixed'][1]),
            n_times_gap_same=float(n * (1 - max(spectra['same_parity0'][1],
                                               spectra['same_parity1'][1]))))

        if n == 4:
            # Q_2 = C_4: the hypercube spectrum must equal graphs/cycle's closed
            # free-fermion form at n=4, q=2 (independent family, independent code)
            from families.graphs.cycle import spectrum as CY
            rec['cycle_closed_form_crosscheck_n4'] = {
                f'parity{p_}': float(np.abs(
                    np.sort(CY.block_spectrum_closed_form(4, 2, p_))[::-1]
                    - spectra[f'same_parity{p_}']).max()) for p_ in (0, 1)}
        if n == 8:
            rec['free_fermion_ansatz'] = free_fermion_ansatz(spectra)
        # ---- labels
        labels = {}
        Tref_cache = {}
        for lname, b, sector in (('b0', 0, 'same'), ('single_zero', single_zero(n), 'same'),
                                 ('single_zero', single_zero(n), 'mixed'),
                                 ('b0', 0, 'mixed')):
            if sector == 'same':
                name = f'same_parity{bin(b).count("1") & 1}'
            else:
                name = 'mixed'
            Kf, idx, pi, B, lam, V = sector_blocks[name]
            bi = int(np.searchsorted(idx, b))
            assert idx[bi] == b
            # reference propagation and the reconstruction gate
            L1, rel, dg, _ = propagate_deviation(B, pi, bi, 600)
            Tl = SV.depth_to_reach(np.arange(1, 601), L1, 1e-3)
            Tr = SV.depth_to_reach(np.arange(1, 601), rel, 1e-3)
            Td = SV.depth_to_reach(np.arange(1, 601), dg, 1e-3)
            rec_l = analyze_label(lam, V, pi, bi, Tref=Tl, Tref_rel=Tr)
            rec_l['n_times_gap_visible'] = (n * (1 - rec_l['lambda1_visible'])
                                            if 'lambda1_visible' in rec_l else None)
            err = 0.0
            for T in (1, 5, 20, 60):
                w_dense = np.zeros(len(pi)); w_dense[bi] = 1.0
                Bt = np.linalg.matrix_power(B, T)
                w_dense = Bt[bi, :] - pi
                w_spec = spectral_row(lam, V, pi, bi, T)
                err = max(err, float(np.abs(w_dense - w_spec).max()))
            rec_l['reconstruction_err_T_1_5_20_60'] = err
            rec_l['T_reach_1e-3'] = dict(L1=Tl, rel=Tr, diag=Td)
            rec_l['block'] = name
            rec_l['b'] = format(b, f'0{n}b')
            rec_l['sector'] = sector
            labels[f'{lname}_{sector}'] = rec_l
        rec['labels'] = labels
        res[f'n{n}'] = rec
    return res


# ================================================================ STAGE lumped
def build_lumped(n, group_elements, sector, b):
    return OB.build_lumped_chain(n, E.edges(n), group_elements, Q, sector, int(b))


def lumped_blocks(chain, sector):
    """ [(name, orbit-index array, pi_mass on it)]: same -> parity blocks,
    mixed -> everything except the all-ones orbit.  pi_mass is built here from
    shared.kernels.stationary (not chain.pi_mass), then gated against it. """
    n = chain.n
    reps = chain.reps.astype(np.int64)
    counts = chain.counts.astype(float)
    par = parity_of(reps)
    out = []
    if sector == 'same':
        for p in (0, 1):
            idx = np.flatnonzero(par == p)
            pi = counts[idx] * K.stationary(n, Q, 'same', p)[reps[idx]]
            out.append((f'same_parity{p}', idx, pi))
    else:
        N = 1 << n
        idx = np.flatnonzero(reps != N - 1)
        pi = counts[idx] * K.stationary(n, Q, 'mixed')[reps[idx]]
        out.append(('mixed', idx, pi))
    return out


def dense_row_curve(n, sector, b, depths):
    """ Dense K^t(b,.) via shared.kernels.apply_layer on ONE column, 2^n."""
    N = 1 << n
    gs = E.layers(n)
    S = np.zeros((2,) * n + (1,))
    S.reshape(N, 1)[int(b), 0] = 1.0
    wanted = set(depths)
    out = {}
    for t in range(1, max(wanted) + 1):
        S = K.apply_layer(S, gs, Q, sector)
        if t in wanted:
            out[t] = S.reshape(N).copy()
    return out


def overlap_gate(n, chain, sector, b, depths):
    """ Route overlap: lumped masses vs dense row aggregated per orbit, at every
    requested depth; plus the dense row constant on orbits. """
    dense = dense_row_curve(n, sector, b, depths)
    M = chain.M
    m = np.zeros(len(chain.reps))
    m[chain.orbit_of[b]] = 1.0
    order = np.argsort(chain.orbit_of, kind='stable')
    oo = chain.orbit_of[order]
    starts = np.r_[0, np.flatnonzero(np.diff(oo)) + 1]
    worst_mass, worst_spread = 0.0, 0.0
    for t in range(1, max(depths) + 1):
        m = m @ M
        if t in dense:
            row = dense[t]
            mass = np.bincount(chain.orbit_of, weights=row, minlength=len(m))
            worst_mass = max(worst_mass, float(np.abs(mass - m).max()))
            rs = row[order]
            spread = np.maximum.reduceat(rs, starts) - np.minimum.reduceat(rs, starts)
            worst_spread = max(worst_spread, float(spread.max()))
    return dict(depths=f'1..{max(depths)} (every layer)'
                if len(depths) == max(depths) else sorted(depths),
                max_mass_diff=worst_mass, max_within_orbit_spread=worst_spread)


def lumped_case(n, group_name, group_elements, b, sector, gate_depths=None,
                Tlate=None):
    t0 = time.time()
    chain = build_lumped(n, group_elements, sector, b)
    bo = int(chain.orbit_of[b])
    assert chain.counts[bo] == 1, 'label orbit must be a singleton'
    M = chain.M
    leak_sec = None
    rec = dict(n=n, group=group_name, group_order=int(len(group_elements)),
               n_orbits=int(len(chain.reps)), sector=sector,
               b=format(b, f'0{n}b'), b_orbit=bo,
               route='lumped', exact=True,
               exact_label=f'exact dense eigh of the orbit chain under {group_name} '
                           f'(lem:equivariance); modes visible at b only')
    # which parity does this label live in
    name_b = (f'same_parity{bin(b).count("1") & 1}' if sector == 'same'
              else 'mixed')
    blocks = lumped_blocks(chain, sector)
    # gate: my pi_mass on b's block == chain.pi_mass
    for name, idx, pi in blocks:
        if name == name_b:
            rec['pi_mass_gate_vs_chain'] = float(np.abs(chain.pi_mass[idx] - pi).max())
    if gate_depths:
        rec['overlap_gate'] = overlap_gate(n, chain, sector, b, gate_depths)
    Md = M.toarray()
    rec['blocks'] = {}
    block_data = {}
    for name, idx, pi in blocks:
        B = Md[np.ix_(idx, idx)]
        leak = float(np.abs(np.delete(Md[idx, :], idx, axis=1)).max())
        lam, V, diag = eigh_block(B, pi)
        diag['leak_out_of_block'] = leak
        block_data[name] = (idx, pi, B, lam, V)
        rec['blocks'][name] = dict(
            diag=diag, spectrum=cluster_table(lam, 12),
            lambda1=float(lam[1]) if len(lam) > 1 else None)
    # the label's own block: amplitudes + curves
    idx, pi, B, lam, V = block_data[name_b]
    bi = int(np.flatnonzero(idx == bo)[0])
    L1, rel, dg, _ = propagate_deviation(B, pi, bi, 700)
    Ts = np.arange(1, 701)
    Tl = SV.depth_to_reach(Ts, L1, 1e-3)
    rec['T_reach_1e-3_lumped_exact'] = dict(
        L1=Tl, rel=SV.depth_to_reach(Ts, rel, 1e-3),
        diag=SV.depth_to_reach(Ts, dg, 1e-3))
    Tr = SV.depth_to_reach(Ts, rel, 1e-3)
    lab = analyze_label(lam, V, pi, bi, Tref=Tl, Tref_rel=Tr)
    lab['n_times_gap_visible'] = (n * (1 - lab['lambda1_visible'])
                                  if 'lambda1_visible' in lab else None)
    err = 0.0
    for T in (1, 10, 50, 200):
        w_ref = np.linalg.matrix_power(B, T)[bi, :] - pi if T <= 50 else None
        if w_ref is None:
            w = -pi.copy(); w[bi] += 1.0
            for _ in range(T):
                w = w @ B
                w -= w.sum() * pi
            w_ref = w
        err = max(err, float(np.abs(w_ref - spectral_row(lam, V, pi, bi, T)).max()))
    lab['reconstruction_err_T_1_10_50_200'] = err
    lab['block'] = name_b
    rec['label'] = lab
    # late-decay probe: normalised power iteration to large T
    Tn = Tlate or 6000
    ratio, _, _, _ = propagate_deviation(B, pi, bi, Tn, normalise=True)
    rec['late_ratio'] = {str(T): float(ratio[T - 1])
                         for T in (200, 500, 1000, 2000, 4000, Tn) if T <= Tn}
    rec['wall_s'] = time.time() - t0
    return rec, block_data, chain


def stage_lumped(ns=(4, 8, 16)):
    res = {}
    for n in ns:
        gens = E.automorphism_generators(n)
        m = E.m_of(n)
        res[f'n{n}'] = {}
        cases = []
        # label b = 0 under the full Aut(Q_m), both sectors
        stab0 = OB.stabilizer(gens, n, 0)
        # single-zero label under its stabiliser
        bz = single_zero(n)
        stabz = OB.stabilizer(gens, n, bz)
        cases = [('b0', 'Aut(Q_m)', stab0, 0, 'same'),
                 ('b0', 'Aut(Q_m)', stab0, 0, 'mixed'),
                 ('single_zero', 'Stab_Aut(single-zero label)', stabz, bz, 'same'),
                 ('single_zero', 'Stab_Aut(single-zero label)', stabz, bz, 'mixed')]
        gate_depths = list(range(1, 51))
        for lname, gname, grp, b, sector in cases:
            t0 = time.time()
            rec, _, _ = lumped_case(n, gname, grp, b, sector,
                                    gate_depths=gate_depths,
                                    Tlate=6000 if n == 16 else 3000)
            dj = _load().get('small', {}).get(f'n{n}', {}).get('labels', {}).get(f'{lname}_{sector}')
            if dj is not None:
                va, vb = dj['visible_top'], rec['label']['visible_top']
                k_ = min(len(va), len(vb), 12)
                rec['gate_vs_dense_visible_top12'] = dict(
                    n_visible_dense=dj['n_visible_clusters'],
                    n_visible_lumped=rec['label']['n_visible_clusters'],
                    max_dvalue=max(abs(x['value'] - y['value']) for x, y in zip(va[:k_], vb[:k_])),
                    max_dc=max(abs(x['c'] - y['c']) for x, y in zip(va[:k_], vb[:k_])),
                    max_rel_dA_L1=max(abs(x['A_L1'] - y['A_L1']) / x['A_L1']
                                      for x, y in zip(va[:k_], vb[:k_])))
            res[f'n{n}'][f'{lname}_{sector}'] = rec
            L = rec['label']
            print(f'  n={n} {lname:11s} {sector:5s} orbits={rec["n_orbits"]:5d} '
                  f'lam1_vis={L.get("lambda1_visible"):.9f} '
                  f'gate mass diff={rec["overlap_gate"]["max_mass_diff"]:.1e} '
                  f'spread={rec["overlap_gate"]["max_within_orbit_spread"]:.1e} '
                  f'recon={L["reconstruction_err_T_1_10_50_200"]:.1e} '
                  f'T_L1(1e-3)={rec["T_reach_1e-3_lumped_exact"]["L1"]:.2f} '
                  f'({time.time()-t0:.1f}s)', flush=True)
    return res


# ================================================================ STAGE fourier
def translation_perms(n):
    m = E.m_of(n)
    gens = [np.array(g) for g in E.automorphism_generators(n)[:m]]
    grp = OB.close_group(gens, n)
    s = grp[:, 0].copy()            # g[v] = v ^ s  =>  s = g[0]
    assert np.array_equal(grp, np.arange(n)[None, :] ^ s[:, None])
    return grp, s


def full_sparse_kernel(n, sector):
    """ The full 2^n kernel as a CSR matrix, from the orbit builder with the
    trivial group (route: build_lumped_chain, singletons). """
    ident = np.arange(n, dtype=np.int64)[None, :]
    chain = OB.build_lumped_chain(n, E.edges(n), ident, Q, sector, 0)
    assert len(chain.reps) == (1 << n) and np.array_equal(chain.reps, np.arange(1 << n))
    return chain.M.tocsr()


def momentum_basis(n, grp, s, t, parity):
    """ Orthonormal sparse basis (N x d) of the t-isotypic subspace of the
    translation group, restricted to labels of the given parity. """
    N = 1 << n
    ids = np.arange(N, dtype=np.int64)
    par = parity_of(ids)
    from shared.orbits import canonical_labels
    canon, reps, counts, orbit_of = canonical_labels(n, list(grp))
    reps = reps.astype(np.int64)
    keep = np.flatnonzero(parity_of(reps) == parity)
    rows, cols, vals = [], [], []
    colidx = -np.ones(len(reps), dtype=np.int64)
    colidx[keep] = np.arange(len(keep))
    for g, sg in zip(grp, s):
        chi = -1.0 if (bin(int(t) & int(sg)).count('1') & 1) else 1.0
        img = OB.bit_permute(reps[keep], g, n).astype(np.int64)
        rows.append(img)
        cols.append(np.arange(len(keep)))
        vals.append(np.full(len(keep), chi))
    Bm = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                       shape=(N, len(keep))).tocsr()
    nrm = np.sqrt(np.asarray(Bm.multiply(Bm).sum(0)).ravel())
    good = nrm > 1e-9
    Bm = Bm[:, np.flatnonzero(good)]
    nrm = nrm[good]
    Bm = Bm @ sp.diags(1.0 / nrm)
    return Bm.tocsr()


def fourier_spectrum(n, parity, Kfull, check_pairs=True):
    """ Exact spectrum of the parity block via Z_2^m momentum blocks. """
    m = E.m_of(n)
    grp, s = translation_perms(n)
    N = 1 << n
    pi_full = K.stationary(n, Q, 'same', parity)
    d = np.sqrt(pi_full)
    live = pi_full > 0
    dinv = np.zeros(N); dinv[live] = 1.0 / d[live]
    S = sp.diags(d) @ Kfull @ sp.diags(dinv)
    S = S.tocsr()
    sym = float(abs(S - S.T).max())
    out = {'sym_err': sym, 'blocks': []}
    levels = []
    dims = {}
    for k in range(m + 1):
        t = (1 << k) - 1
        Bm = momentum_basis(n, grp, s, t, parity)
        St = (Bm.T @ (S @ Bm)).toarray()
        St = (St + St.T) / 2
        lam = np.sort(np.linalg.eigvalsh(St))[::-1]
        from math import comb
        out['blocks'].append(dict(k=k, t=int(t), dim=int(Bm.shape[1]),
                                  weight=comb(m, k),
                                  n_unit=int((lam > 1 - UNIT_TOL).sum()),
                                  min_eig=float(lam[-1]),
                                  top=[float(x) for x in lam[:6]]))
        dims[k] = Bm.shape[1]
        levels.append((k, comb(m, k), lam))
    out['dim_total'] = int(sum(b['dim'] * b['weight'] for b in out['blocks']))
    out['expected_dim'] = int(live.sum())
    # merge: global eigenvalue list with multiplicities
    allv = np.concatenate([lam for (_, _, lam) in levels])
    allk = np.concatenate([np.full(len(lam), k) for (k, _, lam) in levels])
    allw = np.concatenate([np.full(len(lam), w) for (_, w, lam) in levels])
    order = np.argsort(-allv)
    allv, allk, allw = allv[order], allk[order], allw[order]
    # cluster the merged (weights are the multiplicity of each entry)
    cl = []
    s0 = 0
    for i in range(1, len(allv) + 1):
        if i == len(allv) or allv[i - 1] - allv[i] > DEGEN_TOL:
            ks = {}
            for kk, ww in zip(allk[s0:i], allw[s0:i]):
                ks[int(kk)] = ks.get(int(kk), 0) + 1   # in-block multiplicity
            cl.append(dict(value=float(allv[s0:i].mean()),
                           mult=int(allw[s0:i].sum()),
                           spread=float(allv[s0] - allv[i - 1]),
                           by_k=ks))
            s0 = i
    for j, c in enumerate(cl):
        c['gap_below'] = float(c['value'] - cl[j + 1]['value']) if j + 1 < len(cl) else None
    out['levels'] = cl
    return out, (allv, allw)


def momentum_eigs(n, parity, Kfull, t):
    """ Eigenvalues (descending) of the single momentum block t. """
    grp, s = translation_perms(n)
    pi_full = K.stationary(n, Q, 'same', parity)
    live = pi_full > 0
    d = np.sqrt(pi_full)
    dinv = np.zeros(len(d)); dinv[live] = 1.0 / d[live]
    S = (sp.diags(d) @ Kfull @ sp.diags(dinv)).tocsr()
    Bm = momentum_basis(n, grp, s, t, parity)
    St = (Bm.T @ (S @ Bm)).toarray()
    return np.sort(np.linalg.eigvalsh((St + St.T) / 2))[::-1]


def union_levels(le, lo, ntop=16):
    """ Mixed-sector spectrum implied by prop:mixedparity: the two same-sign
    blocks stacked (unit level counted once for the non-absorbing block). """
    vals = ([(c['value'], c['mult'], 0) for c in le]
            + [(c['value'], 0, c['mult']) for c in lo])
    vals.sort(key=lambda x: -x[0])
    out = []
    for v, me, mo in vals:
        if out and out[-1]['value'] - v <= DEGEN_TOL:
            out[-1]['mult_even_block'] += me
            out[-1]['mult_odd_block'] += mo
        else:
            out.append(dict(value=v, mult_even_block=me, mult_odd_block=mo))
    for c in out:
        c['mult_mixed'] = c['mult_even_block'] + c['mult_odd_block']
    return out[1:ntop + 1] if out and out[0]['value'] > 1 - UNIT_TOL else out[:ntop]


def stage_fourier(ns=(4, 8, 16)):
    res = {}
    for n in ns:
        t0 = time.time()
        rec = dict(n=n, route='fourier', exact=True,
                   exact_label='exact: Z_2^m-translation momentum blocks, dense eigh '
                               'each; multiplicity = C(m,|t|) x in-block multiplicity')
        for sector in ('same',):
            Kfull = full_sparse_kernel(n, sector)
            for parity in (0, 1):
                f, (allv, allw) = fourier_spectrum(n, parity, Kfull)
                top = [c for c in f['levels'] if c['value'] <= 1 - UNIT_TOL][:14]
                unit = [c for c in f['levels'] if c['value'] > 1 - UNIT_TOL]
                entry = dict(sym_err=f['sym_err'], dim_total=f['dim_total'],
                             expected_dim=f['expected_dim'],
                             n_unit=int(sum(c['mult'] for c in unit)),
                             blocks=f['blocks'], top=top,
                             n_distinct_levels=len(f['levels']))
                if n <= 8:
                    # gate: against the dense multiset
                    Kf = dense_kernel(n, 'same')
                    idx = np.flatnonzero(parity_of(np.arange(1 << n)) == parity)
                    pi = K.stationary(n, Q, 'same', parity)[idx]
                    lam, _, _ = eigh_block(Kf[np.ix_(idx, idx)], pi)
                    ref = np.sort(lam)[::-1]
                    mine = np.sort(np.repeat(allv, allw.astype(int)))[::-1]
                    entry['gate_vs_dense_multiset_maxdiff'] = float(np.abs(ref - mine).max()) \
                        if len(ref) == len(mine) else f'LENGTH {len(ref)} vs {len(mine)}'
                entry['full_levels_top40'] = f['levels'][:40]
                # S_m equivalence gate: other characters of the same weight
                from math import comb
                m_ = E.m_of(n)
                eq = {}
                if n >= 8:
                    for k in range(1, m_ + 1):
                        ts = [t for t in range(1 << m_) if bin(t).count('1') == k]
                        ref = momentum_eigs(n, parity, Kfull, ts[0])
                        eq[str(k)] = dict(n_chars=len(ts), max_diff=float(max(
                            np.abs(momentum_eigs(n, parity, Kfull, t) - ref).max()
                            for t in ts[1:])) if len(ts) > 1 else 0.0)
                entry['S_m_equivalence_gate_max_diff_by_k'] = eq
                kmax = [b for b in f['blocks'] if b['k'] == m_][0]
                entry['staggered_mode_t_all_ones'] = dict(
                    top=kmax['top'][0], one_minus_2_over_n=1 - 2.0 / n,
                    abs_diff=abs(kmax['top'][0] - (1 - 2.0 / n)))
                rec[f'same_parity{parity}'] = entry
                rec.setdefault('_levels', {})[parity] = f['levels']
                print(f'  n={n} parity={parity}: dim {f["dim_total"]}/{f["expected_dim"]} '
                      f'lam1={top[0]["value"]:.9f} mult={top[0]["mult"]} '
                      f'by_k={top[0]["by_k"]}  ({time.time()-t0:.1f}s)', flush=True)
        lv = rec.pop('_levels')
        rec['mixed_by_similarity_top'] = dict(
            note='prop:mixedparity: mixed spectrum = same-even (+) same-odd; '
                 'conditional on the similarity theorem, checked directly against '
                 'dense mixed at n=4,8 (stage small) and against ARPACK mixed at '
                 'n=16 (stage arpack)',
            levels=union_levels(lv[0], lv[1]))
        rec['wall_s'] = time.time() - t0
        res[f'n{n}'] = rec
    return res


# ================================================================ STAGE arpack
def _load():
    if os.path.exists(OUT):
        with open(OUT) as f:
            return json.load(f)
    return {}


def arpack_vs_fourier(key, top):
    """ Each ARPACK cluster against the exact Fourier spectrum: matched value,
    ARPACK multiplicity vs exact multiplicity.  A cluster whose ARPACK multiplicity
    is smaller is a TRUNCATED multiplet (the cutoff fell inside it). """
    D = _load().get('fourier', {}).get('n16')
    if not D:
        return None
    if key == 'same0':
        ex = [(c['value'], c['mult']) for c in D['same_parity0']['full_levels_top40']
              if c['value'] <= 1 - UNIT_TOL]
    elif key == 'same1':
        ex = [(c['value'], c['mult']) for c in D['same_parity1']['full_levels_top40']
              if c['value'] <= 1 - UNIT_TOL]
    else:
        ex = [(c['value'], c['mult_mixed'])
              for c in D['mixed_by_similarity_top']['levels']]
    rows = []
    for t in top:
        j = int(np.argmin([abs(t['value'] - v) for v, _ in ex]))
        rows.append(dict(arpack=t['value'], exact=ex[j][0], diff=t['value'] - ex[j][0],
                         mult_arpack=t['mult'], mult_exact=ex[j][1],
                         complete=bool(t['mult'] == ex[j][1])))
    ok = [r for r in rows if r['complete']]
    return dict(rows=rows, n_complete=len(ok), n_truncated=len(rows) - len(ok),
                max_abs_diff_complete=float(max([abs(r['diff']) for r in ok] + [0.0])),
                first_incomplete_index=next((i for i, r in enumerate(rows)
                                             if not r['complete']), None))


def stage_arpack(n=16, k=40, ncv=None, tol=1e-12, sectors=('same0', 'same1', 'mixed')):
    spec = E.layers(n)
    res = {}
    for key in sectors:
        t0 = time.time()
        if key.startswith('same'):
            p = int(key[-1])
            sector, pi = 'same', K.stationary(n, Q, 'same', p)
        else:
            sector, pi = 'mixed', K.stationary(n, Q, 'mixed')
        matvec, _ = SV.layer_matvec(spec, 'layer', n, Q, sector)
        N_live = int((pi > 0).sum())
        rng = np.random.default_rng(12345)
        v0 = rng.standard_normal(N_live)
        lam, Vv, resid, sp_ = SV.eigenpairs(matvec, pi, k, ncv=ncv or max(3 * k, 120),
                                            tol=tol, v0=v0)
        cl = clusters_of(lam, 1e-8)
        top = [dict(value=c['value'], mult=c['mult'], spread=c['spread'],
                    max_resid=float(resid[c['lo']:c['hi']].max())) for c in cl
               if c['value'] <= 1 - UNIT_TOL]
        # drop the last cluster: it may be a truncated multiplet
        res[key] = dict(
            n=n, sector=sector, N_live=N_live, k=k, ncv=ncv or max(3 * k, 120),
            tol=tol, route='arpack', exact=False,
            exact_label='APPROXIMATE: ARPACK Lanczos, per-pair residual measured '
                        'with one extra matvec; last cluster may be a truncated '
                        'multiplet',
            n_unit_found=int((lam > 1 - UNIT_TOL).sum()),
            top=top, max_resid=float(resid.max()), wall_s=time.time() - t0)
        res[key]['gate_vs_fourier'] = arpack_vs_fourier(key, top)
        print(f'  {key}: unit found {res[key]["n_unit_found"]}, top {top[0]["value"]:.10f} '
              f'x{top[0]["mult"]}, max resid {resid.max():.1e}, '
              f'{time.time()-t0:.1f}s', flush=True)
    return res



# ================================================================ STAGE summary
def _global_levels(D, n, sector, block):
    """ Exact global levels of the label's block: [(value, mult, tag)], descending,
    unit level dropped.  n=4,8 from the dense route, n=16 from the Fourier route
    (mixed by prop:mixedparity, confirmed against dense at n=4,8 and ARPACK at 16). """
    if n < 16:
        cl = D['small'][f'n{n}'][block]['all_levels']
        return [(v, m, '') for v, m in cl if v <= 1 - UNIT_TOL]
    F = D['fourier']['n16']
    if sector == 'same':
        return [(c['value'], c['mult'], 'k=' + ','.join(sorted(c['by_k'])))
                for c in F[block]['full_levels_top40'] if c['value'] <= 1 - UNIT_TOL]
    return [(c['value'], c['mult_mixed'],
             f"even x{c['mult_even_block']} odd x{c['mult_odd_block']}")
            for c in F['mixed_by_similarity_top']['levels']]


def stage_summary():
    D = _load()
    out = {'blocks': [], 'labels': []}
    for n in (4, 8):
        for b in ('same_parity0', 'same_parity1', 'mixed'):
            t = D['small'][f'n{n}'][b]['spectrum']['top'][0]
            out['blocks'].append(dict(
                n=n, block=b, lambda1=t['value'], mult=t['mult'],
                n_one_minus_lambda1=n * (1 - t['value']),
                route='exact dense 2^n eigh'))
    F = D['fourier']['n16']
    for b in ('same_parity0', 'same_parity1'):
        t = F[b]['top'][0]
        out['blocks'].append(dict(
            n=16, block=b, lambda1=t['value'], mult=t['mult'], by_k=t['by_k'],
            n_one_minus_lambda1=16 * (1 - t['value']),
            route='exact Z_2^m-Fourier blocks (ARPACK-confirmed)'))
    u = F['mixed_by_similarity_top']['levels'][0]
    out['blocks'].append(dict(
        n=16, block='mixed', lambda1=u['value'], mult=u['mult_mixed'],
        n_one_minus_lambda1=16 * (1 - u['value']),
        route='conditional on prop:mixedparity (= same-even (+) same-odd); '
              'ARPACK mixed top-12 matches'))
    for n in (4, 8, 16):
        for key, L in D['lumped'][f'n{n}'].items():
            lab = L['label']
            gl = _global_levels(D, n, L['sector'], lab['block'])
            vis_vals = [r['value'] for r in lab['visible_top'] if r['significant']]
            gvis = []
            for v, m, tag in gl[:12]:
                hit = [r for r in lab['visible_top']
                       if abs(r['value'] - v) < 1e-8 and r['significant']]
                gvis.append(dict(value=v, global_mult=m, tag=tag,
                                 visible=bool(hit), c=hit[0]['c'] if hit else 0.0))
            # global multiplicity / class of the label's top visible level
            top = lab['visible_top'][0]
            match = [g for g in gl if abs(g[0] - top['value']) < 1e-8]
            out['labels'].append(dict(
                n=n, label=key, sector=L['sector'], block=lab['block'], b=L['b'],
                n_orbits=L['n_orbits'], group_order=L['group_order'],
                lambda1_visible=lab['lambda1_visible'],
                n_one_minus_lambda1_visible=n * (1 - lab['lambda1_visible']),
                global_mult_of_top_visible=match[0][1] if match else None,
                global_tag_of_top_visible=match[0][2] if match else None,
                global_top_levels_visibility=gvis,
                top_visible=dict(c=top['c'], A_diag=top['A_diag'], A_L1=top['A_L1'],
                                 A_rel=top['A_rel']),
                D_by_cluster_cut=lab['D_by_cluster_cut'],
                kappa_C_L1=lab.get('kappa_C_L1', {}).get('kappa_C'),
                kappa_C_L1_late=lab.get('kappa_C_L1_late'),
                handover_depth_by_cluster_cut=lab.get('handover_depth_by_cluster_cut'),
                kappa_C_rel=lab.get('kappa_C_rel', {}).get('kappa_C'),
                top2_pointwise=lab.get('top2_pointwise'),
                T_reach_at_1e_minus3=L['T_reach_1e-3_lumped_exact'],
                late_local_ratio=L['late_ratio'],
                n_visible=lab['n_visible_clusters'],
                n_invisible=lab['n_invisible_clusters'],
                c_invisible_max=lab['c_invisible_max'],
                c_visible_min=lab['c_visible_min'],
                overlap_gate=L['overlap_gate'],
                recon_err=[v for k, v in lab.items() if k.startswith('reconstruction_err')][0],
                exact_label=L['exact_label']))
    return out


# ================================================================ driver
def merge_write(key, value, extra=None):
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    cur = {}
    if os.path.exists(OUT):
        with open(OUT) as f:
            cur = json.load(f)
    cur.setdefault('meta', {})
    cur['meta'].update(dict(
        file='families/graphs/hypercube/spectrum.py', q=Q, layer_rule=E.LAYER_RULE,
        direction='K[b,a]=Prob(b->a): rows carry probability; w_T = e_b K^T - pi',
        python=sys.executable, degen_tol=DEGEN_TOL, visible_c=VISIBLE_C,
        updated=time.strftime('%Y-%m-%d %H:%M:%S')))
    if extra:
        cur['meta'].update(extra)
    if isinstance(cur.get(key), dict) and isinstance(value, dict):
        cur[key].update(value)      # per-n / per-block merge: stages run separately
    else:
        cur[key] = value
    tmp = OUT + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(cur, f, indent=1, default=float)
    os.replace(tmp, OUT)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('stage', choices=('small', 'lumped', 'fourier', 'arpack', 'summary'))
    ap.add_argument('--ns', type=int, nargs='*', default=None)
    ap.add_argument('--k', type=int, default=40)
    a = ap.parse_args()
    t0 = time.time()
    if a.stage == 'small':
        merge_write('small', stage_small())
    elif a.stage == 'lumped':
        merge_write('lumped', stage_lumped(tuple(a.ns) if a.ns else (4, 8, 16)))
    elif a.stage == 'fourier':
        merge_write('fourier', stage_fourier(tuple(a.ns) if a.ns else (4, 8, 16)))
    elif a.stage == 'arpack':
        merge_write('arpack16', stage_arpack(16, k=a.k))
    elif a.stage == 'summary':
        merge_write('summary', stage_summary())
    print(f'{a.stage} done in {time.time()-t0:.1f}s -> {OUT}')
