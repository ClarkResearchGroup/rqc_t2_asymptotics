#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The eigenvalue ladder at the single-zero mixed label of graphs/hypercube
(Q_m, n = 2^m, edge_averaged: 1 layer = 1 gate, q = 2), and the curve shape it
implies for the strong rows (PATTERN 15: the top of the visible spectrum is
becoming a continuum).

WHAT IS COMPUTED (every number carries its route)
  shells   n = 4, 8, 16 [exact].  Stab(v)-lumped mixed chain (v the vertex of
           the label's zero), split EXACTLY into Walsh-momentum shells
           k = |S| by the operator H = sum_l tau_{e_l} (tau = translation by a
           unit vector).  H commutes with the chain and with Stab(v) = S_m, so
           it acts on the lumped chain; its eigenvalue is m - 2k on shell k.
           Per mode: lambda, shell k, parity class (matched to the Z_2^m
           momentum blocks of the same-sign sector, prop:mixedparity),
           weight at the label (c_ret, c_diag), member L1; per shell top pair:
           cluster L1, splitting delta_k, tunnelling slope b_k.  Per shell: the
           shell's part of the deviation row propagated on its own (L1, diag)
           and T_reach of the partial sums (shells 0..k).
  bounds   [D] closed forms + [V] parity-exact numbers.  Degree-one shell
           trial Y_S = sum_u chi_S(u) a_u (parity-exact closed form), and the
           degree-two shell trials (nearest-neighbour pairs, and all pairs)
           evaluated parity-exactly by exchangeable monomial moments.  Checked
           against exact shell tops (n <= 16 Fourier blocks; n = 32 identified
           levels -- not independent there, the identification uses them).
  n32      [exact] identification of the n = 32 Stab-lumped mixed levels with
           shells (Aut-invariant tops of results/lumped_aut_n32.json for k=0;
           degree-two bounds exclude lower shells for k >= 1; k = m exactly
           1 - 2/n, prop:bipartite), shell weights from the recorded c_return,
           and the diag ladder sum vs the exact diag curve.
  second   [exact] L1 excess L1(w_0 + s w_h) - L1(w_0) vs scale s, n = 8, 16;
           rho_h = L1(w_h)/L1(w_0) (excess <= s rho_h), the identity
           sum sign(w_0) w_h = 0, the flip-set form of the excess, and the
           linear ladder's excess at the same T.
  general  [V] the Laplacian-eigenvector trial closed form and the weight-one
           shell spectrum on C_8, K_6, Q_3, Petersen (theory/gap_upper_bound.tex
           prop:gblaplace, rem:gbtrap).
  aut_build, aut_curve
           [exact] the Aut(Q_m)-lumped MIXED chain (orbits = union of the
           lumped_aut even/odd reps) and the shell-0 (translation-averaged)
           single-zero row on it: L1_0(T), diag_0(T).  n = 32: build in 8
           parts (~20 s each), propagate with --resume in 110 s segments
           (~0.2 s/step on a loaded laptop); chain ~1 GB in results/ladder_aut/.
  model    depth predictions vs exact: shell 0 alone, the linear ladder on L1
           (refuted), the RSS (second-order) ladder, diag ladders.
  order    [arithmetic] the proposed strong-additive form solved inside its own
           model on both paths (n -> inf at fixed eps; eps -> 0 at fixed n):
           the ln(1/eps) coefficient is 1/(r+h) on the first, 1/r on the second.

Output: results/ladder_theory.json (merged per stage).  Walls on this laptop
(4 threads): shells n=16 26 s unloaded (237 s seen under memory pressure);
every other stage < 30 s, except aut_curve, which is segmented.
"""

import argparse
import json
import os
import sys
import time
from math import comb
from fractions import Fraction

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
from shared import orbits as OB                                     # noqa: E402
from families.graphs.hypercube import ensemble as E                 # noqa: E402

Q = 2
RES = os.path.join(_HERE, 'results')
OUT = os.path.join(RES, 'ladder_theory.json')


def merge(key, value):
    d = {}
    if os.path.exists(OUT):
        with open(OUT) as f:
            d = json.load(f)
    d[key] = value
    d['generated_by'] = 'families/graphs/hypercube/ladder_theory.py'
    d['updated'] = time.strftime('%Y-%m-%dT%H:%M:%S')
    with open(OUT, 'w') as f:
        json.dump(d, f, indent=1, default=float)


def load_out():
    with open(OUT) as f:
        return json.load(f)


def depth_to_reach(T, Ecurve, target):
    """ First depth with E <= target, interpolated in log E (same convention
    as shared.solvers.depth_to_reach). """
    T = np.asarray(T, float)
    Ecurve = np.asarray(Ecurve, float)
    i = np.flatnonzero(Ecurve <= target)
    if i.size == 0:
        return None
    i = int(i[0])
    if i == 0:
        return float(T[0])
    e0, e1 = np.log(Ecurve[i - 1]), np.log(Ecurve[i])
    return float(T[i - 1] + (np.log(target) - e0) / (e1 - e0) * (T[i] - T[i - 1]))


def single_zero(n):
    return (1 << n) - 2


# ================================================================ STAGE shells
def translation_perm(n, c):
    """ Vertex permutation u -> u XOR c (a translation of Q_m). """
    return np.arange(n) ^ c


def shell_operator(chain):
    """ H = sum_l tau_{e_l} on mass coordinates of the lumped chain.
    (w H)(a) = sum_l w(tau_l a) for a per-label row w; for an S_m-invariant w
    with orbit masses m_O = |O| w(rep_O):
        (mH)_{O'} = |O'| sum_l m_{orb(tau_l rep_O')} / |orb(tau_l rep_O')|. """
    n = chain.n
    m = E.m_of(n)
    reps = chain.reps.astype(np.int64)
    cnt = chain.counts.astype(float)
    N = len(reps)
    rows, cols, vals = [], [], []
    for l in range(m):
        img = OB.bit_permute(reps, translation_perm(n, 1 << l), n).astype(np.int64)
        o = chain.orbit_of[img]
        # mass at O' (column) receives from O = o (row): value |O'|/|O|
        rows.append(o)
        cols.append(np.arange(N))
        vals.append(cnt / cnt[o])
    Hm = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                       shape=(N, N)).tocsr()
    return Hm


def mixed_stab_chain(n):
    gens = E.automorphism_generators(n)
    bz = single_zero(n)
    stab = OB.stabilizer(gens, n, bz)
    chain = OB.build_lumped_chain(n, E.edges(n), stab, Q, 'mixed', bz)
    return chain, bz


def same_block_spectra(n):
    """ Full eigenvalue list of every (k, parity) momentum block of the
    same-sign sector (Z_2^m translations; route 'fourier' of spectrum.py). """
    from families.graphs.hypercube import spectrum as SPC
    m = E.m_of(n)
    Kfull = SPC.full_sparse_kernel(n, 'same')
    out = {}
    for p in (0, 1):
        for k in range(m + 1):
            out[(k, p)] = SPC.momentum_eigs(n, p, Kfull, (1 << k) - 1)
    return out


def stage_shells(ns=(4, 8, 16), Tmax=None):
    res = {}
    for n in ns:
        t0 = time.time()
        m = E.m_of(n)
        chain, bz = mixed_stab_chain(n)
        Nn = 1 << n
        live = np.flatnonzero(chain.reps != Nn - 1)
        M = chain.M.tocsr()[live][:, live].toarray()
        Pi = chain.pi_mass[live].astype(float)
        Pi = Pi / Pi.sum()
        bo = int(np.flatnonzero(chain.reps[live] == bz)[0])
        Hm = shell_operator(chain).tocsr()[live][:, live].toarray()
        # gates: the all-ones orbit is absorbing and decoupled; H commutes with M
        comm = float(np.abs(M @ Hm - Hm @ M).max())
        # symmetrise both with D = diag(Pi) (mass coords: S = D^-1/2 M^T ... )
        # mass row-vector m' = m M; reversibility Pi_i M_ij = Pi_j M_ji.
        d = np.sqrt(Pi)
        S = (d[:, None] * M) / d[None, :]
        Sh = (d[:, None] * Hm) / d[None, :]
        sym_err = (float(np.abs(S - S.T).max()), float(np.abs(Sh - Sh.T).max()))
        S = (S + S.T) / 2
        Sh = (Sh + Sh.T) / 2
        hv, hV = np.linalg.eigh(Sh)
        modes = []
        Vall = []
        for k in range(m + 1):
            sel = np.flatnonzero(np.abs(hv - (m - 2 * k)) < 1e-8)
            B = hV[:, sel]
            lam, U = np.linalg.eigh(B.T @ S @ B)
            V = B @ U
            for j in range(len(lam)):
                modes.append((float(lam[j]), k, V[:, j]))
        # unit mode: k = 0, lam = 1
        modes.sort(key=lambda x: -x[0])
        assert abs(modes[0][0] - 1) < 1e-10 and modes[0][1] == 0
        lamv = np.array([x[0] for x in modes])
        kv = np.array([x[1] for x in modes])
        V = np.array([x[2] for x in modes]).T
        # parity classes from the same-sign momentum blocks
        blocks = same_block_spectra(n)
        par = []
        for lv, kk in zip(lamv, kv):
            de = np.abs(blocks[(kk, 0)] - lv).min()
            do = np.abs(blocks[(kk, 1)] - lv).min()
            if min(de, do) > 1e-9:
                par.append('?')
            elif de < 1e-9 and do < 1e-9:
                par.append('both')
            else:
                par.append('even' if de < do else 'odd')
        # label weights: row b of the deviation, mass coords
        # w_T (mass) = sqrt(Pi) * sum_j lam_j^T V_j(b) V_j / sqrt(Pi_b)
        vb = V[bo, :]
        c_ret = vb ** 2                        # sums to 1 - Pi_b over non-unit
        c_diag = c_ret / Pi[bo]
        rowfac = np.sqrt(Pi) / np.sqrt(Pi[bo])
        A_L1 = np.abs(rowfac[:, None] * V * vb[None, :]).sum(0)
        # clusters: consecutive modes closer than 1e-6 with the same k
        top = []
        for j in range(1, min(len(lamv), 40)):
            top.append(dict(lam=lamv[j], n_gap=n * (1 - lamv[j]), k=int(kv[j]),
                            parity=par[j], c_ret=c_ret[j], c_diag=c_diag[j],
                            A_L1=A_L1[j]))
        # top pair (even/odd partners) of each shell 0..m-1: cluster L1 at
        # T = 0 (projector only, basis-free), member L1, splitting delta_k and
        # the K_n tunnelling slope b_k = delta_k A_mem,k / lambda_k
        # (complete/README item 6(c), to first order in delta T)
        pairs = []
        for k in range(m):
            jj = [j for j in range(1, len(lamv)) if kv[j] == k and c_ret[j] > 1e-12][:2]
            vec = (rowfac[:, None] * V[:, jj] * vb[None, jj]).sum(1)
            Amem = float(np.mean(A_L1[jj]))
            dl = float(lamv[jj[0]] - lamv[jj[1]])
            pairs.append(dict(k=k, lam=[float(lamv[j]) for j in jj],
                              parity=[par[j] for j in jj],
                              # F-hc-53: the pair is the top two VISIBLE modes of the shell; this
                              # flags (does not enforce) that they are an even/odd pair
                              parity_distinct=bool({par[j] for j in jj} == {'even', 'odd'}),
                              c_ret=float(c_ret[jj].sum()),
                              theta=float(c_ret[jj].sum() * n / comb(m, k)),
                              A_L1_cluster=float(np.abs(vec).sum()), A_L1_member_mean=Amem,
                              delta=dl, b_tunnel=dl * Amem / float(lamv[jj[0]])))
        for r in pairs:
            print('  pair k=%d lam=%s theta=%.4f A_cl=%.4g A_mem=%.4g delta=%.3e b=%.4g%s' % (
                r['k'], np.round(r['lam'], 6), r['theta'], r['A_L1_cluster'],
                r['A_L1_member_mean'], r['delta'], r['b_tunnel'],
                '' if r['parity_distinct'] else '  [NOT an even/odd pair: parities %s]' % (r['parity'],)))
        # shell weights (all modes of the shell)
        shell_w = [float(c_ret[(kv == k) & (lamv < 1 - 1e-10)].sum()) for k in range(m + 1)]
        # per-shell deviation rows, propagated separately
        dev0 = -Pi.copy()
        dev0[bo] += 1.0
        x = dev0 / d                           # symmetric coords
        parts = []
        for k in range(m + 1):
            sel = np.flatnonzero(kv == k)
            Vk = V[:, sel]
            parts.append(Vk @ (Vk.T @ x))
        assert np.abs(sum(parts) - x).max() < 1e-10 * np.abs(x).max()
        Tmax_n = Tmax or {4: 200, 8: 400, 16: 900}[n]
        cur = [p.copy() for p in parts]
        L1 = np.zeros((m + 1, Tmax_n))
        L1cum = np.zeros((m + 1, Tmax_n))
        dg = np.zeros((m + 1, Tmax_n))
        for t in range(Tmax_n):
            cur = [S @ c for c in cur]
            acc = np.zeros_like(x)
            for k in range(m + 1):
                wk = cur[k] * d               # mass coords
                L1[k, t] = np.abs(wk).sum()
                dg[k, t] = wk[bo] / Pi[bo]
                acc = acc + wk
                L1cum[k, t] = np.abs(acc).sum()
        Ts = np.arange(1, Tmax_n + 1)
        reach = {}
        for eps in (1e-3, 1e-6):
            reach[str(eps)] = dict(
                L1_cum=[depth_to_reach(Ts, L1cum[k], eps) for k in range(m + 1)],
                diag_cum=[depth_to_reach(Ts, np.abs(np.cumsum(dg, 0)[k]), eps)
                          for k in range(m + 1)])
        rec = dict(n=n, m=m, route='exact: Stab(v)-lumped mixed chain, joint eigh with '
                   'the shell operator H (dense)', n_orbits=int(len(live)),
                   commutator_MH=comm, sym_err=sym_err,
                   top=top, top_pairs=pairs, shell_weight_all_modes=shell_w,
                   shell_weight_over_Cmk_over_n=[shell_w[k] * n / comb(m, k) for k in range(m + 1)],
                   T_reach=reach,
                   curves=dict(T=Ts[::max(1, Tmax_n // 300)].tolist(),
                               L1=L1[:, ::max(1, Tmax_n // 300)].tolist(),
                               L1cum=L1cum[:, ::max(1, Tmax_n // 300)].tolist(),
                               diag=dg[:, ::max(1, Tmax_n // 300)].tolist()),
                   wall_s=time.time() - t0)
        res[f'n{n}'] = rec
        print(f'n={n} orbits={len(live)} comm={comm:.1e} sym={sym_err} wall={time.time()-t0:.1f}s')
        for r in top[:16]:
            print('  k=%d %-5s n(1-l)=%.5f c_ret=%.5f A_L1=%.4e' % (r['k'], r['parity'], r['n_gap'], r['c_ret'], r['A_L1']))
        print('  shell weights * n / C(m,k):', np.round(rec['shell_weight_over_Cmk_over_n'], 5))
        print('  T_reach:', reach)
    merge('shells', res)
    return res


# ================================================================ STAGE bounds
# Same-sign class P, pi_P(a) ~ 3^(n-|a|) (bit 1 the lighter state).  Exchangeable
# moments: E_P[prod_{u in U} a_u] = (4^-j + t (-2)^-j)/(1+t), j = |U|,
# t = +2^-n (even), -2^-n (odd)  (proof of thm:gbdeg1).  Polynomials are
# multilinear, stored as {frozenset(sites): coef}.  Every number here is a
# Rayleigh quotient of an explicit trial on the parity-conditioned measure, so
# it is an upper bound on the gap of the momentum block that contains the
# trial (Fact 2 of theory/gap_upper_bound.tex; for k >= 1 the block contains
# no constants, so A7 is not even needed).

def _mu(j, t):
    return (Fraction(1, 4 ** j) + t * Fraction((-1) ** j, 2 ** j)) / (1 + t)


def _pmul(f, g):
    h = {}
    for a, x in f.items():
        for b, y in g.items():
            c = a | b
            h[c] = h.get(c, 0) + x * y
    return h


def _pexp(f, mus):
    return sum(x * mus[len(a)] for a, x in f.items())


def _split(f, i, j):
    """ f = A + B a_i + C a_j + D a_i a_j  ->  (B, C, D) """
    B, C, D = {}, {}, {}
    for a, x in f.items():
        hi, hj = i in a, j in a
        r = a - {i, j}
        if hi and hj:
            D[r] = D.get(r, 0) + x
        elif hi:
            B[r] = B.get(r, 0) + x
        elif hj:
            C[r] = C.get(r, 0) + x
    return B, C, D


def _padd(*fs, coefs=None):
    h = {}
    for f, c in zip(fs, coefs or [1] * len(fs)):
        for a, x in f.items():
            h[a] = h.get(a, 0) + c * x
    return h


def shell_trials(m, k, level):
    """ Trial functions of momentum S = {0..k-1}, invariant under the
    coordinate permutations preserving S.  level 1: {Y_S}; level 'nn':
    + nearest-neighbour pairs in directions outside S; level 2: + every pair
    class (|w & S| even, |w \\ S|). """
    n = 1 << m
    Smask = (1 << k) - 1
    chi = lambda u: -1 if bin(u & Smask).count('1') & 1 else 1
    fs = [{frozenset([u]): chi(u) for u in range(n)}]
    if level == 1:
        return fs
    classes = {}
    for u in range(n):
        for w in range(1, n):
            v = u ^ w
            if v < u:
                continue
            ji = bin(w & Smask).count('1')
            lo = bin(w & ~Smask).count('1')
            if ji & 1:
                continue
            if level == 'nn' and not (ji == 0 and lo == 1):
                continue
            classes.setdefault((ji, lo), {})[frozenset([u, v])] = chi(u)
    for key in sorted(classes):
        fs.append(classes[key])
    return fs


def shell_quotient(m, k, parity, level, exact=False):
    """ min Rayleigh quotient n*mu over the trial span, parity-exact. """
    n = 1 << m
    t = Fraction(1, 2 ** n) * (1 if parity == 0 else -1)
    if not exact:
        t = float(t)
    mus = [_mu(j, t) if exact else float(_mu(j, Fraction(t).limit_denominator(1 << 62)))
           for j in range(5)]
    if not exact:
        tt = (1.0 if parity == 0 else -1.0) * 2.0 ** -n
        mus = [(4.0 ** -j + tt * (-0.5) ** j) / (1 + tt) for j in range(5)]
    fs = shell_trials(m, k, level)
    r = len(fs)
    G = np.zeros((r, r))
    Dm = np.zeros((r, r))
    for a in range(r):
        for b in range(a, r):
            g = _pexp(_pmul(fs[a], fs[b]), mus)
            if k == 0:
                g -= _pexp(fs[a], mus) * _pexp(fs[b], mus)
            G[a, b] = G[b, a] = float(g)
    # Dirichlet form: two edge classes, direction in S (dir 0, k >= 1) and
    # outside S (dir m-1, k < m); D = (1/m)[k D_in + (m-k) D_out]
    eq = lambda i, j: {frozenset(): 1, frozenset([i]): -1, frozenset([j]): -1,
                       frozenset([i, j]): 2}
    ne = lambda i, j: {frozenset([i]): 1, frozenset([j]): 1, frozenset([i, j]): -2}
    for (d, wgt) in ((0, k), (m - 1, m - k)):
        if wgt == 0:
            continue
        i, j = 0, 1 << d
        parts = [_split(f, i, j) for f in fs]
        Ieq, Ine = eq(i, j), ne(i, j)
        for a in range(r):
            Ba, Ca, Da = parts[a]
            sa = _padd(Ba, Ca, Da)
            da = _padd(Ba, Ca, coefs=[1, -1])
            for b in range(a, r):
                Bb, Cb, Db = parts[b]
                sb = _padd(Bb, Cb, Db)
                db = _padd(Bb, Cb, coefs=[1, -1])
                v = (0.09 * _pexp(_pmul(Ieq, _pmul(sa, sb)), mus)
                     + 0.25 * _pexp(_pmul(Ine, _pmul(da, db)), mus))
                Dm[a, b] += wgt / m * float(v)
                if b != a:
                    Dm[b, a] += wgt / m * float(v)
    # restrict to the range of G (trial functions can be dependent on a
    # parity class at small n)
    gv, gV = np.linalg.eigh(G)
    keep = gv > 1e-12 * gv.max()
    P = gV[:, keep] / np.sqrt(gv[keep])
    w = np.linalg.eigvalsh(P.T @ Dm @ P)
    return float(n * w[0]), int(keep.sum())


def deg1_closed(m, k, parity):
    """ [D] parity-exact degree-one shell quotient.  k >= 1:
    n R_P(Y_S) = 2 kappa + (6/5)(1 - kappa)(1+4t)/(1-4t), kappa = k/m;
    k = 0: (6/5) rho_P(n)  (thm:gbdeg1). """
    n = 1 << m
    t = Fraction(1, 2 ** n) * (1 if parity == 0 else -1)
    if k == 0:
        rho = (1 + 4 * t) * (1 + t) / (1 + 3 * (n - 1) * t - 4 * t * t)
        return Fraction(6, 5) * rho
    kap = Fraction(k, m)
    return 2 * kap + Fraction(6, 5) * (1 - kap) * (1 + 4 * t) / (1 - 4 * t)


def nn_product_closed(m, k, beta):
    """ [D, product measure: an approximation, not a bound] degree-two
    nearest-neighbour shell quotient f = Y_S + beta Z_nn, y = a - 1/4. """
    Ein = 3 / 8 + 9 / 160 * (m - k) * beta ** 2
    Eout = 9 / 160 * ((2 + beta / 2) ** 2 + (m - k - 1) * beta ** 2)
    num = (k * Ein + (m - k) * Eout) / m
    den = 3 / 16 + 9 / 512 * (m - k) * beta ** 2
    return num / den


def nn_product_min(m, k):
    from scipy.optimize import minimize_scalar
    r = minimize_scalar(lambda b: nn_product_closed(m, k, b), bounds=(-3, 1), method='bounded',
                        options=dict(xatol=1e-12))
    return float(r.fun), float(r.x)


def exact_shell_tops():
    """ Exact shell tops, n(1-lambda): n = 8, 16 from the Fourier blocks
    (spectrum.json 'fourier', block top = top of the whole momentum block);
    n = 32 from stage n32 (visible Stab-lumped levels identified by shell). """
    sj = json.load(open(os.path.join(RES, 'spectrum.json')))['fourier']
    out = {}
    for n in (4, 8, 16):
        m = E.m_of(n)
        for p in (0, 1):
            for b in sj[f'n{n}'][f'same_parity{p}']['blocks']:
                tops = [x for x in b['top'] if x < 1 - 1e-9]
                out[(n, b['k'], p)] = n * (1 - tops[0])
    d = load_out() if os.path.exists(OUT) else {}
    if 'n32' in d:
        for r in d['n32']['levels']:
            if r.get('top_of_shell'):
                for p in r['parities']:
                    out[(32, r['k'], p)] = r['n_gap']
    return out


def stage_bounds():
    t0 = time.time()
    tops = exact_shell_tops()
    rows = []
    for m in (2, 3, 4, 5):
        n = 1 << m
        for k in range(m + 1):
            for p in (0, 1):
                d1 = deg1_closed(m, k, p)
                d1n, _ = shell_quotient(m, k, p, 1)
                nn, rnn = shell_quotient(m, k, p, 'nn') if k < m else (float(d1), 1)
                full, rf = shell_quotient(m, k, p, 2)
                ex = tops.get((n, k, p))
                mf = 6 / 5 + 4 * k / (5 * m)
                row = dict(m=m, n=n, k=k, parity=p, mean_field=mf,
                           deg1_closed=float(d1), deg1_numeric=d1n,
                           deg1_closed_vs_numeric=abs(float(d1) - d1n),
                           deg2_nn=nn, deg2_nn_dim=rnn, deg2_all=full, deg2_all_dim=rf,
                           exact_top=ex,
                           ok=(None if ex is None else
                               bool(float(d1) >= ex - 1e-9 and nn >= ex - 1e-9
                                    and (full is None or full >= ex - 1e-9))))
                rows.append(row)
                print('m=%d k=%d p=%d  mf=%.4f  deg1=%.5f  nn=%.5f  all=%s  exact=%s  ok=%s' % (
                    m, k, p, mf, float(d1), nn, 'None' if full is None else '%.5f' % full,
                    'None' if ex is None else '%.5f' % ex, row['ok']))
    # product-measure nn closed form and its large-m deficit
    asym = []
    for m in (5, 10, 20, 50, 100, 200, 1000):
        for kap in (0.0, 0.2, 0.4, 0.6, 0.8):
            k = int(round(kap * m))
            v, b = nn_product_min(m, k)
            mf = 6 / 5 + 4 * k / (5 * m)
            lead = 12 / 25 * (1 - k / m) / (1 - 2 * k / (5 * m))
            asym.append(dict(m=m, k=k, kappa=k / m, min=v, beta=b,
                             m_deficit=m * (mf - v), leading=lead))
    for a in asym:
        if a['m'] in (5, 50, 1000):
            print('prod nn m=%d k=%d  m*deficit=%.4f  leading (12/25)(1-k)/(1-2k/5)=%.4f' % (
                a['m'], a['k'], a['m_deficit'], a['leading']))
    merge('bounds', dict(rows=rows, product_nn_asymptotics=asym,
                         note='deg1_closed is [D] (exact rational); deg2 numbers are '
                              'parity-exact Rayleigh quotients (float, exchangeable '
                              'moments), hence rigorous upper bounds on the gap of the '
                              'momentum block (same S, same class); exact_top n<=16 = '
                              'Fourier block top, n=32 = identified visible shell top',
                         wall_s=time.time() - t0))


# ================================================================== STAGE n32
def shell_bound_table(rows, m=5):
    """ {(m, k): max over parities of the parity-exact degree-2 nearest-neighbour bound} for the
    rows of stage bounds at this m.  (F-hc-53: this was a dict comprehension over rows with
    `max(deg2_nn, deg2_nn)`, the max of one value, keyed by (m, k) so that the parity listed last
    overwrote the other.)  The max over parities is the lenient choice for a level of unknown
    parity: a shell is excluded as host of the level only if NEITHER parity block can have
    the level as its top.  At m = 5 the two parities differ by <= 1e-7, so no identification
    moves. """
    R = {}
    for r in rows:
        if r['m'] == m:
            key = (r['m'], r['k'])
            R[key] = max(R.get(key, float('-inf')), r['deg2_nn'])
    return R


def pair_modes(lam, tol=1e-6):
    """ Group the recorded modes (descending) into levels: consecutive modes closer than `tol` are
    one level (an even/odd pair), every other mode is a level of its own.  Every mode lands in
    exactly one level, INCLUDING an unpaired last mode (F-hc-53: the loop was
    `while j < len(lam) - 1`, which exited before appending the last mode when it was unpaired, so
    mode 12 of the n = 32 mixed record, the odd member of the shell-0 second level, was missing
    from `levels` and from the diag model). """
    pairs, j = [], 0
    while j < len(lam):
        if j + 1 < len(lam) and lam[j] - lam[j + 1] < tol:
            pairs.append((j, j + 1))
            j += 2
        else:
            pairs.append((j,))
            j += 1
    assert sorted(i for p in pairs for i in p) == list(range(len(lam)))
    return pairs


def stage_n32():
    """ Identify the n = 32 visible mixed levels with shells, read their
    weights, and test the diag ladder sum against the exact diag curve. """
    t0 = time.time()
    n, m = 32, 5
    mx = json.load(open(os.path.join(RES, 'lumped_stab_n32_mixed.json')))
    so = json.load(open(os.path.join(RES, 'lumped_stab_n32_same_odd.json')))
    au = json.load(open(os.path.join(RES, 'lumped_aut_n32.json')))
    b = load_out()['bounds']['rows']
    R = shell_bound_table(b, 5)
    sp_ = mx['spec']
    lam = np.array(sp_['top'])
    cret = np.array(sp_['c_return'])
    cdg = np.array(sp_['c_diag'])
    aut_e = au['spec']['even']['top']
    aut_o = au['spec']['odd']['top']
    odd_set = so['spec']['top']
    levels = []
    # pairs by consecutive closeness (< 1e-6); every recorded mode is in exactly one level
    pairs = pair_modes(lam)
    # identification
    k_of = {}
    for p in pairs:
        L = lam[p[0]]
        g = n * (1 - L)
        if min(abs(L - x) for x in aut_e[:2] + aut_o[:2]) < 1e-9:
            k_of[p] = 0                     # Aut-invariant = momentum 0
        else:
            # every shell k whose degree-2 bound is below g cannot have this as top
            allowed = [k for k in range(1, m + 1) if R[(5, k)] >= g - 1e-9]
            k_of[p] = allowed[0] if allowed else None
    seen = set()
    for p in pairs:
        k = k_of[p]
        top = k not in seen
        seen.add(k)
        L = lam[p[0]]
        par = []
        for jj in p:
            par.append(1 if min(abs(lam[jj] - x) for x in odd_set) < 1e-9 else 0)
        if len(p) == 2 and par == [1, 1]:
            par = [0, 1] if abs(lam[p[0]] - lam[p[1]]) > 1e-12 else par
        levels.append(dict(members=list(p), lam=[float(lam[jj]) for jj in p],
                           n_gap=float(n * (1 - L)), k=k, top_of_shell=top,
                           parities=sorted(set(par)) if len(p) == 1 else [0, 1],
                           c_ret=float(cret[list(p)].sum()),
                           c_diag=float(cdg[list(p)].sum()),
                           theta=float(cret[list(p)].sum() * n / comb(m, k)) if k is not None else None,
                           splitting=float(lam[p[0]] - lam[p[-1]]),
                           mean_field=6 / 5 + 4 * k / (5 * m) if k is not None else None))
    # shell m: exact eigenvalue 1 - 2/n (prop:bipartite), weight exactly 1/n
    # (theta_m = 1: Y_S is itself the eigenvector, so it carries the whole
    # shell weight C(m,m)/n = 1/n; checked at n = 8, 16 by stage shells)
    pib = 3.0 / (4.0 ** n - 1)
    levels.append(dict(members=[], lam=[1 - 2 / n], n_gap=2.0, k=m, top_of_shell=True,
                       parities=[0, 1], c_ret=1 / n, c_diag=1 / n / pib, theta=1.0,
                       splitting=0.0, mean_field=2.0,
                       note='[D] exact eigenvalue and weight; not in the recorded top 12'))
    for r in levels:
        print('k=%s top=%s n(1-l)=%.5f mf=%s c_ret=%.5f theta=%s split=%.2e' % (
            r['k'], r['top_of_shell'], r['n_gap'],
            None if r['mean_field'] is None else '%.4f' % r['mean_field'], r['c_ret'],
            None if r['theta'] is None else '%.4f' % r['theta'], r['splitting']))
    # diag ladder sum vs exact diag curve
    cur = mx['curve']['curve']
    T = np.array(cur['T'], float)
    dg = np.array(cur['diag'])
    model = np.zeros_like(T)
    for r in levels:
        for jj, L in zip(r['members'] or [None], r['lam']):
            c = cdg[jj] if jj is not None else r['c_diag']
            model += c * L ** T
    rel_err = np.abs(model / dg - 1)
    # the same member-resolved sum beyond the recorded curve (T to 2000)
    Tx = np.arange(1, 2001, dtype=float)
    mx_ = np.zeros_like(Tx)
    for r in levels:
        for jj, L in zip(r['members'] or [None], r['lam']):
            c = cdg[jj] if jj is not None else r['c_diag']
            mx_ += c * L ** Tx
    out = dict(levels=levels,
               identification='k=0: equal to the Aut-invariant tops of lumped_aut_n32 '
                              '(even/odd) to 1e-9; k>=1: lowest shell whose parity-exact '
                              'degree-2 bound (stage bounds) is >= the level, i.e. the '
                              'bounds exclude every lower shell; the ladder order and the '
                              'weights C(m,k) theta / n then fix it; k=m: prop:bipartite',
               diag_model=dict(T_reach_model={str(e): depth_to_reach(T, model, e) for e in (1e-1, 1e-2, 1e-3)},
                               T_reach_model_extended={str(e): depth_to_reach(Tx, mx_, e) for e in (1e-3, 1e-6)},
                               T_reach_exact={str(e): depth_to_reach(T, dg, e) for e in (1e-1, 1e-2, 1e-3)},
                               rel_err_T100=float(rel_err[99]), rel_err_T300=float(rel_err[299]),
                               rel_err_T1000=float(rel_err[999]), rel_err_max_T_ge_300=float(rel_err[299:].max())),
               wall_s=time.time() - t0)
    print(out['diag_model'])
    merge('n32', out)


# ============================================================== STAGE second
def stage_second(n=16, Ts=(100, 205, 322)):
    """ How the k >= 1 shells enter L1: exact excess L1(w_0 + s w_h) - L1(w_0)
    as a function of the scale s (w_h = shells 1..m), n = 8, 16.  A linear
    ladder sum would give excess ~ |s|; sign mixing inside translation orbits
    gives 0 below a threshold and ~ s^2 in a Gaussian (continuum) regime. """
    t0 = time.time()
    m = E.m_of(n)
    chain, bz = mixed_stab_chain(n)
    Nn = 1 << n
    live = np.flatnonzero(chain.reps != Nn - 1)
    M = chain.M.tocsr()[live][:, live].toarray()
    Pi = chain.pi_mass[live].astype(float)
    Pi = Pi / Pi.sum()
    bo = int(np.flatnonzero(chain.reps[live] == bz)[0])
    Hm = shell_operator(chain).tocsr()[live][:, live].toarray()
    d = np.sqrt(Pi)
    S = (d[:, None] * M) / d[None, :]
    S = (S + S.T) / 2
    Sh = (d[:, None] * Hm) / d[None, :]
    Sh = (Sh + Sh.T) / 2
    hv, hV = np.linalg.eigh(Sh)
    x = -Pi.copy()
    x[bo] += 1.0
    x = x / d
    B0 = hV[:, np.abs(hv - m) < 1e-8]
    x0 = B0 @ (B0.T @ x)
    xh = x - x0
    res = {}
    try:
        pairs = load_out()['shells'][f'n{n}']['top_pairs']
        lin = ([p['theta'] for p in pairs] + [1.0],
               [float(np.mean(p['lam'])) for p in pairs] + [1 - 2 / n])
    except KeyError:
        lin = None
    cur0, curh = x0.copy(), xh.copy()
    T = 0
    for Tt in sorted(Ts):
        while T < Tt:
            cur0 = S @ cur0
            curh = S @ curh
            T += 1
        w0 = cur0 * d
        wh = curh * d
        L0 = np.abs(w0).sum()
        row = {}
        for s in (0.25, 0.5, 1.0, 2.0, 4.0):
            row[str(s)] = float(np.abs(w0 + s * wh).sum() / L0 - 1)
        # rho_h = L1(w_h)/L1(w_0): by the triangle inequality the excess at
        # scale s is <= s rho_h (prop:hcsymlb(iv)) [D]
        rho = float(np.abs(wh).sum() / L0)
        row['L1_h_over_L1_0'] = rho
        row['triangle_ok'] = bool(all(row[str(s)] <= s * rho + 1e-12
                                      for s in (0.25, 0.5, 1.0, 2.0, 4.0)))
        # prop:hcsymlb(iii): sum_a sign(w_0) w_h = 0 (orbit sums of w_h vanish,
        # sign(w_0) is constant on orbits).  Masses on Stab orbits = label sums.
        row['sign_identity_rel'] = float(np.sign(w0) @ wh / np.abs(wh).sum())
        # exact flip-set form of the excess: L1(w)-L1(w_0) = 2 sum_F |w| + sum_Z |w_h|,
        # F = {w w_0 < 0}, Z = {w_0 = 0}
        w = w0 + wh
        flip = 2 * np.abs(w[(w * w0) < 0]).sum() + np.abs(wh[w0 == 0]).sum()
        row['flip_formula_resid'] = float(abs(np.abs(w).sum() - L0 - flip) / L0)
        # the linear ladder's relative excess at this T (exact theta_k, lam_k)
        if lin is not None:
            row['lin_ladder_Delta'] = float(sum(comb(m, k) * lin[0][k] / lin[0][0]
                                                * (lin[1][k] / lin[1][0]) ** Tt
                                                for k in range(1, m + 1)))
        res[str(Tt)] = row
        print(n, Tt, row)
    merge(f'second_order_n{n}', dict(n=n, route='exact: Stab-lumped mixed chain, shell '
                                     'projection by H', excess_rel_vs_scale=res,
                                     wall_s=time.time() - t0))


# ============================================================== STAGE general
def _dense_label_kernel(n, edges, sector):
    N = 1 << n
    ek = K.edge_kernel(Q, sector)
    Km = np.zeros((N, N))
    for b in range(N):
        for (i, j) in edges:
            pi_, pj = n - 1 - i, n - 1 - j
            row = (((b >> pi_) & 1) << 1) | ((b >> pj) & 1)
            base = b & ~((1 << pi_) | (1 << pj))
            for col in range(4):
                w = ek[row, col]
                if w:
                    a = base | ((col >> 1) << pi_) | ((col & 1) << pj)
                    Km[b, a] += w / len(edges)
    return Km


def stage_general():
    """ [V] for the theory/gap_upper_bound.tex note: on several d-regular
    graphs (not only Q_m), (i) the parity-exact quotient of f = sum_i phi_i a_i
    for every Laplacian eigenvector phi orthogonal to 1 equals
    l/d + (6/5)(1 - l/(2d))(1+4t)/(1-4t); (ii) the mixed kernel restricted to
    the weight-one Pauli labels has eigenvalues 1 - (6/5 + 2l/(5d))/n. """
    import itertools
    graphs = {}
    graphs['C8'] = [(i, (i + 1) % 8) for i in range(8)]
    graphs['K6'] = list(itertools.combinations(range(6), 2))
    graphs['Q3'] = E.edges(8)
    outer = [(i, (i + 1) % 5) for i in range(5)]
    inner = [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    spokes = [(i, 5 + i) for i in range(5)]
    graphs['Petersen'] = outer + inner + spokes
    res = {}
    for name, es in graphs.items():
        es = [tuple(sorted(e)) for e in es]
        n = 1 + max(max(e) for e in es)
        A = np.zeros((n, n))
        for i, j in es:
            A[i, j] = A[j, i] = 1
        deg = A.sum(1)
        assert np.all(deg == deg[0])
        dd = float(deg[0])
        lv, LV = np.linalg.eigh(np.diag(deg) - A)
        N = 1 << n
        site_bits = np.array([[(a >> (n - 1 - i)) & 1 for i in range(n)] for a in range(N)], float)
        Ks = _dense_label_kernel(n, es, 'same')
        err1 = 0.0
        for P in (0, 1):
            pi = K.stationary(n, Q, 'same', P)
            t = (1.0 if P == 0 else -1.0) * 2.0 ** -n
            for j in range(1, n):
                f = site_bits @ LV[:, j]
                mu = (pi * f).sum()
                var = (pi * (f - mu) ** 2).sum()
                Kf = Ks @ f
                dir_ = (pi * f * (f - Kf)).sum()
                val = n * dir_ / var
                cf = lv[j] / dd + 1.2 * (1 - lv[j] / (2 * dd)) * (1 + 4 * t) / (1 - 4 * t)
                err1 = max(err1, abs(val - cf))
        Km = _dense_label_kernel(n, es, 'mixed')
        w1 = [N - 1 - (1 << (n - 1 - i)) for i in range(n)]     # single-zero labels
        sub = Km[np.ix_(w1, w1)]
        ev = np.sort(np.linalg.eigvalsh((sub + sub.T) / 2))[::-1]
        pred = np.sort(1 - (1.2 + 0.4 * lv / dd) / n)[::-1]
        err2 = float(np.abs(ev - pred).max())
        res[name] = dict(n=n, d=dd, max_err_deg1_closed_form=err1, max_err_trap_spectrum=err2,
                         laplacian=lv.round(6).tolist())
        print(name, n, dd, 'deg1 err %.1e' % err1, 'trap err %.1e' % err2)
    merge('general_regular_graphs', res)


# ================================================================ STAGE model
def stage_model():
    """ Depth predictions vs exact, n = 8, 16, 32 (1e-3, 1e-6).
      exact            full curve (n<=16 Stab-lumped; n=32 lumped_stab JSON)
      shell0           k >= 1 dropped: Aut-invariant part alone (exact)
      lin_ladder       the linear ladder sum (coordinator's lead), on L1:
                       L1_0(T) [1 + sum_k C(m,k) theta_k/theta_0 (lam_k/lam_0)^T]
      rss_ladder       second-order law with the per-shell tunnelling slopes
                       b_k = delta_k A_mem,k / lam_k (n <= 16, parameter-free):
                       L1_0(T) sqrt(1 + sum_k (b_k/b_0)^2 (lam_k/lam_0)^(2T))
      diag_ladder      (1/(n pi_b)) sum_k C(m,k) theta_k lam_k^T, one rate per
                       shell (pair mean), exact theta_k and lam_k
      diag_mf          same with lam_k = lam_0 - (4k/(5m))/n (mean-field
                       spacing), theta_k = theta_0
    """
    d = load_out()
    sh = d['shells']
    aut = d['aut_shell0']
    out = {}
    for n in (8, 16, 32):
        m = E.m_of(n)
        pib = 3.0 / (4.0 ** n - 1)
        rec = {}
        if n <= 16:
            s = sh[f'n{n}']
            pairs = s['top_pairs']
            ex = {e: dict(L1=s['T_reach'][e]['L1_cum'][-1], diag=s['T_reach'][e]['diag_cum'][-1])
                  for e in ('0.001', '1e-06')}
            s0 = {e: dict(L1=s['T_reach'][e]['L1_cum'][0], diag=s['T_reach'][e]['diag_cum'][0])
                  for e in ('0.001', '1e-06')}
            th = [p['theta'] for p in pairs] + [1.0]
            lk = [float(np.mean(p['lam'])) for p in pairs] + [1 - 2 / n]
            bk = [p['b_tunnel'] for p in pairs] + [0.0]
        else:
            mx = json.load(open(os.path.join(RES, 'lumped_stab_n32_mixed.json')))
            tr = mx['curve']['T_reach']
            ex = {'0.001': dict(L1=tr['L1']['0.001'], diag=tr['diag']['0.001']),
                  '1e-06': dict(L1=tr['L1']['1e-06'], diag=None)}
            a = aut['n32']['T_reach']
            s0 = {e: dict(L1=a[e]['L1_0'], diag=a[e]['diag_0']) for e in ('0.001', '1e-06')}
            lv = [r for r in d['n32']['levels'] if r['top_of_shell']]
            lv.sort(key=lambda r: r['k'])
            th = [r['theta'] for r in lv]
            lk = [float(np.mean(r['lam'])) for r in lv]
            bk = None
        if f'n{n}' in aut:
            A = aut[f'n{n}']
            T0 = np.array(A['T'], float)
            L10 = np.array(A['L1_0'])
        else:                                   # n = 8: shell-0 curve of stage shells (stride 1)
            c = sh[f'n{n}']['curves']
            T0 = np.array(c['T'], float)
            L10 = np.array(c['L1'][0])
        # linear ladder on L1
        fac = 1 + sum(comb(m, k) * th[k] / th[0] * (lk[k] / lk[0]) ** T0 for k in range(1, m + 1))
        lin = {e: depth_to_reach(T0, L10 * fac, float(e)) for e in ('0.001', '1e-06')}
        rss = None
        if bk is not None:
            f2 = np.sqrt(1 + sum((bk[k] / bk[0]) ** 2 * (lk[k] / lk[0]) ** (2 * T0)
                                 for k in range(1, m)))
            rss = {e: depth_to_reach(T0, L10 * f2, float(e)) for e in ('0.001', '1e-06')}
        # diag ladder (one rate per shell)
        Tg = np.arange(1, 4 * n * n)
        dl = sum(comb(m, k) * th[k] * lk[k] ** Tg for k in range(m + 1)) / (n * pib)
        g0 = n * (1 - lk[0])
        dmf = sum(comb(m, k) * th[0] * lk[0] ** Tg * np.exp(-(4 * k / (5 * m)) * Tg / n)
                  for k in range(m + 1)) / (n * pib)
        # member-resolved exact modes (top 39 at n <= 16; top 12 + shell m at n = 32)
        if n <= 16:
            dmodes = sum(r['c_diag'] * r['lam'] ** Tg for r in sh[f'n{n}']['top'])
        else:
            dmodes = None
            for r in d['n32']['levels']:
                pass
        d0 = th[0] * lk[0] ** Tg / (n * pib)
        dm = ({e: depth_to_reach(Tg, dmodes, float(e)) for e in ('0.001', '1e-06')}
              if dmodes is not None else
              d['n32']['diag_model']['T_reach_model_extended'])
        rec = dict(exact=ex, shell0=s0, lin_ladder_L1=lin, rss_ladder_L1=rss,
                   diag_exact_modes=dm,
                   diag_ladder={e: depth_to_reach(Tg, dl, float(e)) for e in ('0.001', '1e-06')},
                   diag_mf={e: depth_to_reach(Tg, dmf, float(e)) for e in ('0.001', '1e-06')},
                   diag_shell0_onerate={e: depth_to_reach(Tg, d0, float(e)) for e in ('0.001', '1e-06')},
                   theta=th, lam_shell=lk, b_tunnel=bk,
                   rho1_at_TL1=(lk[1] / lk[0]) ** ex['0.001']['L1'])
        out[f'n{n}'] = rec
        print(f'n={n}', json.dumps({k: v for k, v in rec.items() if k not in ('theta', 'lam_shell', 'b_tunnel')}, default=float))
    merge('model', out)


# ============================================================== STAGE order
def stage_order(r=1.2, pb=0.5):
    """ The proposed strong-additive form inside its own model (RSS law,
    geometric per-momentum ratio beta^2, mean-field spacing 4k/(5m), b(n) =
    n^pb, T_0 dropped) -- a check of ARITHMETIC, not of the hypercube:
        ln eps = -r tau + pb ln n + ln(n tau) + (m/2) ln(1 + beta2 e^{-8 tau/(5m)}),
    tau = T/n.  Path A (n -> inf at fixed eps): T/n = K ln n + [ln ln n +
    ln(1/eps) + O(1)]/(r + h), K = (1+pb+q)/r, q = (1/2)log2(1 + beta2 x),
    x = 2^{-8K/5}, h = (4/5)(1 - 2^{-2q}).  Path B (eps -> 0 at fixed n): the
    ladder factor -> 1, slope 1/r, q absent.  Also: T(1e-3)/(n ln n) measured. """
    from scipy.optimize import brentq
    out = dict(model='ln eps = -r tau + pb ln n + ln(n tau) + (m/2) ln(1+beta2 e^{-8tau/(5m)})',
               r=r, pb=pb, pathA={}, pathB={})
    for beta2 in (0.094, 0.23, 1.0):
        K = (1 + pb) / r
        for _ in range(200):                      # self-consistent K, q
            q = 0.5 * np.log2(1 + beta2 * 2 ** (-8 * K / 5))
            K = (1 + pb + q) / r
        h = 0.8 * (1 - 2 ** (-2 * q))
        rows = []
        for m in (10, 20, 40, 80, 160, 320):
            ln_n = m * np.log(2)

            def f(tau, le):
                return (-r * tau + pb * ln_n + ln_n + np.log(tau)
                        + 0.5 * m * np.log1p(beta2 * np.exp(-8 * tau / (5 * m))) - le)
            T = {e: brentq(f, 1e-3, 100 * ln_n + 100, args=(np.log(e),))
                 for e in (1e-3, 1e-6, 1e-9)}
            slopeA = (T[1e-9] - T[1e-3]) / np.log(1e6)
            # path B at this m: deep in eps
            TB = {e: brentq(f, 1e-3, 1e4 * ln_n + 1e4, args=(np.log(e),))
                  for e in (1e-200, 1e-206)}
            slopeB = (TB[1e-206] - TB[1e-200]) / np.log(1e6)
            rows.append(dict(m=m, T_over_nlnn_1e3=T[1e-3] / ln_n, slope_pathA=slopeA,
                             slope_pathB=slopeB, q_ln_n=q * ln_n))
        out['pathA'][str(beta2)] = dict(K=K, q=q, h=h, inv_r=1 / r, inv_r_plus_h=1 / (r + h),
                                        m_threshold_q_ln_n_eq_1=2 / np.log1p(beta2 * 2 ** (-8 * K / 5)),
                                        rows=rows)
        print(f'beta2={beta2}: K={K:.4f} q={q:.4f} 1/r={1/r:.4f} 1/(r+h)={1/(r+h):.4f}')
        for rw in rows:
            print('   ', {k: round(v, 4) for k, v in rw.items()})
    # measured: where the n <= 32 points sit
    d = load_out()['model']
    out['measured_T_over_nlnn_1e3'] = {k: d[k]['exact']['0.001']['L1'] / (int(k[1:]) * np.log(int(k[1:])))
                                       for k in ('n8', 'n16', 'n32')}
    print(out['measured_T_over_nlnn_1e3'])
    merge('order_of_limits', out)


# ============================================= STAGE aut: shell 0 alone, n = 32
# The shell-0 part of the single-zero deviation row is P_0(e_b) - pi, P_0 the
# translation average: it is Aut(Q_m)-invariant (mass 1 spread evenly over the
# n weight-1 Pauli labels).  So it propagates EXACTLY on the Aut-lumped MIXED
# chain, whose orbits are the union of the even and odd same-sign Aut orbits
# already enumerated by lumped_aut.py (results/lumped_aut/n*_p*_reps.npz).
# The chain is built here (lumped_aut builds same-sign chains only) with the
# same canonicaliser, in row chunks so the peak RSS stays ~1 GB.
AUT_WORK = os.path.join(RES, 'ladder_aut')


def _aut_reps(n):
    from families.graphs.hypercube import lumped_aut as LA
    rs, ss = [], []
    for p in (0, 1):
        r, s, ng = LA.load_reps(n, p)
        rs.append(r)
        ss.append(s)
    reps = np.concatenate(rs)
    stab = np.concatenate(ss)
    o = np.argsort(reps)
    reps, stab = reps[o], stab[o]
    full = (1 << n) - 1
    keep = reps != full                       # all-ones (identity) is absorbing
    return reps[keep], stab[keep], ng


def _aut_rows_numba():
    from numba import njit, prange
    from families.graphs.hypercube.lumped_aut import _canon

    @njit(parallel=True, cache=False)
    def rows_chunk(lo, hi, reps, tab, mi, mj, kern, cols, vals, miss):
        N = reps.shape[0]
        Ne = mi.shape[0]
        W = cols.shape[1]
        ng = tab.shape[2]
        for ii in prange(hi - lo):
            i = lo + ii
            acc = np.empty(ng, dtype=np.uint32)
            r = reps[i]
            stay = 0.0
            slot = 1
            for e in range(Ne):
                bi = 1 if (r & mi[e]) != 0 else 0
                bj = 1 if (r & mj[e]) != 0 else 0
                c = 2 * bi + bj
                base = r & ~(mi[e] | mj[e])
                for col in range(4):
                    w = kern[c, col]
                    if w == 0.0:
                        continue
                    if col == c:
                        stay += w / Ne
                        continue
                    t = base
                    if (col >> 1) & 1:
                        t |= mi[e]
                    if col & 1:
                        t |= mj[e]
                    ct = np.int64(_canon(t, tab, acc))
                    k = np.searchsorted(reps, ct)
                    if k >= N or reps[k] != ct:
                        miss[ii] += 1
                        k = i
                    cols[ii, slot] = k
                    vals[ii, slot] = w / Ne
                    slot += 1
            cols[ii, 0] = i
            vals[ii, 0] = stay
            for s in range(slot, W):
                cols[ii, s] = i
                vals[ii, s] = 0.0
    return rows_chunk


def stage_aut_build(n, part, nparts):
    """ Rows [part*N/nparts, (part+1)*N/nparts) of the Aut-lumped mixed chain. """
    from families.graphs.hypercube import lumped_aut as LA
    t0 = time.time()
    os.makedirs(AUT_WORK, exist_ok=True)
    G = LA.group(n)
    tab = LA.build_tables(G, n)
    reps, stab, ng = _aut_reps(n)
    N = len(reps)
    kern = np.ascontiguousarray(K.edge_kernel(Q, 'mixed'), dtype=float)
    es = E.edges(n)
    mi = np.array([1 << (n - 1 - i) for i, j in es], dtype=np.int64)
    mj = np.array([1 << (n - 1 - j) for i, j in es], dtype=np.int64)
    W = 1 + len(es) * 2
    rows_chunk = _aut_rows_numba()
    bounds = np.linspace(0, N, nparts + 1).astype(np.int64)
    lo, hi = int(bounds[part]), int(bounds[part + 1])
    pieces = []
    CH = 100_000
    for a in range(lo, hi, CH):
        b = min(hi, a + CH)
        cols = np.zeros((b - a, W), dtype=np.int64)
        vals = np.zeros((b - a, W))
        miss = np.zeros(b - a, dtype=np.int64)
        rows_chunk(a, b, reps, tab, mi, mj, kern, cols, vals, miss)
        assert int(miss.sum()) == 0, 'target outside the listed orbits'
        rr = np.repeat(np.arange(b - a), W)
        P = sp.csr_matrix((vals.ravel(), (rr, cols.ravel())), shape=(b - a, N))
        P.sum_duplicates()
        P.eliminate_zeros()
        pieces.append(P)
    P = sp.vstack(pieces).tocsr()
    np.savez(os.path.join(AUT_WORK, f'n{n}_mixed_part{part}of{nparts}.npz'),
             indptr=P.indptr, indices=P.indices.astype(np.int32), data=P.data,
             lo=lo, hi=hi, N=N)
    print(f'n={n} part {part}/{nparts}: rows {lo}..{hi} of {N}, nnz {P.nnz}, '
          f'wall {time.time()-t0:.1f}s')


def _aut_load(n, nparts):
    reps, stab, ng = _aut_reps(n)
    N = len(reps)
    ind, dat, ptr = [], [], [np.zeros(1, dtype=np.int64)]
    off = 0
    for p in range(nparts):
        z = np.load(os.path.join(AUT_WORK, f'n{n}_mixed_part{p}of{nparts}.npz'))
        ind.append(z['indices'])
        dat.append(z['data'])
        ptr.append(z['indptr'][1:].astype(np.int64) + off)
        off += int(z['indptr'][-1])
    M = sp.csr_matrix((np.concatenate(dat), np.concatenate(ind), np.concatenate(ptr)),
                      shape=(N, N))
    w = np.bitwise_count(reps.astype(np.uint64)).astype(float)
    # mixed pi(a) = 3^(#zeros) / (4^n - 1), a != all-ones; orbit size ng/stab
    Pi = (ng / stab.astype(float)) * np.exp((n - w) * np.log(3.0) - np.log(4.0 ** n - 1))
    return reps, stab, ng, M, Pi


def _transpose_matvec():
    from numba import njit, prange

    @njit(parallel=True, cache=False)
    def mv(indptr, indices, data, x, out):
        # out = M^T x computed as rows of MT (CSR of the transpose)
        N = indptr.shape[0] - 1
        for i in prange(N):
            s = 0.0
            for p in range(indptr[i], indptr[i + 1]):
                s += data[p] * x[indices[p]]
            out[i] = s
    return mv


def aut_fingerprint(n, nparts, N, nnz):
    """ What identifies the chain a curve checkpoint was propagated on: n, the number of parts, the
    orbit count N, the stored-entry count nnz and the byte size of every part file.  A part
    rebuilt between two --resume segments (a different build, a half-written file) changes at least
    one of them (F-hc-53 / F-hc-20's shape: nothing used to be stored, so a rebuilt part was
    silently mixed into the continued curve). """
    return dict(n=int(n), nparts=int(nparts), N=int(N), nnz=int(nnz),
                part_sizes=[int(os.path.getsize(os.path.join(AUT_WORK, f'n{n}_mixed_part{p}of{nparts}.npz')))
                            for p in range(nparts)])


def check_ckpt(z, fp):
    """ Refuse to resume from a checkpoint `z` (an open npz) unless its stored fingerprint equals
    `fp`.  A checkpoint without a fingerprint (written before F-hc-53) is refused too: delete it and
    rerun the curve stage without --resume. """
    if 'fp' not in z.files:
        raise ValueError('checkpoint has no chain fingerprint (written before F-hc-53): cannot be '
                         'tied to the current parts; delete it and rerun without --resume')
    saved = json.loads(str(z['fp']))
    if saved != fp:
        diff = {k: (saved.get(k), fp.get(k)) for k in set(saved) | set(fp) if saved.get(k) != fp.get(k)}
        raise ValueError(f'checkpoint was propagated on a different chain (saved, current): {diff}')
    if len(z['L1']) != int(z['T']) or len(z['dg']) != int(z['T']) or len(z['x']) != fp['N']:
        raise ValueError('checkpoint is internally inconsistent (curve length, T and N disagree)')


def stage_aut_curve(n, nparts, tmax=800, stop_l1=1e-7, resume=False, budget_s=110):
    t0 = time.time()
    reps, stab, ng, M, Pi = _aut_load(n, nparts)
    N = len(reps)
    s = Pi.sum()
    Pi = Pi / s
    rowsum = float(np.abs(np.asarray(M.sum(1)).ravel() - 1).max())
    # detailed balance on a sample of entries
    rng = np.random.default_rng(1)
    rows = rng.integers(0, N, 2000)
    db = 0.0
    MT = M.T.tocsr()
    MT.sort_indices()
    M.sort_indices()
    for i in rows:
        jr = M.indices[M.indptr[i]:M.indptr[i + 1]]
        vr = M.data[M.indptr[i]:M.indptr[i + 1]]
        jc = MT.indices[MT.indptr[i]:MT.indptr[i + 1]]
        vc = MT.data[MT.indptr[i]:MT.indptr[i + 1]]
        assert np.array_equal(jr, jc), 'sparsity pattern not symmetric'
        a = Pi[i] * vr
        bb = Pi[jr] * vc
        db = max(db, float((np.abs(a - bb) / np.maximum(a, bb)).max()))
    del M
    # query orbit: the weight-1 Pauli labels = single-zero labels, canonical
    # rep is the smallest label with n-1 ones: (1<<n)-1 - (1<<(n-1))
    q = (1 << n) - 1 - (1 << (n - 1))
    bi = int(np.searchsorted(reps, q))
    assert reps[bi] == q and ng // stab[bi] == n, 'weight-1 orbit not found'
    mv = _transpose_matvec()
    ck = os.path.join(AUT_WORK, f'n{n}_mixed_curve_ckpt.npz')
    fp = aut_fingerprint(n, nparts, N, MT.nnz)
    x = -Pi.copy()
    x[bi] += 1.0
    L1, dg = [], []
    T = 0
    if resume and os.path.exists(ck):
        z = np.load(ck)
        check_ckpt(z, fp)
        x, L1, dg, T = z['x'], z['L1'].tolist(), z['dg'].tolist(), int(z['T'])
    y = np.empty_like(x)
    pib = Pi[bi] / n                      # pi of one label in the orbit
    tl = time.time()
    while T < tmax and time.time() - t0 < budget_s:
        mv(MT.indptr, MT.indices, MT.data, x, y)
        x, y = y, x
        x -= x.sum() * Pi
        T += 1
        L1.append(float(np.abs(x).sum()))
        dg.append(float(abs(x[bi] / n) / pib))
        if L1[-1] < stop_l1 and (dg[-1] < 5e-7 or T >= tmax):
            break
    step_s = (time.time() - tl) / max(1, len(L1))
    np.savez(ck, x=x, L1=np.array(L1), dg=np.array(dg), T=T, fp=json.dumps(fp))
    L1 = np.array(L1)
    dg = np.array(dg)
    Ts = np.arange(1, len(L1) + 1)
    rec = dict(n=n, route='exact: Aut(Q_m)-lumped MIXED chain (orbits = union of the '
               'lumped_aut even/odd reps), shell-0 part of the single-zero row',
               n_orbits=N, nnz=int(MT.nnz), rowsum_err=rowsum, db_rel_sample=db,
               pi_sum_raw_minus_1=float(s - 1),
               T=Ts.tolist(), L1_0=L1.tolist(), diag_0=dg.tolist(),
               T_reach={str(e): dict(L1_0=depth_to_reach(Ts, L1, e),
                                     diag_0=depth_to_reach(Ts, dg, e))
                        for e in (1e-3, 1e-6)},
               wall_s_last_segment=time.time() - t0, T_final=T, step_s_last_segment=step_s)
    d = load_out() if os.path.exists(OUT) else {}
    aut = d.get('aut_shell0', {})
    aut[f'n{n}'] = rec
    merge('aut_shell0', aut)
    print(f'n={n}: N={N} nnz={MT.nnz} rowsum={rowsum:.1e} db={db:.1e} '
          f'T_reach={rec["T_reach"]} T={T} wall={time.time()-t0:.1f}s')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', required=True,
                    choices=('shells', 'bounds', 'n32', 'second', 'model', 'general',
                             'order', 'aut_build', 'aut_curve'))
    ap.add_argument('--ns', type=int, nargs='*')
    ap.add_argument('--n', type=int, default=32)
    ap.add_argument('--part', type=int, default=0)
    ap.add_argument('--nparts', type=int, default=1)
    ap.add_argument('--tmax', type=int, default=800)
    ap.add_argument('--resume', action='store_true')
    a = ap.parse_args()
    if a.stage == 'shells':
        stage_shells(tuple(a.ns) if a.ns else (4, 8, 16))
    elif a.stage == 'bounds':
        stage_bounds()
    elif a.stage == 'n32':
        stage_n32()
    elif a.stage == 'model':
        stage_model()
    elif a.stage == 'general':
        stage_general()
    elif a.stage == 'order':
        stage_order()
    elif a.stage == 'second':
        for nn in (a.ns or (8, 16)):
            stage_second(nn, Ts=(40, 92, 158) if nn == 8 else (100, 205, 322))
    elif a.stage == 'aut_build':
        stage_aut_build(a.n, a.part, a.nparts)
    elif a.stage == 'aut_curve':
        stage_aut_curve(a.n, a.nparts, a.tmax, resume=a.resume)


if __name__ == '__main__':
    main()
