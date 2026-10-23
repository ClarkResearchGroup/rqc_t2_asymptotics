#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Checks for the spectral-gap theory of graphs/hypercube (q = 2, edge_averaged)
and for the shared bound it rests on (theory/gap_upper_bound.tex).

Every number written carries a status and a route:
    exact_rational   Fraction arithmetic, no float.
    exact_float      float64 linear algebra on the exact operator (no
                     truncation, no fit); eigen-residuals recorded.
    approx_product   product-measure (parity-UNconditioned) closed form: an
                     approximation to the parity-exact value, NOT a bound
                     (F-hc-17).  Its error against the exact value is recorded.
    conditional      as stated in the record (n = 32 tops are Aut-invariant
                     tops; class tops only if the class top is Aut-invariant).

OPERATOR.  Built here from the 4x4 kernel, independently of
shared.kernels.apply_layer (the 4x4 matrix itself is pinned equal to
shared.kernels.edge_kernel).  Same-sign q=2 per-edge kernel: an equal pair
(00 or 11) goes to 00 w.p. 9/10 and 11 w.p. 1/10; an unequal pair goes to 01
or 10 w.p. 1/2.  That is the pi-conditional expectation given the rest of the
label and the pair's parity (heat-bath), so each K_e is a pi-orthogonal
projection and an edge average is pi-self-adjoint and PSD.

Mixed sector q=2 (label bit 1 = identity Pauli): a pair other than 11 goes to
00/01/10 w.p. 3/5, 1/5, 1/5; 11 is fixed.  Used only for the degree-1 mixed
formula; everything else goes through prop:mixedparity.

Site convention: site = bit position p of the label integer.  For Q_m the
cube distance between bit positions p, p' is popcount(p ^ p'); this is the
same graph as ensemble.edges (site i = bit n-1-i is the translation by the
all-ones vertex, an automorphism).

STAGES (each well under the 600 s cap; run separately):
    v1      exact rationals: degree-1 trial f = |a| for even / odd / mixed,
            n = 2..400, closed form vs direct binomial sums.
    dense   small graphs (K_2, K_n, C_n, P_n, star, Q_2, Q_3, Q_4, uniform
            perfect matching): exact class tops and the degree-1 bound;
            Q_m trial spaces V1, V2a, V2, V3, Vw (parity-exact) and the squared
            overlap of the top eigenspace with each optimal trial vector.
    n32     the same trial spaces at m = 5 on the cached Aut(Q_5)-lumped chains
            (results/lumped_aut/n32_p{0,1}_*.npz, built by lumped_aut.py).
    w2      exact rationals: the degree-2 weight trial phi_n of thm:gbw2,
            closed form vs the definition, n = 3..400, both classes; sympy
            re-derivation; operator checks (graph independence); the A7
            counterexample of F-hc-29.
    asym    product-measure closed forms (triangle-free d-regular, V2a; Q_m,
            V2) to m = 60, the 1/m deficit coefficient, and the comparison
            with the parity-exact values from `dense` and `n32`.

Usage:  python gap_theory.py --stage {v1,dense,n32,asym,w2}
"""

import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
           'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ.setdefault(_v, '4')

import argparse                                                     # noqa: E402
import datetime                                                     # noqa: E402
import itertools                                                    # noqa: E402
import json                                                         # noqa: E402
import sys                                                          # noqa: E402
import time                                                         # noqa: E402
from fractions import Fraction as Fr                                # noqa: E402
from math import comb                                               # noqa: E402

import numpy as np                                                  # noqa: E402
import scipy.linalg as sla                                          # noqa: E402
import scipy.sparse as sp                                           # noqa: E402
from scipy.sparse.linalg import eigsh                               # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
from shared import kernels as SK                                    # noqa: E402

RESULTS = os.path.join(HERE, 'results')
JSON = os.path.join(RESULTS, 'gap_theory.json')
LUMPED = os.path.join(RESULTS, 'lumped_aut')
SIX5 = 1.2

KS = np.array([[.9, 0, 0, .1], [0, .5, .5, 0], [0, .5, .5, 0], [.9, 0, 0, .1]])
KM = np.array([[.6, .2, .2, 0], [.6, .2, .2, 0], [.6, .2, .2, 0], [0, 0, 0, 1.]])
assert np.allclose(KS, np.asarray(SK.edge_kernel(2, 'same')), atol=1e-15, rtol=0)
assert np.allclose(KM, np.asarray(SK.edge_kernel(2, 'mixed')), atol=1e-15)

# Known exact class tops (task brief; PATTERN 6, 10).  Gates for this module.
KNOWN = {('Q', 2, 0): 0.782843, ('Q', 3, 0): 0.901375, ('Q', 4, 0): 0.9384799196,
         ('Q', 2, 1): 0.7, ('Q', 3, 1): 0.862030, ('Q', 4, 1): 0.9372807753,
         ('Q', 5, 0): 0.966917811228083, ('Q', 5, 1): 0.9669177355175309}


# ------------------------------------------------------------------ helpers
def merge(key, value):
    os.makedirs(RESULTS, exist_ok=True)
    d = {}
    if os.path.exists(JSON):
        with open(JSON) as fh:
            d = json.load(fh)
    d.setdefault('meta', {})
    d['meta'].update(dict(
        family='graphs/hypercube', q=2, layer_rule='edge_averaged',
        script='families/graphs/hypercube/gap_theory.py',
        theory=['families/graphs/hypercube/theory_working_notes.tex',
                'theory/gap_upper_bound.tex'],
        units='n*(1-lambda) and n*mu: linear gap per gate times n (NOT the '
              'summary table log-rate r)',
        updated=datetime.datetime.now().isoformat(timespec='seconds')))
    d[key] = value
    with open(JSON, 'w') as fh:
        json.dump(d, fh, indent=1)


def popcount(x):
    return np.bitwise_count(np.asarray(x, dtype=np.uint64)).astype(np.int64)


def pi_same(n, parity):
    """ pi_P(a) propto 3^(n-|a|) on the parity class, 0 off it. """
    a = np.arange(1 << n)
    w = popcount(a)
    pi = np.where((w & 1) == parity, 3.0 ** (n - w), 0.0)
    return pi / pi.sum()


def pi_mixed(n):
    a = np.arange(1 << n)
    pi = 3.0 ** (n - popcount(a))
    pi[-1] = 0.0
    return pi / pi.sum()


def edge_targets(n, p, pp):
    """ For every label a: pair index 2*bit_p+bit_pp and the 4 relabelled
    states with the pair set to 00, 01, 10, 11. """
    a = np.arange(1 << n)
    bp, bq = (a >> p) & 1, (a >> pp) & 1
    base = a & ~((1 << p) | (1 << pp))
    tg = np.stack([base | ((c >> 1) << p) | ((c & 1) << pp) for c in range(4)], 1)
    return 2 * bp + bq, tg


def layer_sparse(n, edges, kern=KS, weights=None):
    """ Edge-averaged layer sum_e w_e K_e as a sparse 2^n x 2^n row-stochastic
    matrix (rows = from, cols = to). """
    N = 1 << n
    w = np.full(len(edges), 1.0 / len(edges)) if weights is None else weights
    rows, cols, vals = [], [], []
    a = np.arange(N)
    for (p, pp), we in zip(edges, w):
        idx, tg = edge_targets(n, p, pp)
        for c in range(4):
            v = kern[idx, c] * we
            nz = v != 0
            rows.append(a[nz]); cols.append(tg[nz, c]); vals.append(v[nz])
    L = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(N, N))
    L.sum_duplicates()
    return L


def pm_layer_dense(n, kern=KS):
    """ Uniform mixture over all perfect matchings of K_n of the product of the
    matching's (commuting) gates. """
    N = 1 << n

    def matchings(vs):
        if not vs:
            yield []
            return
        v0 = vs[0]
        for k in range(1, len(vs)):
            rest = vs[1:k] + vs[k + 1:]
            for mm in matchings(rest):
                yield [(v0, vs[k])] + mm
    Ms = list(matchings(list(range(n))))
    L = np.zeros((N, N))
    E = {e: layer_sparse(n, [e], kern).toarray() for M in Ms for e in M}
    for M in Ms:
        P = np.eye(N)
        for e in M:
            P = P @ E[e]
        L += P
    return L / len(Ms), len(Ms)


def class_spectrum(L, pi, k=4, dense_max=2048):
    """ Top non-unit eigenvalues (and eigenvectors, in sqrt(pi) coordinates)
    of the pi-symmetrised kernel restricted to supp(pi), unit mode deflated. """
    S = np.flatnonzero(pi > 0)
    s = np.sqrt(pi[S])
    Lc = L[S][:, S] if sp.issparse(L) else L[np.ix_(S, S)]
    if sp.issparse(Lc):
        Sym = sp.diags(s) @ Lc @ sp.diags(1 / s)
        asym = abs(Sym - Sym.T).max()
    else:
        Sym = (s[:, None] * Lc) / s[None, :]
        asym = np.abs(Sym - Sym.T).max()
    top = s / np.linalg.norm(s)
    if len(S) <= dense_max:
        A = Sym.toarray() if sp.issparse(Sym) else Sym
        A = 0.5 * (A + A.T)
        A = A - np.outer(top, top)          # deflate the unit mode
        ev, V = np.linalg.eigh(A)
        o = np.argsort(ev)[::-1][:k]
        ev, V = ev[o], V[:, o]
        res = float(np.max(np.linalg.norm(A @ V - V * ev, axis=0)))
    else:
        A = 0.5 * (Sym + Sym.T)
        from scipy.sparse.linalg import LinearOperator
        op = LinearOperator(A.shape, matvec=lambda x: A @ x - top * (top @ x), dtype=float)
        ev, V = eigsh(op, k=k, which='LA', tol=1e-13, v0=np.random.default_rng(3).standard_normal(len(S)))
        o = np.argsort(ev)[::-1]
        ev, V = ev[o], V[:, o]
        res = float(np.max(np.linalg.norm(A @ V - top[:, None] * (top @ V) - V * ev, axis=0)))
    # A7 guard (F-hc-29).  With the unit mode deflated, ev[0] is lambda_1 only
    # if the unit eigenvalue is simple in the class, i.e. supp(mu) is a
    # connected spanning graph.  Otherwise the class splits and ev[0] = 1.
    assert ev[0] < 1 - 1e-9, f'unit eigenvalue degenerate in class (A7 fails): {ev[0]}'
    return dict(S=S, s=s, ev=ev, V=V, residual=res, asym=float(asym))


def pencil(PhiS, LPhiS, piS, tol=1e-11):
    """ Smallest Rayleigh quotient of <f,(I-L)f>_pi / Var_pi(f) over the span of
    the columns, constants removed.  Returns (mu_min, coefficient vector of the
    optimal CENTRED function, centred basis). """
    w = piS
    mean = w @ PhiS
    Pc = PhiS - mean[None, :]
    LPc = LPhiS - mean[None, :]           # L 1 = 1
    G = Pc.T @ (w[:, None] * Pc)
    D = Pc.T @ (w[:, None] * (Pc - LPc))
    G, D = 0.5 * (G + G.T), 0.5 * (D + D.T)
    g, U = np.linalg.eigh(G)
    keep = g > tol * max(g.max(), 1e-300)
    B = U[:, keep] / np.sqrt(g[keep])[None, :]
    Dr = B.T @ D @ B
    mu, X = np.linalg.eigh(0.5 * (Dr + Dr.T))
    c = B @ X[:, 0]
    return float(mu[0]), c, Pc


def overlap(fS, s, V_top):
    """ Squared L2(pi) overlap of f (centred, on the class) with the span of the
    listed top eigenvectors (sqrt(pi) coordinates). """
    g = s * fS
    g = g / np.linalg.norm(g)
    return float(np.sum((V_top.T @ g) ** 2))


# ------------------------------------------------------------------ stage v1
def v1_closed(n, cls):
    """ n * R(|a|) in exact rationals.  Same sector: (6/5)(1+4t)(1+t)/(1+3(n-1)t
    -4t^2), t = +2^-n (even), -2^-n (odd).  Mixed: (6/5)(4^n-1)/(4^n-1-3n). """
    if cls == 'mixed':
        return Fr(6, 5) * Fr(4 ** n - 1, 4 ** n - 1 - 3 * n)
    t = Fr(1 if cls == 'even' else -1, 2 ** n)
    den = 1 + 3 * (n - 1) * t - 4 * t * t
    if den == 0:
        return None
    return Fr(6, 5) * (1 + 4 * t) * (1 + t) / den


def v1_direct(n, cls):
    """ The same quotient from binomial sums: per edge <f,(I-K_e)f> =
    (9/25) P(a_i=a_j) (same) or (6/25) P(x_e != 00) (mixed); Var by weights. """
    if cls == 'mixed':
        # x = 1 - a: non-identity indicator, pi(x) propto 3^|x|, x != 0
        Z = sum(comb(n, k) * 3 ** k for k in range(1, n + 1))
        Ek = Fr(sum(k * comb(n, k) * 3 ** k for k in range(1, n + 1)), Z)
        Ek2 = Fr(sum(k * k * comb(n, k) * 3 ** k for k in range(1, n + 1)), Z)
        p00 = Fr(sum(comb(n - 2, k) * 3 ** k for k in range(1, n - 1)), Z)
        Edir = Fr(6, 25) * (1 - p00)
    else:
        par = 0 if cls == 'even' else 1
        ks = [k for k in range(n + 1) if k % 2 == par]
        Z = sum(comb(n, k) * 3 ** (n - k) for k in ks)
        Ek = Fr(sum(k * comb(n, k) * 3 ** (n - k) for k in ks), Z)
        Ek2 = Fr(sum(k * k * comb(n, k) * 3 ** (n - k) for k in ks), Z)
        peq = Fr(sum((comb(n - 2, k) + (comb(n - 2, k - 2) if k >= 2 else 0)) * 3 ** (n - k)
                     for k in ks), Z)
        Edir = Fr(9, 25) * peq
    V = Ek2 - Ek * Ek
    return None if V == 0 else n * Edir / V


def stage_v1(nmax=400, nmax_direct=80):
    t0 = time.time()
    out = {'status': 'exact_rational', 'route': 'Fraction arithmetic; closed form '
           'vs direct binomial sums', 'classes': {}}
    for cls in ('even', 'odd', 'mixed'):
        vals, mism, sign = {}, [], {'below': [], 'equal': [], 'above': []}
        for n in range(2, nmax + 1):
            c = v1_closed(n, cls)
            if n <= nmax_direct:
                d = v1_direct(n, cls)
                if c != d:
                    mism.append(n)
            if c is None:
                vals[n] = None
                continue
            if n <= 40 or n in (64, 100, 128, 256, 399, 400):
                vals[n] = float(c)
            sign['below' if c < Fr(6, 5) else 'equal' if c == Fr(6, 5) else 'above'].append(n)
        out['classes'][cls] = dict(
            n_times_R1=vals,
            closed_equals_direct_for_n_le=nmax_direct, mismatches=mism,
            n_below_6_5=[min(sign['below']), max(sign['below'])] if sign['below'] else [],
            n_count_below=len(sign['below']),
            n_equal_6_5=sign['equal'], n_above_6_5_list=sign['above'][:12],
            n_count_above=len(sign['above']))
    # odd excess vs the first-order form (3n-8) 2^-n
    ex = {}
    for n in (4, 8, 16, 32, 64):
        c = v1_closed(n, 'odd')
        ex[n] = dict(excess=float(c / Fr(6, 5) - 1), first_order=(3 * n - 8) / 2.0 ** n)
    out['odd_excess_vs_(3n-8)2^-n'] = ex
    out['wall_s'] = time.time() - t0
    merge('v1', out)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != 'n_times_R1'}
                      for k, v in out['classes'].items()}, indent=1))
    print('n=3..8 odd', [round(out['classes']['odd']['n_times_R1'][n], 4) for n in range(3, 9)])


# --------------------------------------------------------------- graph zoo
def graph_edges(name, n):
    if name == 'K':
        return list(itertools.combinations(range(n), 2))
    if name == 'C':
        return [(i, (i + 1) % n) for i in range(n)]
    if name == 'P':
        return [(i, i + 1) for i in range(n - 1)]
    if name == 'star':
        return [(0, i) for i in range(1, n)]
    if name == 'Q':
        return [(p, pp) for p in range(n) for pp in range(p + 1, n)
                if bin(p ^ pp).count('1') == 1]
    raise ValueError(name)


def top_record(L, pi, n, k=4, dense_max=2048):
    sp_ = class_spectrum(L, pi, k=k, dense_max=dense_max)
    lam = float(sp_['ev'][0])
    return dict(lambda1=lam, n_gap=n * (1 - lam), top4=[float(x) for x in sp_['ev']],
                residual=sp_['residual'], asym=sp_['asym']), sp_


def degree1_quotient(L, pi, n):
    f = popcount(np.arange(1 << n)).astype(float)
    S = pi > 0
    mu, _, _ = pencil(f[S][:, None], (L @ f)[S][:, None], pi[S])
    return n * mu


# ---------------------------------------------------- Q_m trial functions
def cube_pairs(n):
    m = n.bit_length() - 1
    return {d: [(p, pp) for p in range(n) for pp in range(p + 1, n)
                if bin(p ^ pp).count('1') == d] for d in range(1, m + 1)}


def cube_triple_types(n):
    types = {}
    for tr in itertools.combinations(range(n), 3):
        u, v, w = tr
        key = tuple(sorted((bin(u ^ v).count('1'), bin(u ^ w).count('1'),
                            bin(v ^ w).count('1'))))
        types.setdefault(key, []).append(tr)
    return types


def cube_features(labels, n, with_triples=True):
    """ Aut(Q_m)-invariant basis functions on integer labels: k = |a|,
    S_d = sum over pairs at cube distance d of a_p a_p', triple-type sums
    T_{d1,d2,d3}, and weight indicators. """
    labels = np.asarray(labels, dtype=np.int64)
    bits = ((labels[:, None] >> np.arange(n)[None, :]) & 1).astype(np.float64)
    k = bits.sum(1)
    feats = {'k': k}
    for d, prs in cube_pairs(n).items():
        A = np.zeros((n, n))
        for p, pp in prs:
            A[p, pp] = A[pp, p] = 1
        feats[f'S{d}'] = 0.5 * np.einsum('ij,ij->i', bits, bits @ A)
    if with_triples:
        bb = bits.astype(np.uint8)
        for key, trs in sorted(cube_triple_types(n).items()):
            acc = np.zeros(len(labels))
            for u, v, w in trs:
                acc += bb[:, u] & bb[:, v] & bb[:, w]
            feats['T%d%d%d' % key] = acc
    for w in range(n + 1):
        feats[f'w{w}'] = (k == w).astype(float)
    return feats


SPACES = {
    'V1': lambda f, m: ['k'],
    'V2a': lambda f, m: ['k', 'S1'],
    'V2': lambda f, m: ['k'] + [f'S{d}' for d in range(1, m + 1)],
    'V3': lambda f, m: ['k'] + [f'S{d}' for d in range(1, m + 1)] + sorted(x for x in f if x[0] == 'T'),
    'Vw': lambda f, m: sorted((x for x in f if x[0] == 'w'), key=lambda s: int(s[1:])),
}


def trial_table(feats, Lapply, piS, m, n, s=None, Vtop=None):
    out = {}
    for name, sel in SPACES.items():
        cols = sel(feats, m)
        Phi = np.stack([feats[c] for c in cols], 1)
        LPhi = Lapply(Phi)
        mu, c, Pc = pencil(Phi, LPhi, piS)
        rec = dict(n_mu=n * mu, dim=len(cols))
        if Vtop is not None:
            rec['overlap_top'] = overlap(Pc @ c, s, Vtop)
        out[name] = rec
    return out


def stage_dense():
    t0 = time.time()
    res = {'status': 'exact_float', 'route': 'dense/sparse operator built from the '
           '4x4 kernel in this script; eigh (class <= 2048) or eigsh tol 1e-13',
           'graphs': {}, 'hypercube_trials': {}, 'perfect_matching': {}}
    # (1) zoo: class tops and degree-1 bound
    zoo = [('K', 2)] + [('K', n) for n in range(3, 9)] + [('C', n) for n in (4, 6, 8, 10)] \
        + [('P', n) for n in (4, 6, 8, 10)] + [('star', n) for n in (4, 6, 8, 10)] \
        + [('Q', 4), ('Q', 8)]
    for name, n in zoo:
        E = graph_edges(name, n)
        L = layer_sparse(n, E)
        rec = {}
        for cls, par in (('even', 0), ('odd', 1)):
            pi = pi_same(n, par)
            r, _ = top_record(L, pi, n)
            r['n_R1_operator'] = degree1_quotient(L, pi, n) if n >= 3 else None
            c = v1_closed(n, cls)
            r['n_R1_closed'] = float(c) if c is not None else None
            r['bound_holds'] = (r['n_gap'] <= (r['n_R1_closed'] or np.inf) + 1e-10)
            r['n_gap_le_6_5'] = bool(r['n_gap'] <= SIX5 + 1e-10)
            rec[cls] = r
        if n <= 10:
            Lm = layer_sparse(n, E, KM)
            pim = pi_mixed(n)
            r, _ = top_record(Lm, pim, n)
            f = n - popcount(np.arange(1 << n)).astype(float)
            S = pim > 0
            mu, _, _ = pencil(f[S][:, None], (Lm @ f)[S][:, None], pim[S])
            r['n_R1_operator'] = n * mu
            r['n_R1_closed'] = float(v1_closed(n, 'mixed'))
            r['equals_max_even_odd'] = abs(r['lambda1'] - max(rec['even']['lambda1'],
                                                              rec['odd']['lambda1']))
            rec['mixed'] = r
        res['graphs'][f'{name}{n}'] = rec
        print(name, n, {c: round(v['n_gap'], 5) for c, v in rec.items()},
              'R1 even', rec['even']['n_R1_closed'], flush=True)

    # (1b) 1 - 2/n on regular bipartite graphs: f = sum_i chi(i) a_i is an
    # exact eigenvector in every class (gap_upper_bound.tex, prop:bipartite)
    bip = {}
    for name, n in (('Q', 4), ('Q', 8), ('Q', 16), ('C', 6), ('C', 8), ('C', 10)):
        E = graph_edges(name, n)
        L = layer_sparse(n, E)
        chi = np.array([(-1) ** bin(p).count('1') if name == 'Q' else (-1) ** p
                        for p in range(n)], dtype=float)
        a = np.arange(1 << n)
        f = (((a[:, None] >> np.arange(n)[None, :]) & 1) * chi[None, :]).sum(1)
        r = {}
        for cls, par in (('even', 0), ('odd', 1), ('mixed', None)):
            if par is None:
                if n > 10:
                    continue
                Lm, pi = layer_sparse(n, E, KM), pi_mixed(n)
                g = Lm @ f
            else:
                pi = pi_same(n, par)
                g = L @ f
            S = pi > 0
            r[cls] = dict(residual=float(np.abs(g[S] - (1 - 2 / n) * f[S]).max()),
                          mean=float(pi[S] @ f[S]))
        bip[f'{name}{n}'] = r
    res['bipartite_1_minus_2_over_n'] = bip
    print('bipartite', {k: max(v['residual'] for v in r.values()) for k, r in bip.items()})

    # (2) uniform perfect matching (commuting gates, g = n/2 per layer)
    for n in (4, 6, 8):
        L, nM = pm_layer_dense(n)
        rec = {'n_matchings': nM, 'g': n // 2}
        for cls, par in (('even', 0), ('odd', 1)):
            pi = pi_same(n, par)
            r, _ = top_record(L, pi, n)
            r['one_minus_lambda1'] = 1 - r['lambda1']
            r['bound_g_R1'] = (n // 2) * float(v1_closed(n, cls)) / n
            r['bound_holds'] = bool(r['one_minus_lambda1'] <= r['bound_g_R1'] + 1e-12)
            rec[cls] = r
        res['perfect_matching'][f'n{n}'] = rec
        print('PM', n, {c: (round(rec[c]['one_minus_lambda1'], 5), round(rec[c]['bound_g_R1'], 5))
                        for c in ('even', 'odd')}, flush=True)

    # (3) Q_m trial spaces, parity-exact, m = 2, 3, 4
    for m in (2, 3, 4):
        n = 1 << m
        E = graph_edges('Q', n)
        L = layer_sparse(n, E)
        feats_all = cube_features(np.arange(1 << n), n)
        rec = {}
        for cls, par in (('even', 0), ('odd', 1)):
            pi = pi_same(n, par)
            r, spc = top_record(L, pi, n, k=6, dense_max=2048)
            gate = KNOWN[('Q', m, par)]
            r['known_top'] = gate
            r['matches_known'] = abs(r['lambda1'] - gate) < 5e-7
            ev = spc['ev']
            top_idx = np.flatnonzero(np.abs(ev - ev[0]) < 1e-9)
            r['top_multiplicity_in_listed'] = int(len(top_idx))
            S = spc['S']
            feats = {k: v[S] for k, v in feats_all.items()}

            def Lapply(Phi, L=L, S=S, N=1 << n):
                full = np.zeros((N, Phi.shape[1]))
                full[S] = Phi
                return (L @ full)[S]
            r['trials'] = trial_table(feats, Lapply, pi[S], m, n, spc['s'],
                                      spc['V'][:, top_idx])
            rec[cls] = r
        res['hypercube_trials'][f'm{m}'] = rec
        print('Q', m, {c: (round(rec[c]['n_gap'], 4),
                           {k: round(v['n_mu'], 4) for k, v in rec[c]['trials'].items()})
                       for c in rec}, flush=True)
    res['wall_s'] = time.time() - t0
    merge('dense', res)


# ------------------------------------------------------------------ stage n32
def stage_n32(parities=(0, 1)):
    t0 = time.time()
    n, m = 32, 5
    out = json.load(open(JSON)).get('n32', {}) if os.path.exists(JSON) else {}
    out.update(status='exact_float (bounds: unconditional upper bounds on the class '
               'gap; tops: Aut-invariant tops, class tops only conditionally, F-hc-13)',
               route='cached Aut(Q_5)-lumped chains results/lumped_aut/n32_p*_{reps,chain}.npz '
                     '(lumped_aut.py); Pi recomputed here from 3^(n-|rep|) and orbit sizes')
    for par in parities:
        t1 = time.time()
        z = np.load(os.path.join(LUMPED, f'n32_p{par}_reps.npz'))
        reps, stab, ng = z['reps'].astype(np.int64), z['stab'].astype(np.int64), int(z['ng'])
        zc = np.load(os.path.join(LUMPED, f'n32_p{par}_chain.npz'))
        N = len(reps)
        M = sp.csr_matrix((zc['data'], zc['indices'], zc['indptr']), shape=(N, N))
        wt = popcount(reps)
        size = ng / stab.astype(float)
        raw = size * 3.0 ** (n - wt)
        Ztrue = (4.0 ** n + (1 if par == 0 else -1) * 2.0 ** n) / 2
        Pi = raw / raw.sum()
        gates = dict(orbit_count=int(N), sum_orbit_sizes_over_2pow31=float(size.sum() / 2 ** 31),
                     Z_rel_err=float(raw.sum() / Ztrue - 1),
                     row_sum_err=float(np.abs(np.asarray(M.sum(1)).ravel() - 1).max()))
        Dg = sp.diags(Pi) @ M
        gates['detailed_balance'] = float(abs(Dg - Dg.T).max())
        s = np.sqrt(Pi)
        Sym = sp.diags(s) @ M @ sp.diags(1 / s)
        Sym = 0.5 * (Sym + Sym.T)
        top = s / np.linalg.norm(s)
        from scipy.sparse.linalg import LinearOperator
        op = LinearOperator(Sym.shape, matvec=lambda x: Sym @ x - top * (top @ x), dtype=float)
        ev, V = eigsh(op, k=3, which='LA', tol=1e-13,
                      v0=np.random.default_rng(5).standard_normal(N))
        o = np.argsort(ev)[::-1]
        ev, V = ev[o], V[:, o]
        resid = float(np.linalg.norm(Sym @ V[:, 0] - top * (top @ V[:, 0]) - ev[0] * V[:, 0]))
        lam = float(ev[0])
        feats = cube_features(reps, n)

        def Lapply(Phi):
            return M @ Phi
        trials = trial_table(feats, Lapply, Pi, m, n, s, V[:, :1])
        out[f'p{par}'] = dict(
            aut_invariant_top=lam, n_gap=n * (1 - lam), top3=[float(x) for x in ev],
            eig_residual=resid, known_top=KNOWN[('Q', 5, par)],
            matches_known=abs(lam - KNOWN[('Q', 5, par)]) < 1e-11,
            gates=gates, trials=trials, n_triple_types=sum(1 for k in feats if k[0] == 'T'),
            wall_s=time.time() - t1)
        print('n32 p', par, round(n * (1 - lam), 6), gates,
              {k: (round(v['n_mu'], 5), round(v['overlap_top'], 4)) for k, v in trials.items()},
              flush=True)
        del M, Sym, Dg, zc
    out['wall_s'] = time.time() - t0
    merge('n32', out)


# ----------------------------------------------------------------- stage asym
def v2a_regular(d, tau_d=0.0, b=None):
    """ Product-measure n*R for f = sum y + beta sum_E y_i y_j on a d-regular
    graph with tau_d = mean number of triangles per edge (uniform edge layer):
        n R = (9/160)[(2 + beta/2)^2 + (d - 1 - t/4) beta^2]
              / [3/16 + (9/512) d beta^2].
    Minimised over beta in closed form (2x2 generalized eigenproblem). """
    A = (9 / 160) * np.array([[4.0, 1.0], [1.0, 0.25 + (d - 1 - tau_d / 4)]])
    B = np.array([[3 / 16, 0.0], [0.0, 9 * d / 512]])
    return float(sla.eigh(A, B, eigvals_only=True)[0])


def v2_cube(m):
    """ Product-measure n*mu for V2 = span{sum y, P_1..P_m} on Q_m:
    E = (9/160)(2a+b1/2)^2 + (27/1280) sum_w C(m-1,w)(b_w+b_{w+1})^2
        + (9/256) sum_w C(m-1,w)(b_w-b_{w+1})^2,   w = 1..m-1, b_{m+1} = 0;
    n Var = (3/16) a^2 + (9/512) sum_d C(m,d) b_d^2. """
    r = m + 1
    A = np.zeros((r, r))
    v = np.zeros(r); v[0], v[1] = 2.0, 0.5
    A += (9 / 160) * np.outer(v, v)
    for w in range(1, m):
        e = np.zeros(r); e[w] = 1.0; e[w + 1] = 1.0
        A += (27 / 1280) * comb(m - 1, w) * np.outer(e, e)
        e = np.zeros(r); e[w] = 1.0; e[w + 1] = -1.0
        A += (9 / 256) * comb(m - 1, w) * np.outer(e, e)
    B = np.diag([3 / 16] + [(9 / 512) * comb(m, d) for d in range(1, m + 1)])
    return float(sla.eigh(A, B, eigvals_only=True)[0])


def weight_chain_gap(n, parity):
    """ n * (1 - top non-unit eigenvalue) of the K_n weight chain (the
    S_n-invariant sector of one parity class): from weight k, a uniform pair
    is 00 w.p. C(n-k,2)/C(n,2) -> k+2 w.p. 1/10, and 11 w.p. C(k,2)/C(n,2)
    -> k-2 w.p. 9/10.  By exchangeability of pi_P this is ALSO the Vw bound
    of every graph and every edge distribution with connected spanning
    support (A7; gap_upper_bound.tex thm:gbweight). """
    ks = np.arange(parity, n + 1, 2, dtype=float)
    N = len(ks)
    if N < 2:
        return None
    E = n * (n - 1) / 2.0
    up = 0.1 * (n - ks) * (n - ks - 1) / 2.0 / E       # 0 at the top state
    dn = 0.9 * ks * (ks - 1) / 2.0 / E                  # 0 at k = 0, 1
    # reversible birth-death chain: symmetrise without pi (pi underflows at
    # large n): off-diagonal sqrt(P[i,i+1] P[i+1,i]); the top eigenvalue is
    # the unit mode, the second is lambda_1 of the sector.
    off = np.sqrt(up[:-1] * dn[1:])
    ev = sla.eigh_tridiagonal(1 - up - dn, off, eigvals_only=True,
                              select='i', select_range=(N - 2, N - 1))
    ev = np.sort(ev)[::-1]
    assert abs(ev[0] - 1) < 1e-12, ev[0]
    return n * (1 - float(ev[1]))


def stage_asym():
    t0 = time.time()
    d0 = json.load(open(JSON)) if os.path.exists(JSON) else {}
    out = {'status': 'approx_product (closed forms are product-measure: '
           'approximations to the parity-exact bounds, not bounds themselves)'}
    # weight chain = Vw on every graph; K_n class top = weight chain?
    wc = {}
    for n in list(range(3, 9)) + [16, 32, 64, 128, 1024]:
        r = {}
        for cls, par in (('even', 0), ('odd', 1)):
            w = weight_chain_gap(n, par)
            r[cls] = dict(n_gap_weight_chain=w)
            if w is not None and cls == 'even':
                r[cls]['minus_(6/5-4/(5n))'] = w - (SIX5 - 0.8 / n)
            g = d0.get('dense', {}).get('graphs', {}).get(f'K{n}')
            if g:
                r[cls]['K_n_class_top_n_gap'] = g[cls]['n_gap']
                r[cls]['K_n_top_is_Sn_invariant'] = bool(abs(g[cls]['n_gap'] - w) < 1e-9)
            m = n.bit_length() - 1
            if (1 << m) == n and 2 <= m <= 5:
                src = (d0.get('dense', {}).get('hypercube_trials', {}).get(f'm{m}', {}).get(cls)
                       if m <= 4 else d0.get('n32', {}).get(f'p{par}'))
                if src:
                    r[cls]['hypercube_Vw'] = src['trials']['Vw']['n_mu']
                    r[cls]['Vw_equals_weight_chain'] = bool(abs(src['trials']['Vw']['n_mu'] - w) < 1e-8)
        wc[n] = r
    out['weight_chain'] = {'status': 'exact_float (eigh_tridiagonal of the birth-death chain)',
                           'rows': wc}
    # F-hc-28: scan of the weight chain in both classes.  For n >= 9 the odd
    # value is < 6/5 (thm:gbw2 proves it; this is the numerical cross-check).
    scan_n = list(range(3, 3001)) + [4096, 8192]
    sc = {}
    for cls, par in (('even', 0), ('odd', 1)):
        v = {n: weight_chain_gap(n, par) for n in scan_n}
        ge9 = {n: x for n, x in v.items() if n >= 9}
        nmin, nmax = min(ge9, key=ge9.get), max(ge9, key=ge9.get)
        sc[cls] = dict(
            n_above_6_5=[n for n, x in v.items() if x > SIX5 + 1e-12],
            n_equal_6_5_within_1e_12=[n for n, x in v.items() if abs(x - SIX5) <= 1e-12],
            min_over_n_ge_9=dict(n=nmin, value=ge9[nmin]),
            max_over_n_ge_9=dict(n=nmax, value=ge9[nmax]),
            values_n3_to_20={n: v[n] for n in range(3, 21)},
            n_times_6_5_minus_wc={n: n * (SIX5 - v[n]) for n in (100, 1000, 3000, 4096, 8192)})
    out['weight_chain_scan'] = {
        'status': 'exact_float (eigh_tridiagonal, top two eigenvalues; no fit)',
        'n_range': '3..3000, 4096, 8192', 'classes': sc}
    print('scan', json.dumps({c: {k: x for k, x in r.items() if k != 'values_n3_to_20'}
                              for c, r in sc.items()}, indent=1))
    print(json.dumps(wc, indent=0)[:3000])
    rows = {}
    for m in list(range(2, 21)) + [30, 40, 60, 100, 200]:
        a, b = v2a_regular(m), v2_cube(m) if m <= 60 else None
        rows[m] = dict(V2a=a, V2=b, m_deficit_V2a=m * (SIX5 - a),
                       m_deficit_V2=(m * (SIX5 - b) if b is not None else None),
                       m2_gap_V2a_minus_V2=(m * m * (a - b) if b is not None else None))
    out['cube_product_forms'] = rows
    # 1/d expansion check: d*(6/5 - V2a) -> 12/(25 - 10 tau)
    out['deficit_coefficient'] = {
        'formula': 'd*(6/5 - nR_V2a) -> 12/(25 - 10 tau), tau = triangles per edge / d',
        'tau0_d1e6': 1e6 * (SIX5 - v2a_regular(1e6, 0.0)),
        'tau1_d1e6': 1e6 * (SIX5 - v2a_regular(1e6, 1e6 - 1)),
        'tau0_pred': 12 / 25, 'tau1_pred': 12 / 15}
    # complete graph: d = n-1, triangles per edge n-2; compare with complete's
    # n(1-lambda1) = 6/5 - 4/(5n) + O(n^-2) (families/graphs/complete README 1)
    out['complete_check'] = {n: dict(V2a_product=v2a_regular(n - 1, n - 2),
                                     complete_two_term=SIX5 - 0.8 / n)
                             for n in (8, 32, 128, 1024, 8192)}
    # product vs parity-exact (F-hc-17)
    cmp_ = {}
    ex = {}
    if 'dense' in d0:
        for m in (2, 3, 4):
            ex[m] = d0['dense']['hypercube_trials'][f'm{m}']
    if 'n32' in d0:
        ex[5] = {('even' if p == 'p0' else 'odd'): dict(
            n_gap=d0['n32'][p]['n_gap'], trials=d0['n32'][p]['trials'])
            for p in ('p0', 'p1') if p in d0['n32']}
    for m, rec in ex.items():
        c = {'product_V2a': v2a_regular(m), 'product_V2': v2_cube(m)}
        for cls, r in rec.items():
            c[cls] = dict(exact_gap=r['n_gap'], parity_exact_V2a=r['trials']['V2a']['n_mu'],
                          parity_exact_V2=r['trials']['V2']['n_mu'],
                          product_minus_exact_V2a=c['product_V2a'] - r['trials']['V2a']['n_mu'],
                          product_minus_exact_V2=c['product_V2'] - r['trials']['V2']['n_mu'],
                          product_V2a_is_bound=bool(c['product_V2a'] >= r['n_gap']),
                          product_V2_is_bound=bool(c['product_V2'] >= r['n_gap']),
                          m_deficit_exact=m * (SIX5 - r['n_gap']),
                          m_deficit_V3=m * (SIX5 - r['trials']['V3']['n_mu']))
        cmp_[m] = c
    out['product_vs_parity_exact'] = cmp_
    out['wall_s'] = time.time() - t0
    merge('asym', out)
    for m in (2, 3, 4, 5, 10, 20, 60):
        print(m, {k: (round(v, 5) if v is not None else None) for k, v in rows[m].items()})
    print(json.dumps(out['deficit_coefficient'], indent=1))
    print(json.dumps(out['complete_check'], indent=1))
    print(json.dumps(cmp_, indent=1))


# ----------------------------------------------- stage w2 (thm:gbw2, F-hc-28)
def w2_NV(n, t):
    """ thm:gbw2 closed form.  phi_n(k) = k - (4/(5n)) k(k-1), k = |a|:
        6/5 - n R_P(phi_n) = (2/5) N(n,t) / V(n,t),
        Var_P(phi_n) = V / (400 n (1+t)^2),  t = +2^-n even, -2^-n odd. """
    N = (18 * (3 * n + 11) + 81 * (12 * n**3 - 76 * n**2 + 161 * n - 122) * t
         - 72 * (81 * n**2 - 180 * n + 140) * t * t)
    V = (3 * (9 * n**2 + 18 * n - 2) + 81 * (n - 1) * (4 * n**2 - 9 * n + 6) * t
         - 12 * (81 * n**2 - 96 * n + 40) * t * t)
    return N, V


def w2_direct(n, par):
    """ n R_P(phi_n) from the DEFINITION, in exact rationals: per edge
    E[Var(f | sigma_e)] = (9/100) [p00(k) (phi(k+2)-phi(k))^2
    + p11(k) (phi(k)-phi(k-2))^2], p00 = (n-k)(n-k-1)/(n(n-1)),
    p11 = k(k-1)/(n(n-1)) (exchangeability); no detailed-balance step. """
    b = Fr(-4, 5 * n)
    phi = lambda k: k + b * k * (k - 1)
    ks = [k for k in range(n + 1) if k % 2 == par]
    w = {k: comb(n, k) * 3 ** (n - k) for k in ks}
    Z = sum(w.values())
    E1 = Fr(sum(w[k] * phi(k) for k in ks), Z)
    E2 = Fr(sum(w[k] * phi(k) ** 2 for k in ks), Z)
    nn1 = n * (n - 1)
    Edir = Fr(9, 100) * Fr(1, Z) * sum(
        w[k] * (Fr((n - k) * (n - k - 1), nn1) * (phi(k + 2) - phi(k)) ** 2
                + Fr(k * (k - 1), nn1) * (phi(k) - phi(k - 2)) ** 2) for k in ks)
    return n * Edir / (E2 - E1 * E1), E2 - E1 * E1


def w2_symbolic():
    """ Re-derive N and V with sympy from the falling-factorial moments
    pi_P[(k)_j] = (n)_j (4^-j + t (-2)^-j) / (1+t).  Returns True/False, or
    None if sympy is unavailable. """
    try:
        import sympy as S
    except ImportError:
        return None
    n, t, k = S.symbols('n t k')

    def ff(x, j):
        r = 1
        for i in range(j):
            r *= (x - i)
        return r

    def E(poly):
        P = S.Poly(S.expand(poly), k)
        tot = 0
        for (r,), c in P.terms():
            for j in range(r + 1):
                tot += c * S.functions.combinatorial.numbers.stirling(r, j) * ff(n, j) * (
                    S.Rational(1, 4) ** j + t * S.Rational(-1, 2) ** j)
        return tot / (1 + t)
    phi = k - S.Rational(4, 5) / n * k * (k - 1)
    dphi = S.expand(phi.subs(k, k + 2) - phi)
    nE = E((n - k) * (n - k - 1) * dphi ** 2) / (10 * (n - 1))
    Var = E(phi ** 2) - E(phi) ** 2
    Nh, Vh = w2_NV(n, t)
    okV = S.simplify(Var - Vh / (400 * n * (1 + t) ** 2)) == 0
    okD = S.simplify(S.Rational(6, 5) * Var - nE - Nh / (1000 * n * (1 + t) ** 2)) == 0
    return bool(okV and okD)


def stage_w2(nmax=400):
    t0 = time.time()
    out = {'status': 'exact_rational (closed form vs the definition, Fraction '
           'arithmetic) + exact_float (operator checks)', 'classes': {}}
    out['sympy_rederivation_matches'] = w2_symbolic()
    for cls, par in (('even', 0), ('odd', 1)):
        mism, below, equal, above, vals = [], [], [], [], {}
        for n in range(3, nmax + 1):
            t = Fr(1 if par == 0 else -1, 2 ** n)
            N, V = w2_NV(n, t)
            closed = Fr(6, 5) - Fr(2, 5) * N / V
            d, var = w2_direct(n, par)
            if d != closed or var != V / (400 * n * (1 + t) ** 2):
                mism.append(n)
            (below if N > 0 else equal if N == 0 else above).append(n)
            if n <= 20 or n in (64, 128, 256, 400):
                vals[n] = dict(n_R=float(closed), N=float(N))
        out['classes'][cls] = dict(
            closed_equals_definition_n=[3, nmax], mismatches=mism,
            n_below_6_5=[min(below), max(below)] if below else [], n_count_below=len(below),
            n_equal_6_5=equal, n_above_6_5=above, values=vals)
    # the analytic tail used in the proof: odd, n >= 11:
    # N >= 18(3n+11) - 972 n^3 2^-n - 5832 n^2 4^-n
    tail = {n: float(18 * (3 * n + 11) - Fr(972 * n ** 3, 2 ** n) - Fr(5832 * n ** 2, 4 ** n))
            for n in range(8, 16)}
    out['odd_tail_lower_bound_on_N'] = tail
    # operator checks: graph independence of n R(phi_n), and exact top <= it
    ops = {}
    rng = np.random.default_rng(7)
    cases = [('K', 9), ('C', 9), ('P', 10), ('star', 11), ('K', 12), ('Q', 16)]
    for name, n in cases:
        edges = graph_edges(name, n)
        wts = None
        L = layer_sparse(n, edges, weights=wts)
        k = popcount(np.arange(1 << n)).astype(float)
        phi = k - 0.8 / n * k * (k - 1)
        rec = {}
        for cls, par in (('even', 0), ('odd', 1)):
            pi = pi_same(n, par)
            S_ = pi > 0
            mu, _, _ = pencil(phi[S_][:, None], (L @ phi)[S_][:, None], pi[S_])
            t = Fr(1 if par == 0 else -1, 2 ** n)
            N, V = w2_NV(n, t)
            closed = float(Fr(6, 5) - Fr(2, 5) * N / V)
            r = dict(n_R_operator=n * mu, n_R_closed=closed, diff=n * mu - closed)
            if n <= 12:
                tr, _ = top_record(L, pi, n, k=2)
                r['exact_n_gap'] = tr['n_gap']
                r['exact_le_trial'] = bool(tr['n_gap'] <= n * mu + 1e-10)
            rec[cls] = r
        ops[f'{name}{n}'] = rec
    # a non-uniform mu on a connected graph (random weights on C_10 + chords)
    n = 10
    edges = graph_edges('C', n) + [(0, 5), (2, 7), (1, 4)]
    wts = rng.random(len(edges)); wts /= wts.sum()
    L = layer_sparse(n, edges, weights=wts)
    k = popcount(np.arange(1 << n)).astype(float)
    phi = k - 0.8 / n * k * (k - 1)
    rec = {}
    for cls, par in (('even', 0), ('odd', 1)):
        pi = pi_same(n, par)
        S_ = pi > 0
        mu, _, _ = pencil(phi[S_][:, None], (L @ phi)[S_][:, None], pi[S_])
        N, V = w2_NV(n, Fr(1 if par == 0 else -1, 2 ** n))
        rec[cls] = dict(n_R_operator=n * mu, diff=n * mu - float(Fr(6, 5) - Fr(2, 5) * N / V))
    ops['C10+chords_random_mu'] = rec
    out['operator_checks'] = {'status': 'exact_float', 'rows': ops}
    # F-hc-29: A7 is needed.  n = 4, mu uniform on the matching {01, 23}.
    n = 4
    L = layer_sparse(n, [(0, 1), (2, 3)]).toarray()
    cx = {}
    for cls, par in (('even', 0), ('odd', 1)):
        pi = pi_same(n, par)
        S_ = np.flatnonzero(pi > 0)
        s = np.sqrt(pi[S_])
        A = (s[:, None] * L[np.ix_(S_, S_)]) / s[None, :]
        ev = np.sort(np.linalg.eigvalsh(0.5 * (A + A.T)))[::-1]
        nonunit = float(ev[ev < 1 - 1e-9][0])
        cx[cls] = dict(unit_multiplicity=int(np.sum(ev > 1 - 1e-9)),
                       n_R_deg1=float(v1_closed(n, cls)),
                       n_gap_largest_nonunit=n * (1 - nonunit))
    out['A7_counterexample_n4_matching'] = cx
    out['wall_s'] = time.time() - t0
    merge('w2', out)
    print(json.dumps({c: {k: v for k, v in r.items() if k != 'values'}
                      for c, r in out['classes'].items()}, indent=1))
    print('sympy', out['sympy_rederivation_matches'])
    print('odd values', {n: round(v['n_R'], 6) for n, v in out['classes']['odd']['values'].items()})
    print('tail', tail)
    print(json.dumps(ops, indent=1))
    print(json.dumps(cx, indent=1))
    print('wall', out['wall_s'])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', required=True, choices=['v1', 'dense', 'n32', 'asym', 'w2'])
    ap.add_argument('--parity', type=int, default=None)
    a = ap.parse_args()
    if a.stage == 'v1':
        stage_v1()
    elif a.stage == 'dense':
        stage_dense()
    elif a.stage == 'n32':
        stage_n32((0, 1) if a.parity is None else (a.parity,))
    elif a.stage == 'w2':
        stage_w2()
    else:
        stage_asym()


if __name__ == '__main__':
    main()
