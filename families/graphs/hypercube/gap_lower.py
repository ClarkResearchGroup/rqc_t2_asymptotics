#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Checks for the spectral-gap LOWER bounds of theory/gap_lower_bound.tex and of
families/graphs/hypercube/theory_working_notes.tex sec:hclower.

Every number written carries a status and a route:
    exact_rational  Fraction arithmetic, no float.
    exact_float     float64 linear algebra on the exact operator (no truncation,
                    no fit); residuals or comparisons recorded.
    certified       a two-sided or one-sided bound obtained by evaluating a
                    positive test function on EVERY state (Collatz-Wielandt);
                    rigorous up to float64 round-off in that evaluation.
    formal          a formal 1/d expansion (order-by-order identity, remainder
                    not bounded); the identity itself is checked here.
    conditional     as stated in the record.

THE WALSH FORM.  Z_A = prod_{i in A} (-1)^{a_i}, A a subset of sites.  With
eta = q/(q^2+1), per-edge conditional expectation K_e gives
    K_e Z_A = Z_A                           if |A cap e| is 0 or 2,
    K_e Z_A = eta (Z_{A minus i} + Z_{A plus j})   if A cap e = {i}, e = {i,j}.
So K is block triangular with blocks {1, Z} (eigenvalue 1, twice) and W_T on the
proper non-empty subsets, entrywise >= 0.  Hence the non-unit spectrum of K IS
spec(W_T), and lambda_1 is a Perron root.

OPERATOR.  The check of the Walsh form uses a dense kernel built from
shared.kernels.edge_kernel, not from the formula above: comparing W_T against a
K built from the same line would certify the line (theory/README.md, "A check
can certify a line of code").

STAGES (each under the 600 s cap; run separately):
    walsh    spec(W_T) = non-unit spec(K), dense, q = 2, 3, many graphs and layer
             rules; rho(W_T) = even top; Aut-invariance of the even top vector;
             Q_4 by sparse W_T.
    iso      isoperimetric birth-death chain J: Q_m to m = 24, cycle, path, K_n,
             star; constants c_J; fixed-degree tree profiles.
    series   the 1/d expansion: J_infinity solution at every q (rationals), the
             first and second order eigenfunctions as residual scalings on
             explicit sets, K_n, the quasi-random triangle formula.
    bounds   the closed-form sub- and super-solutions: the identity for S(A),
             exhaustive sign checks, Theorems' conditions, certified R_m.
    cluster  Aut-orbits of all subsets of size <= W on Q_m; truncated Perron
             (rigorous upper bound on R_m) and the hybrid certificate (rigorous
             lower bound on R_m); series comparison.  Its upper side is the
             phi-basis Rayleigh-Ritz column (F-hc-58): a compression of H to orbit
             sums of phi_S, tighter than the truncated Perron root; also the
             estimate of the m^-3 coefficient and the seeded cover recursion.
    cover    lead (A): the subcube recursion; K_n by K_{n-1}, where Chebyshev is
             a constant factor too weak and Bessel closes it.
    phi      lead (B): the Pauli-product basis, non-negativity, Collatz-Wielandt
             algebra on low weight.
    scan     lead (D): the degree-scan graphs against the J bound and the
             closed-form upper bound.
    general  thm:gliso and cor:glmincut on random irregular graphs, random edge
             weights, q = 2, 3, 5.
    cg       prop:glspec: the closed-form Rayleigh quotient against a dense K, the
             bound on the scan graphs, and c(G) against phi-Ritz and exact chains
             on K_n, Q_m, K_{d,d}, H(2,k), Paley (F-hc-56).
    chains   exact Walsh chains on occupancy vectors of twin cells, no Ritz:
             K_{s,s,s}, K_{s x 4}, C_5[s] (F-hc-64); Lindsey-profile J on H(2,k),
             the other side of the bracket there.
    hetero   prop:glhetero, c(G) is not the coefficient off vertex-transitive
             graphs: closed-form trial on Q_d joined to H(2,k), checked against a
             kernel-built Rayleigh quotient; unconstrained weight <= 2 Ritz on
             actual graphs; the non-transitive cell family where c(G) survives
             (F-hc-62).

Usage:  python gap_lower.py --stage {walsh,iso,series,bounds,cluster,cover,phi,scan,general,cg,chains,hetero}
        (cluster also takes --plan m:W,m:W,... and --ritz-only)
"""

import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
           'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS', 'NUMBA_NUM_THREADS'):
    os.environ.setdefault(_v, '4')

import argparse                                                     # noqa: E402
import datetime                                                     # noqa: E402
import itertools                                                    # noqa: E402
import json                                                         # noqa: E402
import sys                                                          # noqa: E402
import time                                                         # noqa: E402
from fractions import Fraction as Fr                                # noqa: E402
from math import comb, log2                                         # noqa: E402

import numpy as np                                                  # noqa: E402
import scipy.linalg as sla                                          # noqa: E402
import scipy.sparse as sp                                           # noqa: E402
from scipy.sparse.linalg import LinearOperator, eigs, eigsh, splu   # noqa: E402
from scipy.special import gammaln                                   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from shared import kernels as SK                                    # noqa: E402

RESULTS = os.path.join(HERE, 'results')
JSON = os.path.join(RESULTS, 'gap_lower.json')
ETA = 0.4
# exact class tops, imported from results/gap_theory.json (gap_theory.py); the
# m = 5 entries are the Aut-invariant tops of lumped_aut.
TOPS = {2: (0.7828427125, 0.7), 3: (0.9013752194, 0.8620303781),
        4: (0.9384799196, 0.9372807753),
        5: (0.966917811228083, 0.9669177355175309)}


def merge(key, value):
    os.makedirs(RESULTS, exist_ok=True)
    d = {}
    if os.path.exists(JSON):
        with open(JSON) as fh:
            d = json.load(fh)
    d.setdefault('meta', {})
    d['meta'].update(dict(
        family='graphs/hypercube (plus shared-theory checks on other graphs)',
        q=2, layer_rule='edge_averaged unless a record says otherwise',
        script='families/graphs/hypercube/gap_lower.py',
        theory=['theory/gap_lower_bound.tex',
                'families/graphs/hypercube/theory_working_notes.tex sec:hclower'],
        units='R = n(1-lambda): linear gap per gate times n (NOT the summary '
              'table log-rate r)',
        updated=datetime.datetime.now().isoformat(timespec='seconds')))
    d[key] = value
    with open(JSON, 'w') as fh:
        json.dump(d, fh, indent=1, default=float)


def popcount(x):
    return np.bitwise_count(np.asarray(x, dtype=np.uint64)).astype(np.int64)


# ------------------------------------------------------------------ graphs
def g_complete(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def g_cycle(n):
    return [(min(i, (i + 1) % n), max(i, (i + 1) % n)) for i in range(n)]


def g_path(n):
    return [(i, i + 1) for i in range(n - 1)]


def g_star(n):
    return [(0, i) for i in range(1, n)]


def g_cube(m):
    n = 1 << m
    return [(a, a ^ (1 << k)) for a in range(n) for k in range(m)
            if a < a ^ (1 << k)]


def g_petersen():
    return ([(i, (i + 1) % 5) for i in range(5)]
            + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
            + [(i, i + 5) for i in range(5)])


def g_tree(n):
    return [((i - 1) // 2, i) for i in range(1, n)]


# ------------------------------------------------------------------ dense K
def dense_edge(n, e, q=2):
    """ Full 2^n x 2^n single-edge kernel from shared.kernels (row stochastic),
    pair index = 2*a_i + a_j.  It acts on functions by (K f)(a) = sum K(a,b) f(b). """
    Ke = np.asarray(SK.edge_kernel(q, 'same'), dtype=float)
    N = 1 << n
    i, j = e
    P = np.zeros((N, N))
    for a in range(N):
        ai, aj = (a >> i) & 1, (a >> j) & 1
        s = ai * 2 + aj
        base = a & ~(1 << i) & ~(1 << j)
        for t in range(4):
            P[a, base | ((t >> 1) << i) | ((t & 1) << j)] += Ke[s, t]
    return P


def dense_K(n, edges, q=2):
    return sum(dense_edge(n, e, q) for e in edges) / len(edges)


def walsh_edge(n, e, q=2):
    """ Matrix w with K_e Z_A = sum_B w[A,B] Z_B, from the closed form only. """
    eta = q / (q * q + 1)
    N = 1 << n
    i, j = e
    W = np.zeros((N, N))
    for A in range(N):
        ii, jj = (A >> i) & 1, (A >> j) & 1
        if ii == jj:
            W[A, A] = 1.0
        else:
            u, v = (i, j) if ii else (j, i)
            W[A, A & ~(1 << u)] += eta
            W[A, A | (1 << v)] += eta
    return W


def transient(W, n):
    N = 1 << n
    T = list(range(1, N - 1))
    return W[np.ix_(T, T)]


def spec_sorted(M):
    return np.sort(sla.eigvals(M).real)[::-1]


def class_tops(P, n, q):
    N = 1 << n
    par = popcount(np.arange(N)) % 2
    out = []
    for p in (0, 1):
        I = np.where(par == p)[0]
        ev = np.sort(np.abs(sla.eigvals(P[np.ix_(I, I)])))[::-1]
        out.append(float(ev[1]))
    return out


def walsh_sparse(n, edges, keep_unit=False):
    """ W on all 2^n subsets from the closed form of lem:glwalsh, sparse; the block
    W_T on the proper non-empty subsets unless keep_unit. """
    N = 1 << n
    rows, cols, vals = [], [], []
    A = np.arange(N, dtype=np.int64)
    for (i, j) in edges:
        ii, jj = (A >> i) & 1, (A >> j) & 1
        same = np.where(ii == jj)[0]
        rows.append(same), cols.append(same), vals.append(np.ones(len(same)))
        diff = np.where(ii != jj)[0]
        u = np.where(ii[diff] == 1, i, j)
        v = np.where(ii[diff] == 1, j, i)
        rows.extend([diff, diff])
        cols.extend([diff & ~(1 << u), diff | (1 << v)])
        vals.extend([ETA * np.ones(len(diff))] * 2)
    W = sp.csr_matrix((np.concatenate(vals) / len(edges),
                       (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    if keep_unit:
        return W
    keep = np.arange(1, N - 1)
    return W[keep][:, keep]


def R_walsh(n, edges):
    """ n(1 - rho(W_T)) by ARPACK, for connected graphs up to n = 18 or so. """
    vals = eigs(walsh_sparse(n, edges), k=1, which='LM', tol=1e-12, ncv=40,
                return_eigenvectors=False)
    return n * (1 - float(vals[0].real))


def stage_walsh():
    t0 = time.time()
    recs = []
    cases = [('K4', 4, g_complete(4)), ('K6', 6, g_complete(6)),
             ('K8', 8, g_complete(8)), ('C5', 5, g_cycle(5)),
             ('C8', 8, g_cycle(8)), ('P6', 6, g_path(6)),
             ('star7', 7, g_star(7)), ('Q2', 4, g_cube(2)),
             ('Q3', 8, g_cube(3)), ('Petersen', 10, g_petersen()),
             ('tree7', 7, g_tree(7))]
    for q in (2, 3):
        for name, n, edges in cases:
            if n > 8 and q == 3:
                continue
            P = dense_K(n, edges, q)
            W = sum(walsh_edge(n, e, q) for e in edges) / len(edges)
            ev_K = spec_sorted(P)
            ev_W = spec_sorted(transient(W, n))
            e, o = class_tops(P, n, q)
            rec = dict(graph=name, n=n, q=q, rule='edge_averaged',
                       spec_diff=float(np.max(np.abs(ev_K[2:] - ev_W))),
                       rho=float(ev_W[0]), even=e, odd=o,
                       rho_minus_even=float(ev_W[0] - e),
                       status='exact_float')
            recs.append(rec)
            assert rec['spec_diff'] < 1e-10, rec
            assert abs(rec['rho_minus_even']) < 1e-10, rec
            assert o <= e + 1e-12, rec
    # non-self-adjoint and multi-gate layers: every layer is a product of K_e
    prod = []
    for q in (2, 3):
        # brickwork period on C_6: K_odd K_even (not self-adjoint)
        n = 6
        ev = [(0, 1), (2, 3), (4, 5)]
        od = [(1, 2), (3, 4), (0, 5)]
        Ke = np.linalg.multi_dot([dense_edge(n, e, q) for e in ev])
        Ko = np.linalg.multi_dot([dense_edge(n, e, q) for e in od])
        P = Ko @ Ke
        We = np.linalg.multi_dot([walsh_edge(n, e, q) for e in ev])
        Wo = np.linalg.multi_dot([walsh_edge(n, e, q) for e in od])
        # K_a K_b Z_A = K_a (sum wb[A,B] Z_B) = sum wb[A,B] wa[B,C] Z_C
        W = Ke * 0 + We @ Wo
        evK = sla.eigvals(P)
        evW = sla.eigvals(transient(W, n))
        evK = evK[np.argsort(-np.abs(evK))]
        evW = evW[np.argsort(-np.abs(evW))]
        e, o = class_tops(P, n, q)
        prod.append(dict(rule='brickwork period', graph='C6', q=q, n=n,
                         modulus_spec_diff=float(np.max(np.abs(
                             np.abs(evK[2:]) - np.abs(evW)))),
                         rho=float(abs(evW[0])),
                         rho_imag=float(abs(evW[0].imag)), even=e, odd=o,
                         self_adjoint=False, status='exact_float'))
        assert prod[-1]['modulus_spec_diff'] < 1e-9
        assert abs(prod[-1]['rho'] - e) < 1e-9
        # uniform perfect matching on K_4, K_6
        for n in (4, 6):
            def matchings(vs):
                if not vs:
                    yield []
                    return
                a = vs[0]
                for k in range(1, len(vs)):
                    for r in matchings(vs[1:k] + vs[k + 1:]):
                        yield [(a, vs[k])] + r
            ms = list(matchings(list(range(n))))
            P = sum(np.linalg.multi_dot([dense_edge(n, e, q) for e in M])
                    if len(M) > 1 else dense_edge(n, M[0], q) for M in ms) / len(ms)
            W = sum(np.linalg.multi_dot([walsh_edge(n, e, q) for e in M[::-1]])
                    if len(M) > 1 else walsh_edge(n, M[0], q) for M in ms) / len(ms)
            evK = spec_sorted(P)
            evW = spec_sorted(transient(W, n))
            e, o = class_tops(P, n, q)
            prod.append(dict(rule='uniform perfect matching', graph='K%d' % n,
                             q=q, n=n,
                             spec_diff=float(np.max(np.abs(evK[2:] - evW))),
                             rho=float(evW[0]), even=e, odd=o,
                             status='exact_float'))
            assert prod[-1]['spec_diff'] < 1e-9
            assert abs(prod[-1]['rho'] - e) < 1e-9
    # Q_4: sparse W_T on all 65534 states, Perron vector and its symmetries
    m, n = 4, 16
    edges = g_cube(4)
    N = 1 << n
    keep = np.arange(1, N - 1)
    WT = walsh_sparse(n, edges)
    vals_, vecs = eigs(WT, k=2, which='LM', tol=1e-13, ncv=40)
    o = np.argsort(-np.abs(vals_))
    rho = float(vals_[o[0]].real)
    right = np.abs(vecs[:, o[0]].real)
    full = np.zeros(N)
    full[keep] = right
    comp = full[(N - 1) ^ np.arange(N)]
    q4 = dict(rho=rho, second=float(abs(vals_[o[1]])),
              R=n * (1 - rho), imported_even_top=TOPS[4][0],
              diff=abs(rho - TOPS[4][0]),
              complement_asymmetry=float(np.max(np.abs(full - comp))
                                         / np.max(full)),
              status='exact_float (ARPACK on the 65534-state W_T)')
    assert q4['diff'] < 1e-9
    merge('walsh', dict(edge_averaged=recs, other_layers=prod, Q4=q4,
                        max_spec_diff=max(r['spec_diff'] for r in recs),
                        seconds=time.time() - t0))
    print('walsh: %d edge_averaged cases, max spectral diff %.2e; %d product-'
          'layer cases; Q4 rho %.10f (imported %.10f)' % (
              len(recs), max(r['spec_diff'] for r in recs), len(prod), rho,
              TOPS[4][0]))
    for r in prod:
        print('  ', r['rule'], r['graph'], 'q=%d' % r['q'], 'rho=%.10f even=%.10f '
              'odd=%.10f' % (r['rho'], r['even'], r['odd']))


# ------------------------------------------------------------------ J chain
def harper_e(wmax):
    """ e[w] = max internal edges of a w-subset of the cube = sum_{i<w} popcount(i),
    w = 0..wmax (Harper 1964, Bernstein 1967, Hart 1976). """
    pc = popcount(np.arange(wmax))
    return np.concatenate([[0], np.cumsum(pc)])


def J_top(b, nE, eta=ETA):
    """ Top eigenvalue of the tridiagonal birth-death chain with boundary profile
    b[w], w = 1..n-1, by its symmetric form. """
    bb = np.asarray(b, dtype=float) / nE
    d = 1 - bb
    e = eta * np.sqrt(bb[:-1] * bb[1:])
    L = len(d)
    w = sla.eigvalsh_tridiagonal(d, e, select='i', select_range=(L - 1, L - 1))
    return float(w[-1])


def cube_profile(m):
    n = 1 << m
    e = harper_e(n)
    return (m * np.arange(n + 1) - 2 * e)[1:n]


def stage_iso():
    t0 = time.time()
    rows = []
    for m in range(2, 25):
        n = 1 << m
        b = cube_profile(m)
        assert np.all(b == b[::-1]) and b.min() >= m
        rho = J_top(b, n * m / 2)
        R = n * (1 - rho)
        rec = dict(m=m, n=n, R_J=R, m_deficit=m * (1.2 - R),
                   status='certified (exact tridiagonal top; lower bound on R_m)')
        if m in TOPS:
            rec['R_exact_even'] = n * (1 - TOPS[m][0])
            assert R <= rec['R_exact_even'] + 1e-8
        rows.append(rec)
        print('m=%2d R_J=%.8f m*def=%.5f exact=%s' % (
            m, R, m * (1.2 - R), rec.get('R_exact_even', '')), flush=True)
    # large m: truncate at w <= 4096 (the top vector is localised at w = O(1))
    large = []
    for m in (32, 64, 128, 256, 512, 1024, 4096):
        W = 4096
        e = harper_e(W + 1)
        b = (m * np.arange(W + 1) - 2 * e[:W + 1])[1:]
        rho = J_top(b, 1.0)      # eigenvalue of 1 - U; U in units of edges
        # here bb = b, so 1 - rho = lowest of tridiagonal U; R = 2 X / m
        X = 1 - rho
        large.append(dict(m=m, R_J_trunc=2 * X / m,
                          m_deficit=m * (1.2 - 2 * X / m),
                          status='exact_float on the Dirichlet truncation '
                                 'w <= 4096 of J; an estimate of R_J from above, '
                                 'tail below float precision'))
        print('m=%4d R_J(trunc)=%.8f m*def=%.5f' % (m, 2 * X / m,
                                                     m * (1.2 - 2 * X / m)))
    # first-order constant of the Harper-profile J
    e = harper_e(200)
    cJ = 2.7 * sum(2 * int(e[w]) * 4.0 ** (-w) for w in range(1, 200))
    other = {}
    # K_n: J is exact (b depends on |A| only); chain value vs dense
    for n in (6, 8):
        b = np.array([w * (n - w) for w in range(1, n)])
        rho = J_top(b, comb(n, 2))
        P = dense_K(n, g_complete(n))
        e_, o_ = class_tops(P, n, 2)
        other['K%d' % n] = dict(R_J=n * (1 - rho), R_exact=n * (1 - e_),
                                diff=float(abs(rho - e_)),
                                status='exact_float; J is exact on K_n')
    # cycle, path: J is exact; compare with the closed forms in the family READMEs
    for n in (6, 8, 10):
        b = 2 * np.ones(n - 1)
        rho = J_top(b, n)
        P = dense_K(n, g_cycle(n))
        e_, o_ = class_tops(P, n, 2)
        other['C%d' % n] = dict(
            R_J=n * (1 - rho), R_exact=n * (1 - e_),
            closed_form=2 * (1 - 0.8 * np.cos(np.pi / n)),
            diff=float(abs(rho - e_)), status='exact_float')
        b = np.ones(n - 1)
        rho = J_top(b, n - 1)
        P = dense_K(n, g_path(n))
        e_, o_ = class_tops(P, n, 2)
        other['P%d' % n] = dict(
            R_J=n * (1 - rho), R_exact=n * (1 - e_),
            closed_form=n * (1 - 0.8 * np.cos(np.pi / n)) / (n - 1),
            diff=float(abs(rho - e_)), status='exact_float')
    # star: b_min(w) = min(w, n-w)
    for n in (6, 8, 10):
        b = np.array([min(w, n - w) for w in range(1, n)])
        rho = J_top(b, n - 1)
        P = dense_K(n, g_star(n))
        e_, o_ = class_tops(P, n, 2)
        other['star%d' % n] = dict(R_J=n * (1 - rho), R_exact=n * (1 - e_),
                                   status='exact_float; J a bound, not sharp')
    star_large = []
    for n in (32, 128, 512, 2048, 8192):
        b = np.array([min(w, n - w) for w in range(1, n)], dtype=float)
        star_large.append(dict(n=n, R_J=n * (1 - J_top(b, n - 1))))
        print('star n=%d R_J=%.6f' % (n, star_large[-1]['R_J']))
    other['star_large_n'] = star_large
    # fixed degree, forest profile b(w) = (d-2) w + 2.  On a connected d-regular
    # graph beta(w) <= (d-2) w + 2, so this is an UPPER bound on R_J of that graph,
    # not a bound on R: Q_4 has R = 0.98432 above the d = 4 value 0.98416.
    tree = []
    for d in (3, 4, 5, 6, 8, 12, 16, 32, 64, 256):
        W = 2000
        b = np.array([(d - 2) * w + 2 for w in range(1, W + 1)], dtype=float)
        X = 1 - J_top(b, 1.0)
        tree.append(dict(d=d, R_tree=2 * X / d, d_deficit=d * (1.2 - 2 * X / d),
                         status='exact_float, Dirichlet truncation w <= 2000; an '
                                'upper bound on R_J, not a bound on R (arithmetic only)'))
        print('tree d=%3d R=%.6f d*def=%.4f' % (d, 2 * X / d, d * (1.2 - 2 * X / d)))
    merge('iso', dict(Q_m=rows, large_m=large, c_J=cJ, other=other,
                      forest_profile=tree, seconds=time.time() - t0))
    print('c_J = %.6f' % cJ)


# ------------------------------------------------------------------ series
def invariants(A, adj, n):
    """ w, i, Ch (cherries inside A), C_O (pairs of A with a common outside
    neighbour, counted per neighbour) for a set A (python set), adjacency sets. """
    w = len(A)
    deg = {u: len(adj[u] & A) for u in A}
    i = sum(deg.values()) // 2
    Ch = sum(comb(x, 2) for x in deg.values())
    out = {}
    for u in A:
        for v in adj[u]:
            if v not in A:
                out[v] = out.get(v, 0) + 1
    CO = sum(comb(x, 2) for x in out.values())
    return w, i, Ch, CO


def pair_dist(x, y):
    return bin(x ^ y).count('1')


def set_inv(A):
    """ (w, i, Ch, C_O) of a subset of a hypercube, from pair distances only:
    a pair at distance 2 has exactly two common neighbours, each in A or not. """
    L = list(A)
    w = len(L)
    i = ch = co = 0
    S = set(L)
    for p in range(w):
        for r in range(p + 1, w):
            x, y = L[p], L[r]
            dd = pair_dist(x, y)
            if dd == 1:
                i += 1
            elif dd == 2:
                diff = x ^ y
                b1 = diff & -diff
                inside = int((x ^ b1) in S) + int((x ^ (diff ^ b1)) in S)
                ch += inside
                co += 2 - inside
    return w, i, ch, co


def U_eval(F, A, m, L):
    """ Sum over boundary edges of F(A) - 0.8 F(A minus u) - 0.2 F(A plus v), the
    energy operator on 2^{-|A|} F(A).  A lives in coordinates < L; every direction
    s >= L is a generic direction and is evaluated once, with multiplicity m - L.
    F(empty) must be 0. """
    FA = F(A)
    tot = 0.0
    for u in A:
        for s in range(L + 1):
            mult = 1 if s < L else m - L
            v = u ^ (1 << s)
            if v not in A:
                tot += mult * (FA - 0.8 * F(A - {u}) - 0.2 * F(A | {v}))
    return tot


def random_small_set(rng, L, w):
    """ A random growth in coordinates < L, then a few removals. """
    A = {0}
    while len(A) < w + 2:
        u = list(A)[rng.integers(len(A))]
        A.add(u ^ (1 << int(rng.integers(L))))
    while len(A) > w:
        A.remove(list(A)[rng.integers(len(A))])
    return A


def stage_series():
    t0 = time.time()
    # J_infinity: b(w) = d w.  h(w) = w q^-w solves it with X = d s at every q.
    rat = []
    for q in (2, 3, 4, 5, 7):
        qf = Fr(q)
        eta = qf / (qf * qf + 1)
        s = (qf * qf - 1) / (qf * qf + 1)
        h = lambda w: Fr(w) * qf ** (-w) if w >= 0 else Fr(0)
        ok = all(w * (h(w) - eta * h(w - 1) - eta * h(w + 1)) == s * h(w)
                 for w in range(1, 60))
        theta1 = 2 * (qf * qf - 1) / (qf * qf + 1)
        rat.append(dict(q=q, eigenfunction_identity=ok, theta1=str(theta1),
                        status='exact_rational'))
        assert ok
    # order-by-order eigenfunction on Q_m, residual on explicit sets:
    # F1 = w + g1/m i, X1 = .6 m - .24
    # F2 = F1 + (1.856 i + 1.28 Ch + .48 CO)/m^2, X2 = X1 - .3712/m
    def scales(m, nsets=600, seed=3, L=12):
        rng = np.random.default_rng(seed)
        r0, r1, r2 = 0., 0., 0.
        for _ in range(nsets):
            w = int(rng.integers(1, 8))
            A = random_small_set(rng, L, w)

            def F0(S):
                return float(len(S))

            def F1(S):
                x, i, _, _ = set_inv(S)
                return x + 1.2 * i / m

            def F2(S):
                x, i, ch, co = set_inv(S)
                return x + 1.2 * i / m + (1.856 * i + 1.28 * ch + .48 * co) / m**2
            X1 = .6 * m - .24
            X2 = X1 - .3712 / m
            r0 = max(r0, abs(U_eval(F0, A, m, L) - .6 * m * F0(A)) / F0(A))
            r1 = max(r1, abs(U_eval(F1, A, m, L) - X1 * F1(A)) / F1(A))
            r2 = max(r2, abs(U_eval(F2, A, m, L) - X2 * F2(A)) / F2(A))
        return r0, r1, r2
    res = []
    for m in (32, 64, 128, 256, 512, 1024, 4096):
        r0, r1, r2 = scales(m)
        res.append(dict(m=m, order0=r0, order1=r1, order2=r2))
        print('m=%5d relres: X0 %.3e  X1 %.3e  X2 %.3e' % (m, r0, r1, r2))
    # log2 of the fall between the last two m (a factor 4), not a power of 1/m
    expo = [float(np.log2(res[-2]['order%d' % k] / res[-1]['order%d' % k]))
            for k in range(3)]
    # K_n: J exact.  c(K_n) = lim n(6/5 - R).  Long rationals not needed.
    kn = []
    for n in (256, 1024, 4096, 16384):
        b = np.array([w * (n - w) for w in range(1, n)], dtype=float)
        rho = J_top(b, comb(n, 2))
        R = n * (1 - rho)
        kn.append(dict(n=n, R=R, n_deficit=n * (1.2 - R), status='exact_float'))
        print('K_%d R=%.9f n*def=%.5f' % (n, R, n * (1.2 - R)))
    # general q, first order: F = w + 2 s i / d on the weight q^-w, X = s d - 2 s e
    def res_q(q, m, L=12, nsets=200, seed=5):
        a_, e_ = q * q / (q * q + 1.), 1 / (q * q + 1.)
        s_ = a_ - e_
        rng = np.random.default_rng(seed)
        worst = 0.

        def F(S):
            x, i, _, _ = set_inv(S)
            return x + 2 * s_ * i / m
        for _ in range(nsets):
            A = random_small_set(rng, L, int(rng.integers(1, 8)))
            FA = F(A)
            tot = 0.
            for u in A:
                for t in range(L + 1):
                    mult = 1 if t < L else m - L
                    v = u ^ (1 << t)
                    if v not in A:
                        tot += mult * (FA - a_ * F(A - {u}) - e_ * F(A | {v}))
            worst = max(worst, abs(tot - (s_ * m - 2 * s_ * e_) * FA) / FA)
        return worst
    qres = [dict(q=q, m=m, relres=res_q(q, m)) for q in (3, 5) for m in (256, 1024, 4096)]
    for r in qres:
        print(r)
    merge('series', dict(J_infinity=rat, residual_scaling=res, general_q=qres,
                         residual_exponents=expo, K_n=kn,
                         c1='12/25', c2='464/625 = 0.7424',
                         status='formal (identity at each order, remainder '
                                'not bounded); residual exponents are the check',
                         seconds=time.time() - t0))
    print('log2 of the residual fall over m = 1024 -> 4096, a factor 4 in m '
          '(expect 0, 2, 4, i.e. powers 0, 1, 2 of 1/m): ', expo)


# ------------------------------------------------------------------ bounds
def S_formula(w, i, CA, CO, d, c, gam, eta=ETA):
    a, e = eta / c, eta * c
    tau, sig = 1 - a - e, a - e
    X = d * (tau + sig - gam * e)
    I0 = -2 * sig + 2 * a * gam * d - 2 * a * gam + 2 * e * gam - d * gam * X / d
    return d * tau * w * (w - 1) + i * (I0 + tau * w * (d * gam - 2) - 2 * tau * gam * i) \
        - 2 * a * gam * CA - 2 * e * gam * CO, X


def U_direct(A, adj, c, gam, n, eta=ETA):
    """ Direct evaluation of the formula operator on g(A) = c^w (w + gam i), with
    g(V) kept at its formula value (the tilde-U of the document). """
    def g(S):
        if not S:
            return 0.0
        w = len(S)
        i = sum(1 for u in S for v in adj[u] if v in S and u < v)
        return c ** w * (w + gam * i)
    gA = g(A)
    tot = 0.0
    for u in A:
        for v in adj[u]:
            if v not in A:
                tot += gA - eta * g(A - {u}) - eta * g(A | {v})
    return tot


def stage_bounds():
    t0 = time.time()
    out = {}
    # 1. the identity, on explicit sets of several regular graphs (any c, gamma)
    rng = np.random.default_rng(7)
    graphs = [('Q3', 8, g_cube(3)), ('Q4', 16, g_cube(4)),
              ('Pet', 10, g_petersen()), ('K6', 6, g_complete(6)),
              ('C8', 8, g_cycle(8))]
    maxerr = 0.
    for name, n, edges in graphs:
        adj = {v: set() for v in range(n)}
        for a, b in edges:
            adj[a].add(b), adj[b].add(a)
        d = len(adj[0])
        for _ in range(3000):
            sz = int(rng.integers(1, n))
            A = set(rng.choice(n, sz, replace=False).tolist())
            c = float(rng.uniform(.3, .8))
            gam = float(rng.uniform(0, 1.5))
            w, i, CA, CO = invariants(A, adj, n)
            S, X = S_formula(w, i, CA, CO, d, c, gam)
            lhs = U_direct(A, adj, c, gam, n) / c ** w - X * (w + gam * i)
            maxerr = max(maxerr, abs(lhs - S) / (1 + abs(lhs)))
    out['identity_max_relerr'] = maxerr
    print('S(A) identity, max relative error %.2e' % maxerr)
    assert maxerr < 1e-10
    # 2. upper bound (subsolution) c = 1/2, g = 6/5 + 1/d, exhaustive on Q_3, Q_4
    ub = []
    for m in (2, 3, 4):
        d, n = m, 1 << m
        adj = {v: set(v ^ (1 << s) for s in range(m)) for v in range(n)}
        gam = (1.2 + 1 / d) / d
        worst = -1e9
        N = 1 << n
        # exhaustive, vectorised invariants would be overkill below 2^16
        for code in range(1, N - 1):
            A = {v for v in range(n) if (code >> v) & 1}
            w, i, CA, CO = invariants(A, adj, n)
            S, X = S_formula(w, i, CA, CO, d, .5, gam)
            worst = max(worst, S)
        Rub = 2 * X / d + 1.6 * 2.0 ** (-n) * n * (1 + (1.2 + 1 / d) / 2)
        ub.append(dict(m=m, max_S=worst, R_upper=Rub, closed=1.2 - .48 / d - .4 / d**2,
                       R_exact=n * (1 - TOPS[m][0]), status='certified (exhaustive)'))
        assert worst <= 1e-12
        assert Rub >= n * (1 - TOPS[m][0]) - 1e-12
        print('m=%d max S %.3e R_upper %.5f (exact %.5f)' % (m, worst, Rub, n * (1 - TOPS[m][0])))
    out['upper_exhaustive'] = ub
    # 3. lower bound: every step of the proof of thm:hcsharp for m >= 16, kappa = 7.6.
    # The inequalities are evaluated with the exact tau, a, e, I0 and with the
    # exact worst case over w <= m^2, not with the rounded constants of the text.
    def cond(m, kappa=7.6, t=2):
        L = 2 * log2(m)
        eps = kappa / m ** 2
        c = .5 + eps
        a, e = ETA / c, ETA * c
        tau, sig = 1 - a - e, a - e
        gam = 1.2 / m
        X = m * (1 - 2 * e - gam * e)
        I0 = .4 * a + 4.4 * e - 1.2 - 2 * a * gam + 3.2 * e * gam
        theta = (L / m) * (.8 + 1.2 * L / m)
        margin = (1 - theta) * m * tau - 2 * a * gam * t / 2 - .5 * max(0., -I0)
        # direct worst case over 2 <= w <= m^2 of the bound on S / (w(w-1))
        worst = 1e9
        for w in range(2, min(m ** 2, 200000) + 1):
            imax = w * log2(w) / 2
            val = m * tau - a * gam * t - (imax / (w * (w - 1))) * (
                max(0., -I0) + .8 * tau * w + 2 * tau * gam * imax)
            worst = min(worst, val)
        bmin = min(m ** 2 * (m - L), 2.0 ** (min(m, 60) - 1))
        R = 2 * X / m
        return dict(m=m, kappa=kappa, eps=eps, tau=tau, tau_over_eps=tau / eps,
                    theta=theta, margin_text=margin, margin_worst_case=worst,
                    b_tau_over_X=bmin * tau / X, sigma_minus=sig - gam * e * m,
                    R_bound=R, closed=1.2 - .48 / m - 13 / m ** 2,
                    status='certified (conditions of the proof, all m listed)')
    conds = [cond(m) for m in (16, 17, 18, 20, 24, 32, 48, 64, 128, 256, 1024, 4096)]
    for r in conds:
        print({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items() if k != 'status'})
        assert r['tau_over_eps'] >= 1.1
        assert r['eps'] <= 0.03 and r['theta'] <= 0.7
        assert r['margin_text'] >= 0 and r['margin_worst_case'] >= 0
        assert r['b_tau_over_X'] >= 1 and r['sigma_minus'] > 0
        assert r['R_bound'] >= r['closed']
    out['lower_conditions'] = conds
    # 3b. adversarial sets against the actual S(A) at the theorem's parameters
    def adversary(m, seed=11, W=None):
        W = m ** 2 if W is None else W
        eps = 7.6 / m ** 2
        c, gam = .5 + eps, 1.2 / m
        sets = []
        k = 0
        while (1 << (k + 1)) <= min(W, 256):
            k += 1
            sets.append(('subcube', set(range(1 << k))))
        ball1 = {0} | {1 << s for s in range(m)}
        sets.append(('ball1', ball1))
        sets.append(('sphere1', ball1 - {0}))
        sph2 = {(1 << s) | (1 << t) for s in range(m) for t in range(s + 1, m)}
        if len(sph2) <= min(W, 700):
            sets.append(('sphere2', sph2))
            sets.append(('sphere12', sph2 | (ball1 - {0})))
            sets.append(('ball2', sph2 | ball1))
        rng = np.random.default_rng(seed)
        for _ in range(150):
            w = int(2 ** rng.uniform(1, np.log2(min(W, 128))))
            L = int(rng.integers(int(np.ceil(np.log2(w))) + 1, min(m, 14) + 1))
            A = {0}
            while len(A) < w:
                u = list(A)[rng.integers(len(A))]
                A.add(u ^ (1 << int(rng.integers(L))))
            sets.append(('random', A))
        worst = (1e99, None)
        for name, A in sets:
            w, i, ch, co = set_inv(A)
            S, X = S_formula(w, i, ch, co, m, c, gam)
            val = S / max(w * (w - 1), 1)
            if w >= 2 and val < worst[0]:
                worst = (val, (name, w, i, ch, co))
        return dict(m=m, min_S_over_w2=worst[0], at=worst[1])
    adv = [adversary(m) for m in (16, 24, 32, 64)]
    for r in adv:
        print(r)
        assert r['min_S_over_w2'] >= 0
    out['adversarial'] = adv
    # 4. supersolution on the small cubes as a sanity test of the method (not of
    # the m >= 16 theorem): best (c, gamma) by grid, certified over all subsets
    # via the invariants; h = g + g o complement
    cert = []
    for m in (3, 4):
        d, n = m, 1 << m
        adj = {v: set(v ^ (1 << s) for s in range(m)) for v in range(n)}
        N = 1 << n
        inv = np.zeros((N, 4), dtype=np.int64)
        for code in range(1, N - 1):
            A = {v for v in range(n) if (code >> v) & 1}
            inv[code] = invariants(A, adj, n)
        best = (0, None)
        for c in np.linspace(.5, .8, 31):
            for gam in np.linspace(0, 1.5, 31):
                w, i, CA, CO = (inv[1:N - 1, k] for k in range(4))
                # (U g)(A) / c^w in closed form from S + X (w + gam i)
                S, X = S_formula(w, i, CA, CO, d, c, gam)
                U1 = (S + X * (w + gam * i)) * c ** (w * 1.0)
                g1 = c ** (w * 1.0) * (w + gam * i)
                codes = np.arange(1, N - 1)
                compl = (N - 1) ^ codes
                U2, g2 = U1[compl - 1], g1[compl - 1]
                val = float(np.min((U1 + U2) / (g1 + g2)))
                if val > best[0]:
                    best = (val, (float(c), float(gam)))
        cert.append(dict(m=m, c_gamma=best[1], R_lower=2 * best[0] / d,
                         R_exact=n * (1 - TOPS[m][0]),
                         status='certified on all subsets (true h(V)=0 only helps)'))
        print(cert[-1])
    out['small_cube_supersolution'] = cert
    out['seconds'] = time.time() - t0
    merge('bounds', out)


# ------------------------------------------------------------------ cluster
_NUMBA = None


def numba_kernels():
    global _NUMBA
    if _NUMBA is not None:
        return _NUMBA
    import numba

    @numba.njit(cache=False)
    def canon(rows, w, m, perms, nperm):
        """ Canonical column multiset of the w x m bit matrix under row
        permutation and (per column) complement normalising row 0 to 0.
        Rows with different distance profiles are never exchanged: this can only
        make the canonical form finer on hash collisions... it never merges
        different orbits, since the output determines the set up to Aut. """
        masks = np.zeros(m, dtype=np.int64)
        for s in range(m):
            x = 0
            for r in range(w):
                x |= ((rows[r] >> s) & 1) << r
            masks[s] = x
        key = np.zeros(w, dtype=np.int64)
        for r in range(w):
            k = 0
            for r2 in range(w):
                x = rows[r] ^ rows[r2]
                pc = 0
                while x:
                    x &= x - 1
                    pc += 1
                k += (1 << (pc * 5 % 60)) + pc * pc * 7919
            key[r] = k
        full = (1 << w) - 1
        best = np.full(m, 1 << 40, dtype=np.int64)
        cur = np.zeros(m, dtype=np.int64)
        for p in range(nperm):
            ok = True
            for t in range(w - 1):
                if key[perms[p, t]] > key[perms[p, t + 1]]:
                    ok = False
                    break
            if not ok:
                continue
            for s in range(m):
                x = masks[s]
                y = 0
                for t in range(w):
                    y |= ((x >> perms[p, t]) & 1) << t
                if y & 1:
                    y ^= full
                cur[s] = y
            cur.sort()
            for s in range(m):
                if cur[s] < best[s]:
                    best[:] = cur
                    break
                if cur[s] > best[s]:
                    break
        return best
    _NUMBA = canon
    return canon


def perm_table(w):
    return np.array(list(itertools.permutations(range(w))), dtype=np.int64)


def rows_of(best, w, m):
    rows = np.zeros(w, dtype=np.int64)
    for s in range(m):
        x = int(best[s])
        for r in range(w):
            rows[r] |= ((x >> r) & 1) << s
    return rows


class Orbits:
    """ All Aut(Q_m) orbits of subsets of size <= W, with the energy operator. """
    def __init__(self, m, W, verbose=True):
        self.m, self.W = m, W
        canon = numba_kernels()
        self.canon = canon
        self.perms = {w: perm_table(w) for w in range(1, W + 1)}
        self.index = {}
        self.reps = []
        self.size = []
        first = np.zeros(1, dtype=np.int64)
        b0 = canon(first, 1, m, self.perms[1], len(self.perms[1]))
        self.index[(1, b0.tobytes())] = 0
        self.reps.append(rows_of(b0, 1, m))
        self.size.append(1)
        frontier = [0]
        n = 1 << m
        t0 = time.time()
        for w in range(1, W):
            nxt = []
            buf = np.zeros(w + 1, dtype=np.int64)
            P, NP = self.perms[w + 1], len(self.perms[w + 1])
            for idx in frontier:
                rep = self.reps[idx]
                inA = set(rep.tolist())
                buf[:w] = rep
                for v in range(n):
                    if v in inA:
                        continue
                    buf[w] = v
                    b = canon(buf, w + 1, m, P, NP)
                    k = (w + 1, b.tobytes())
                    if k not in self.index:
                        self.index[k] = len(self.reps)
                        self.reps.append(rows_of(b, w + 1, m))
                        self.size.append(w + 1)
                        nxt.append(self.index[k])
            frontier = nxt
            if verbose:
                print('  m=%d level %d: %d orbits (%.1fs)' % (
                    m, w + 1, len(nxt), time.time() - t0), flush=True)
        self.N = len(self.reps)
        self.size = np.array(self.size)
        self.build()
        self.index = self.reps = None        # needed only by build(); 1 GB at m = 10

    def lookup(self, rows, w):
        b = self.canon(rows, w, self.m, self.perms[w], len(self.perms[w]))
        return self.index[(w, b.tobytes())]

    def build(self):
        m, W = self.m, self.W
        R, C, V = [], [], []
        self.b = np.zeros(self.N)
        self.i = np.zeros(self.N)
        for a in range(self.N):
            rep = self.reps[a]
            w = len(rep)
            inA = set(rep.tolist())
            b = 0
            ii = 0
            down = {}
            up = {}
            for r, u in enumerate(rep.tolist()):
                outward = 0
                for s in range(m):
                    v = u ^ (1 << s)
                    if v in inA:
                        ii += 1
                    else:
                        outward += 1
                        if w < W:
                            buf = np.append(rep, v)
                            t = self.lookup(buf, w + 1)
                            up[t] = up.get(t, 0) + 1
                b += outward
                if outward and w > 1:
                    t = self.lookup(np.delete(rep, r), w - 1)
                    down[t] = down.get(t, 0) + outward
            self.b[a] = b
            self.i[a] = ii // 2
            R.append(a), C.append(a), V.append(float(b))
            for t, x in list(up.items()) + list(down.items()):
                R.append(a), C.append(t), V.append(-ETA * x)
        self.U = sp.csr_matrix((V, (R, C)), shape=(self.N, self.N))

    def top(self, U=None, v0=None):
        """ Smallest eigenvalue of U and its positive vector (Perron top of the
        non-negative matrix c I - U, by ARPACK above 400 states). """
        U = self.U if U is None else U
        if self.N <= 400:
            ev, vec = sla.eig(U.toarray())
            k = np.argmin(ev.real)
            return float(ev[k].real), np.abs(vec[:, k].real)
        c = float(U.diagonal().max())
        A = (sp.identity(self.N, format='csr') * c - U).tocsr()
        ev, vec = eigs(A, k=1, which='LR', tol=1e-12, ncv=80, maxiter=20000,
                       v0=np.ones(self.N) if v0 is None else v0)
        return c - float(ev[0].real), np.abs(vec[:, 0].real)


def tail_ratio(m, W, X):
    """ Solve the J equation b(w)[t(w) - .4 t(w-1) - .4 t(w+1)] = X t(w) from the
    centre n/2 (reflecting) down to level W; returns t[w] for w = W..n/2 with
    t[W] = 1, or None if positivity fails. """
    n = 1 << m
    b = np.concatenate([[0], cube_profile(m)])
    N = n // 2
    t = {N: 1.0}
    t[N - 1] = (1 - X / b[N]) / .8
    for w in range(N - 1, W, -1):
        t[w - 1] = (t[w] * (1 - X / b[w]) / .4) - t[w + 1]
        if t[w - 1] <= 0:
            return None
        # rescale to keep it finite for huge tails
        if t[w - 1] > 1e250:
            f = 1e-250
            for k in t:
                t[k] *= f
    return {w: t[w] / t[W] for w in t}, b


HYBRID_MAXIT, HYBRID_TOL = 400, 1e-10


def hybrid(orb):
    """ Rigorous lower bound on R_m: h on orbits |A| <= W, t(w) on levels w > W with
    the worst-case boundary b_min(w), the mirror on |A| > n/2. """
    m, W = orb.m, orb.W
    n = 1 << m
    if W >= n // 2:
        return None
    X, h = orb.top()
    levelW = np.where(orb.size == W)[0]
    Xc = X
    converged = False
    for it in range(HYBRID_MAXIT):
        res = tail_ratio(m, W, Xc)
        if res is None:
            return None
        t, bprof = res
        h = h / np.max(h[levelW])
        bstar = levelW[np.argmax(h[levelW])]
        zeta = t[W + 1]
        dU = sp.csr_matrix((ETA * orb.b[levelW] * zeta,
                            (levelW, np.full(len(levelW), bstar))),
                           shape=orb.U.shape)
        Xnew, h = orb.top((orb.U - dU).tocsr(), v0=h)
        h = h / np.max(h[levelW])
        done = abs(Xnew - Xc) < HYBRID_TOL
        Xc = Xnew
        if done:
            converged = True
            break
    # A short fixed-point run gives a valid but loose certificate (F-hc-61: m = 4).
    assert converged, 'hybrid fixed point not converged: m=%d W=%d' % (m, W)
    # the certificate: direct evaluation with the final h and tail
    res = tail_ratio(m, W, Xc)
    t, bprof = res
    h = h / np.max(h[levelW])
    Uh = orb.U @ h
    Uh[levelW] -= ETA * orb.b[levelW] * t[W + 1] * 1.0
    ratio = float(np.min(Uh / h))
    # level W+1 and above hold with equality against Xc by construction of t,
    # given h <= t(W) = 1 on level W
    assert np.max(h[levelW]) <= 1 + 1e-12
    Xcert = min(ratio, Xc)
    return dict(X=Xcert, R=2 * Xcert / m, zeta=t[W + 1], iterations=it + 1)


def update_cluster(**kw):
    """ merge() replaces a whole key; the records, the Ritz column and the rest of
    'cluster' are written by different runs. """
    d = {}
    if os.path.exists(JSON):
        d = json.load(open(JSON)).get('cluster', {})
    d.update(kw)
    merge('cluster', d)


def delta2(n, k):
    """ Largest squared overlap of a unit vector in span{phi_S : 1 <= |S| <= k} with
    the normalised centred Z: sum_{1<=j<=k} C(n,j) 3^j / (4^n - 1), since
    E_nu[Z phi_S] = 2^-n 3^{|S|/2}.  Below 2^-1900 past n = 1000; returned as 0. """
    if n > 1000:
        return 0.
    return float(Fr(sum(comb(n, j) * 3 ** j for j in range(1, k + 1)), 4 ** n - 1))


def cube_ritz(m, k=5, depth=7):
    """ The upper side of --stage cluster (F-hc-58).  H compressed to Aut-orbit sums
    of phi_S, 1 <= |S| <= k, and BFS depth <= depth for m >= 7 (m = 5, 6: all orbits).
    A subspace orthogonal to 1, so removing the Z component gives a vector orthogonal
    to ker H, and X/(1 - delta2) bounds the smallest non-zero eigenvalue over both
    classes, which is the even top (thm:glperron).  This is what prop:glphi(c) leaves
    of "a Pauli truncation is not a bound": it fails only through delta. """
    D = None if m <= 6 else depth
    X, N, asym = phi_ritz((0,), canon_cube, *cube_moves(m), k, D)
    d2 = delta2(1 << m, k)
    R = 2 * X / m / (1 - d2)
    return dict(m=m, n=1 << m if m < 63 else float(2 ** m), k=k, depth=D, orbits=N,
                delta2=d2, R_ritz=R, m_deficit=m * (1.2 - R),
                series_2=1.2 - .48 / m - .7424 / m ** 2, asym=asym,
                status='rigorous upper bound on R_m up to float round-off (Rayleigh-'
                       'Ritz on a subspace, X/(1-delta^2)); also a near-exact '
                       'estimate of R_m [approximate]')


def ritz_column():
    """ phi-Ritz upper side; m^-3 estimate; cover recursion seeded from a certified
    row.  Needs 'iso', 'cover' and 'cluster' records in the JSON. """
    t0 = time.time()
    rows = []
    for m in (5, 6, 7, 8, 9, 10, 12, 16, 20, 24, 32):
        r = cube_ritz(m)
        rows.append(r)
        print('m=%2d k=%d D=%s orbits=%d delta2=%.1e R<=%.7f m*def>=%.5f series2 %.6f' % (
            m, r['k'], r['depth'], r['orbits'], r['delta2'], r['R_ritz'], r['m_deficit'],
            r['series_2']), flush=True)
        assert r['asym'] < 1e-9
        assert r['series_2'] > r['R_ritz'], 'the series is above R at every m tested'
        if m in TOPS:
            assert r['R_ritz'] >= (1 << m) * (1 - TOPS[m][0]) - 1e-12
    d = json.load(open(JSON))
    for r in d['cluster']['records']:
        if r['R_lower'] is not None:
            bound = [x for x in rows if x['m'] == r['m']]
            assert not bound or r['R_lower'] <= bound[0]['R_ritz'] + 1e-9, r
    # c_3: R = 6/5 - .48/m - .7424/m^2 - c_3/m^3.  [approximate]: k = 4, 5 compared
    large = []
    ms = (128, 256, 512, 1024)
    for k, D in ((4, 7), (5, 7)):
        est = []
        for m in ms:
            X, N, _ = phi_ritz((0,), canon_cube, *cube_moves(m), k, D)
            est.append(m ** 3 * (1.2 - .48 / m - .7424 / m ** 2 - 2 * X / m))
        rich = [2 * est[i + 1] - est[i] for i in range(len(ms) - 1)]
        large.append(dict(k=k, depth=D, m=list(ms), m3_residual=est, richardson=rich))
        print('c3 k=%d D=%d: %s  Richardson %s' % (k, D, np.round(est, 4), np.round(rich, 4)),
              flush=True)
    # R_m >= R_{m-1}(1 - eps_m), seeded from the certified row at m - 1
    eps = {r['m']: r['epsilon'] for r in d['cover']['rows']}
    J = {r['m']: r['R_J'] for r in d['iso']['Q_m']}
    best = {}
    for r in d['cluster']['records']:
        if r['R_lower'] is not None:
            best[r['m']] = max(best.get(r['m'], 0.), r['R_lower'])
    seeded = [dict(m=m, seed_R=best[m - 1], recursion=best[m - 1] * (1 - eps[m]),
                   R_J=J[m], cluster=best[m],
                   status='arithmetic on certified inputs') for m in (8, 9, 10)]
    for r in seeded:
        print(r, flush=True)
    update_cluster(ritz=rows, ritz_c3=large, seeded_recursion=seeded,
                   ritz_seconds=time.time() - t0)


def stage_cluster(mlist=None, spec=None, ritz_only=False):
    t0 = time.time()
    plan = [(3, 3), (3, 4), (4, 4), (4, 5), (4, 6), (5, 4), (5, 5), (5, 6), (5, 7),
            (5, 8), (6, 5), (6, 6), (6, 7), (6, 8), (7, 5), (7, 6), (7, 7),
            (8, 5), (8, 6), (9, 5), (9, 6), (10, 5), (10, 6), (11, 5), (12, 5)]
    if mlist is not None:
        plan = [(m, w) for (m, w) in plan if m in mlist]
    if spec is not None:
        plan = [tuple(int(x) for x in p.split(':')) for p in spec.split(',')]
    if ritz_only:
        plan = []
    recs = []
    for m, W in plan:
        if time.time() - t0 > 520:
            print('budget stop before', m, W)
            break
        t1 = time.time()
        orb = Orbits(m, W, verbose=False)
        X, h = orb.top()
        rup = 2 * X / m
        hy = hybrid(orb)
        s2 = 1.2 - .48 / m - .7424 / m ** 2
        rec = dict(m=m, W=W, orbits=orb.N, R_upper=rup,
                   R_lower=None if hy is None else hy['R'],
                   hybrid_iterations=None if hy is None else hy['iterations'],
                   series_2=s2, seconds=time.time() - t1,
                   status='certified: R_upper = truncated Perron (W_T restricted '
                          'to |A|<=W, so rho >= its root); R_lower = hybrid '
                          'supersolution evaluated on every orbit and level, fixed '
                          'point converged')
        if m in TOPS:
            rec['R_exact_even'] = (1 << m) * (1 - TOPS[m][0])
        recs.append(rec)
        print('m=%2d W=%d orbits=%6d R in [%s, %.6f] iterations %s series2 %.6f exact %s (%.1fs)' % (
            m, W, orb.N, 'None' if hy is None else '%.6f' % hy['R'], rup,
            rec['hybrid_iterations'], s2, rec.get('R_exact_even', '-'), rec['seconds']),
            flush=True)
        d = {}
        if os.path.exists(JSON):
            d = json.load(open(JSON)).get('cluster', {})
        old = d.get('records', [])
        old = [r for r in old if not (r['m'] == m and r['W'] == W)]
        update_cluster(records=sorted(old + [rec], key=lambda r: (r['m'], r['W'])))
    if ritz_only or time.time() - t0 < 400:      # about 150 s
        ritz_column()
    else:
        print('Ritz column skipped for the 600 s cap: run --ritz-only')


# ------------------------------------------------------------------ cover (A)
def class_moment(n, k, s):
    """ pi_P(Z_S), |S| = k, s = +1 even class, -1 odd.  Exact rational below
    n = 256; above it the s-terms are below float precision for k << n, and
    k = n/2 is evaluated directly (it is 2^(1-n/2) or 0). """
    if n <= 256:
        return float((Fr(1, 2 ** k) + s * Fr(1, 2 ** (n - k))) / (1 + s * Fr(1, 2 ** n)))
    if 2 * k == n:
        return 0.0 if s < 0 else 2.0 ** (1 - n / 2) if n < 2000 else 0.0
    return 2.0 ** (-k)


def eps_m(m, mu_over_m):
    """ Rank-one leak bound for one half-cube parity: max over the two classes of
    ||(H-b) r||^2 / (b-mu)^2, r the normalised centred half-cube parity. """
    n = 2 ** m
    best = 0.
    for s in (1, -1):
        p1 = class_moment(n, 1, s)
        p2 = class_moment(n, 2, s)
        fbar = class_moment(n, n // 2, s)
        norm2 = 1 - fbar ** 2
        E1 = 1 - 0.8 * p1                  # f q_e f = 1 - .4 (Z_i + Z_j)
        E2 = 1 - 1.6 * p1 + 0.64 * p2      # two crossing edges
        c = n // 2
        b = c * E1
        S2 = b + c * (c - 1) * E2
        bb, ss = b / norm2, S2 / norm2
        mu = mu_over_m * m
        best = max(best, (ss - bb ** 2) / (bb - mu) ** 2)
    return best


def class_corr(n):
    """ Correlation of Z_u, Z_v in the even class of n sites, exact rational. """
    z = Fr(1, 2)
    mean = (z + z ** (n - 1)) / (1 + z ** n)
    pair = (z ** 2 + z ** (n - 2)) / (1 + z ** n)
    return float((pair - mean ** 2) / (1 - mean ** 2))


def stage_cover():
    t0 = time.time()
    R = {m: (1 << m) * (1 - TOPS[m][0]) for m in TOPS}
    rows = []
    for m in range(3, 31):
        e = eps_m(m, .6)
        rows.append(dict(m=m, epsilon=e, n_times_eps=e * 2 ** m, ratio_exact=(
            R[m] / R[m - 1] if m in R and m - 1 in R else None)))
        print('m=%2d eps_m=%.6e n*eps=%.4f exact R_m/R_{m-1}=%s' % (
            m, e, e * 2 ** m, rows[-1]['ratio_exact']))
    def tailprod(m0):
        p = 1.
        for m in range(m0 + 1, 31):
            p *= 1 - eps_m(m, .6)
        return p
    out = dict(rows=rows,
               r_from_m4=R[4] * tailprod(4), r_from_m5=R[5] * tailprod(5),
               status='certified (Chebyshev leak; m=5 base uses the even top, '
                      'unconditional by thm:glperron)')
    print('r >= %.5f (from m=4), r >= %.5f (from m=5)' % (out['r_from_m4'], out['r_from_m5']))
    # actual leak at m = 3, 4 vs the bound (Lanczos on the exact class operator)
    leaks = []
    for m in (3, 4):
        n = 1 << m
        edges = g_cube(m)
        N = 1 << n
        codes = np.arange(N, dtype=np.int64)
        pi = 3.0 ** (n - popcount(codes))
        par = popcount(codes) % 2
        for par_val in (0, 1):
            I = np.where(par == par_val)[0]
            pos = -np.ones(N, dtype=np.int64)
            pos[I] = np.arange(len(I))
            sq = np.sqrt(pi[I] / pi[I].sum())

            def mv(x):
                full = np.zeros(N)
                full[I] = x / sq
                out_ = np.zeros(N)
                for (i, j) in edges:
                    mi, mj = 1 << i, 1 << j
                    ai, aj = (codes >> i) & 1, (codes >> j) & 1
                    eq = (ai == aj)
                    base = codes & ~(mi | mj)
                    f00 = full[base]
                    f11 = full[base | mi | mj]
                    f01 = full[base | mj]
                    f10 = full[base | mi]
                    v = np.where(eq, .9 * f00 + .1 * f11, .5 * (f01 + f10))
                    out_ += v
                return (out_[I] * sq) / len(edges)
            from scipy.sparse.linalg import LinearOperator
            L = LinearOperator((len(I), len(I)), matvec=mv, dtype=float)
            ev, vec = eigsh(L, k=2, which='LA', tol=1e-12)
            o = np.argsort(-ev)
            u = vec[:, o[1]]
            xi = 0.
            for l in range(m):
                half = np.array([i for i in range(n) if not (i >> l) & 1], dtype=np.int64)
                mask = sum(1 << int(i) for i in half)
                z = 1.0 - 2.0 * (popcount(codes[I] & mask) % 2)
                zc = z - np.sum(z * sq * sq)
                zc /= np.sqrt(np.sum(zc * zc * sq * sq))
                xi += float(np.sum(u * zc * sq)) ** 2
            leaks.append(dict(m=m, parity=par_val, xi_exact=xi,
                              bound=m * eps_m(m, n * (1 - float(ev[o[1]])) / 2)))
            print(leaks[-1])
    out['leaks'] = leaks
    # K_n by K_{n-1}.  In a class the extra kernel of H_{-v} is one function, the
    # centred Z_v.  Chebyshev on it gives Sum ~ 4, the cover needs Sum <~ 1.  The
    # r_v are nearly orthonormal, so Bessel gives Sum <= lambda_max(Gram), which
    # is enough.  Dense, even class, n = 3..12.
    kn = []
    prev = None
    for n in range(3, 13):
        P = dense_K(n, g_complete(n))
        N = 1 << n
        codes = np.arange(N)
        pi = 3.0 ** (n - popcount(codes))
        I = np.where(popcount(codes) % 2 == 0)[0]
        p = pi[I] / pi[I].sum()
        D = np.sqrt(p)
        S = (D[:, None] * P[np.ix_(I, I)]) / D[None, :]
        S = (S + S.T) / 2
        ev, vec = np.linalg.eigh(S)
        u = vec[:, -2]
        nE = n * (n - 1) / 2
        Hmat = nE * (np.eye(len(I)) - S)
        rs = []
        for v in range(n):
            z = 1.0 - 2.0 * ((codes[I] >> v) & 1)
            zc = z - np.sum(z * p)
            zc /= np.sqrt(np.sum(zc * zc * p))
            rs.append(zc * D)
            if v == 0:
                zu = z * D
        rs = np.array(rs)
        Hr = Hmat @ rs[0]
        b_c = float(rs[0] @ Hr)
        var = float(Hr @ Hr) - b_c ** 2
        b_u = float(zu @ (Hmat @ zu))
        mu = nE * (1 - ev[-2])
        xi = float(np.sum((rs @ u) ** 2))
        gram = float(np.linalg.eigvalsh(rs @ rs.T)[-1])
        rho = class_corr(n)
        R = n * (1 - ev[-2])
        rec = dict(n=n, R=R, mu=mu, energy_uncentred=b_u, energy_centred=b_c,
                   var=var, chebyshev_sum=n * var / (b_c - mu) ** 2 if b_c > mu else None,
                   xi_exact=xi, gram_max=gram, one_plus_n1_rho=1 + (n - 1) * rho,
                   rho=rho, status='exact_float (rho exact_rational)')
        assert abs(gram - (1 + (n - 1) * rho)) < 1e-10 and xi <= gram + 1e-10
        if prev is not None:
            rec['ratio'] = R / prev
            rec['bessel_floor'] = 1 - rho
            rec['leak_floor'] = (n - xi) / (n - 1)
            assert R >= prev * (1 - rho) - 1e-10 and R >= prev * rec['leak_floor'] - 1e-10
        prev = R
        kn.append(rec)
        print({k: (round(v, 6) if isinstance(v, float) else v) for k, v in rec.items()
               if k != 'status'})
    out['K_n_leak'] = kn
    out['seconds'] = time.time() - t0
    merge('cover', out)


# ------------------------------------------------------------------ phi (B)
def stage_phi():
    t0 = time.time()
    m, n = 3, 8
    edges = g_cube(m)
    N = 1 << n
    codes = np.arange(N)
    a = ((codes[:, None] >> np.arange(n)) & 1).astype(float)
    nu = np.prod(np.where(a == 1, .25, .75), axis=1)
    phi1 = (1 - 4 * a) / np.sqrt(3)
    Phi = np.ones((N, N))
    for S in range(1, N):
        idx = [i for i in range(n) if (S >> i) & 1]
        Phi[:, S] = np.prod(phi1[:, idx], axis=1)
    D = np.sqrt(nu)
    B = D[:, None] * Phi              # orthonormal columns
    orth = float(np.max(np.abs(B.T @ B - np.eye(N))))
    P = dense_K(n, edges)
    Ksym = B.T @ ((D[:, None] * P) / D[None, :]) @ B
    neg = float(Ksym.min())
    wt = popcount(codes)
    # Collatz-Wielandt algebra: g = a^|S|
    rng = np.random.default_rng(5)
    maxerr = 0.
    adj = {v: set(v ^ (1 << s) for s in range(m)) for v in range(n)}
    for aa in (.1, .3, .7):
        g = aa ** wt.astype(float)
        Kg = Ksym @ g
        alpha = (3 - np.sqrt(3) * aa) / 5
        beta = (2 * np.sqrt(3) / aa - 2) / 5
        for S in rng.integers(1, N, 400):
            A = {v for v in range(n) if (int(S) >> v) & 1}
            i = sum(1 for u in A for v in adj[u] if v in A and u < v)
            b = sum(1 for u in A for v in adj[u] if v not in A)
            pred = 1 - (b * alpha - i * beta) / len(edges)
            maxerr = max(maxerr, abs(Kg[S] / g[S] - pred))
    # truncated Dirichlet tops on the low-weight region vs the even class top
    trunc = []
    for wmax in (1, 2, 3, 4, 5):
        I = np.where((wt >= 1) & (wt <= wmax))[0]
        ev = np.linalg.eigvalsh((Ksym[np.ix_(I, I)] + Ksym[np.ix_(I, I)].T) / 2)
        trunc.append(dict(wmax=wmax, R=n * (1 - ev[-1])))
    merge('phi', dict(m=m, orthonormal_err=orth, K_min_entry=neg,
                      collatz_algebra_max_err=maxerr, weight_truncated=trunc,
                      R_exact=n * (1 - TOPS[3][0]), status='exact_float',
                      seconds=time.time() - t0))
    print('orth %.2e, min entry of K in phi basis %.3e, CW algebra err %.2e' % (orth, neg, maxerr))
    print(trunc, 'exact', n * (1 - TOPS[3][0]))


# ------------------------------------------------------------------ scan (D)
def b_profile(n, edges):
    N = 1 << n
    codes = np.arange(N, dtype=np.int64)
    b = np.zeros(N, dtype=np.int16)
    for (i, j) in edges:
        b += (((codes >> i) ^ (codes >> j)) & 1).astype(np.int16)
    w = popcount(codes)
    out = np.zeros(n + 1, dtype=np.int64)
    for k in range(1, n):
        out[k] = b[w == k].min()
    return out[1:n]


def scan_graphs(recs):
    """ key -> (n, edges) for degree_scan.json.  F-hc-59: six records were made by a
    sampler the catalogue no longer has, so catalogue edges pair the stored R with a
    different graph.  seed_used is compared on every record; on a mismatch the graph
    is rebuilt at the stored seed by the direct path (d random perfect matchings) and
    the stored R is asserted against an independent Perron root of W_T.  Storing edges
    in the record is degree_scan.py's side of the finding. """
    import degree_scan as DS
    built = {}
    for n in (12, 16, 18, 20):
        for g in ['rr', 'circ', 'cayley', 'tf', 'prod', 'dense']:
            for item in DS.catalogue(n, [g]):
                built['n%d/%s' % (n, item[0])] = (n, item[3], item[2].get('seed_used'))
    out = {}
    rebuilt = []
    for key, r in recs.items():
        if key not in built:
            continue
        n, edges, used = built[key]
        stored = r.get('params', {}).get('seed_used')
        if 'edges_sha256' in r:
            # F-hc-59 fixed: the record carries its own graph.  Use it, and assert it
            # is hash-consistent and equals the current catalogue graph.
            es = [tuple(e) for e in r['edges']]
            assert DS.edges_hash(n, es) == r['edges_sha256'], key
            assert stored == used and DS.edges_hash(n, edges) == r['edges_sha256'], key
            out[key] = (n, es)
            continue
        if stored != used:
            h, d = n // 2, int(r['d'])
            rng = np.random.default_rng(stored)
            es = set()
            for _ in range(d):
                p = rng.permutation(h)
                es.update((i, h + int(p[i])) for i in range(h))
            assert len(es) == h * d, key
            edges = sorted(es)
            Rw = R_walsh(n, edges)
            assert abs(Rw - float(r['R'])) < 1e-8, (key, Rw, r['R'])
            rebuilt.append(dict(key=key, seed_stored=stored, seed_catalogue=used,
                                R_stored=float(r['R']), R_walsh=Rw))
        out[key] = (n, edges)
    return out, rebuilt


def stage_scan():
    t0 = time.time()
    d = json.load(open(os.path.join(RESULTS, 'degree_scan.json')))
    recs = d['records']
    rows = []
    bad = 0
    missing = 0
    built, rebuilt = scan_graphs(recs)
    for key, r in recs.items():
        if key not in built:
            missing += 1
            continue
        n, edges = built[key]
        edges = [tuple(e) for e in edges]
        dd = int(r['d'])
        b = b_profile(n, edges)
        RJ = n * (1 - J_top(b, len(edges)))
        R = float(r['R'])
        g = 1.2 + 1 / dd
        ub = 1.2 - .48 / dd - .4 / dd ** 2 + 1.6 * 2.0 ** (-n) * n * (1 + g / 2)
        ok = RJ <= R + 1e-9 and R <= ub + 1e-9
        bad += (not ok)
        rows.append(dict(key=key, n=n, d=dd, tau=r.get('tau'), R=R, R_J=RJ,
                         R_upper=ub, ratio=RJ / R, ok=bool(ok)))
    print('graphs', len(rows), 'missing', missing, 'violations', bad)
    print('rebuilt at the stored seed (F-hc-59):', rebuilt)
    merge('scan', dict(rows=rows, violations=bad, missing=missing, rebuilt=rebuilt,
                       seconds=time.time() - t0,
                       status='R exact (degree_scan.py); R_J from the exact min '
                              'of b(A) over all subsets; R_upper closed form'))
    if rows:
        ratio = [x['ratio'] for x in rows]
        print('R_J/R min %.4f median %.4f max %.4f' % (
            min(ratio), float(np.median(ratio)), max(ratio)))
        for x in sorted(rows, key=lambda y: y['ratio'])[:4]:
            print('  lowest', x['key'], round(x['R'], 4), round(x['R_J'], 4))
        for x in sorted(rows, key=lambda y: -y['ratio'])[:4]:
            print('  highest', x['key'], round(x['R'], 4), round(x['R_J'], 4))


# ------------------------------------------------------------------ general
def stage_general():
    """ thm:gliso and cor:glmincut with arbitrary mu and q, on random connected
    irregular graphs: dense K from shared.kernels, min cut over all subsets. """
    t0 = time.time()
    rng = np.random.default_rng(2026)
    rows = []
    while len(rows) < 60:
        n = int(rng.integers(5, 10))
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        keep = [p for p in pairs if rng.random() < .55]
        if not keep:
            continue
        par = list(range(n))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x
        for a, b in keep:
            par[find(a)] = find(b)
        if len({find(v) for v in range(n)}) > 1:
            continue
        mu = rng.dirichlet(np.ones(len(keep)) * .7)
        q = int(rng.choice([2, 3, 5]))
        eta = q / (q * q + 1.)
        P = sum(m_ * dense_edge(n, e, q) for m_, e in zip(mu, keep))
        ev, od = class_tops(P, n, q)
        N = 1 << n
        codes = np.arange(N, dtype=np.int64)
        cut = np.zeros(N)
        for m_, (i, j) in zip(mu, keep):
            cut += m_ * (((codes >> i) ^ (codes >> j)) & 1)
        w = popcount(codes)
        beta = np.array([cut[w == k].min() for k in range(1, n)])
        rhoJ = J_top(beta, 1.0, eta)
        kappa = float(cut[1:N - 1].min())
        gap = 1 - ev
        rec = dict(n=n, q=q, edges=len(keep), gap=gap, gapJ=1 - rhoJ, kappa=kappa,
                   odd_le_even=bool(od <= ev + 1e-11),
                   J_ok=bool(rhoJ >= ev - 1e-11),
                   cut_ok=bool((1 - 2 * eta) * kappa <= gap + 1e-11 and gap <= kappa + 1e-11))
        rows.append(rec)
        assert rec['odd_le_even'] and rec['J_ok'] and rec['cut_ok'], rec
    r = [x['gapJ'] / x['gap'] for x in rows]
    merge('general', dict(rows=rows, gapJ_over_gap=[min(r), float(np.median(r)), max(r)],
                          status='exact_float; random connected irregular graphs, '
                                 'random mu (Dirichlet 0.7), q in {2,3,5}',
                          seconds=time.time() - t0))
    print('60 random weighted graphs pass; gap_J/gap min %.3f median %.3f max %.3f' % (
        min(r), float(np.median(r)), max(r)))


# ------------------------------------------------------------------ cg (F-hc-56)
SQ3_5 = np.sqrt(3) / 5


def c_of_G(a, mult, d, n):
    """ c(G) = (12/25) (1/n) sum_s a_s^2 / (d - (2/5) a_s). """
    a = np.asarray(a, dtype=float)
    mult = np.asarray(mult, dtype=float)
    return float(.48 * np.sum(mult * a * a / (d - .4 * a)) / n)


def spec_complete(n):
    return [n - 1., -1.], [1., n - 1.], n - 1, n


def spec_cube(m):
    # multiplicities as ratios to n: C(m,j)/2^m, built without overflow
    w = np.exp([sum(np.log(m - i) - np.log(i + 1) for i in range(j)) - m * np.log(2)
                for j in range(m + 1)])
    return [m - 2. * j for j in range(m + 1)], list(w), m, 1


def spec_kdd(d):
    return [d, -d, 0.], [1., 1., 2. * d - 2.], d, 2 * d


def spec_rook(k):
    return [2. * k - 2, k - 2., -2.], [1., 2. * k - 2, (k - 1.) ** 2], 2 * k - 2, k * k


def spec_paley(p):
    s = np.sqrt(p)
    return [(p - 1) / 2., (s - 1) / 2, (-s - 1) / 2], [1., (p - 1) / 2., (p - 1) / 2.], (p - 1) // 2, p


def phi_ritz(start, canon, boundary, internal, kmax, depth=None):
    """ H = sum_e (1 - K_e) compressed to the orbit-lumped span of phi_S, 1 <= |S|
    <= kmax (and BFS depth <= depth), from the pair block rules only:
       u in S, v not in S:  (1-K_e) phi_S = .8 phi_S - .2 phi_{S-u+v} - (sqrt3/5) phi_{S+v}
       u, v in S:           (1-K_e) phi_S = .4 phi_S - (sqrt3/5)(phi_{S-u} + phi_{S-v})
    A subspace, so the smallest eigenvalue X gives R <= 2X/d/(1-delta^2), delta the
    overlap with the centred Z, which is negligible at the sizes used here.
    The lumped matrix is similar to a symmetric one; recovering orbit sizes from the
    entries and asserting symmetry is a real check on boundary() and canon(). """
    index = {start: 0}
    order = [start]
    level = [0]
    entries = {}
    ii = 0
    while ii < len(order):
        S = order[ii]
        j = ii
        ii += 1
        out = {}

        def add(T, c):
            out[T] = out.get(T, 0.) + c
        for (u, v, m) in boundary(S):
            add(S, .8 * m)
            add(canon(S, u, v), -.2 * m)
            if len(S) < kmax:
                add(canon(S, None, v), -SQ3_5 * m)
        for (u, v) in internal(S):
            add(S, .4)
            add(canon(S, u, None), -SQ3_5)
            add(canon(S, v, None), -SQ3_5)
        for T, c in out.items():
            if T not in index:
                if depth is not None and level[j] >= depth:
                    continue
                index[T] = len(order)
                order.append(T)
                level.append(level[j] + 1)
            entries[(index[T], j)] = entries.get((index[T], j), 0.) + c
    N = len(order)
    C = np.zeros((N, N))
    for (a, b), c in entries.items():
        C[a, b] = c
    # orbit log-sizes along the BFS tree
    logw = np.full(N, np.nan)
    logw[0] = 0.
    frontier = [0]
    while frontier:
        nxt = []
        for b in frontier:
            for a in np.nonzero(C[:, b])[0]:
                if np.isnan(logw[a]) and C[b, a] != 0:
                    logw[a] = logw[b] + np.log(C[a, b] / C[b, a])
                    nxt.append(int(a))
        frontier = nxt
    assert not np.isnan(logw).any()
    D = np.exp(.5 * (logw[:, None] - logw[None, :]))
    M = C / D                                      # C[a,b] sqrt(w_b/w_a)
    asym = float(np.max(np.abs(M - M.T)) / np.max(np.abs(M)))
    assert asym < 1e-9, asym
    X = float(np.linalg.eigvalsh((M + M.T) / 2)[0])
    return X, N, asym


def canon_cube(S, rem, add):
    T = [x for x in S if x != rem]
    if add is not None:
        T.append(add)
    k = len(T)
    best = None
    for b in T:
        X = [x ^ b for x in T if x != b]
        allb = 0
        for x in X:
            allb |= x
        bits = [c for c in range(allb.bit_length()) if (allb >> c) & 1]
        for perm in itertools.permutations(X):
            cols = sorted((sum(((perm[r] >> c) & 1) << r for r in range(k - 1))
                           for c in bits), reverse=True)
            key = tuple(cols)
            if best is None or key < best:
                best = key
    rows = [0] * k
    for c, pat in enumerate(best):
        for r in range(k - 1):
            if (pat >> r) & 1:
                rows[r + 1] |= 1 << c
    return tuple(sorted(rows))


def cube_moves(m):
    def active(S):
        allb = 0
        for x in S:
            allb |= x ^ S[0]
        return allb.bit_length()

    def boundary(S):
        a = active(S)
        out = []
        for u in S:
            for c in range(a):
                v = u ^ (1 << c)
                if v not in S:
                    out.append((u, v, 1))
            if m > a:
                out.append((u, u ^ (1 << a), m - a))
        return out

    def internal(S):
        a = active(S)
        return [(u, u ^ (1 << c)) for u in S for c in range(a)
                if (u ^ (1 << c)) in S and u < (u ^ (1 << c))]
    return boundary, internal


def canon_clique(S, rem, add):
    w = len(S) - (rem is not None) + (add is not None)
    return tuple(range(w))


def clique_moves(n):
    def boundary(S):
        return [(u, len(S) + 1, n - len(S)) for u in S]

    def internal(S):
        return [(u, v) for u in S for v in S if u < v]
    return boundary, internal


def canon_kdd(S, rem, add):
    T = [x for x in S if x != rem]
    if add is not None:
        T.append(add)
    x = sum(1 for t in T if t[0] == 0)
    y = len(T) - x
    x, y = max(x, y), min(x, y)
    return tuple((0, i) for i in range(x)) + tuple((1, i) for i in range(y))


def kdd_moves(d):
    def boundary(S):
        x = sum(1 for t in S if t[0] == 0)
        y = len(S) - x
        return [((0, i), (1, y), d - y) for i in range(x)] + [
            ((1, i), (0, x), d - x) for i in range(y)]

    def internal(S):
        return [(u, v) for u in S for v in S if u[0] == 0 and v[0] == 1]
    return boundary, internal


def canon_rook(S, rem, add):
    T = [x for x in S if x != rem]
    if add is not None:
        T.append(add)
    best = None
    for cells in (T, [(c, r) for r, c in T]):
        rows = sorted({r for r, _ in cells})
        for perm in itertools.permutations(rows):
            rm = {r: i for i, r in enumerate(perm)}
            pat = {}
            for r, c in cells:
                pat[c] = pat.get(c, 0) | (1 << rm[r])
            key = tuple(sorted(pat.values(), reverse=True))
            if best is None or key < best:
                best = key
    return tuple(sorted((r, j) for j, p in enumerate(best)
                        for r in range(p.bit_length()) if (p >> r) & 1))


def rook_moves(k):
    def boundary(S):
        Rs = sorted({r for r, _ in S})
        Cs = sorted({c for _, c in S})
        out = []
        for u in S:
            r, c = u
            for c2 in Cs:
                if c2 != c and (r, c2) not in S:
                    out.append((u, (r, c2), 1))
            for r2 in Rs:
                if r2 != r and (r2, c) not in S:
                    out.append((u, (r2, c), 1))
            if k > len(Cs):
                out.append((u, (r, max(Cs) + 1), k - len(Cs)))
            if k > len(Rs):
                out.append((u, (max(Rs) + 1, c), k - len(Rs)))
        return out

    def internal(S):
        return [(u, v) for u in S for v in S if u < v and (u[0] == v[0] or u[1] == v[1])]
    return boundary, internal


def paley_tools(p):
    """ Actual Paley graph on Z_p, p = 1 mod 4, canonicalised under x -> a x + b,
    a a non-zero square: sharply transitive on arcs of each of the two types. """
    sq = sorted({(x * x) % p for x in range(1, p)})
    is_sq = [False] * p
    for x in sq:
        is_sq[x] = True
    inv = [0] * p
    inv[1] = 1
    for x in range(2, p):
        inv[x] = (p - (p // x) * inv[p % x] % p) % p
    nr = next(x for x in range(2, p) if not is_sq[x])

    def canon(S, rem, add):
        T = [x for x in S if x != rem]
        if add is not None:
            T.append(add)
        if len(T) == 1:
            return (0,)
        best = None
        for u in T:
            for v in T:
                if v == u:
                    continue
                dv = (v - u) % p
                a = inv[dv] if is_sq[dv] else (nr * inv[dv]) % p
                key = tuple(sorted((a * (x - u)) % p for x in T))
                if best is None or key < best:
                    best = key
        return best

    def boundary(S):
        inS = set(S)
        return [(u, (u + s) % p, 1) for u in S for s in sq if (u + s) % p not in inS]

    def internal(S):
        return [(u, v) for i, u in enumerate(S) for v in S[i + 1:] if is_sq[(v - u) % p]]
    return canon, boundary, internal


def kdd_chain(d, W=60):
    """ Walsh chain on (x, y), x + y <= W: (Uh)(x,y) with no lumping error.  Dense;
    the truncation error is of order W^2 4^-W. """
    st = [(x, y) for x in range(min(W, d) + 1) for y in range(min(W, d) + 1)
          if 1 <= x + y <= W and (x, y) != (d, d)]
    idx = {s: i for i, s in enumerate(st)}
    U = np.zeros((len(st), len(st)))
    for (x, y), i in idx.items():
        l, r = x * (d - y), y * (d - x)
        U[i, i] = l + r
        for T, c in (((x - 1, y), l), ((x, y + 1), l), ((x, y - 1), r), ((x + 1, y), r)):
            if T in idx:
                U[i, idx[T]] -= ETA * c
    ev = np.linalg.eigvals(U)
    return 2 * float(ev.real.min()) / d


def rayleigh_direct(n, edges, g):
    """ Rayleigh quotient of H on u = L + sum_{i<j} g_ij phi_i phi_j in L^2(nu), with
    the dense K of shared.kernels: shares no line with the closed form. """
    N = 1 << n
    codes = np.arange(N)
    a = ((codes[:, None] >> np.arange(n)) & 1).astype(float)
    nu = np.prod(np.where(a == 1, .25, .75), axis=1)
    ph = (1 - 4 * a) / np.sqrt(3)
    u = ph.sum(1) + .5 * np.einsum('ai,ij,aj->a', ph, g, ph)
    P = dense_K(n, edges)
    Ku = P @ u
    return len(edges) * float(np.sum(nu * u * (u - Ku)) / np.sum(nu * u * u))


def rayleigh_closed(Adj, g):
    n, d = len(Adj), Adj[0].sum()
    M = d * np.eye(n) - .4 * Adj
    X = (-2 * np.sqrt(3) / 5 * np.trace(Adj @ g) + .5 * np.trace(g @ M @ g)
         - .6 * np.sum(Adj * g * g))
    return .6 * d + X / (n + .5 * np.trace(g @ g))


def opt_g(Adj):
    n, d = len(Adj), Adj[0].sum()
    g = 2 * np.sqrt(3) / 5 * Adj @ np.linalg.inv(d * np.eye(n) - .4 * Adj)
    return g - np.diag(np.diag(g))


def glspec_bound(R_formula_c, d, n):
    return 1.2 - R_formula_c / d + (56. / 75) / d ** 2 + 11 * n * n * 4.0 ** (-n)


def stage_cg():
    t0 = time.time()
    out = {}
    # (1) closed-form quotient against dense K, and the proof's inequalities
    tests = {'Q3': (8, g_cube(3)), 'K5': (5, g_complete(5)), 'K6': (6, g_complete(6)),
             'C8': (8, g_cycle(8)), 'petersen': (10, g_petersen())}
    rng = np.random.default_rng(7)
    worst = 0.
    rows = []
    for name, (n, edges) in tests.items():
        Adj = np.zeros((n, n))
        for i, j in edges:
            Adj[i, j] = Adj[j, i] = 1
        d = Adj[0].sum()
        trials = [opt_g(Adj)]
        for _ in range(3):
            r = rng.normal(size=(n, n)) / d
            r = (r + r.T) / 2
            trials.append(r - np.diag(np.diag(r)))
        for g in trials:
            worst = max(worst, abs(rayleigh_direct(n, edges, g) - rayleigh_closed(Adj, g)))
        a = np.linalg.eigvalsh(Adj)
        cG = c_of_G(a, np.ones(n), d, n)
        rows.append(dict(graph=name, n=n, d=float(d), cG=cG,
                         ritz_R=2 * rayleigh_closed(Adj, trials[0]) / d))
    out['closed_form'] = dict(max_err=worst, rows=rows, status='exact_float, dense K')
    print('closed-form quotient vs dense K: max err %.2e' % worst)

    # (2) the bound and the Jensen floor on the scan graphs
    d_ = json.load(open(os.path.join(RESULTS, 'degree_scan.json')))
    recs = d_['records']
    built, rebuilt = scan_graphs(recs)
    srows = []
    viol = floor_viol = 0
    for key, r in recs.items():
        if key not in built:
            continue
        n, edges = built[key]
        Adj = np.zeros((n, n))
        for i, j in edges:
            Adj[i, j] = Adj[j, i] = 1
        d = int(r['d'])
        a = np.linalg.eigvalsh(Adj)
        cG = c_of_G(a, np.ones(n), d, n)
        tau = float(np.sum(a ** 3)) / (n * d * d)
        floor = 12 / (25 - 10 * tau)
        R = float(r['R'])
        ub = glspec_bound(cG, d, n)
        viol += R > ub + 1e-9
        floor_viol += cG < floor - 1e-12
        srows.append(dict(key=key, n=n, d=d, tau=tau, R=R, cG=cG, c_floor=floor, ub=ub,
                          d_deficit=d * (1.2 - R)))
    rat = [x['d_deficit'] / x['cG'] for x in srows]
    rat0 = [x['d_deficit'] / x['c_floor'] for x in srows]
    out['scan'] = dict(rows=srows, graphs=len(srows), bound_violations=int(viol),
                       floor_violations=int(floor_viol),
                       ratio_deficit_over_cG=[min(rat), float(np.median(rat)), max(rat)],
                       ratio_deficit_over_floor=[min(rat0), float(np.median(rat0)), max(rat0)],
                       rebuilt=rebuilt,
                       status='R exact (degree_scan.py); bound closed form')
    print('scan: %d graphs, bound violations %d, floor violations %d; deficit/cG %s, '
          'deficit/floor %s' % (len(srows), viol, floor_viol, out['scan']['ratio_deficit_over_cG'],
                                out['scan']['ratio_deficit_over_floor']))

    # (3) the five families
    fam = {}

    def run(name, sizes, spec, build, ks, depth=None):
        rows = []
        for s in sizes:
            a, mult, d, n = spec(s)
            cG = c_of_G(a, mult, d, n)
            rec = dict(size=s, d=int(d), cG=cG, ritz={})
            start, canon, boundary, internal = build(s)
            for k in ks:
                if k == 4 and name == 'paley':
                    continue
                if name == 'paley' and k == 3 and s > 2000:
                    continue
                X, N, asym = phi_ritz(start, canon, boundary, internal, k, depth)
                rec['ritz'][k] = dict(R=2 * X / d, d_deficit=d * (1.2 - 2 * X / d), orbits=N,
                                      asym=asym)
            rows.append(rec)
            print(name, s, 'cG %.5f' % cG, {k: round(v['d_deficit'], 5) for k, v in rec['ritz'].items()},
                  'orbits', [v['orbits'] for v in rec['ritz'].values()], flush=True)
        kk = max(rows[-1]['ritz'])
        last, prev = rows[-1], rows[-2]
        if kk in prev['ritz']:
            x1, x0 = last['ritz'][kk]['d_deficit'], prev['ritz'][kk]['d_deficit']
            f = prev['d'] / last['d']              # one Richardson step in 1/d, not a fit
            fam[name] = dict(rows=rows, richardson=(x1 - f * x0) / (1 - f), k=kk,
                             status='phi-Ritz: rigorous upper bound on R up to delta^2, so a '
                                    'lower bound on d*deficit; k-stability is evidence for equality')
            print('  Richardson', fam[name]['richardson'], flush=True)
        else:
            fam[name] = dict(rows=rows, status='phi-Ritz')
    run('K_n', [256, 1024, 4096, 16384], spec_complete,
        lambda n: ((0,), canon_clique, *clique_moves(n)), (2, 3, 4))
    run('Q_m', [256, 1024, 4096], spec_cube,
        lambda m: ((0,), canon_cube, *cube_moves(m)), (2, 3), depth=5)
    run('K_dd', [64, 256, 1024, 4096], spec_kdd,
        lambda d: (((0, 0),), canon_kdd, *kdd_moves(d)), (2, 3, 4))
    run('H2k', [256, 1024, 4096, 16384], spec_rook,
        lambda k: (((0, 0),), canon_rook, *rook_moves(k)), (2, 3, 4))

    def pal(p):
        c, b, i = paley_tools(p)
        return (0,), c, b, i
    run('paley', [101, 401, 1601, 10009], spec_paley, pal, (2, 3))
    out['families'] = fam

    # (4) K_{d,d} by the exact Walsh chain, a route sharing nothing with the Ritz code
    ch = []
    assert abs(kdd_chain(8) - 1.1013001777) < 1e-8
    for d in (64, 128, 256, 512, 1024):
        R = kdd_chain(d)
        ch.append(dict(d=d, R=R, d_deficit=d * (1.2 - R)))
        print('K_dd chain', ch[-1], flush=True)
    a, b = ch[-2]['d_deficit'], ch[-1]['d_deficit']
    out['K_dd_chain'] = dict(rows=ch, richardson=2 * b - a,
                             status='exact Walsh chain truncated at x+y<=60 (error W^2 4^-W); '
                                    'gate K_{8,8} = 1.1013001777')
    print('  chain Richardson %.5f (4/7 = %.5f)' % (2 * b - a, 4 / 7))
    out['seconds'] = time.time() - t0
    merge('cg', out)
    print('seconds %.1f' % out['seconds'])


# ------------------------------------------------------------------ chains (F-hc-64)
def cell_chain(cells, adj, W):
    """ Walsh U on occupancy vectors x, 1 <= |x| <= W, of a graph whose sites split
    into cells of twins: adj[p][q] says cells p, q are completely joined (p = q: the
    cell is a clique).  The product of the Sym(cell) lies in Aut, so x is an orbit
    label and the lumping is exact (thm:glperron).  The cut at W is a truncation of
    W_T, a rigorous upper bound on R (prop:glcw(c)). """
    assert W < sum(cells)
    t = len(cells)
    st = [x for x in itertools.product(*[range(min(W, s) + 1) for s in cells])
          if 1 <= sum(x) <= W]
    idx = {x: i for i, x in enumerate(st)}
    I, J, V = [], [], []
    for x, i in idx.items():
        b = 0.
        for p in range(t):
            for r in range(t):
                c = x[p] * (cells[r] - x[r]) * bool(adj[p][r])
                if c == 0:
                    continue
                b += c
                y = list(x)
                y[p] -= 1
                z = list(x)
                z[r] += 1
                for T in (tuple(y), tuple(z)):
                    if T in idx:
                        I.append(i), J.append(idx[T]), V.append(-ETA * c)
        I.append(i), J.append(i), V.append(b)
    return sp.csc_matrix((V, (I, J)), shape=(len(st), len(st))), len(st)


def low_inverse(U, guess):
    """ Smallest (Perron) eigenvalue of the M-matrix U by inverse iteration. """
    N = U.shape[0]
    sigma = guess * .7
    lu = splu((U - sigma * sp.identity(N, format='csc')).tocsc())
    v = np.ones(N) / np.sqrt(N)
    mu = guess
    for _ in range(300):
        w = lu.solve(v)
        v = w / np.linalg.norm(w)
        mu2 = sigma + 1 / (v @ lu.solve(v))
        if abs(mu2 - mu) < 1e-13 * abs(mu2):
            mu = mu2
            break
        mu = mu2
    res = float(np.abs(U @ v - mu * v).max() / np.abs(v).max())
    assert (v > 0).all() or (v < 0).all()
    assert res < 1e-8
    return float(mu), res


def cell_R(cells, adj, W, guess=.6):
    d = sum(c for c, a in zip(cells, adj[0]) if a) - bool(adj[0][0])
    U, N = cell_chain(cells, adj, W)
    X, res = low_inverse(U, guess * d)
    return 2 * X / d, d, N, res


def multipartite(t):
    return [[p != r for r in range(t)] for p in range(t)]


def blow5():
    return [[((p - r) % 5 in (1, 4)) for r in range(5)] for p in range(5)]


def edges_of(cells, adj):
    """ Edge list of a twin-cell graph, for the gates. """
    lab = [p for p, s in enumerate(cells) for _ in range(s)]
    n = len(lab)
    return n, [(i, j) for i in range(n) for j in range(i + 1, n) if adj[lab[i]][lab[j]]]


def spec_multipartite(s, t):
    return [(t - 1.) * s, 0., -s * 1.], [1., t * (s - 1.), t - 1.], (t - 1) * s, s * t


def spec_blow5(s):
    return ([2 * s * np.cos(2 * np.pi * j / 5) for j in range(5)] + [0.],
            [1.] * 5 + [5 * (s - 1.)], 2 * s, 5 * s)


def rook_profile(k):
    """ b_min(w) on H(2,k): Lindsey (1964) [imported], rows filled in order. """
    n = k * k
    w = np.arange(1, n, dtype=np.int64)
    a, r = w // k, w % k
    e = a * k * (k - 1) // 2 + k * a * (a - 1) // 2 + r * (r - 1) // 2 + r * a
    return 2 * (k - 1) * w - 2 * e


def g_rook(k):
    return [(i, j) for i in range(k * k) for j in range(i + 1, k * k)
            if i // k == j // k or i % k == j % k]


def stage_chains():
    t0 = time.time()
    out = {}
    # gates: a dense K from shared.kernels (small), or W_T on all subsets
    gates = []
    for name, cells, adj in (('K_{4,4,4}', [4] * 3, multipartite(3)),
                             ('K_{3,3,3,3}', [3] * 4, multipartite(4)),
                             ('C5[2]', [2] * 5, blow5())):
        n, edges = edges_of(cells, adj)
        R = cell_R(cells, adj, n - 1)[0]
        Rw = R_walsh(n, edges)
        gates.append(dict(graph=name, n=n, R_chain=R, R_walsh=Rw, diff=abs(R - Rw)))
        print(gates[-1], flush=True)
        assert abs(R - Rw) < 1e-9
    assert abs(cell_R([8, 8], multipartite(2), 15)[0] - 1.1013001777) < 1e-8
    out['gates'] = gates

    def fam(name, cells_of, adj, sizes, W, spec, target):
        rows = []
        for s in sizes:
            t1 = time.time()
            R, d, N, res = cell_R(cells_of(s), adj, W)
            a, mult, dd, n = spec(s)
            assert dd == d
            rows.append(dict(s=s, d=d, n=n, R=R, d_deficit=d * (1.2 - R),
                             cG=c_of_G(a, mult, d, n), states=N, res=res))
            print(name, s, {k: rows[-1][k] for k in ('d', 'd_deficit', 'cG', 'states')},
                  round(time.time() - t1, 1), flush=True)
        rich = [(y['d_deficit'] - x['d'] / y['d'] * x['d_deficit']) / (1 - x['d'] / y['d'])
                for x, y in zip(rows, rows[1:])]
        print('  Richardson %s, c(G) limit %.5f' % (np.round(rich, 5), target), flush=True)
        return dict(rows=rows, W=W, richardson=rich, cG_limit=target,
                    status='exact chain, both sides of the coefficient; a truncation at '
                           '|x|<=W (rigorous upper bound on R); Richardson one step in 1/d')
    out['K_sss'] = fam('K_sss', lambda s: [s] * 3, multipartite(3),
                       [256, 512, 1024, 2048], 40, lambda s: spec_multipartite(s, 3), 2 / 3)
    out['K_s4'] = fam('K_s4', lambda s: [s] * 4, multipartite(4),
                      [512, 1024], 28, lambda s: spec_multipartite(s, 4), 12 / 17)
    out['C5s'] = fam('C5s', lambda s: [s] * 5, blow5(),
                     [256, 512, 1024], 16, spec_blow5, 16 / 29)
    # the other side of the bracket on H(2,k): J on Lindsey's profile
    for k in (3, 4):
        assert np.all(b_profile(k * k, g_rook(k)) == rook_profile(k))
    lind = []
    for k in (16, 32, 64, 128, 256):
        b = rook_profile(k)
        assert np.all(b == b[::-1])
        R = k * k * (1 - J_top(b, k * k * (k - 1)))
        d = 2 * (k - 1)
        a, mult, _, n = spec_rook(k)
        lind.append(dict(k=k, d=d, R_J=R, d_deficit_upper=d * (1.2 - R),
                         cG=c_of_G(a, mult, d, n)))
        print(lind[-1], flush=True)
    out['lindsey_H2k'] = dict(rows=lind, status='certified lower bound on R by thm:gliso, '
                              "given Lindsey's profile [imported, brute-forced at k = 3, 4]")
    out['seconds'] = time.time() - t0
    merge('chains', out)


# ------------------------------------------------------------------ hetero (F-hc-62)
SWITCH_B = 2 * np.sqrt(3) / 5


def rook_edge_energy(al, g1, g2, k):
    """ <u,(1-K_e)u> for one edge of H(2,k), u = al sum phi_i + g1 (adjacent pairs) +
    g2 (non-adjacent pairs).  Blocks of prop:glphi(a): S = {} gives (al, al, g1);
    S = {l} gives (g_li, g_lj, 0) with k-2 sites (g1,g1), 2(k-1) sites (g1,g2) and
    (k-1)(k-2) sites (g2,g2). """
    t0 = 2 * al * al + g1 * g1 - (2 * al / np.sqrt(5) + np.sqrt(.6) * g1) ** 2
    return (t0 + (k - 2) * 1.2 * g1 * g1 + 2 * (k - 1) * (g1 * g1 + g2 * g2 - (g1 + g2) ** 2 / 5)
            + (k - 1) * (k - 2) * 1.2 * g2 * g2)


def rook_site_mass(al, g1, g2, k):
    """ sum_{S contains y} u_S^2. """
    return al * al + 2 * (k - 1) * g1 * g1 + (k - 1) ** 2 * g2 * g2


def switched_trial(k, t):
    """ Rook-supported trial on Q_d + H(2,k) with t switches: minimum of the quadratic
    form over (al, g1, g2), so a rigorous upper bound on R(G) up to delta^2 and float.
    Edges inside the cube act as 0; t edges of the rook part are gone (edge-transitive,
    so any t cost the same); each of the 2t cut edges costs (4/5) sum_{S contains y} u_S^2. """
    def energy(x):
        return ((k * k * (k - 1) - t) * rook_edge_energy(*x, k)
                + 2 * t * .8 * rook_site_mass(*x, k))
    norm = np.array([k * k, k * k * (k - 1.), k * k * (k - 1.) ** 2 / 2])
    I = np.diag(1 / np.sqrt(norm))
    Q = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            Q[i, j] = (energy(I[i] + I[j]) - energy(I[i] - I[j])) / 4
    ev, vec = np.linalg.eigh((Q + Q.T) / 2)
    return float(ev[0]), I @ vec[:, 0]


def rayleigh_kernel(n, A, u):
    """ Rayleigh quotient of H in L^2(nu) on the 2^n-vector u, with K_e from
    shared.kernels applied entrywise: no block rule. """
    Ke = np.asarray(SK.edge_kernel(2, 'same'), dtype=float)
    N = 1 << n
    codes = np.arange(N, dtype=np.int64)
    Hu = np.zeros(N)
    for i in range(n):
        for j in range(i + 1, n):
            if not A[i, j]:
                continue
            ai, aj = (codes >> i) & 1, (codes >> j) & 1
            s = 2 * ai + aj
            base = codes & ~((1 << i) | (1 << j))
            Ku = np.zeros(N)
            for t in range(4):
                Ku += Ke[s, t] * u[base | ((t >> 1) << i) | ((t & 1) << j)]
            Hu += u - Ku
    bits = ((codes[:, None] >> np.arange(n)) & 1)
    nu = np.prod(np.where(bits == 1, .25, .75), axis=1)
    return float(np.sum(nu * u * Hu) / np.sum(nu * u * u))


def cube_c(m):
    j = np.arange(m + 1, dtype=float)
    w = np.exp(gammaln(m + 1) - gammaln(j + 1) - gammaln(m - j + 1) - m * np.log(2.))
    return c_of_G(m - 2 * j, w, m, 1)


def switched_graph(k, NX, t, seed=5):
    """ Y = H(2,k) joined by t disjoint edge switches to X, a random connected
    bipartite circulant of degree d on NX sites. """
    d, nY = 2 * (k - 1), k * k
    n = nY + NX
    A = np.zeros((n, n), dtype=np.int8)
    for i, j in g_rook(k):
        A[i, j] = A[j, i] = 1
    N = NX // 2
    rng = np.random.default_rng(seed)
    while True:
        S = rng.choice(N, d, replace=False)
        A[nY:, nY:] = 0
        for i in range(N):
            for x in S:
                u, v = nY + i, nY + N + (i + x) % N
                A[u, v] = A[v, u] = 1
        if sp.csgraph.connected_components(sp.csr_matrix(A[nY:, nY:]), directed=False)[0] == 1:
            break
    cnt = 0
    for r in range(k):
        for c in range(0, k - 1, 2):
            if cnt == t:
                break
            y, yp = r * k + c, r * k + c + 1
            u, v = nY + cnt, nY + N + (cnt + int(S[0])) % N
            assert A[y, yp] and A[u, v]
            A[y, yp] = A[yp, y] = A[u, v] = A[v, u] = 0
            A[y, u] = A[u, y] = A[yp, v] = A[v, yp] = 1
            cnt += 1
    assert cnt == t and (A.sum(0) == d).all()
    return A, d, nY


def ritz_weight2(A, d):
    """ H compressed to all phi_i and phi_i phi_j, unconstrained, by the block rules.
    A subspace: a rigorous upper bound on R up to delta^2. """
    n = len(A)
    Asp = sp.csr_matrix(A.astype(float))
    iu = np.triu_indices(n, 1)
    M = len(iu[0])

    def mv(x):
        x = np.asarray(x).ravel()
        al = x[:n]
        g = np.zeros((n, n))
        g[iu] = x[n:]
        g = g + g.T
        Ag = Asp @ g
        ya = .8 * d * al - .2 * (Asp @ al) - SQ3_5 * Ag.diagonal()
        Yg = (1.6 * d - 1.2 * A) * g - .2 * (Ag + Ag.T) - SQ3_5 * A * (al[:, None] + al[None, :])
        return np.concatenate([ya, Yg[iu]])
    L = LinearOperator((n + M, n + M), matvec=mv, dtype=float)
    v0 = np.concatenate([np.ones(n) / np.sqrt(n), np.zeros(M)])
    v0 += 1e-3 * np.random.default_rng(1).normal(size=n + M) / np.sqrt(n + M)
    ev, vec = eigsh(L, k=1, which='SA', v0=v0, tol=1e-7, ncv=40, maxiter=2000)
    return float(ev[0]), vec[:, 0]


def uniform_trial(A, d):
    """ The trial of prop:glspec on A: uniform weight-one amplitude. """
    n = len(A)
    Af = A.astype(float)
    a, Q = np.linalg.eigh(Af)
    gs = SWITCH_B * (Q * (a / (d - .4 * a))) @ Q.T
    g = gs - np.diag(np.diag(gs))
    Mg = d * g - .4 * Af @ g
    num = -SWITCH_B * np.sum(Af * g) + .5 * np.sum(g * Mg) - .6 * np.sum(Af * g * g)
    return .6 * d + num / (n + .5 * np.sum(g * g)), c_of_G(a, np.ones(n), d, n), \
        .48 * np.sum((Q * Q) * (a * a / (d - .4 * a))[None, :], axis=1)


def stage_hetero():
    t0 = time.time()
    out = {}
    # (1) the closed-form energy against the kernel: Y = H(2,3), X = K_{4,4}, n = 17
    worst = 0.
    k = 3
    nY, n = 9, 17
    AY = np.zeros((nY, nY), dtype=int)
    for i, j in g_rook(k):
        AY[i, j] = AY[j, i] = 1
    codes = np.arange(1 << n, dtype=np.int64)
    bits = ((codes[:, None] >> np.arange(nY)) & 1).astype(float)
    ph = (1 - 4 * bits) / np.sqrt(3)
    for t in (0, 1, 2):
        A = np.zeros((n, n), dtype=int)
        A[:nY, :nY] = AY
        A[nY:13, 13:] = A[13:, nY:13] = 1
        for r in range(t):
            y, yp, x, xp = 3 * r, 3 * r + 1, 9 + r, 13 + r
            assert A[y, yp] and A[x, xp]
            A[y, yp] = A[yp, y] = A[x, xp] = A[xp, x] = 0
            A[y, x] = A[x, y] = A[yp, xp] = A[xp, yp] = 1
        assert (A.sum(0)[:nY] == 4).all() and (A.sum(0)[nY:] == 4).all()
        ev, (al, g1, g2) = switched_trial(k, t)
        G = np.where(AY == 1, g1, g2)
        np.fill_diagonal(G, 0.)
        u = al * ph.sum(1) + .5 * np.einsum('ai,ij,aj->a', ph, G, ph, optimize=True)
        worst = max(worst, abs(ev - rayleigh_kernel(n, A, u)))
    out['closed_form_vs_kernel'] = dict(max_err=worst, graph='H(2,3) + K_{4,4}, n = 17, t = 0,1,2',
                                        status='exact_float, K_e from shared.kernels')
    print('closed-form trial vs kernel: %.2e' % worst, flush=True)
    assert worst < 1e-11
    # (2) Q_d + H(2,k), t = ceil(d log2 log2 d); the analytic floor of prop:glhetero
    rows = []
    for k in (64, 256, 1024, 4096, 1 << 20):
        d = 2 * (k - 1)
        t = int(np.ceil(d * log2(log2(d))))
        X, _ = switched_trial(k, t)
        R = 2 * X / d
        a, mult, _, n_ = spec_rook(k)
        cY = c_of_G(a, mult, d, n_)
        floor = cY - (16 / 5) * (t / k ** 2) * (1 + 4 / (3 * d)) - (56 / 75) / d
        rows.append(dict(k=k, d=d, t=t, t_over_nY=t / k ** 2, R_upper=R,
                         d_deficit_lower=d * (1.2 - R), analytic_floor=floor, c_rook=cY,
                         c_cube=cube_c(d)))
        print(rows[-1], flush=True)
        assert rows[-1]['d_deficit_lower'] >= floor - 1e-9
    out['switched'] = dict(rows=rows, status='rigorous upper bound on R(G_k) up to delta^2 and '
                           'float; c(G) equals c_cube up to the interlacing term, below 1e-30')
    # (3) unconstrained weight <= 2 Ritz on actual graphs: does the amplitude move?
    loc = []
    for (k, NX, t) in ((8, 1024, 14), (16, 1024, 30), (16, 1024, 60)):
        t1 = time.time()
        A, d, nY = switched_graph(k, NX, t)
        n = len(A)
        Q2, c, ci = uniform_trial(A, d)
        ev, x = ritz_weight2(A, d)
        al = x[:n]
        loc.append(dict(k=k, d=d, n=n, t=t, c_G=c, c_i_Y=float(ci[:nY].mean()),
                        c_i_X=float(ci[nY:].mean()), uniform_d_deficit=d * (1.2 - 2 * Q2 / d),
                        ritz_d_deficit=d * (1.2 - 2 * ev / d),
                        mass_on_Y=float(np.sum(al[:nY] ** 2) / np.sum(al ** 2)),
                        site_share_Y=nY / n, seconds=time.time() - t1))
        print(loc[-1], flush=True)
    out['localisation'] = dict(rows=loc, status='rigorous upper bound on R up to delta^2; not '
                               'asymptotic; X a random bipartite circulant')
    # (4) non-transitive, d - a_2 growing: the cell family, where c(G) survives
    adj = [[True, True, False], [True, False, True], [False, True, True]]
    for s in (2, 3):
        cells = [s, s + 1, s]
        n, edges = edges_of(cells, adj)
        e_, _ = class_tops(dense_K(n, edges), n, 2)
        R = cell_R(cells, adj, n - 1)[0]
        print('cell gate s=%d: chain %.10f dense %.10f' % (s, R, n * (1 - e_)), flush=True)
        assert abs(R - n * (1 - e_)) < 1e-9
    cell = []
    for s in (1024, 2048, 4096):
        cells = [s, s + 1, s]
        R, d, N, res = cell_R(cells, adj, 28, .55)
        a = np.array([2. * s, s - 1., -(s + 1.), -1., 0.])
        mult = np.array([1., 1., 1., 2. * (s - 1), s * 1.])
        n = 3 * s + 1
        assert abs(mult.sum() - n) < 1e-9 and abs((mult * a * a).sum() - n * d) < 1e-3
        cell.append(dict(s=s, d=d, n=n, gap=d - (s - 1), R=R, d_deficit=d * (1.2 - R),
                         cG=c_of_G(a, mult, d, n)))
        print(cell[-1], flush=True)
    A = np.zeros((385, 385), dtype=np.int8)
    lab = [p for p, c in enumerate([128, 129, 128]) for _ in range(c)]
    for i in range(385):
        for j in range(i + 1, 385):
            if adj[lab[i]][lab[j]]:
                A[i, j] = A[j, i] = 1
    _, _, ci = uniform_trial(A, 256)
    x0, x1 = cell[-2]['d_deficit'], cell[-1]['d_deficit']
    out['cells'] = dict(rows=cell, richardson=2 * x1 - x0,
                        c_i_s128=[float(ci[0]), float(ci[128]), float(ci[-1])],
                        status='exact chain, truncation W = 28; [V] on one family only')
    print('cell family: Richardson %.5f; c_i at s = 128 %s' % (2 * x1 - x0, out['cells']['c_i_s128']))
    out['seconds'] = time.time() - t0
    merge('hetero', out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', required=True,
                    choices=['walsh', 'iso', 'series', 'bounds', 'cluster',
                             'cover', 'phi', 'scan', 'general', 'cg', 'chains',
                             'hetero'])
    ap.add_argument('--m', type=int, nargs='*', default=None)
    ap.add_argument('--plan', type=str, default=None, help='m:W,m:W,...')
    ap.add_argument('--ritz-only', action='store_true',
                    help='cluster: skip the orbit rows, compute the Ritz column')
    a = ap.parse_args()
    if a.stage == 'cluster':
        stage_cluster(a.m, a.plan, a.ritz_only)
    else:
        globals()['stage_' + a.stage]()


if __name__ == '__main__':
    main()
