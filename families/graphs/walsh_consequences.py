#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The consequences of theory/gap_lower_bound.tex (the Walsh form of the label
kernel) on the graph families other than graphs/complete and graphs/hypercube,
each checked on at least one instance of the family.

Every number written carries a status and a route:
    exact_float   float64 linear algebra on the exact operator, no truncation,
                  no fit.  dense = the label kernel from shared.kernels on the
                  whole class; walsh = the folded Walsh block below, on all
                  subsets; aut = the same block lumped by Aut.
    certified     a rigorous bound evaluated exactly (min cut, J on the exact
                  profile); the inequality is what is tested.
    imported      a family value read from that family's notes.

THE FOLDED BLOCKS.  K Z_A = sum_B W(A,B) Z_B (lem:glwalsh) and Z Z_A = Z_{A^c},
so W_T commutes with complement.  Sites are bits MSB-first (site i = bit n-1-i),
matching shared/orbits.py.  On reps R = {A : site 0 not in A, A != empty},
    M_s(A,B) = W(A,B) + s W(A,B^c),  s = +1, -1,
and spec(K | even class) = {1} + spec(M_+), spec(K | odd class) = {1} + spec(M_-).
M_+ >= 0 entrywise, M_- has no sign.

OPERATOR.  W is built from the closed form, so stage core compares it against a
dense K from shared.kernels.edge_kernel, in both sectors, where dense fits.

STAGES (each under the 600 s cap; run separately):
    core   every family at small n, q = 2, 3: class tops by dense K and by M_s;
           the mixed top; Aut-lumped tops; Perron vector, f(0), its sign;
           cor:glmincut, thm:gliso, thm:glupper, prop:glspec.
    depth  dense spectral K^T at n <= 12: cor:glsigneddepth, prop:glsuper,
           prop:glargweight, at every label and depth.
    wall   the full free-fermion spectra of path and cycle from the wall grading of
           W_T, n <= 12, q = 2, 3, 5, dense K where it fits; the odd top of the cycle
           and its vanishing amplitude at single-zero labels (F105).
    big    n = 24 (LPS X^{5,3}, Cayley sym_*): Aut-lumped folded blocks and the
           exact profile.
    prism, rr, star, tree, clique   family-specific reach; see each function.
    starcw the two test functions of prop:stargap, star/theory_working_notes.tex.
    tower  the growing-degree Cayley towers: inputs of (E), Perron law at n = 24.

Usage:  python walsh_consequences.py --stage {core,depth,wall,big,prism,rr,star,starcw,tree,clique,tower}
        (TREE_J_ONLY=1 stops stage tree after the profile sweeps)
"""

import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
           'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS', 'NUMBA_NUM_THREADS'):
    os.environ.setdefault(_v, '4')

import argparse                                                     # noqa: E402
import datetime                                                     # noqa: E402
import json                                                         # noqa: E402
import sys                                                          # noqa: E402
import time                                                         # noqa: E402
from math import comb                                               # noqa: E402

import networkx as nx                                               # noqa: E402
import numpy as np                                                  # noqa: E402
import scipy.linalg as sla                                          # noqa: E402
import scipy.sparse as sp                                           # noqa: E402
from scipy.sparse.linalg import eigs                                # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
from shared import kernels as SK                                    # noqa: E402
from shared import orbits as SO                                     # noqa: E402

RESULTS = os.path.join(HERE, 'results')
JSON = os.path.join(RESULTS, 'walsh_consequences.json')


def merge(key, value):
    """ One JSON, several stages run side by side: take a lock file around the read and
    the write. """
    os.makedirs(RESULTS, exist_ok=True)
    lock = JSON + '.lock'
    while True:
        try:
            os.close(os.open(lock, os.O_CREAT | os.O_EXCL))
            break
        except FileExistsError:
            time.sleep(.05)
    try:
        d = {}
        if os.path.exists(JSON):
            with open(JSON) as fh:
                d = json.load(fh)
        d.setdefault('meta', {})
        d['meta'].update(dict(
            script='families/graphs/walsh_consequences.py',
            theory='theory/gap_lower_bound.tex',
            units='R = n(1-lambda_1), gap per gate times n',
            updated=datetime.datetime.now().isoformat(timespec='seconds')))
        d[key] = value
        with open(JSON, 'w') as fh:
            json.dump(d, fh, indent=1, default=float)
    finally:
        os.remove(lock)


def popcount(x):
    return np.bitwise_count(np.asarray(x, dtype=np.uint64)).astype(np.int64)


def eta_of(q):
    return q / (q * q + 1.0)


# ------------------------------------------------------------------ instances
def _aut_nx(n, edges, cap=200000):
    """ Generators of Aut(G) as site permutations: every automorphism, by
    networkx, on graphs whose group is small.  `cap` guards the enumeration. """
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(edges)
    gm = nx.algorithms.isomorphism.GraphMatcher(G, G)
    out = []
    for iso in gm.isomorphisms_iter():
        out.append([iso[i] for i in range(n)])
        if len(out) > cap:
            raise RuntimeError('Aut too large for enumeration')
    return np.array(out, dtype=np.int64)


def inst(family, name, n, edges, gens=None):
    return dict(family=family, name=name, n=int(n),
                edges=[tuple(int(x) for x in e) for e in edges], gens=gens)


def leaf_swaps(n):
    """ Adjacent leaf transpositions, generating S_{n-1} on the star. """
    out = []
    for i in range(1, n - 1):
        p = list(range(n))
        p[i], p[i + 1] = p[i + 1], p[i]
        out.append(p)
    return np.array(out, dtype=np.int64)


def clique_gens(m, k):
    """ S_k^m plus the reflection of the row. """
    n = m * k
    out = []
    for c in range(m):
        for i in range(k - 1):
            p = list(range(n))
            p[c * k + i], p[c * k + i + 1] = p[c * k + i + 1], p[c * k + i]
            out.append(p)
    out.append([(m - 1 - i // k) * k + i % k for i in range(n)])
    return np.array(out, dtype=np.int64)


def instances_core():
    from families.graphs.random_regular import ensemble as RR
    from families.graphs.prism import ensemble as PR
    from families.graphs.tree import ensemble as TR
    from families.graphs.cayley import ensemble as CY
    from families.graphs.clique_path import ensemble as CP
    from families.graphs.path import ensemble as PA
    from families.graphs.cycle import ensemble as CC
    from families.graphs.star import ensemble as ST
    out = []
    for n, d, s in [(10, 3, 0), (12, 3, 0), (12, 3, 1), (12, 3, 2), (12, 3, 3),
                    (16, 3, 0), (12, 4, 0), (12, 5, 0)]:
        e = RR.edges(n, d=d, seed=s)
        out.append(inst('random_regular', 'n%d_d%d_s%d' % (n, d, s), n, e,
                        _aut_nx(n, e)))
    for n in (6, 8, 10, 12, 16):
        e = PR.edges(n)
        out.append(inst('prism', 'n%d' % n, n, e, _aut_nx(n, e)))
    e = CY.edges(6, instance='sym_tc')
    out.append(inst('cayley', 'sym_tc_m3', 6, e, _aut_nx(6, e)))
    for n in (7, 9, 11, 13, 15):
        e = TR.edges(n)
        out.append(inst('tree', 'binary_n%d' % n, n, e, _aut_nx(n, e)))
    for (m, k) in [(2, 3), (3, 2), (3, 3), (2, 4), (4, 2), (2, 5), (3, 4)]:
        n = m * k
        out.append(inst('clique_path', 'm%d_k%d' % (m, k), n,
                        CP.edges(n, m=m, k=k), clique_gens(m, k)))
    for n in (6, 8, 10, 12):
        e = ST.edges(n)                 # S_{n-1} is closed explicitly: n <= 10 only
        out.append(inst('star', 'n%d' % n, n, e, leaf_swaps(n) if n <= 10 else None))
    for n in (6, 7, 8, 10, 12):
        e = CC.edges(n)
        out.append(inst('cycle', 'n%d' % n, n, e, _aut_nx(n, e)))
    for n in (6, 7, 8, 10, 12):
        e = PA.edges(n)
        out.append(inst('path', 'n%d' % n, n, e, _aut_nx(n, e)))
    return out


# ----------------------------------------------------------- the folded blocks
def folded_walsh(n, edges, q, sign):
    """ M_s on reps A in 1 .. 2^(n-1) - 1, index A - 1 (site 0 = top bit = out). """
    eta = eta_of(q)
    N = 1 << n
    M = 1 << (n - 1)
    A = np.arange(1, M, dtype=np.int64)
    rows, cols, vals = [], [], []

    def add(src, tgt, v):
        keep = (tgt != 0) & (tgt != N - 1)
        src, tgt = src[keep], tgt[keep]
        up = (tgt & M) != 0
        rows.append(src)
        cols.append(np.where(up, (N - 1) ^ tgt, tgt) - 1)
        vals.append(np.where(up, sign * v, v))

    idx = A - 1
    for (i, j) in edges:
        bi, bj = n - 1 - i, n - 1 - j
        ii, jj = (A >> bi) & 1, (A >> bj) & 1
        same = ii == jj
        rows.append(idx[same]), cols.append(idx[same])
        vals.append(np.ones(int(same.sum())))
        d = ~same
        u = np.where(ii[d] == 1, bi, bj)
        v = np.where(ii[d] == 1, bj, bi)
        add(idx[d], A[d] & ~(np.int64(1) << u), eta)
        add(idx[d], A[d] | (np.int64(1) << v), eta)
    return sp.csr_matrix((np.concatenate(vals) / len(edges),
                          (np.concatenate(rows), np.concatenate(cols))),
                         shape=(M - 1, M - 1))


def top_real(M, left=False, v0=None, ncv=None):
    """ Largest real eigenvalue of a sparse real matrix with real spectrum (A6),
    and its eigenvector.  Dense below 600 states. """
    X = M.T if left else M
    N = X.shape[0]
    if N < 600:
        w, v = sla.eig(X.toarray())
        k = int(np.argmax(w.real))
        return float(w[k].real), v[:, k].real
    w, v = eigs(X, k=1, which='LR', tol=1e-12, ncv=ncv or min(N - 1, 60),
                maxiter=200000, v0=v0)
    return float(w[0].real), v[:, 0].real


def top_k(M, k, ncv=None):
    """ The k largest eigenvalues of M by real part. """
    N = M.shape[0]
    if N < 600:
        w = sla.eigvals(M.toarray()).real
    else:
        w = eigs(M, k=k, which='LR', tol=1e-11, ncv=ncv or min(N - 1, max(60, 3 * k)),
                 maxiter=200000, return_eigenvectors=False).real
    return [float(x) for x in np.sort(w)[::-1][:k]]


def walsh_f(n, q, y):
    """ f on the even class from the left vector y on the reps: f = 2 sum_R y_A Z_A
    minus its pi mean.  Walsh-Hadamard transform in place, all 2^n labels. """
    N = 1 << n
    c = np.zeros(N)
    c[1:(1 << (n - 1))] = y
    h = 1
    while h < N:
        lo = c.reshape(-1, 2 * h)
        a, b = lo[:, :h].copy(), lo[:, h:].copy()
        lo[:, :h], lo[:, h:] = a + b, a - b
        h *= 2
    par = popcount(np.arange(N)) & 1
    pi = SK.stationary(n, q, 'same', 0)
    f = 2 * c
    f = f - float(pi @ f)
    f[par == 1] = 0.0
    return f, pi


# ---------------------------------------------------------------- dense routes
def dense_edge(n, e, q, sector):
    Ke = np.asarray(SK.edge_kernel(q, sector), dtype=float)
    N = 1 << n
    bi, bj = n - 1 - e[0], n - 1 - e[1]
    a = np.arange(N, dtype=np.int64)
    s = ((a >> bi) & 1) * 2 + ((a >> bj) & 1)
    base = a & ~(np.int64(1) << bi) & ~(np.int64(1) << bj)
    P = np.zeros((N, N))
    for t in range(4):
        tgt = base | (np.int64(t >> 1) << bi) | (np.int64(t & 1) << bj)
        np.add.at(P, (a, tgt), Ke[s, t])
    return P


def dense_K(n, edges, q, sector='same'):
    P = np.zeros((1 << n, 1 << n))
    for e in edges:
        P += dense_edge(n, e, q, sector)
    return P / len(edges)


def dense_class_tops(n, edges, q):
    """ Second eigenvalue of K on each parity class, same sector, and of the mixed
    kernel off its absorbing label; the count of unit eigenvalues over both classes
    (A7 says 2). """
    K = dense_K(n, edges, q, 'same')
    par = popcount(np.arange(1 << n)) & 1
    tops = []
    units = 0
    for p in (0, 1):
        I = np.where(par == p)[0]
        ev = np.sort(sla.eigvals(K[np.ix_(I, I)]).real)[::-1]
        tops.append(float(ev[1]))
        units += int((np.abs(ev - 1) < 1e-10).sum())
    Km = dense_K(n, edges, q, 'mixed')
    keep = np.arange((1 << n) - 1)                     # drop the all-ones label
    ev = np.sort(sla.eigvals(Km[np.ix_(keep, keep)]).real)[::-1]
    return tops[0], tops[1], float(ev[1]), units


# ---------------------------------------------------------------- Aut lumping
def lumped_folded(n, edges, q, gens, strategy='auto'):
    """ M_s lumped by <gens>: right class functions, so row sums over the target
    orbit.  Returns (M_plus, M_minus, reps of the kept orbits, counts). """
    eta = eta_of(q)
    N = 1 << n
    canon, reps, counts, orbit_of = SO.canonical_labels(n, gens, strategy=strategy)
    full = N - 1
    comp = orbit_of[full ^ reps.astype(np.int64)]       # orbit of the complement
    no = len(reps)
    keep = np.zeros(no, dtype=bool)
    idx = np.arange(no)
    trivial = (reps == 0) | (reps == full)
    orb_full = orbit_of[full]
    keep = (idx <= comp) & ~trivial & (idx != orb_full)
    newidx = -np.ones(no, dtype=np.int64)
    newidx[keep] = np.arange(int(keep.sum()))
    sc = comp == idx                                    # self-complementary
    R = reps[keep].astype(np.int64)
    src = np.arange(len(R))
    rows, cols, vals, flips = [], [], [], []
    for (i, j) in edges:
        bi, bj = n - 1 - i, n - 1 - j
        ii, jj = (R >> bi) & 1, (R >> bj) & 1
        same = ii == jj
        rows.append(src[same]), cols.append(src[same])
        vals.append(np.ones(int(same.sum()))), flips.append(np.zeros(int(same.sum()), bool))
        d = ~same
        u = np.where(ii[d] == 1, bi, bj)
        v = np.where(ii[d] == 1, bj, bi)
        for tgt in (R[d] & ~(np.int64(1) << u), R[d] | (np.int64(1) << v)):
            s0 = src[d]
            good = (tgt != 0) & (tgt != full)
            o = orbit_of[tgt[good]]
            s0 = s0[good]
            fl = ~keep[o]
            oo = np.where(fl, comp[o], o)
            rows.append(s0), cols.append(newidx[oo])
            vals.append(eta * np.ones(len(s0))), flips.append(fl)
    r = np.concatenate(rows)
    c = np.concatenate(cols)
    v = np.concatenate(vals) / len(edges)
    f = np.concatenate(flips)
    S = int(keep.sum())
    Mp = sp.csr_matrix((v, (r, c)), shape=(S, S))
    Mm = sp.csr_matrix((np.where(f, -v, v), (r, c)), shape=(S, S))
    live = np.where(~sc[keep])[0]
    return Mp, Mm[live][:, live], R, counts[keep]


# ---------------------------------------------------------------- profile, J
def b_profile(n, edges):
    """ b(A) for every A and min over each size, enumerated.  beta[w], w = 0..n """
    N = 1 << n
    c = np.arange(N, dtype=np.int64)
    b = np.zeros(N, dtype=np.int16)
    for (i, j) in edges:
        b += (((c >> i) ^ (c >> j)) & 1).astype(np.int16)
    w = popcount(c)
    out = np.zeros(n + 1, dtype=np.int64)
    for k in range(1, n):
        out[k] = int(b[w == k].min())
    return out


def J_top(beta, nE, q):
    """ rho(J) on w = 1..n-1 for an integer profile beta[w], by the symmetric form. """
    bb = np.asarray(beta[1:-1], dtype=float) / nE
    e = eta_of(q) * np.sqrt(bb[:-1] * bb[1:])
    L = len(bb)
    return float(sla.eigvalsh_tridiagonal(1 - bb, e, select='i',
                                          select_range=(L - 1, L - 1))[-1])


def J_matrix(beta, nE, q):
    bb = np.asarray(beta[1:-1], dtype=float) / nE
    eta = eta_of(q)
    J = np.diag(1 - bb)
    for k in range(len(bb) - 1):
        J[k, k + 1] = eta * bb[k]
        J[k + 1, k] = eta * bb[k + 1]
    return J


def regular_bounds(n, edges):
    """ thm:glupper and prop:glspec, q = 2, for a regular graph; None otherwise. """
    A = np.zeros((n, n))
    for (i, j) in edges:
        A[i, j] = A[j, i] = 1
    deg = A.sum(1)
    if deg.min() != deg.max():
        return None
    d = float(deg[0])
    a = np.linalg.eigvalsh(A)
    cG = 12 / 25 * float(np.mean(a * a / (d - .4 * a)))
    return dict(d=d, cG=cG, glupper=6 / 5 - 12 / (25 * d) - 2 / (5 * d * d)
                + 3 * n * 2.0 ** (-n),
                glspec=6 / 5 - cG / d + 56 / (75 * d * d) + 11 * n * n * 4.0 ** (-n),
                d_minus_a2=d - float(a[-2]))


# ------------------------------------------------------------------ stage core
def check_instance(rec, q):
    n, edges, gens = rec['n'], rec['edges'], rec['gens']
    nE = len(edges)
    t0 = time.time()
    out = dict(family=rec['family'], name=rec['name'], n=n, q=q, nE=nE)
    Mp = folded_walsh(n, edges, q, +1)
    Mm = folded_walsh(n, edges, q, -1)
    even, h = top_real(Mp)
    odd, _ = top_real(Mm)
    even2, y = top_real(Mp, left=True, v0=np.abs(h) + 1e-3)
    out.update(even_top4=top_k(Mp, 4), odd_top4=top_k(Mm, 4))
    assert abs(even - even2) < 1e-9
    y = y if y.sum() > 0 else -y
    out.update(even_walsh=even, odd_walsh=odd, R=n * (1 - even),
               R_odd=n * (1 - odd), even_minus_odd=even - odd,
               y_min_over_max=float(y.min() / y.max()))
    if n <= 10:
        de, do, dm, un = dense_class_tops(n, edges, q)
        out.update(even_dense=de, odd_dense=do, mixed_dense=dm, unit_count=un,
                   dense_vs_walsh=max(abs(de - even), abs(do - odd)),
                   mixed_vs_even=abs(dm - even))
    # Aut
    if gens is not None and len(gens):
        P, Q, _, _ = lumped_folded(n, edges, q, gens)
        ae, _ = top_real(P)
        out.update(n_orbits=P.shape[0], aut_even=ae, aut_vs_even=abs(ae - even))
        if Q.shape[0] > 1:
            ao, _ = top_real(Q)
            out.update(aut_odd=ao, aut_odd_vs_odd=odd - ao)
    # bounds
    beta = b_profile(n, edges)
    kappa = int(beta[1:n].min())
    eta = eta_of(q)
    gap = 1 - even
    rJ = J_top(beta, nE, q)
    out.update(min_cut=kappa, beta=[int(x) for x in beta[1:n]],
               mincut_low=(1 - 2 * eta) * kappa / nE, gap=gap,
               mincut_high=kappa / nE, rho_J=rJ, R_J=n * (1 - rJ),
               J_ratio=(1 - rJ) / gap,
               ok_mincut=bool((1 - 2 * eta) * kappa / nE <= gap + 1e-12
                              and gap <= kappa / nE + 1e-12),
               ok_iso=bool(even <= rJ + 1e-12))
    if q == 2:
        rb = regular_bounds(n, edges)
        if rb:
            out.update(rb)
            out.update(ok_glupper=bool(out['R'] <= rb['glupper'] + 1e-10),
                       ok_glspec=bool(out['R'] <= rb['glspec'] + 1e-10))
    # f at the all-zero label
    if n <= 20:
        f, pi = walsh_f(n, q, y)
        par = popcount(np.arange(1 << n)) & 1
        I = np.where(par == 0)[0]
        fe = f[I]
        k = int(np.argmax(np.abs(fe)))
        # m_bar of prop:glsigned
        N = 1 << n
        wA = popcount(np.arange(1, 1 << (n - 1)))
        eps = float(q) ** (-n)
        mA = (float(q) ** (-wA) + float(q) ** (-(n - wA))) / (1 + eps)
        mbar = float(y @ mA / y.sum())
        out.update(f0=float(f[0]), f0_is_max=bool(f[0] >= fe.max() - 1e-9 * abs(f[0])),
                   absmax_over_f0=float(np.abs(fe).max() / f[0]),
                   absmax_bound=(1 + mbar) / (1 - mbar),
                   absmax_label=int(I[k]), absmax_weight=int(popcount(I[k])),
                   absmax_is_zero=bool(np.abs(fe).max() <= abs(f[0]) * (1 + 1e-9)),
                   c1_0=float(f[0] ** 2 / (pi @ (f * f))))
        if gens is not None and len(gens):
            viol = 0.0
            lab = np.arange(N, dtype=SO._min_uint_dtype(n))
            for g in gens[:min(len(gens), 8)]:
                viol = max(viol, float(np.abs(f[SO.bit_permute(lab, g, n)] - f).max()))
            out['aut_violation'] = viol / float(np.abs(f).max())
    out['wall'] = time.time() - t0
    return out


def stage_core():
    t0 = time.time()
    rows = []
    for rec in instances_core():
        for q in (2, 3):
            if rec['n'] > 13 and q != 2:
                continue
            r = check_instance(rec, q)
            rows.append(r)
            print('%-15s %-14s q=%d R=%.6f R_odd=%.6f J=%.6f cut=%d f0max=%s |f|max/f0=%.3f '
                  '[%.1fs]' % (r['family'], r['name'], q, r['R'], r['R_odd'], r['R_J'],
                               r['min_cut'], r.get('f0_is_max'),
                               r.get('absmax_over_f0', float('nan')), r['wall']), flush=True)
            if time.time() - t0 > 540:
                print('stopping: near the 600 s cap')
                merge('core', rows)
                return
    merge('core', rows)
    print('wall %.1f s' % (time.time() - t0))


# ----------------------------------------------------------------- stage depth
def depth_check(rec, q):
    """ cor:glsigneddepth, prop:glsuper, prop:glargweight on one instance, at every
    label of both classes and every depth with diag_0(T) >= 1e-9, by the spectral
    form of K on each class (float round-off sits near 1e-13 here). """
    n, edges = rec['n'], rec['edges']
    nE = len(edges)
    N = 1 << n
    K = dense_K(n, edges, q, 'same')
    wt = popcount(np.arange(N))
    eps = float(q) ** (-n)
    r = (q + 1.0) / (q - 1.0)
    sp_ = {}
    for s in (0, 1):
        I = np.where((wt & 1) == s)[0]
        pi = SK.stationary(n, q, 'same', s)[I]
        rt = np.sqrt(pi)
        S = rt[:, None] * K[np.ix_(I, I)] / rt[None, :]
        S = .5 * (S + S.T)
        lam, V = np.linalg.eigh(S)
        k = int(np.argmax(np.abs(V.T @ rt)))        # the unit mode
        assert abs(lam[k] - 1) < 1e-10
        lam, V = np.delete(lam, k), np.delete(V, k, axis=1)
        sp_[s] = (I, pi, lam, V)
    I, pi, lam, V = sp_[0]
    i0 = int(np.where(I == 0)[0][0])
    c0 = V[i0] ** 2 / pi[i0]

    def diag0(t):
        return float(c0 @ lam ** t)
    Tmax = 0
    while diag0(Tmax + 1) >= 1e-9:
        Tmax += 1
    T = np.arange(Tmax + 1)
    # max over B of (1 + |m_B^s|)/(1 - m_B^+), from the proof of prop:glargweight
    wB = np.arange(1, n)

    def m(sig):
        return (float(q) ** (-wB) + sig * float(q) ** (-(n - wB))) / (1 + sig * eps)
    C_b = {s: r ** wt[sp_[s][0]] * (1 + (1 - 2 * s) * eps) / (1 + eps)
           * float(np.max((1 + np.abs(m(1 - 2 * s))) / (1 - m(1)))) for s in (0, 1)}
    beta = b_profile(n, edges)
    J = J_matrix(beta, nE, q)
    wh = 1 - m(1)
    alpha = (q / (q + 1.0)) ** n * (1 + eps) / 2
    binom = np.array([comb(n, w) for w in wB], dtype=float)
    t_vec = wh.copy()
    out = dict(family=rec['family'], name=rec['name'], n=n, q=q, Tmax=int(Tmax))
    worst_row_neg = worst_row_max = worst_arg = worst_super = 0.0
    argmax_nonzero = 0
    pV = V / np.sqrt(pi)[:, None]
    for t in T:
        lt = lam ** int(t)
        d0 = float(c0 @ lt)
        F = (pV * lt) @ pV[i0]                      # the row of 0 at depth t
        assert abs(F[i0] - d0) < 1e-9 * max(d0, 1e-9)
        worst_row_max = max(worst_row_max, float((F.max() - F[i0]) / d0))
        worst_row_neg = max(worst_row_neg, float(-F.min() / d0))
        for s in (0, 1):
            Is, ps, ls, Vs = sp_[s]
            db = ((Vs ** 2) @ (ls ** int(t))) / ps
            worst_arg = max(worst_arg, float(np.max(db / (C_b[s] * d0))))
            if (db > d0 * (1 + 1e-9)).any():
                argmax_nonzero += 1
        sup = alpha * float(binom @ t_vec)
        worst_super = max(worst_super, d0 / sup)
        t_vec = J @ t_vec
    out.update(row_max_excess=worst_row_max, row_neg_over_F0=worst_row_neg,
               row_neg_bound=(1 + m(1)[0]) / (1 - m(1)[0]),
               argweight_worst_ratio=worst_arg, super_worst_ratio=worst_super,
               depths_with_b_above_0=int(argmax_nonzero))
    return out


def stage_depth():
    t0 = time.time()
    rows = []
    want = {'n10_d3_s0', 'n12_d3_s0', 'n12_d4_s0', 'n10', 'n12', 'sym_tc_m3',
            'binary_n11', 'm3_k3', 'm2_k5', 'm3_k4'}
    for rec in instances_core():
        if rec['name'] not in want or rec['n'] > 12:
            continue
        for q in (2, 3):
            r = depth_check(rec, q)
            rows.append(r)
            print('%-15s %-12s q=%d Tmax=%4d rowmax %.1e neg/F0 %.3f(<=%.3f) arg %.3f super %.3f '
                  'depths b>0: %d' % (r['family'], r['name'], q, r['Tmax'],
                                      r['row_max_excess'], r['row_neg_over_F0'],
                                      r['row_neg_bound'], r['argweight_worst_ratio'],
                                      r['super_worst_ratio'], r['depths_with_b_above_0']),
                  flush=True)
            if time.time() - t0 > 520:
                merge('depth', rows)
                print('stopping: near the 600 s cap')
                return
    merge('depth', rows)
    print('wall %.1f s' % (time.time() - t0))


# ------------------------------------------------------------------ stage wall
def subset_sums(vals):
    out = np.zeros(1)
    size = np.zeros(1, dtype=np.int64)
    for v in vals:
        out = np.concatenate([out, out + v])
        size = np.concatenate([size, size + 1])
    return out, size


def path_spectrum(n, q):
    """ prop:ffwalsh: 1 - sum_{k in S} e_k, S any subset of 1..n-1, one copy per class. """
    eta = eta_of(q)
    e = [(1 - 2 * eta * np.cos(k * np.pi / n)) / (n - 1) for k in range(1, n)]
    return np.sort(1 - subset_sums(e)[0])[::-1]


def cycle_spectrum(n, q, s):
    """ Even class (s = +1): antiperiodic wall momenta; odd class: periodic.  Sums over
    even subsets of the n momenta. """
    eta = eta_of(q)
    p = [(2 * k + 1) * np.pi / n if s > 0 else 2 * k * np.pi / n for k in range(n)]
    v, size = subset_sums([(1 - 2 * eta * np.cos(x)) / n for x in p])
    return np.sort(1 - v[size % 2 == 0])[::-1]


def walsh_class_f(n, q, y, s):
    """ f on class s (+1 even, -1 odd) from a left eigenvector y of M_s; complex y is
    allowed through its real and imaginary parts by the caller. """
    N = 1 << n
    c = np.zeros(N)
    c[1:(1 << (n - 1))] = y
    h = 1
    while h < N:
        lo = c.reshape(-1, 2 * h)
        a, b = lo[:, :h].copy(), lo[:, h:].copy()
        lo[:, :h], lo[:, h:] = a + b, a - b
        h *= 2
    par = popcount(np.arange(N)) & 1
    want = 0 if s > 0 else 1
    pi = SK.stationary(n, q, 'same', want)
    g = 2 * c
    f = g - float(pi @ g)
    f[par != want] = 0.0
    return f, pi


def top_block_amplitude(n, edges, q, s, k=6, tol=1e-9, starts=4):
    """ The top eigenspace of M_s, and the largest |f(b)|/sup|f| over the single-zero
    labels on it.  Krylov finds one vector per distinct eigenvalue in exact arithmetic,
    so a degenerate top needs several random starts; their span is the eigenspace. """
    M = folded_walsh(n, edges, q, s)
    rng = np.random.default_rng(0)
    vecs, top, nxt = [], None, None
    for _ in range(starts):
        w, v = eigs(M.T, k=k, which='LR', tol=1e-12, ncv=min(M.shape[0] - 1, 80),
                    maxiter=200000, v0=rng.standard_normal(M.shape[0]))
        o = np.argsort(-w.real)
        w, v = w.real[o], v[:, o]
        top = w[0] if top is None else max(top, w[0])
        for j in range(len(w)):
            if abs(w[j] - top) < tol:
                vecs.extend([v[:, j].real, v[:, j].imag])
            else:
                nxt = w[j] if nxt is None else max(nxt, w[j])
                break
    u, sv, _ = np.linalg.svd(np.column_stack(vecs), full_matrices=False)
    basis = u[:, sv > 1e-8 * sv[0]]
    N = 1 << n
    zero1 = np.array([(N - 1) ^ (1 << i) for i in range(n)])
    worst = 0.0
    for j in range(basis.shape[1]):
        f, _ = walsh_class_f(n, q, basis[:, j], s)
        worst = max(worst, float(np.abs(f[zero1]).max() / np.abs(f).max()))
    return dict(top=float(top), mult=int(basis.shape[1]), next=float(nxt),
                amp_single_zero=worst)


def stage_wall():
    t0 = time.time()
    rows = []
    from families.graphs.path import ensemble as PA
    from families.graphs.cycle import ensemble as CC
    for q in (2, 3, 5):
        for n in (4, 5, 6, 7, 8, 9, 10, 11, 12):
            pred = path_spectrum(n, q)
            e = PA.edges(n)
            dev = 0.0
            for s in (+1, -1):
                ev = np.sort(sla.eigvals(folded_walsh(n, e, q, s).toarray()).real)[::-1]
                dev = max(dev, float(np.abs(ev - pred[1:]).max()))
            r = dict(family='path', n=n, q=q, walsh_vs_formula=dev)
            if n <= 8:
                K = dense_K(n, e, q)
                par = popcount(np.arange(1 << n)) & 1
                for p in (0, 1):
                    I = np.where(par == p)[0]
                    ev = np.sort(sla.eigvals(K[np.ix_(I, I)]).real)[::-1]
                    r['dense_vs_formula_%d' % p] = float(np.abs(ev - pred).max())
            rows.append(r)
            e = CC.edges(n)
            r = dict(family='cycle', n=n, q=q)
            for s in (+1, -1):
                pred = cycle_spectrum(n, q, s)
                ev = np.sort(sla.eigvals(folded_walsh(n, e, q, s).toarray()).real)[::-1]
                r['walsh_vs_formula_%+d' % s] = float(np.abs(ev - pred[1:]).max())
                if n <= 8:
                    K = dense_K(n, e, q)
                    par = popcount(np.arange(1 << n)) & 1
                    I = np.where(par == (0 if s > 0 else 1))[0]
                    ev = np.sort(sla.eigvals(K[np.ix_(I, I)]).real)[::-1]
                    r['dense_vs_formula_%+d' % s] = float(np.abs(ev - pred).max())
            rows.append(r)
    worst = max(v for r in rows for k, v in r.items() if 'formula' in k)
    print('worst |spectrum - formula|, n = 4..12, q = 2,3,5: %.2e' % worst)
    # the odd top of the cycle and its selection rule (F105)
    sel = []
    for n in (8, 10, 12, 14, 16):
        eta = .4
        top = 1 - (2 - 2 * eta * (1 + np.cos(2 * np.pi / n))) / n
        excited = 1 - 2 * (1 - 2 * eta * np.cos(2 * np.pi / n)) / n
        r = top_block_amplitude(n, CC.edges(n), 2, -1)
        r.update(family='cycle', n=n, q=2, formula_top=float(top), formula_excited=float(excited),
                 auditor_lam_max={10: 0.944721360, 12: 0.957735027, 14: 0.965769650,
                                  16: 0.971193977}.get(n))
        sel.append(r)
        print('cycle odd n=%d top %.9f (formula %.9f) mult %d next %.9f (excited %.9f) '
              'amp at single-zero %.2e' % (n, r['top'], top, r['mult'], r['next'], excited,
                                           r['amp_single_zero']), flush=True)
    merge('wall', dict(spectrum=rows, selection=sel, worst=worst))
    print('wall %.1f s' % (time.time() - t0))


# ------------------------------------------------------------------- stage big
def big_row(family, name, n, edges, gens, q=2, relax=True, extra=None):
    t0 = time.time()
    P, Q, R, cnt = lumped_folded(n, edges, q, gens, strategy='relax' if relax else 'auto')
    te = top_k(P, 4, ncv=40)
    to = top_k(Q, 4, ncv=40)
    beta = b_profile(n, edges)
    nE = len(edges)
    rJ = J_top(beta, nE, q)
    gap = 1 - te[0]
    eta = eta_of(q)
    kappa = int(beta[1:n].min())
    out = dict(family=family, name=name, n=n, q=q, nE=nE, n_orbits=int(P.shape[0]),
               even_top4=te, odd_top4_aut=to, R=n * gap, R_odd_aut=n * (1 - to[0]),
               min_cut=kappa, mincut_low=(1 - 2 * eta) * kappa / nE, mincut_high=kappa / nE,
               gap=gap, rho_J=rJ, R_J=n * (1 - rJ), beta=[int(x) for x in beta[1:n]],
               ok_mincut=bool((1 - 2 * eta) * kappa / nE <= gap <= kappa / nE),
               ok_iso=bool(te[0] <= rJ))
    if extra:
        out.update(extra)
    rb = regular_bounds(n, edges) if q == 2 else None
    if rb:
        out.update(rb)
        out.update(ok_glupper=bool(out['R'] <= rb['glupper']),
                   ok_glspec=bool(out['R'] <= rb['glspec']))
    out['wall'] = time.time() - t0
    print('%-10s %-14s n=%d orbits=%d even %s odd(aut) %s R=%.6f R_J=%.6f [%.0fs]'
          % (family, name, n, out['n_orbits'], ' '.join('%.7f' % x for x in te[:3]),
             ' '.join('%.7f' % x for x in to[:3]), out['R'], out['R_J'], out['wall']), flush=True)
    return out


def stage_big():
    from families.graphs.lps import ensemble as LE, autgroup as LA
    from families.graphs.cayley import ensemble as CY
    t0 = time.time()
    rows = []
    e = LE.edges(5, 3)
    g = LA.automorphism_generators(5, 3)
    rows.append(big_row('lps', 'X53_Aut', 24, e, g,
                        extra=dict(imported_lam1=0.9547578912, imported_lam2=0.9547501868)))
    merge('big', rows)
    st = SO.stabilizer(g, 24, 0x7fffff)
    rows.append(big_row('lps', 'X53_Stab_single_zero', 24, e, st,
                        extra=dict(stab_order=int(st.shape[0]), imported_lam3=0.942592)))
    merge('big', rows)
    for name in ('sym_tc', 'sym_star', 'sym_bubble'):
        e = CY.edges(24, instance=name)
        rows.append(big_row('cayley', name, 24, e, _aut_nx(24, e)))
        merge('big', rows)
        if time.time() - t0 > 500:
            print('stopping: near the 600 s cap')
            return
    print('wall %.1f s' % (time.time() - t0))


def stage_prism():
    from families.graphs.prism import ensemble as PR
    t0 = time.time()
    rows = []
    for n in (18, 20, 22, 24):
        e = PR.edges(n)
        rows.append(big_row('prism', 'n%d' % n, n, e, _aut_nx(n, e)))
        merge('prism', rows)
    amp = []
    for n in (12, 16, 20):
        r = top_block_amplitude(n, PR.edges(n), 2, -1, k=8, tol=1e-9)
        r.update(n=n)
        amp.append(r)
        print('prism odd n=%d top %.9f mult %d next %.9f amp at single-zero %.2e'
              % (n, r['top'], r['mult'], r['next'], r['amp_single_zero']), flush=True)
    merge('prism_amp', amp)
    print('wall %.1f s' % (time.time() - t0))


def stage_rr():
    """ Sparse folded blocks, no lumping: the Aut of these instances is trivial. """
    from families.graphs.random_regular import ensemble as RR
    t0 = time.time()
    rows = []
    for n, d, s in [(14, 3, 0), (16, 3, 0), (18, 3, 0), (20, 3, 0), (20, 3, 1), (20, 3, 2),
                    (22, 3, 0)]:
        e = RR.edges(n, d=d, seed=s)
        Mp = folded_walsh(n, e, 2, +1)
        te = top_k(Mp, 3, ncv=40)
        del Mp
        Mm = folded_walsh(n, e, 2, -1)
        to = top_k(Mm, 3, ncv=40)
        del Mm
        beta = b_profile(n, e)
        rJ = J_top(beta, len(e), 2)
        rb = regular_bounds(n, e)
        r = dict(family='random_regular', n=n, d=d, seed=s, even_top3=te, odd_top3=to,
                 R=n * (1 - te[0]), R_odd=n * (1 - to[0]), R_J=n * (1 - rJ),
                 min_cut=int(beta[1:n].min()), ok_iso=bool(te[0] <= rJ),
                 ok_glupper=bool(n * (1 - te[0]) <= rb['glupper']),
                 ok_glspec=bool(n * (1 - te[0]) <= rb['glspec']), cG=rb['cG'],
                 glspec=rb['glspec'], glupper=rb['glupper'])
        rows.append(r)
        print('rr n=%d s=%d even %s odd %s R=%.5f R_odd=%.5f R_J=%.5f cut=%d [%.0fs]'
              % (n, s, ' '.join('%.6f' % x for x in te), ' '.join('%.6f' % x for x in to),
                 r['R'], r['R_odd'], r['R_J'], r['min_cut'], time.time() - t0), flush=True)
        merge('rr', rows)
        if time.time() - t0 > 250:      # n = 22 alone costs about 330 s
            print('stopping: near the 600 s cap')
            return


# ------------------------------------------------------------------ stage star
def star_blocks(n, q):
    """ M_s on leaf weight w = 1..n-1 (hub out): the S_{n-1}-lump of the folded block.
    Lose a leaf: w-1.  Gain the hub: the complement of (hub out, n-1-w leaves). """
    eta = eta_of(q)
    N = n - 1
    out = []
    for s in (+1, -1):
        rows, cols, vals = [], [], []
        for w in range(1, n):
            rows.append(w - 1), cols.append(w - 1), vals.append(1 - w / N)
            if w > 1:
                rows.append(w - 1), cols.append(w - 2), vals.append(eta * w / N)
            if w < n - 1:
                rows.append(w - 1), cols.append(n - 1 - w - 1), vals.append(s * eta * w / N)
        out.append(sp.csc_matrix((vals, (rows, cols)), shape=(N, N)))
    return out


def stage_star():
    from scipy.sparse.linalg import splu, LinearOperator
    t0 = time.time()
    rows = []
    for q in (2, 3, 4, 5):
        for n in (4, 8, 12, 16, 20, 32, 64, 128, 256, 448, 1024, 4096, 16384, 65536):
            Mp, Mm = star_blocks(n, q)
            r = dict(n=n, q=q)
            for key, M in (('even', Mp), ('odd', Mm)):
                if n <= 2048:
                    w = np.sort(sla.eigvals(M.toarray()).real)[::-1][:3]
                else:
                    A = M - 1.00001 * sp.identity(n - 1, format='csc')
                    lu = splu(A)
                    op = LinearOperator(A.shape, matvec=lu.solve, dtype=float)
                    v = eigs(op, k=3, which='LM', tol=1e-11, return_eigenvectors=False)
                    w = np.sort(1.00001 + 1 / v.real)[::-1]
                r[key] = [float(x) for x in w]
            r['R'] = n * (1 - r['even'][0])
            r['R_chain_limit'] = 1 - q ** -2.0
            r['even_minus_odd'] = r['even'][0] - r['odd'][0]
            if n <= 4096:
                beta = np.array([0] + [min(w, n - w) for w in range(1, n)] + [0])
                r['R_J'] = n * (1 - J_top(beta, n - 1, q))
            rows.append(r)
            print('star q=%d n=%6d R=%.6f R_J=%s lam1-lam2 ratio %.4f even-odd %.3e [%.0fs]'
                  % (q, n, r['R'], '%.5f' % r['R_J'] if 'R_J' in r else '  -  ',
                     (r['even'][0] - r['even'][1]) / (1 - r['even'][0]), r['even_minus_odd'],
                     time.time() - t0), flush=True)
    merge('star', rows)


def star_test(n, q, c, tau):
    """ h(w) = w c^w + (alpha j + gamma) c^j, j = n-1-w, on the even block.  tau = 0 is the
    exact tail, used at c = 1/q for the upper side of prop:stargap; tau > 0, c > 1/q is the
    lower side.  Returns min and max of (U h)/h, U = (n-1)(I - M_+). """
    eta = eta_of(q)
    N = n - 1
    w = np.arange(1, n, dtype=float)
    al = (eta + tau) / (1 - eta * c)
    ga = (eta * c * al + tau) / (1 - eta * c)
    h = w * c ** w + (al * (N - w) + ga) * c ** (N - w)
    Mp, _ = star_blocks(n, q)
    r = N * (h - Mp @ h) / h
    return float(r.min()), float(r.max())


def stage_starcw():
    t0 = time.time()
    rows = []
    for q in (2, 3, 5):
        for n in (32, 128, 512, 2048):
            if n * np.log(q) > 690 * 2:     # c^n underflows; the theorem covers the rest
                continue
            target = 1 - q ** -2.0
            Mp, _ = star_blocks(n, q)
            up = star_test(n, q, 1.0 / q, 0.0)[1]
            best = (-1, None)
            for dc in (.2, .1, .05, .03, .02, .01, .005, .002, .001, 3e-4, 1e-4):
                for tau in (.1, .03, .01, .003, .001, 3e-4, 1e-4, 3e-5, 1e-5):
                    lo = star_test(n, q, 1.0 / q + dc, tau)[0]
                    if lo > best[0]:
                        best = (lo, (dc, tau))
            exact = None
            if n <= 2048:
                exact = (n - 1) * (1 - float(np.sort(sla.eigvals(Mp.toarray()).real)[-1]))
            r = dict(n=n, q=q, target=target, cw_low=best[0], cw_low_at=best[1], cw_high=up,
                     exact_X=exact)
            rows.append(r)
            print('star CW q=%d n=%6d  %.6f <= X %s <= %.6f   target %.6f (dc,tau)=%s'
                  % (q, n, best[0], '=%.6f' % exact if exact else '', up, target, best[1]),
                  flush=True)
    merge('star_cw', rows)
    print('wall %.1f s' % (time.time() - t0))


# ------------------------------------------------------------------ stage tree
def tree_profile(n, edges):
    """ Exact beta(w) on a tree by min-plus knapsack: dp[v][x][w] = least cut inside the
    subtree of v with v's bit x and w sites in A. """
    ch = [[] for _ in range(n)]
    for (a, b) in edges:
        ch[min(a, b)].append(max(a, b))     # BFS fill: parent has the smaller index
    inf = 10 ** 9
    dp = [None] * n
    for v in range(n - 1, -1, -1):
        d0, d1 = np.array([0, inf]), np.array([inf, 0])
        for c in ch[v]:
            c0, c1 = dp[c]
            L = len(d0) + len(c0) - 1
            n0, n1 = np.full(L, inf, dtype=np.int64), np.full(L, inf, dtype=np.int64)
            best0 = np.minimum(c0, c1 + 1)
            best1 = np.minimum(c1, c0 + 1)
            for i in np.where(d0 < inf)[0]:
                n0[i:i + len(c0)] = np.minimum(n0[i:i + len(c0)], d0[i] + best0)
            for i in np.where(d1 < inf)[0]:
                n1[i:i + len(c1)] = np.minimum(n1[i:i + len(c1)], d1[i] + best1)
            d0, d1 = n0, n1
            dp[c] = None
        dp[v] = (d0, d1)
    b = np.minimum(dp[0][0], dp[0][1])
    b[0] = b[n] = 0
    return b


def stage_tree():
    from families.graphs.tree import ensemble as TR
    t0 = time.time()
    rows = []
    for n in (7, 15, 31, 63, 127, 255, 511, 1023, 2047, 4095):
        e = TR.edges(n)
        beta = tree_profile(n, e)
        if n <= 15:
            assert (beta == b_profile(n, e)).all(), n
        r = dict(n=n, beta_max=int(beta.max()))
        for q in (2, 3, 4, 8):
            X = (n - 1) * (1 - J_top(beta, n - 1, q))
            r['X_J_q%d' % q] = X
            r['floor_q%d' % q] = 1 - 2 * eta_of(q)
        rows.append(r)
        print('tree n=%5d (n-1)(1-rho_J): q=2 %.5f q=3 %.5f q=4 %.5f q=8 %.5f  beta_max %d [%.0fs]'
              % (n, r['X_J_q2'], r['X_J_q3'], r['X_J_q4'], r['X_J_q8'], r['beta_max'],
                 time.time() - t0), flush=True)
    merge('tree_J', rows)
    # every tree size, BFS fill: the smallest certified (n-1)(1-rho_J)
    sweep = []
    for n in range(4, 513):
        beta = tree_profile(n, TR.edges(n))
        sweep.append(dict(n=n, **{'X_J_q%d' % q: (n - 1) * (1 - J_top(beta, n - 1, q))
                                  for q in (2, 3, 4, 8)}))
    merge('tree_J_all_n', sweep)
    for q in (2, 3, 4, 8):
        k = 'X_J_q%d' % q
        print('q=%d min over n=4..512 of (n-1)(1-rho_J): %.5f at n=%d; last 100 min %.5f'
              % (q, min(r[k] for r in sweep), min(sweep, key=lambda r: r[k])['n'],
                 min(r[k] for r in sweep[-100:])), flush=True)
    if os.environ.get('TREE_J_ONLY'):
        return
    ex = []
    for n in (7, 11, 15, 18, 20, 22):
        e = TR.edges(n)
        Mp = folded_walsh(n, e, 2, +1)
        te = top_k(Mp, 3, ncv=40)
        del Mp
        Mm = folded_walsh(n, e, 2, -1)
        to = top_k(Mm, 3, ncv=40)
        del Mm
        ex.append(dict(n=n, even_top3=te, odd_top3=to, X=(n - 1) * (1 - te[0]),
                       X_odd=(n - 1) * (1 - to[0])))
        print('tree exact n=%d even %s odd %s X=%.5f X_odd=%.5f [%.0fs]'
              % (n, ' '.join('%.6f' % x for x in te), ' '.join('%.6f' % x for x in to),
                 ex[-1]['X'], ex[-1]['X_odd'], time.time() - t0), flush=True)
        merge('tree_exact', ex)


# ---------------------------------------------------------------- stage clique
def clique_blocks(m, k, q):
    """ M_s on occupancy vectors (S_k^m-lumped), and the exact profile beta(w). """
    eta = eta_of(q)
    base = k + 1
    S = base ** m
    idx = np.arange(S, dtype=np.int64)
    occ = np.stack([(idx // base ** c) % base for c in range(m)], axis=1).astype(np.int64)
    nE = m * k * (k - 1) // 2 + (m - 1) * k * k
    comp = (S - 1) - idx                                # k - w_c, digit by digit
    keep = (idx <= comp) & (idx != 0)
    newid = -np.ones(S, dtype=np.int64)
    newid[keep] = np.arange(int(keep.sum()))
    ins = occ.copy()                                    # sites of A in N[c]
    ins[:, 1:] += occ[:, :-1]
    ins[:, :-1] += occ[:, 1:]
    outs = k - occ                                      # sites outside A in N[c]
    outs[:, 1:] += k - occ[:, :-1]
    outs[:, :-1] += k - occ[:, 1:]
    b = (occ * outs).sum(1)
    total = occ.sum(1)
    n = m * k
    beta = np.zeros(n + 1, dtype=np.int64)
    for w in range(1, n):
        beta[w] = b[total == w].min()
    R0 = idx[keep]
    src = np.arange(len(R0))
    rows, cols, vals, flip = [src], [src], [1 - b[keep] / nE], [np.zeros(len(R0), dtype=bool)]

    def add(tgt, wgt, mask):
        s0, t0, wv = src[mask], tgt[mask], wgt[mask]
        good = (t0 != 0) & (t0 != S - 1)
        s0, t0, wv = s0[good], t0[good], wv[good]
        fl = ~keep[t0]
        rep = np.where(fl, comp[t0], t0)
        rows.append(s0), cols.append(newid[rep]), vals.append(eta * wv / nE), flip.append(fl)

    occ_k, ins_k, outs_k = occ[keep], ins[keep], outs[keep]
    for c in range(m):
        # lose a site of clique c: w_c * (outs in N[c]) boundary edges
        add(R0 - base ** c, (occ_k[:, c] * outs_k[:, c]).astype(float), occ_k[:, c] > 0)
        # gain a site of clique c: (k - w_c) * (ins in N[c])
        add(R0 + base ** c, ((k - occ_k[:, c]) * ins_k[:, c]).astype(float), occ_k[:, c] < k)
    r, c_, v, f = (np.concatenate(rows), np.concatenate(cols), np.concatenate(vals),
                   np.concatenate(flip))
    D = int(keep.sum())
    Mp = sp.csr_matrix((v, (r, c_)), shape=(D, D))
    Mm = sp.csr_matrix((np.where(f, -v, v), (r, c_)), shape=(D, D))
    live = np.where(R0 != comp[R0])[0]                  # an odd function vanishes on a
    return Mp, Mm[live][:, live], beta, nE              # self-complementary state


def clique_limit(m, q):
    """ The k -> infinity constant: (mean boundary) x = k lam_min(B), B = a diag(g) -
    b (I + Adj(P_m)), g the closed degree on the path of cells. """
    a, b_ = q * q / (q * q + 1.0), 1 / (q * q + 1.0)
    Adj = np.zeros((m, m))
    for c in range(m - 1):
        Adj[c, c + 1] = Adj[c + 1, c] = 1
    g = 1 + Adj.sum(1)
    B = a * np.diag(g) - b_ * (np.eye(m) + Adj)
    x = float(np.linalg.eigvalsh(B)[0])
    return m * x / (1.5 * m - 1)


def stage_clique():
    t0 = time.time()
    rows = []
    grid = [(2, 3), (3, 3), (3, 4), (4, 2), (2, 8), (8, 2), (5, 3), (3, 5), (4, 4), (5, 5), (6, 6),
            (7, 7), (3, 8), (3, 16), (3, 32), (3, 64), (4, 8), (4, 16), (4, 24), (5, 12)]
    for (m, k) in grid:
        for q in (2, 3):
            if q == 3 and (m, k) not in ((3, 4), (3, 32), (4, 16), (5, 12)):
                continue
            Mp, Mm, beta, nE = clique_blocks(m, k, q)
            te = top_k(Mp, 2, ncv=40)
            to = top_k(Mm, 2, ncv=40) if Mm.shape[0] > 2 else [float('nan')] * 2
            n = m * k
            kappa = int(beta[1:n].min())
            rJ = J_top(beta, nE, q)
            r = dict(m=m, k=k, q=q, n=n, nE=nE, even_top=te, odd_top=to, R=n * (1 - te[0]),
                     R_odd=n * (1 - to[0]), R_J=n * (1 - rJ), min_cut=kappa,
                     R_mincut_low=n * (1 - 2 * eta_of(q)) * kappa / nE,
                     R_mincut_high=n * kappa / nE, R_limit_k=clique_limit(m, q),
                     ok=bool(te[0] <= rJ + 1e-12 and (1 - te[0]) <= kappa / nE + 1e-12))
            rows.append(r)
            print('clique (m,k)=(%d,%d) q=%d n=%d R=%.5f R_odd=%.5f R_J=%.5f cut=%d [%.3f,%.3f] '
                  'limit %.5f [%.0fs]' % (m, k, q, n, r['R'], r['R_odd'], r['R_J'], kappa,
                                          r['R_mincut_low'], r['R_mincut_high'], r['R_limit_k'],
                                          time.time() - t0), flush=True)
            merge('clique', rows)
            if time.time() - t0 > 520:
                print('stopping: near the 600 s cap')
                return


def stage_tower():
    """ The Cayley towers with growing degree, sym_star and sym_bubble (d = m - 1): the
    spectral inputs of (E) at m <= 7, the set-size inputs exhaustively at m = 4, and the
    Perron law at n = 24 (d = 3, so a report of how far the fixed-degree instance is from
    the limit of thm:glamp, not a test of it). """
    from families.graphs.cayley import ensemble as CY
    t0 = time.time()
    rows = []
    for name in ('sym_star', 'sym_bubble'):
        for m in (4, 5, 6, 7):
            n = int(np.prod(range(1, m + 1)))
            e = CY.edges(n, instance=name)
            rb = regular_bounds(n, e)
            pred = 1.0 if name == 'sym_star' else 2 * (1 - np.cos(np.pi / m))
            rows.append(dict(name=name, m=m, n=n, d=rb['d'], d_minus_a2=rb['d_minus_a2'],
                             imported_gap=float(pred), cG=rb['cG'], glupper=rb['glupper'],
                             glspec=rb['glspec']))
            print('%-10s m=%d n=%d d=%d d-a2=%.6f (imported %.6f) c(G)=%.4f R<=%.4f'
                  % (name, m, n, rb['d'], rb['d_minus_a2'], pred, rb['cG'],
                     min(rb['glupper'], rb['glspec'])), flush=True)
    merge('tower', rows)
    law = []
    for name in ('sym_star', 'sym_bubble'):
        n = 24
        e = CY.edges(n, instance=name)
        beta = b_profile(n, e)
        d = 3
        w = np.arange(1, n)
        harper = w * (d - np.log2(w))
        c4free = d * w - w * (1 + np.sqrt(4 * w - 3)) / 2
        gens = _aut_nx(n, e)
        _, reps, counts, orbit_of = SO.canonical_labels(n, gens, strategy='relax')
        P, _, R, cnt = lumped_folded(n, e, 2, gens, strategy='relax')
        rho, h = top_real(P)
        _, m_ = top_real(P, left=True, v0=np.abs(h) + 1e-3)
        m_ = m_ if m_.sum() > 0 else -m_
        u = m_ / cnt
        N = 1 << n
        val = np.zeros(len(reps))
        val[orbit_of[R]] = u
        val[orbit_of[(N - 1) ^ R]] = u
        y = val[orbit_of[1:(1 << (n - 1))]]
        f, pi = walsh_f(n, 2, y)
        wt = popcount(np.arange(N))
        I = np.where((wt & 1) == 0)[0]
        fe, pe, we = f[I], pi[I], wt[I].astype(float)
        c1 = float(fe[0] ** 2 / (pe @ fe ** 2))
        mw = pe @ we
        cov = pe @ ((we - mw) * fe)
        corr2 = float(cov ** 2 / ((pe @ (we - mw) ** 2) * (pe @ fe ** 2)))
        wR = np.minimum(popcount(R), n - popcount(R))
        P1 = float(m_[wR == 1].sum() / m_.sum())
        P2 = float(m_[wR == 2].sum() / m_.sum())
        r = dict(name=name, n=n, R=n * (1 - rho), c1_over_n=c1 / n, corr2=corr2, P1=P1, P2=P2,
                 limit_c1_over_n=.75, limit_P1=.5,
                 harper_ok=bool((beta[1:n] >= harper - 1e-9).all()),
                 c4free_ok=bool((beta[1:n] >= c4free - 1e-9).all()),
                 f0_is_max=bool(fe[0] >= fe.max() - 1e-9 * fe[0]))
        law.append(r)
        print('%-10s n=24 R=%.6f c1/n=%.4f Corr2=%.4f P1=%.4f P2=%.4f harper %s c4free %s f0max %s [%.0fs]'
              % (name, r['R'], r['c1_over_n'], corr2, P1, P2, r['harper_ok'], r['c4free_ok'],
                 r['f0_is_max'], time.time() - t0), flush=True)
        merge('tower_law', law)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', required=True)
    a = ap.parse_args()
    globals()['stage_' + a.stage]()


if __name__ == '__main__':
    main()
