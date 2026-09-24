#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Large-q (small-p) series of the tree rate mu(q) = lim_n (n-1)(1-lambda_1),
p = q/(q^2+1), beyond the known mu = 1 - p - 2p^2 + O(p^3)
(`wall_reformulation_notes.md`, "Large-q (small-p) expansion").

Reuses the subset/wall operator of `mu_closedform.py` / `wall_reformulation_notes.md`:
    (A u)(S) = |S| u(S) - p * sum_v deg_S(v) * u(S XOR d(v))
on S subset of the E = n-1 edges of a complete binary tree, S = empty removed
(absorbing). mu_1(q) = smallest eigenvalue of A.

ROUTE 1 -- numerical extraction at n=7 (E=6) and n=15 (E=14), exact ARPACK
diagonalisation of the full 2^E-1 subset space at q = 8..512, fit
(mu_1 - 1 + p + 2p^2)/p^3 = c3 + c4 p linearly in p.

ROUTE 2 -- symbolic Rayleigh-Schrodinger (Bloch effective-Hamiltonian)
degenerate perturbation theory in EXACT rational arithmetic, done on the
n=7 tree after lumping by its automorphism group (order 8) into 21 orbits
(orbit counts 3,21,903,1631721 for h=1,2,3,4 per the notes) -- this keeps the
degenerate model space (both |S|=1 orbits: the root-edge orbit and the
leaf-edge orbit) at dimension 2 instead of 6, so the standard 2-state
degenerate Bloch recursion applies with no further internal degeneracy to
resolve. Orbit-lumping is exact (the generator commutes with Aut(tree), so it
block-diagonalises and the Perron/ground eigenvalue lives entirely in the
symmetric block) -- verified below against the notes' n=7 exact values at
q=2,3,4 before trusting the derived series.
"""

import itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from fractions import Fraction
import sympy as sy

from mu_ref import MU


def p_of_q(q):
    return q / (q**2 + 1.0)


# ============================================================ tree builder
def complete_binary_tree(levels):
    """ n = 2^levels - 1 vertices, BFS order, root = 0 (levels=2 -> n=3 cherry,
    levels=3 -> n=7, levels=4 -> n=15). Returns
    (n, E, edge_list, vertex_edges) with vertex_edges[v] = incident edge-bit mask. """
    n = 2**levels - 1
    edges = []
    parent_edge = {}
    for v in range(n):
        for c in (2 * v + 1, 2 * v + 2):
            if c < n:
                eid = len(edges)
                edges.append((v, c))
                parent_edge[c] = eid
    E = len(edges)
    vertex_edges = [0] * n
    for eid, (u, v) in enumerate(edges):
        vertex_edges[u] |= (1 << eid)
        vertex_edges[v] |= (1 << eid)
    return n, E, edges, vertex_edges


def build_sparse_operator(E, vertex_edges, p):
    """ Sparse A on states S = 1..2^E-1 (S=0 dropped/absorbing), float p. """
    dim = (1 << E) - 1
    rows, cols, vals = [], [], []
    for s in range(1, 1 << E):
        i = s - 1
        rows.append(i); cols.append(i); vals.append(float(bin(s).count('1')))
        for mask in vertex_edges:
            deg = bin(s & mask).count('1')
            if deg == 0:
                continue
            t = s ^ mask
            if t == 0:
                continue
            rows.append(i); cols.append(t - 1); vals.append(-p * deg)
    return sp.csr_matrix((vals, (rows, cols)), shape=(dim, dim))


def smallest_eig(E, vertex_edges, p):
    A = build_sparse_operator(E, vertex_edges, p)
    dim = A.shape[0]
    if dim <= 200:
        w = np.linalg.eigvals(A.toarray())
        w = w[np.abs(w.imag) < 1e-9].real
        return float(np.min(w))
    w, v = spla.eigs(A, k=1, which='SR', tol=1e-10, maxiter=5000)
    val = w[0]
    assert abs(val.imag) < 1e-8, val
    return float(val.real)


# ================================================================= ROUTE 1
def route1():
    print("=" * 70)
    print("ROUTE 1: numerical extraction, n=7 and n=15")
    qs = [8, 16, 32, 64, 128, 256, 512]
    results = {}
    for levels, n in [(3, 7), (4, 15)]:
        _, E, _, vertex_edges = complete_binary_tree(levels)
        row = []
        for q in qs:
            p = p_of_q(q)
            mu = smallest_eig(E, vertex_edges, p)
            y = (mu - 1 + p + 2 * p**2) / p**3
            row.append((q, p, mu, y))
        results[n] = row
        print(f"\n  n={n} (E={E}):")
        for q, p, mu, y in row:
            print(f"    q={q:4d}  p={p:.8f}  mu={mu:.12f}  y=(mu-1+p+2p^2)/p^3={y:.6f}")

    # linear fit y = c3 + c4 * p, per n, using all 7 points and also last-4
    # (small-p) subset for a Richardson-style stability check
    fits = {}
    for n, row in results.items():
        ps = np.array([r[1] for r in row])
        ys = np.array([r[3] for r in row])
        M = np.vstack([np.ones_like(ps), ps]).T
        (c3, c4), *_ = np.linalg.lstsq(M, ys, rcond=None)
        # subset fit on the 4 smallest-p points only, as an error estimate
        M2, ys2 = M[-4:], ys[-4:]
        (c3b, c4b), *_ = np.linalg.lstsq(M2, ys2, rcond=None)
        fits[n] = (c3, c4, c3b, c4b)
        print(f"\n  n={n}: full 7-pt fit  c3={c3:.5f}  c4={c4:.4f}")
        print(f"         smallest-4-p fit  c3={c3b:.5f}  c4={c4b:.4f}"
              f"   (spread as error estimate: dc3={abs(c3-c3b):.5f}, dc4={abs(c4-c4b):.4f})")

    print(f"\n  n-dependence: c3(7)={fits[7][0]:.5f} vs c3(15)={fits[15][0]:.5f}"
          f"  (delta={fits[7][0]-fits[15][0]:+.5f})")
    print(f"                c4(7)={fits[7][1]:.4f} vs c4(15)={fits[15][1]:.4f}"
          f"  (delta={fits[7][1]-fits[15][1]:+.4f})")
    return results, fits


# ================================================================= ROUTE 2
def build_orbit_lumped_n7():
    """ Exact-arithmetic orbit-lumped operator for n=7 (h=2, E=6), lumped by
    Aut(tree) (order 8: swap the two root subtrees, and independently swap
    each pair of sibling leaves). Returns (N, D, Wmat, p_states) with D the
    integer diagonal (|S| per orbit), Wmat the integer hopping-count matrix
    (so the full lumped operator is diag(D) - p*Wmat), and p_states = list of
    orbit indices with D==1 (the degenerate |S|=1 model space, put first). """
    n, E, edges, vertex_edges = complete_binary_tree(3)
    assert E == 6

    # generators of Aut(tree) as permutations of edge-bit positions 0..5
    # edges (BFS): 0:(0,1) 1:(0,2) 2:(1,3) 3:(1,4) 4:(2,5) 5:(2,6)
    def perm_apply(perm, s):
        t = 0
        for b in range(E):
            if s & (1 << b):
                t |= (1 << perm[b])
        return t

    g_root = [1, 0, 4, 5, 2, 3]   # swap root children: 0<->1, 2<->4, 3<->5
    g_leftleaf = [0, 1, 3, 2, 4, 5]   # swap leaves under vertex 1: 2<->3
    g_rightleaf = [0, 1, 2, 3, 5, 4]   # swap leaves under vertex 2: 4<->5
    gens = [g_root, g_leftleaf, g_rightleaf]

    # generate full group (order 8) by closure
    group = {tuple(range(E))}
    frontier = list(group)
    while frontier:
        new_frontier = []
        for g in frontier:
            for h in gens:
                comp = tuple(h[g[i]] for i in range(E))
                if comp not in group:
                    group.add(comp)
                    new_frontier.append(comp)
        frontier = new_frontier
    group = list(group)
    assert len(group) == 8, len(group)

    # orbits of nonempty subsets 1..63
    seen = {}
    orbit_reps = []
    for s in range(1, 1 << E):
        if s in seen:
            continue
        orb = set(perm_apply(list(g), s) for g in group)
        rep = min(orb)
        oid = len(orbit_reps)
        orbit_reps.append(rep)
        for x in orb:
            seen[x] = oid
    N = len(orbit_reps)

    D = [bin(s).count('1') for s in orbit_reps]
    Wmat = [[0] * N for _ in range(N)]
    for i, s in enumerate(orbit_reps):
        for mask in vertex_edges:
            deg = bin(s & mask).count('1')
            if deg == 0:
                continue
            t = s ^ mask
            if t == 0:
                continue
            j = seen[t]
            Wmat[i][j] += deg

    p_states = [i for i in range(N) if D[i] == 1]
    return N, D, Wmat, p_states, orbit_reps


def route2():
    print("\n" + "=" * 70)
    print("ROUTE 2: symbolic degenerate RS/Bloch perturbation theory, n=7")
    N, D, Wmat, p_idx, orbit_reps = build_orbit_lumped_n7()
    print(f"  n=7 lumped to N={N} orbits (Aut order 8); |S|=1 orbits: {p_idx}"
          f" (reps {[orbit_reps[i] for i in p_idx]})")
    assert len(p_idx) == 2, "expected exactly 2 degenerate |S|=1 orbits"

    # sanity check: lumped operator reproduces the notes' exact n=7 values
    true7 = {2: 0.3442612887, 3: 0.5448137004, 4: 0.6645273480}
    Dnp = np.array(D, dtype=float)
    Wnp = np.array(Wmat, dtype=float)
    for q, ref in true7.items():
        p = p_of_q(q)
        L = np.diag(Dnp) - p * Wnp
        w = np.linalg.eigvals(L)
        w = w[np.abs(w.imag) < 1e-9].real
        mu = float(np.min(w))
        print(f"  check q={q}: lumped mu_1={mu:.10f}  notes={ref:.10f}  diff={mu-ref:+.2e}")

    # exact rational Bloch recursion
    p_sym = sy.symbols('p')
    Q_idx = [i for i in range(N) if i not in p_idx]
    reorder = p_idx + Q_idx  # P states first
    inv = {orig: new for new, orig in enumerate(reorder)}
    Dr = [D[i] for i in reorder]
    Wr = sy.Matrix([[Fraction(Wmat[reorder[i]][reorder[j]]) for j in range(N)] for i in range(N)])
    V = -Wr  # full operator = diag(Dr) + p*V
    P_new = [0, 1]
    Q_new = list(range(2, N))

    def Pproj(M):
        # M is N x k; return rows at P_new
        return M[P_new, :]

    def Qzero_and_resolve(M):
        """ Given RHS (N x 2), return Omega^(n): zero on P rows, and on Q
        rows divide entry (i,:) by (1 - D_i) (exact Fraction/sympy Rational). """
        out = sy.zeros(N, 2)
        for i in Q_new:
            denom = sy.Integer(1 - Dr[i])
            for c in range(2):
                out[i, c] = M[i, c] / denom
        return out

    Omega = {0: sy.zeros(N, 2)}
    for c, pi in enumerate(P_new):
        Omega[0][pi, c] = 1
    Heff = {}
    order = 4
    for m in range(1, order + 1):
        Heff[m] = Pproj(V * Omega[m - 1])  # 2x2
        rhs = V * Omega[m - 1]
        for k in range(1, m):
            rhs -= Omega[m - k] * Heff[k]
        Omega[m] = Qzero_and_resolve(rhs)

    Heff_total = sy.eye(2)
    for m in range(1, order + 1):
        Heff_total += p_sym**m * Heff[m]
    Heff_total = sy.expand(Heff_total)
    print("\n  H_eff(p) (2x2, exact, to O(p^4)):")
    sy.pprint(Heff_total)

    tr = Heff_total.trace()
    det = Heff_total.det()
    disc = sy.sqrt(sy.expand(tr**2 - 4 * det))
    lam_minus = sy.expand((tr - disc) / 2)
    series = sy.series(lam_minus, p_sym, 0, order + 1).removeO()
    series = sy.expand(series)
    poly = sy.Poly(series, p_sym)
    coeffs = {d: poly.coeff_monomial(p_sym**d) for d in range(order + 1)}
    print("\n  ground eigenvalue series (exact rationals):")
    for d in range(order + 1):
        print(f"    p^{d}: {coeffs.get(d, 0)}")
    return coeffs


# =========================================================== FINAL SUMMARY
def summary(coeffs, route1_fits):
    print("\n" + "=" * 70)
    print("SUMMARY: series through p^3 and p^4, vs exact mu(q)")
    c3_exact = float(coeffs[3])
    c4_exact = float(coeffs[4])
    print(f"  n=7 EXACT symbolic: c3={coeffs[3]} = {c3_exact:.6f},"
          f" c4={coeffs[4]} = {c4_exact:.6f}")
    print(f"  n=7 route-1 fit    : c3={route1_fits[7][0]:.6f}, c4={route1_fits[7][1]:.4f}"
          "  (should match the exact values above)")
    print(f"  n=15 route-1 fit   : c3={route1_fits[15][0]:.6f}, c4={route1_fits[15][1]:.4f}"
          "  (finite-size shifted; not the n->inf limit)")

    true_mu = {q: MU[q] for q in (2, 3, 4)}
    c3, c4 = route1_fits[15][0], route1_fits[15][1]  # use n=15 as best finite-n estimate
    print(f"\n  Using n=15 route-1 (c3={c3:.4f}, c4={c4:.4f}) series at q=2,3,4:")
    print(f"  {'q':>3} {'exact mu':>10} {'p3-series':>10} {'p4-series':>10} "
          f"{'Pade[2/1]':>10} {'Pade[2/2]':>10}")
    for q, ref in true_mu.items():
        p = p_of_q(q)
        s3 = 1 - p - 2 * p**2 + c3 * p**3
        s4 = s3 + c4 * p**4
        # Pade[2/1] of (mu-1) = -p -2p^2 +c3p^3 +c4p^4, as f(p) = a1 p + a2 p^2
        #   over 1 + b1 p, matched to O(p^3)
        a1, a2, a3 = -1.0, -2.0, c3
        b1 = -a3 / a2 if a2 != 0 else 0.0
        pade21 = 1 + (a1 * p + a2 * p**2) / (1 + b1 * p)
        # Pade[2/2]: (a1 p + a2 p^2)/(1+b1 p+b2 p^2) matched to O(p^4)
        # a3 = a1*b2 ... solve b1,b2 from a3 = -a1 b2? do it properly:
        # f = a1 p + a2 p^2 + a3 p^3 + a4 p^4 + ...
        # N(p)=a1 p + a2 p^2 ; D(p) = 1+b1 p + b2 p^2 ; N = f*D matched to p^3,p^4
        a4 = c4
        # coefficient of p^3 in f*D: a3 + a2*b1 + a1*b2 = 0
        # coefficient of p^4 in f*D: a4 + a3*b1 + a2*b2 = 0
        Mb = np.array([[a2, a1], [a3, a2]])
        rhsb = -np.array([a3, a4])
        b1b2 = np.linalg.solve(Mb, rhsb)
        b1p, b2p = b1b2
        pade22 = 1 + (a1 * p + a2 * p**2) / (1 + b1p * p + b2p * p**2)
        print(f"  {q:>3} {ref:>10.5f} {s3:>10.5f} {s4:>10.5f} {pade21:>10.5f} {pade22:>10.5f}")


if __name__ == '__main__':
    results, fits = route1()
    coeffs = route2()
    summary(coeffs, fits)
