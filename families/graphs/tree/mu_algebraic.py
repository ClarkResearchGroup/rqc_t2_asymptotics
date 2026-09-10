#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
mu_n(p) on the complete binary tree, p a continuous parameter in (0, 1/2],
treated as the single control parameter (chain depends on q only through
w1 = 1/(q^2+1), i.e. p = q/(q^2+1) = sqrt(w1(1-w1))).

Same subset/wall operator as mu_series_bign.py:
    (A u)(S) = |S| u(S) - p * sum_v deg_S(v) u(S XOR d(v))
S subset of E = n-1 edges, S=0 dropped (absorbing). Wall-count truncation
(keep |S|<=K) for n=31,63; full space for n=15.

Structure (diagonal wall-counts, and the (row,col,deg) triples for the
off-diagonal hops) is built ONCE per (n,K) and re-used across all p, since
only the p-prefactor changes -- this is what makes a 40-point p-sweep at
n=31 tractable in the time budget.

CLI: mu_algebraic.py   (no args; runs the full sweep, ~a few hundred s)
"""
import itertools
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from math import comb
from fractions import Fraction


def complete_binary_tree(levels):
    n = 2**levels - 1
    edges = []
    for v in range(n):
        for c in (2 * v + 1, 2 * v + 2):
            if c < n:
                edges.append((v, c))
    E = len(edges)
    vertex_edges = [0] * n
    for eid, (u, v) in enumerate(edges):
        vertex_edges[u] |= (1 << eid)
        vertex_edges[v] |= (1 << eid)
    return n, E, edges, vertex_edges


def enumerate_states(E, K):
    states = []
    for k in range(1, K + 1):
        for combo in itertools.combinations(range(E), k):
            s = 0
            for b in combo:
                s |= (1 << b)
            states.append(s)
    return states


def build_structure(E, vertex_edges, K):
    """Build diagonal wall-counts and (row,col,deg) hop triples once; the
    p-dependence is just A(p) = D - p*W where W has entries = deg."""
    states = enumerate_states(E, K)
    index = {s: i for i, s in enumerate(states)}
    dim = len(states)
    diag = np.array([bin(s).count('1') for s in states], dtype=float)
    rows, cols, degs = [], [], []
    for s, i in index.items():
        for mask in vertex_edges:
            deg = bin(s & mask).count('1')
            if deg == 0:
                continue
            t = s ^ mask
            if t == 0 or t not in index:
                continue
            rows.append(i); cols.append(index[t]); degs.append(deg)
    W = sp.csr_matrix((degs, (rows, cols)), shape=(dim, dim))
    D = sp.diags(diag)
    return D, W, dim


def smallest_eig(D, W, p, dim):
    A = (D - p * W).tocsr()
    if dim <= 300:
        w = np.linalg.eigvals(A.toarray())
        w = w[np.abs(w.imag) < 1e-9].real
        return float(np.min(w))
    w, v = spla.eigs(A, k=1, which='SR', tol=1e-10, maxiter=20000)
    assert abs(w[0].imag) < 1e-6, w[0]
    return float(w[0].real)


def aitken(seq):
    """Aitken delta-squared extrapolation of a 3-term sequence."""
    x0, x1, x2 = seq
    denom = (x2 - 2 * x1 + x0)
    if abs(denom) < 1e-14:
        return x2, float('nan')
    return x2 - (x2 - x1)**2 / denom, denom


def main():
    t_start = time.time()

    # p grid: 40 values spanning (0.02, 0.5), plus the four required points
    special = [0.4, 0.3, 4 / 17, 8 / 65]
    grid = list(np.linspace(0.02, 0.49, 36))
    ps = sorted(set(round(x, 6) for x in grid + special))
    # trim/pad to exactly 40 by merging near-duplicates and adding points
    ps = [p for p in ps if 0.02 <= p <= 0.5]
    while len(ps) > 40:
        # drop the point closest to its neighbor (not one of the specials)
        diffs = [ps[i + 1] - ps[i] for i in range(len(ps) - 1)]
        j = int(np.argmin(diffs))
        cand = ps[j] if not any(abs(ps[j] - s) < 1e-9 for s in special) else ps[j + 1]
        ps.remove(cand)
    while len(ps) < 40:
        ps.append(round(ps[-1] - 0.005, 6))
        ps = sorted(set(ps))
    ps = sorted(ps)
    print(f"n=31 p-grid: {len(ps)} points")

    # ---- n=15: full space (exact, no truncation) ----
    n15, E15, _, ve15 = complete_binary_tree(4)
    D15, W15, dim15 = build_structure(E15, ve15, E15)  # K=E=full
    print(f"n=15: full dim={dim15}")

    # ---- n=31: K=6 (converged to 1e-8 per mu_series.md) ----
    n31, E31, _, ve31 = complete_binary_tree(5)
    D31_6, W31_6, dim31_6 = build_structure(E31, ve31, 6)
    print(f"n=31: K=6 dim={dim31_6}  (build {time.time()-t_start:.1f}s)")

    # ---- n=63: K=4, corrected using n=31's K4-vs-K6 gap ----
    n63, E63, _, ve63 = complete_binary_tree(6)
    D63_4, W63_4, dim63_4 = build_structure(E63, ve63, 4)
    D31_4, W31_4, dim31_4 = build_structure(E31, ve31, 4)
    print(f"n=63: K=4 dim={dim63_4}; n=31 K=4 dim={dim31_4}  "
          f"(build {time.time()-t_start:.1f}s)")

    # subset of 10 p's for n=63 (and the correction): span the full range
    # and force-include the four required points (0.4, 0.3, 4/17, 8/65).
    ps63 = [0.02, 0.073714, 8 / 65, 0.167714, 0.221429, 4 / 17,
            0.3, 0.355714, 0.4, 0.49]
    ps63 = sorted(round(x, 6) for x in ps63)
    print(f"n=63 p-subset ({len(ps63)}): {ps63}")

    rows15 = {}
    rows31 = {}
    rows63 = {}

    for p in ps:
        mu31 = smallest_eig(D31_6, W31_6, p, dim31_6)
        rows31[p] = mu31
    print(f"n=31 sweep done ({time.time()-t_start:.1f}s)")

    for p in ps63:
        mu15 = smallest_eig(D15, W15, p, dim15)
        rows15[p] = mu15
        mu31_4 = smallest_eig(D31_4, W31_4, p, dim31_4)
        delta = rows31[p] - mu31_4  # K6 - K4 correction at n=31
        mu63_4 = smallest_eig(D63_4, W63_4, p, dim63_4)
        mu63 = mu63_4 + delta
        rows63[p] = (mu63, mu63_4, delta)
    print(f"n=15/63 sweep done ({time.time()-t_start:.1f}s)")

    # ---- report table ----
    print("\np, n15, n31, n63(corr), aitken, err_bar")
    extrap = {}
    for p in ps63:
        m15 = rows15[p]
        m31 = rows31[p]
        m63, m63_4, delta = rows63[p]
        a, denom = aitken([m15, m31, m63])
        errbar = max(abs(a - m63), abs(m63 - m31))
        extrap[p] = (a, errbar)
        print(f"{p:.6f}  {m15:.6f}  {m31:.6f}  {m63:.6f}  {a:.6f}  {errbar:.2e}"
              f"  (K4corr delta={delta:.2e})")

    print("\nfull n=31 (K=6) sweep, all 40 p:")
    for p in ps:
        print(f"{p:.6f}  {rows31[p]:.8f}")

    # ---- K5 vs K6 gap at n=31, all 40 p: error bar / convergence check ----
    D31_5, W31_5, dim31_5 = build_structure(E31, ve31, 5)
    k56_err = {}
    for p in ps:
        mu5 = smallest_eig(D31_5, W31_5, p, dim31_5)
        k56_err[p] = abs(rows31[p] - mu5)
    print(f"\nK5-vs-K6 gap at n=31 (truncation error bar), all 40 p:")
    for p in ps:
        print(f"{p:.6f}  K6-K5 gap={k56_err[p]:.2e}")

    # ---- p -> 1/2 end: K-convergence trend (K4,5,6 + Aitken-in-K) ----
    print("\np -> 1/2 end (q -> 1):")
    for pend in [0.495, 0.499, 0.4999, 0.5]:
        vals = []
        for K, (Dk, Wk, dimk) in [(4, (D31_4, W31_4, dim31_4)),
                                   (5, (D31_5, W31_5, dim31_5)),
                                   (6, (D31_6, W31_6, dim31_6))]:
            vals.append(smallest_eig(Dk, Wk, pend, dimk))
        a, _ = aitken(vals)
        print(f"  p={pend}: K4={vals[0]:.5f} K5={vals[1]:.5f} K6={vals[2]:.5f}"
              f"  Aitken-in-K={a:.5f}")

    # ---- candidate algebraic forms, fit on even-index points, test on odd ----
    from scipy.optimize import curve_fit
    ps_arr = np.array(ps)
    mu_arr = np.array([rows31[p] for p in ps])
    train = np.arange(0, len(ps), 2)
    test = np.arange(1, len(ps), 2)

    def rms_max(f, idx, *popt):
        r = mu_arr[idx] - f(ps_arr[idx], *popt)
        return float(np.sqrt(np.mean(r**2))), float(np.max(np.abs(r)))

    print("\nCandidate algebraic forms (fit on evens, test on odds):")
    fa = lambda p, c: 1 - p - 2 * p**2 / (1 + c * p)
    popt, _ = curve_fit(fa, ps_arr[train], mu_arr[train], p0=[1.0])
    print(f"  1-p-2p^2/(1+c p): c={popt[0]:.4f}  train rms/max={rms_max(fa, train, *popt)}"
          f"  test rms/max={rms_max(fa, test, *popt)}")

    fb = lambda p, a, b, d: (1 - a * p - b * p**2) / (1 - d * p)
    popt, _ = curve_fit(fb, ps_arr[train], mu_arr[train], p0=[1, 1, 1])
    print(f"  (1-ap-bp^2)/(1-dp): a,b,d={popt}  train={rms_max(fb, train, *popt)}"
          f"  test={rms_max(fb, test, *popt)}")

    fc = lambda p: 1 - p - 2 * p**2 + 2 * p**3 - 2.91 * p**4
    r = mu_arr - fc(ps_arr)
    print(f"  series p^4 (c3=2,c4=-2.91): rms/max="
          f"{np.sqrt(np.mean(r**2)):.5f}/{np.max(np.abs(r)):.5f}")

    fd = lambda p, A, B, C, D, E: np.sqrt(np.maximum(A + B * p + C * p**2, 1e-9)) + D + E * p
    popt, _ = curve_fit(fd, ps_arr[train], mu_arr[train], p0=[1, 0, -1, 0, -0.5], maxfev=20000)
    print(f"  sqrt(A+Bp+Cp^2)+D+Ep: {popt}  train={rms_max(fd, train, *popt)}"
          f"  test={rms_max(fd, test, *popt)}")

    # ---- degree<=4 polynomial P(mu,p)=0 search (least-squares null vector) ----
    terms, labels = [], []
    for i in range(5):
        for j in range(5):
            if i + j <= 4:
                terms.append(mu_arr**i * ps_arr**j)
                labels.append(f"mu^{i} p^{j}")
    M = np.vstack(terms).T
    scale = np.abs(M).max(axis=0); scale[scale == 0] = 1
    U, S, Vt = np.linalg.svd(M / scale, full_matrices=False)
    print(f"\nDegree<=4 poly null-space search: singular values (last few) "
          f"{S[-4:]}")
    c = Vt[-1] / scale
    c = c / np.max(np.abs(c))
    print("  coefficients (not integer/rational-looking):")
    for l, cc in zip(labels, c):
        if abs(cc) > 1e-3:
            print(f"    {l}: {cc:.4f}")

    print(f"\ntotal wall time: {time.time()-t_start:.1f}s")


if __name__ == '__main__':
    main()
