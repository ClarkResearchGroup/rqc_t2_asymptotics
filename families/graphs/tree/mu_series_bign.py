#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Wall-count-truncated large-q series of the tree rate mu(q), n=31 and n=63,
where the full 2^E-1 subset space (mu_series.py's route 1) is out of reach.

Same operator as mu_series.py:
    (A u)(S) = |S| u(S) - p * sum_v deg_S(v) u(S XOR d(v))
on S subset of E = n-1 edges (S=0 absorbing/dropped). "Walls" = |S|.

Truncation: keep only states S with 1 <= |S| <= K ("wall count" <= K).
Moves that would leave this truncated set (i.e. S XOR d(v) has |S XOR d(v)|
> K, which happens only via a "birth" step since a hop can raise |S| by at
most 1) are dropped -- the truncated operator is just the full operator's
matrix restricted to (rows, cols) both inside the truncated index set. This
is a hard variational-style truncation (not a projection/reflecting
boundary); convergence is checked empirically in K.

CLI: mu_series_bign.py <levels> <Kmax> [qlist]
  n = 2^levels - 1.  Runs K = 3..Kmax (or fewer if state count too large)
  and prints convergence + the fit for the largest converged K.
"""
import sys
import itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from math import comb


def p_of_q(q):
    return q / (q**2 + 1.0)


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
    """ All bitmasks S subset of range(E) with 1<=popcount(S)<=K. """
    states = []
    for k in range(1, K + 1):
        for combo in itertools.combinations(range(E), k):
            s = 0
            for b in combo:
                s |= (1 << b)
            states.append(s)
    return states


def build_truncated_operator(E, vertex_edges, K, p):
    states = enumerate_states(E, K)
    index = {s: i for i, s in enumerate(states)}
    dim = len(states)
    rows, cols, vals = [], [], []
    for s, i in index.items():
        rows.append(i); cols.append(i); vals.append(float(bin(s).count('1')))
        for mask in vertex_edges:
            deg = bin(s & mask).count('1')
            if deg == 0:
                continue
            t = s ^ mask
            if t == 0 or t not in index:
                continue  # drop moves leaving the truncated set (or to absorbing state)
            j = index[t]
            rows.append(i); cols.append(j); vals.append(-p * deg)
    A = sp.csr_matrix((vals, (rows, cols)), shape=(dim, dim))
    return A, dim


def smallest_eig_trunc(E, vertex_edges, K, p):
    A, dim = build_truncated_operator(E, vertex_edges, K, p)
    if dim <= 300:
        w = np.linalg.eigvals(A.toarray())
        w = w[np.abs(w.imag) < 1e-9].real
        return float(np.min(w)), dim
    w, v = spla.eigs(A, k=1, which='SR', tol=1e-10, maxiter=20000)
    val = w[0]
    assert abs(val.imag) < 1e-6, val
    return float(val.real), dim


def state_count(E, K):
    return sum(comb(E, k) for k in range(1, K + 1))


def main():
    levels = int(sys.argv[1])
    Kmax = int(sys.argv[2])
    qs = [int(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 else [16, 32, 64, 128, 256, 512]
    n, E, edges, vertex_edges = complete_binary_tree(levels)
    print(f"n={n} E={E} Kmax={Kmax}")
    for K in range(3, Kmax + 1):
        print(f"  K={K}: state count = {state_count(E, K)}")

    # convergence check at q=16
    p16 = p_of_q(16)
    prev = None
    last_diff = None
    converged_K = None
    for K in range(3, Kmax + 1):
        import time
        t0 = time.time()
        mu, dim = smallest_eig_trunc(E, vertex_edges, K, p16)
        dt = time.time() - t0
        print(f"  q=16 K={K} dim={dim} mu={mu:.12f}  ({dt:.1f}s)")
        if prev is not None:
            last_diff = abs(mu - prev)
            if last_diff < 1e-8:
                converged_K = K
                print(f"  -> converged at K={K} (|mu_K - mu_{K-1}| = {last_diff:.2e} < 1e-8)")
                prev = mu
                break
        prev = mu
    if converged_K is None:
        converged_K = Kmax
        print(f"  -> NOT converged to 1e-8 by Kmax={Kmax}; using K={Kmax} with prior-K diff as error bar")
        print(f"     |mu_Kmax - mu_(Kmax-1)| = {last_diff:.2e}" if last_diff is not None else "")

    K = converged_K
    print(f"\n  Using K={K} for the q-series and fit.")
    row = []
    for q in qs:
        p = p_of_q(q)
        mu, dim = smallest_eig_trunc(E, vertex_edges, K, p)
        y = (mu - 1 + p + 2 * p**2) / p**3
        row.append((q, p, mu, y))
        print(f"    q={q:4d}  p={p:.8f}  mu={mu:.12f}  y={y:.6f}")

    ps = np.array([r[1] for r in row])
    ys = np.array([r[3] for r in row])
    M = np.vstack([np.ones_like(ps), ps]).T
    (c3, c4), *_ = np.linalg.lstsq(M, ys, rcond=None)
    M2, ys2 = M[-4:], ys[-4:]
    (c3b, c4b), *_ = np.linalg.lstsq(M2, ys2, rcond=None)
    print(f"\n  n={n} K={K}: full-{len(qs)}-pt fit  c3={c3:.5f}  c4={c4:.4f}")
    print(f"         smallest-4-p fit  c3={c3b:.5f}  c4={c4b:.4f}"
          f"   (spread: dc3={abs(c3-c3b):.5f}, dc4={abs(c4-c4b):.4f})")


if __name__ == '__main__':
    main()
