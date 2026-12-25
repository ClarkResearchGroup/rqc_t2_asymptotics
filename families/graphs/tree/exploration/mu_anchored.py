#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Leaf-anchored few-wall reduction of the tree wall operator.

Same operator as mu_series_bign.py / mu_algebraic.py:
    (A u)(S) = |S| u(S) - p * sum_v deg_S(v) u(S XOR d(v))
on S subset of E edges of a complete binary tree, S=0 dropped (absorbing).

Two things this file does:

(1) analyze_ground_state(levels, K, p): builds the K-wall-truncated operator
    on the complete tree of the given height, gets its ground (right)
    eigenvector, and bins its L2 mass by wall count |S| and by the wall
    edges' LEVEL (= leaf-depth of the edge's child endpoint; level 0 = a
    leaf edge). Reports whether mass is anchored near the leaves and the
    single-wall amplitude decay ratio with level.

(2) build_operator(L, K, p, boundary): the leaf-anchored semi-infinite
    problem, levels 0 (leaves) .. L-1 tracked, boundary at level L. This
    reuses the SAME finite-tree construction (levels=L+1, i.e. n=2^(L+1)-1)
    with one twist:
      - boundary='cut'  : the finite tree's own root (degree 2) IS the
        boundary -- no wall can ever appear at level L, and a wall reaching
        level L-1 can only move sideways/die, never proceed further ("root"
        wall-grading rule). This is the literal finite subtree.
      - boundary='open' : give that same root a PHANTOM extra incident edge
        (index E, never included in any enumerated state) so its degree is
        3, matching a true interior vertex of the infinite tree. Any move
        that would set the phantom edge (i.e. birth a wall AT level L) then
        lands on a state outside the enumerated set and is dropped -- this
        is exactly "drop moves creating walls above L" with the boundary
        vertex otherwise behaving like the rest of the tree.
    The two differ only in vertex_edges[root]; everything below level L is
    identical (and identical to the infinite tree) in both.

Ground energy of build_operator(L, K, p, boundary) -> mu_anchored(L, K, p),
a finite matrix whose size depends only on L, K (not on n). Convergence in
L (both boundaries) is the claimed derivation of mu(p).

CLI:
  mu_anchored.py profile <levels> <K> <p>          # step 1: ground-state analysis
  mu_anchored.py sweep <boundary> <Lmax> <Kmax> [plist]   # step 2: L,K convergence table
"""
import sys
import time
import itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from math import comb


from mu_ref import MU

TARGETS = {q / (q * q + 1): mu for q, mu in MU.items()}   # keyed by p


# ---------------------------------------------------------------- geometry --

def complete_binary_tree(levels):
    """levels = number of layers (root..leaves), n = 2**levels - 1."""
    n = 2 ** levels - 1
    edges = []  # (parent, child)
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


def leaf_depths(n, levels):
    """leaf-depth[v]: 0 for a leaf, increasing toward the root."""
    depth_root = [0] * n
    for v in range(1, n):
        depth_root[v] = depth_root[(v - 1) // 2] + 1
    maxd = levels - 1
    return [maxd - d for d in depth_root]


def edge_levels(edges, depth_leaf):
    """level of edge (parent,child) := leaf-depth of the child (0 = leaf edge)."""
    return [depth_leaf[c] for (_, c) in edges]


# --------------------------------------------------------- operator build --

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
    """diag (wall count) + (row,col,deg) hop triples, p-independent."""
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
                continue  # includes: move touches the phantom / above-L bit
            rows.append(i); cols.append(index[t]); degs.append(deg)
    W = sp.csr_matrix((degs, (rows, cols)), shape=(dim, dim))
    D = sp.diags(diag)
    return D, W, dim, states, index


def smallest_eig(D, W, p, dim, want_vec=False):
    A = (D - p * W).tocsr()
    if dim <= 300:
        if want_vec:
            w, v = np.linalg.eig(A.toarray())
            i = int(np.argmin(w.real))
            return float(w[i].real), v[:, i].real
        w = np.linalg.eigvals(A.toarray())
        w = w[np.abs(w.imag) < 1e-9].real
        return float(np.min(w)), None
    if want_vec:
        w, v = spla.eigs(A, k=1, which='SR', tol=1e-10, maxiter=20000)
        assert abs(w[0].imag) < 1e-6, w[0]
        return float(w[0].real), v[:, 0].real
    w = spla.eigs(A, k=1, which='SR', tol=1e-10, maxiter=20000, return_eigenvectors=False)
    assert abs(w[0].imag) < 1e-6, w[0]
    return float(w[0].real), None


# --------------------------------------------------- (1) ground-state scan --

def analyze_ground_state(levels, K, p, label=''):
    t0 = time.time()
    n, E, edges, vertex_edges = complete_binary_tree(levels)
    depth_leaf = leaf_depths(n, levels)
    elev = edge_levels(edges, depth_leaf)
    maxlev = max(elev)
    D, W, dim, states, index = build_structure(E, vertex_edges, K)
    mu, vec = smallest_eig(D, W, p, dim, want_vec=True)
    if vec[np.argmax(np.abs(vec))] < 0:
        vec = -vec
    vec = vec / np.linalg.norm(vec)
    w2 = vec ** 2

    # mass by wall count
    mass_k = {}
    for s, i in index.items():
        k = bin(s).count('1')
        mass_k[k] = mass_k.get(k, 0.0) + w2[i]

    # mass by max wall level (= how far the deepest wall reaches from leaves)
    mass_maxlev = {}
    for s, i in index.items():
        m = max(elev[b] for b in range(E) if (s >> b) & 1)
        mass_maxlev[m] = mass_maxlev.get(m, 0.0) + w2[i]

    # single-wall amplitude vs level (normalise to level 0)
    amp1 = {}
    for s, i in index.items():
        if bin(s).count('1') == 1:
            b = s.bit_length() - 1
            amp1.setdefault(elev[b], []).append(w2[i])
    amp1_mean = {lv: float(np.mean(v)) for lv, v in sorted(amp1.items())}
    base = amp1_mean.get(0, None)
    amp1_ratio = {lv: (a / base if base else None) for lv, a in amp1_mean.items()}

    # k=2 relation split: sibling (share parent vertex) vs vertex-adjacent
    # (share any endpoint, not siblings) vs disjoint
    endpoints = [set(e) for e in edges]
    rel2 = {'sibling': 0.0, 'adjacent': 0.0, 'disjoint': 0.0}
    for s, i in index.items():
        if bin(s).count('1') != 2:
            continue
        bits = [b for b in range(E) if (s >> b) & 1]
        e1, e2 = edges[bits[0]], edges[bits[1]]
        if e1[0] == e2[0]:
            rel2['sibling'] += w2[i]
        elif endpoints[bits[0]] & endpoints[bits[1]]:
            rel2['adjacent'] += w2[i]
        else:
            rel2['disjoint'] += w2[i]

    dt = time.time() - t0
    print(f"\n=== profile n={n} (levels={levels}) K={K} p={p:.6f} {label} "
          f"dim={dim} mu={mu:.8f} ({dt:.1f}s) ===")
    print(f"  mass by wall count: " +
          ", ".join(f"k={k}:{v:.4f}" for k, v in sorted(mass_k.items())))
    print(f"  mass by max-wall-level (0=leaf .. {maxlev}=root-adjacent): " +
          ", ".join(f"{lv}:{v:.4f}" for lv, v in sorted(mass_maxlev.items())))
    cum = 0.0
    print("  cumulative mass with max-wall-level <= ell:")
    for lv in sorted(mass_maxlev):
        cum += mass_maxlev[lv]
        print(f"    ell<={lv}: {cum:.4f}")
    print(f"  single-wall mean mass per level (raw): {amp1_mean}")
    print(f"  single-wall amplitude ratio to level 0: {amp1_ratio}")
    print(f"  k=2 relation split: {rel2}")
    return dict(n=n, K=K, p=p, mu=mu, mass_k=mass_k, mass_maxlev=mass_maxlev,
                amp1_ratio=amp1_ratio, rel2=rel2)


# ---------------------------------------------- (2) leaf-anchored operator --

def build_operator(L, K, p, boundary):
    """L = number of tracked levels above the leaves (0..L-1); boundary
    vertex sits at level L. levels param to complete_binary_tree = L+1."""
    levels = L + 1
    n, E, edges, vertex_edges = complete_binary_tree(levels)
    vertex_edges = list(vertex_edges)
    if boundary == 'open':
        vertex_edges[0] |= (1 << E)  # phantom parent edge on the root
    elif boundary != 'cut':
        raise ValueError(boundary)
    D, W, dim, states, index = build_structure(E, vertex_edges, K)
    mu, _ = smallest_eig(D, W, p, dim)
    return mu, dim, n


def sweep(boundary, Ls, Ks, ps):
    print(f"\n=== sweep boundary={boundary} ===")
    for K in Ks:
        for L in Ls:
            row = []
            t0 = time.time()
            try:
                for p in ps:
                    mu, dim, n = build_operator(L, K, p, boundary)
                    row.append(mu)
            except MemoryError:
                print(f"  L={L} K={K}: MemoryError, skipped")
                continue
            dt = time.time() - t0
            dims_str = f"dim={dim} n={n}"
            vals = "  ".join(f"p={p:.6f}:mu={mu:.6f}(tgt {TARGETS.get(p,'?')})"
                              for p, mu in zip(ps, row))
            print(f"  L={L} K={K} {dims_str} ({dt:.1f}s): {vals}")


def main():
    cmd = sys.argv[1]
    if cmd == 'profile':
        levels = int(sys.argv[2]); K = int(sys.argv[3]); p = float(sys.argv[4])
        analyze_ground_state(levels, K, p)
    elif cmd == 'sweep':
        boundary = sys.argv[2]
        Lmax = int(sys.argv[3]); Kmax = int(sys.argv[4])
        Ls = [int(x) for x in sys.argv[5].split(',')] if len(sys.argv) > 5 else list(range(2, Lmax + 1))
        Ks = [int(x) for x in sys.argv[6].split(',')] if len(sys.argv) > 6 else list(range(2, Kmax + 1))
        ps = [float(eval(x)) for x in sys.argv[7].split(',')] if len(sys.argv) > 7 else list(TARGETS.keys())
        sweep(boundary, Ls, Ks, ps)
    else:
        print(__doc__)


if __name__ == '__main__':
    main()
