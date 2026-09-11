#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Leaf-excitation local characterisation.

Reuses mu_anchored.build_operator's open-boundary construction (phantom
edge at the top level, degree-3 boundary vertex) but returns the lowest
few eigenvalues (not just the ground one) and, for w_leaf, the ground
eigenvector evaluated at each single-wall (k=1) leaf-edge state, taken as
the proxy for "the no-wall configuration" (S=0 is absorbing/excluded from
the truncated K>=1 state space, so it cannot be evaluated directly; see
leafmode.md for the calibration this stands in for).

CLI:
  leafmode.py energies <Lmax> <Kmax> [plist]   # step 1: mu_leaf, levels 2/3
  leafmode.py weight <L> <K> [plist]           # step 2: w_leaf proxy
"""
import sys
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from mu_anchored import (complete_binary_tree, build_structure,
                          enumerate_states)

Q_TO_P = {2: 0.4, 3: 0.3, 4: 4 / 17, 8: 8 / 65}
PLIST_DEFAULT = [0.1, 8 / 65, 4 / 17, 0.3, 0.4, 0.45]


def build_open_operator(L, K, p):
    levels = L + 1
    n, E, edges, vertex_edges = complete_binary_tree(levels)
    vertex_edges = list(vertex_edges)
    vertex_edges[0] |= (1 << E)  # phantom parent edge -> degree-3 boundary
    D, W, dim, states, index = build_structure(E, vertex_edges, K)
    A = (D - p * W).tocsr()
    return A, dim, n, E, edges, states, index


def lowest_levels(L, K, p, nlev=3):
    A, dim, n, E, edges, states, index = build_open_operator(L, K, p)
    if dim <= 300:
        w, v = np.linalg.eig(A.toarray())
        order = np.argsort(w.real)
        w = w.real[order][:nlev]
        v = v[:, order][:, :nlev].real
    else:
        w, v = spla.eigs(A, k=min(nlev + 2, dim - 1), which='SR',
                          tol=1e-10, maxiter=20000)
        order = np.argsort(w.real)
        w = w.real[order][:nlev]
        v = v[:, order][:, :nlev].real
    return w, v, dim, n, E, edges, states, index


def energies_table(Ls, Ks, ps):
    print(f"{'L':>2} {'K':>2} {'p':>8} {'dim':>8} {'mu0':>10} {'mu1':>10} "
          f"{'mu2':>10} {'time(s)':>8}")
    for K in Ks:
        for L in Ls:
            for p in ps:
                t0 = time.time()
                try:
                    w, v, dim, n, E, edges, states, index = lowest_levels(
                        L, K, p, nlev=3)
                except MemoryError:
                    print(f"{L:>2} {K:>2} {p:>8.5f}  MemoryError")
                    continue
                dt = time.time() - t0
                vals = list(w) + [np.nan] * (3 - len(w))
                print(f"{L:>2} {K:>2} {p:>8.5f} {dim:>8d} "
                      f"{vals[0]:>10.5f} {vals[1]:>10.5f} {vals[2]:>10.5f} "
                      f"{dt:>8.1f}")


def weight_proxy(L, K, ps):
    """Ground eigenvector, evaluated on the leaf-edge (level-0) single-wall
    states, as the local proxy for f(0) (see leafmode.md)."""
    print(f"L={L} K={K}")
    print(f"{'p':>8} {'dim':>8} {'mu0':>10} {'sum_leaf_k1_w2':>16} "
          f"{'w2_per_leaf':>12} {'n_leaves':>8}")
    for p in ps:
        A, dim, n, E, edges, states, index = build_open_operator(L, K, p)
        if dim <= 300:
            w, v = np.linalg.eig(A.toarray())
            i = int(np.argmin(w.real))
            vec = v[:, i].real
        else:
            w, v = spla.eigs(A, k=1, which='SR', tol=1e-10, maxiter=20000)
            vec = v[:, 0].real
        if vec[np.argmax(np.abs(vec))] < 0:
            vec = -vec
        vec = vec / np.linalg.norm(vec)
        w2 = vec ** 2
        mu0 = float(np.min(w.real))
        # leaf edges: level-0 = child is a leaf of the (L+1)-level tree
        n_full = 2 ** (L + 1) - 1
        leaves = set(range(n_full // 2, n_full))
        leaf_edge_bits = [b for b, (u, c) in enumerate(edges) if c in leaves]
        sum_w2 = 0.0
        for s, i2 in index.items():
            if bin(s).count('1') == 1:
                b = s.bit_length() - 1
                if b in leaf_edge_bits:
                    sum_w2 += w2[i2]
        n_leaves = len(leaf_edge_bits)
        print(f"{p:>8.5f} {dim:>8d} {mu0:>10.5f} {sum_w2:>16.6e} "
              f"{sum_w2 / n_leaves:>12.6e} {n_leaves:>8d}")


def aitken(x2, x3, x4):
    d1, d2 = x3 - x2, x4 - x3
    if d2 == d1:
        return x4
    return x4 - d2 ** 2 / (d2 - d1)


def cherry_check(qs=(2, 3, 4, 8)):
    """Cross-check: mu_closedform's small explicit fragments (E=3 cherry
    apex+2 leaves+boundary edge = Model C; E=7 root+2 cherries+boundary
    edge = Model C) exactly reproduce leafmode's L=2 and L=3 open-boundary
    ground energies (same operator, same boundary treatment, verified to
    5-6 digits) -- see leafmode.md Sec 3."""
    from mu_closedform import mu1_numeric
    masks3 = {'u': 0b111, 'c1': 0b001, 'c2': 0b010}
    masks7c = {
        'R': 0b1000011,
        'u1': (1 << 0) | (1 << 2) | (1 << 3),
        'u2': (1 << 1) | (1 << 4) | (1 << 5),
        'c1a': 1 << 2, 'c1b': 1 << 3, 'c2a': 1 << 4, 'c2b': 1 << 5,
    }
    flip7 = ['R', 'u1', 'u2', 'c1a', 'c1b', 'c2a', 'c2b']
    print(f"{'q':>3} {'cherry(E=3)=L2':>15} {'2-level(E=7)=L3':>17}")
    for q in qs:
        vc = mu1_numeric(3, masks3, ['u', 'c1', 'c2'], 0, {}, q)
        vf = mu1_numeric(7, masks7c, flip7, 0, {}, q)
        print(f"{q:>3} {vc:>15.5f} {vf:>17.5f}")


def main():
    cmd = sys.argv[1]
    if cmd == 'cherry':
        cherry_check()
    elif cmd == 'energies':
        Lmax = int(sys.argv[2]); Kmax = int(sys.argv[3])
        Ls = [int(x) for x in sys.argv[4].split(',')] if len(sys.argv) > 4 else [2, 3, 4]
        Ks = [int(x) for x in sys.argv[5].split(',')] if len(sys.argv) > 5 else [4, 5, 6]
        ps = [float(eval(x)) for x in sys.argv[6].split(',')] if len(sys.argv) > 6 else PLIST_DEFAULT
        energies_table(Ls, Ks, ps)
    elif cmd == 'weight':
        L = int(sys.argv[2]); K = int(sys.argv[3])
        ps = [float(eval(x)) for x in sys.argv[4].split(',')] if len(sys.argv) > 4 else PLIST_DEFAULT
        weight_proxy(L, K, ps)
    else:
        print(__doc__)


if __name__ == '__main__':
    main()
