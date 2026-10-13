#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Spectral anatomy of the SAME-sign sector seen from the all-zero query row.

Operator: exactly same_band.py's (Aut(tree)-lumped, all-zero query, parity-0,
sqrt(pi)-symmetrised, layer = (1/(n-1)) sum_e).  When the root's two child
subtrees are isomorphic and kept as separate tensor axes (n = 31), the
operator is additionally projected onto the root-swap-SYMMETRIC subspace:
antisymmetric modes have f(0) = 0 and never enter either weak notion.

Per mode k (f_k normalised E_pi f_k^2 = 1, sign f_k(0) >= 0):
  gap_k = (n-1)(1-lam_k), w_k = f_k(0)^2, E_pi|f_k|, E_pi f_k^4,
  energy_k(c) = sum_{e in c} <f_k, (I - P_e) f_k>_pi, the share of the gap
  carried by the gates on edge class c = (depth of child vertex, height of
  child subtree); sum_c energy_k(c) = gap_k.  Basis-independent (the sector
  similarity maps each P_e to its own edge), so it localises the mode the
  same way in the label and in the wall picture.

Curves from the top-K modes (exact identities, truncated at K):
  anti(T)  = sum_k lam_k^T w_k                    (anticoncentration)
  L1(T)    = E_pi | sum_k lam_k^T f_k(0) f_k |    (additive weak, = sum|u|)
  L1_rest(T): same with mode 1 removed;  L2_rest(T) = sqrt(sum_{k>1} lam^2T w)
Output: results/weak/anatomy_n{n}_q{q}.json.
"""
import os
import sys
import json
import time
import argparse

import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import (                  # noqa: E402
    build, apply_layer, pi_mass, alloc_buffers, index_of, build_tree,
    subtree_vertices)
from shared.kernels import edge_kernel                            # noqa: E402

OUT = os.path.join(_HERE, 'results', 'weak')
os.makedirs(OUT, exist_ok=True)


def tree_geometry(n):
    edges, children, parent = build_tree(n, 2)
    depth = [0]*n
    for v in range(n):                       # BFS numbering: parent < child
        if parent[v] >= 0:
            depth[v] = depth[parent[v]] + 1
    height = [0]*n
    for v in range(n - 1, -1, -1):
        if children[v]:
            height[v] = 1 + max(height[c] for c in children[v])
    return children, parent, depth, height


def _internal_op_filtered(root, children, iso, shapes, k, keep):
    """ shape_lumped.internal_op restricted to internal edges (u,c) with
    keep(c) True; the kept set must be Aut(subtree)-invariant (it is: keep
    depends on depth and height only). """
    import scipy.sparse as sp
    from families.graphs.tree.shape_lumped import canon
    verts = subtree_vertices(children, root)
    ein = [(w, c) for w in verts for c in children[w] if keep(c)]
    S = shapes[root]
    m = S.size
    if not ein:
        return None, 0
    rows, cols, vals = [], [], []
    src = np.arange(m, dtype=np.int64)
    for (i, j) in ein:
        bi = (S.rep >> i) & 1
        bj = (S.rep >> j) & 1
        row = (2*bi + bj).astype(np.int64)
        base = S.rep & ~(np.int64(1) << i) & ~(np.int64(1) << j)
        for a in range(4):
            w = k[row, a]
            nz = np.flatnonzero(w)
            if nz.size == 0:
                continue
            nm = base[nz]
            if a >> 1:
                nm = nm | (np.int64(1) << i)
            if a & 1:
                nm = nm | (np.int64(1) << j)
            rows.append(src[nz])
            cols.append(canon(nm, root, children, iso, shapes))
            vals.append(w[nz])
    M = sp.coo_matrix((np.concatenate(vals),
                       (np.concatenate(rows), np.concatenate(cols))),
                      shape=(m, m)).tocsr()
    M.sum_duplicates()
    got = np.asarray(M.sum(axis=1)).ravel()
    assert np.abs(got - len(ein)).max() < 1e-11
    return M, len(ein)


def class_layers(F, kern):
    """ {class: (Fc, n_edges)} with Fc a shallow copy of F whose layer is
    sum over edges (parent,c) of class c = 'd{depth(c)}h{height(c)}' only. """
    import copy
    from families.graphs.tree.shape_lumped import DENSE_MAX
    n = F.n
    children, parent, depth, height = tree_geometry(n)
    key = lambda c: f'd{depth[c]}h{height[c]}'
    classes = sorted({key(v) for v in range(1, n)},
                     key=lambda s: (int(s[1:s.index('h')]), int(s[s.index('h')+1:])))
    bitpos = {v: i for i, v in enumerate(F.expanded)}
    root_axis = {r: ax for ax, r in enumerate(F.shape_roots, start=1)}
    out = {}
    B = F.dims[0]
    idx = np.arange(B)
    for cl in classes:
        Fc = copy.copy(F)
        Fc.ops1 = []
        ne_tot = 0
        for ax, r in enumerate(F.shape_roots, start=1):
            M, ne = _internal_op_filtered(r, children, F.iso, F.shapes, kern,
                                          lambda c: key(c) == cl)
            ne_tot += ne
            if M is not None and M.nnz:
                if F.dims[ax] <= DENSE_MAX:
                    Fc.ops1.append((ax, 'dense', np.ascontiguousarray(M.T.toarray())))
                else:
                    Fc.ops1.append((ax, 'sparse', (M.T.tocsr(), M.tocsr())))
        bb = np.zeros((B, B))
        nbb = 0
        for v in range(1, n):
            u = parent[v]
            if key(v) != cl or not (u in bitpos and v in bitpos):
                continue
            nbb += 1
            pi_, pj_ = bitpos[u], bitpos[v]
            bi = (idx >> pi_) & 1
            bj = (idx >> pj_) & 1
            for a in range(4):
                tgt = ((idx & ~(1 << pi_) & ~(1 << pj_))
                       | ((a >> 1) << pi_) | ((a & 1) << pj_))
                np.add.at(bb, (idx, tgt), kern[2*bi + bj, a])
        ne_tot += nbb
        Fc.bitop = np.ascontiguousarray(bb.T) if nbb else None
        Fc.couples = []
        for v in range(1, n):
            u = parent[v]
            if key(v) == cl and u in bitpos and v in root_axis:
                Fc.couples.append((bitpos[u], root_axis[v]))
                ne_tot += 1
        out[cl] = (Fc, ne_tot)
    assert sum(x[1] for x in out.values()) == n - 1
    return out


def swap_axes(F):
    """ (ax1, ax2) if the root's two children are isomorphic separate axes. """
    children, parent, depth, height = tree_geometry(F.n)
    if F.expanded != [0] or len(F.shape_roots) != 2:
        return None
    a, b = F.shape_roots
    if parent[a] != 0 or parent[b] != 0 or F.iso[a] != F.iso[b]:
        return None
    if F.dims[1] != F.dims[2]:
        return None
    # identical shape tables needed for a plain transpose
    if not np.array_equal(F.shapes[a].mult, F.shapes[b].mult):
        return None
    return (1, 2)


def run(n, q, K, tgrid):
    t0 = time.perf_counter()
    F = build(n, 'same', None, d=2, q=q, query='all_zero')
    kern = edge_kernel(q, 'same')
    alloc_buffers(F, np.float64)
    pim = pi_mass(F)
    sqrt_pi = np.sqrt(np.maximum(pim, 0.0))
    inv_sqrt_pi = np.where(sqrt_pi > 0, 1.0/np.where(sqrt_pi > 0, sqrt_pi, 1.0), 0.0)
    scale = 1.0/(n - 1)
    sw = swap_axes(F)
    perm = None
    if sw is not None:
        perm = list(range(len(F.dims)))
        perm[sw[0]], perm[sw[1]] = perm[sw[1]], perm[sw[0]]

    def sym(x):
        if perm is None:
            return x
        return 0.5*(x + np.transpose(x, perm))

    sp_flat = sqrt_pi.reshape(-1)
    isp_flat = inv_sqrt_pi.reshape(-1)

    def matvec(y):
        y = np.asarray(y).reshape(-1)
        x = sym((sp_flat*y).reshape(F.dims))
        out = np.empty_like(x)
        apply_layer(F, np.ascontiguousarray(x), out, kern)
        out *= scale
        out = sym(out)
        return isp_flat*out.reshape(-1)

    L = LinearOperator((F.dim, F.dim), matvec=matvec, dtype=np.float64)
    k = min(K, F.dim - 2)
    v0 = sym(sqrt_pi.copy()).reshape(-1) + 1e-3*np.random.default_rng(0).random(F.dim)*sp_flat
    evals, evecs = eigsh(L, k=k, which='LA', tol=1e-11, maxiter=20000, v0=v0)
    t_eig = time.perf_counter() - t0
    order = np.argsort(-evals)
    evals, evecs = evals[order], evecs[:, order]
    zero_idx = index_of(F, 0)

    CL = class_layers(F, kern)
    keys = list(CL)
    nedges = {kk: CL[kk][1] for kk in keys}
    buf = np.empty(F.dims)

    modes, fs = [], []
    for j in range(len(evals)):
        lam = float(evals[j])
        if lam > 1 - 1e-8:
            continue
        f = (evecs[:, j]*isp_flat).reshape(F.dims)
        if f[zero_idx] < 0:
            f = -f
        nrm = float(np.sum(pim*f*f))
        if nrm <= 0:
            continue
        f /= np.sqrt(nrm)
        f0 = float(f[zero_idx])
        energy = {}
        mass = np.ascontiguousarray(pim*f)
        for kk in keys:
            Fc, ne = CL[kk]
            apply_layer(Fc, mass, buf, kern)
            energy[kk] = float(ne - np.sum(buf*f))
        swp = None
        if perm is not None:
            swp = float(np.sum(pim*f*np.transpose(f, perm)))
        modes.append(dict(lam=lam, gap=(n - 1)*(1 - lam), f0=f0, w=f0*f0,
                          Eabs=float(np.sum(pim*np.abs(f))),
                          E4=float(np.sum(pim*f**4)),
                          energy=energy, swap=swp))
        fs.append(f)
    del evecs

    lam = np.array([m['lam'] for m in modes])
    f0 = np.array([m['f0'] for m in modes])
    curves = []
    for t in tgrid:
        T = t*(n - 1)
        c = lam**T*f0
        dev = np.zeros(F.dims)
        for ci, f in zip(c[1:], fs[1:]):
            dev += ci*f
        L1_rest = float(np.sum(pim*np.abs(dev)))
        dev += c[0]*fs[0]
        L1 = float(np.sum(pim*np.abs(dev)))
        curves.append(dict(t=float(t), T=float(T),
                           anti=float(np.sum(lam**T*f0*f0)),
                           L1=L1, L1_rest=L1_rest,
                           L2_rest=float(np.sqrt(np.sum((lam[1:]**(2*T))*f0[1:]**2))),
                           L1_root=float(abs(c[0])*modes[0]['Eabs'])))
    res = dict(n=n, q=q, dim=int(F.dim), dims=[int(x) for x in F.dims],
               swap_projected=perm is not None, K=k, n_modes=len(modes),
               edge_classes=keys, n_edges_per_class=nedges,
               modes=modes, curves=curves,
               wall_eig_s=t_eig, wall_total_s=time.perf_counter() - t0)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, nargs='+', required=True)
    ap.add_argument('--q', type=int, default=2)
    ap.add_argument('--K', type=int, default=30)
    ap.add_argument('--cap', type=int, default=600, help='wall-time cap, s')
    a = ap.parse_args()
    import signal
    signal.alarm(a.cap)            # project rule: no run past 600 s wall
    tgrid = np.round(np.arange(1.0, 90.01, 0.5), 3)
    for n in a.n:
        r = run(n, a.q, a.K, tgrid)
        fn = os.path.join(OUT, f'anatomy_n{n}_q{a.q}.json')
        with open(fn, 'w') as fh:
            json.dump(r, fh, indent=1)
        print(f'n={n} q={a.q} dim={r["dim"]} modes={r["n_modes"]} '
              f'eig={r["wall_eig_s"]:.1f}s total={r["wall_total_s"]:.1f}s',
              flush=True)
        for m in r['modes'][:12]:
            cs = ' '.join(f'{v:.3f}' for v in m['energy'].values())
            print(f'  gap={m["gap"]:.4f} w={m["w"]:.3f} E|f|={m["Eabs"]:.3f} '
                  f'E4={m["E4"]:.2f} sw={m["swap"]} energy[{cs}]', flush=True)


if __name__ == '__main__':
    main()
