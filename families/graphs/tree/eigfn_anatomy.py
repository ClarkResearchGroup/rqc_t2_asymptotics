#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Anatomy of the tree layer operator's slow eigenfunctions, on the FULL 2^n
label space (not the shape-lumped orbit space `shape_lumped.py`/`spectral.py`
use). Builds M = (1/(n-1)) sum_e k_e directly as a sparse CSR over all 2^n
labels, symmetrizes w.r.t. the stationary measure pi, and reads off f_1, f_2
(right eigenfunctions) and u_1 = pi*f_1 (left eigen-measure) structurally:
amplitude at single-zero (weight-1) labels, mass by Pauli weight W, how much
of f_1 is a function of W alone, and its Walsh/degree expansion under the
near-product stationary measure.

Bit convention: label integer b, bit v of b is vertex v's local state.
Both `edge_kernel(2,'same')` and `edge_kernel(2,'mixed')` are invariant under
swapping which of an edge's two vertices is "first" (checked structurally:
rows/cols 01 and 10 are identical in both sectors), so no bit-order choice is
needed per edge.

Mixed sector: bit=1 means "identity" (trivial local operator); the all-ones
label is the absorbing global identity, EXCLUDED from pi's support. Bit=0
means "non-identity" -- W = #zeros is the Pauli weight. Single-zero labels
(all bits 1 except one v) are weight-1 Pauli strings -- the argmax used by
the additive_strong query row (see MEMORY.md's `single-row-additive-strong-
gap`). The all-zero label is weight n, the highest-weight Pauli.

Same sector: pi lives on one parity block (of |b| = Hamming weight) at a
time; the all-zero label (weight 0) is the argmax of pi in both parity-0 and
--- consistently with 'same' pi ~ Tr Pi_a growing as weight shrinks -- the
same label sits at the top of BOTH the pi-mass ordering and (empirically)
the slow mode's amplitude ordering.
"""

import os
import sys
import json
import time

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import build_tree      # noqa: E402
from families.graphs.tree.ensemble import site_roles            # noqa: E402
from shared.kernels import edge_kernel, stationary              # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'eigfn_anatomy')
os.makedirs(RESULTS_DIR, exist_ok=True)

Q = 2
D = 2
NS = (7, 11, 15)
KTOP = 8  # ARPACK eigenpairs requested (buffer over the 6 non-trivial ones)


# --------------------------------------------------------------- the operator
def build_M_sector(n, edge_list, sector):
    """ M[b, b'] = (1/(n-1)) sum_e k_e[.,.] acting on the two bits of e,
    as a sparse CSR over all 2^n labels. Vectorized over the label axis per
    edge (n-1 edges x 4 kernel columns x 2^n labels), not a Python loop over
    labels -- fast enough for n up to 15 (2^15 = 32768). """
    N = 1 << n
    K = edge_kernel(Q, sector)
    scale = 1.0/(n - 1)
    b = np.arange(N, dtype=np.int64)
    rows_all, cols_all, data_all = [], [], []
    for (i, j) in edge_list:
        bi = (b >> i) & 1
        bj = (b >> j) & 1
        r = 2*bi + bj
        base = b & ~np.int64((1 << i) | (1 << j))
        for c in range(4):
            w = K[r, c]
            nz = w != 0.0
            if not np.any(nz):
                continue
            ci, cj = c >> 1, c & 1
            newb = base[nz] | (ci << i) | (cj << j)
            rows_all.append(b[nz])
            cols_all.append(newb)
            data_all.append(w[nz]*scale)
    rows = np.concatenate(rows_all)
    cols = np.concatenate(cols_all)
    data = np.concatenate(data_all)
    return coo_matrix((data, (rows, cols)), shape=(N, N)).tocsr()


def popcount(arr):
    w = np.zeros(arr.shape, dtype=np.int64)
    a = arr.copy()
    while np.any(a):
        w += a & 1
        a >>= 1
    return w


# ------------------------------------------------------------- Walsh degree
def walsh_coeffs(farr, n, p0=0.75, p1=0.25):
    """ G[S] = E_prod[f * psi_S], all 2^n coefficients at once, via an
    axis-wise (per-bit) contraction -- exact under the product measure with
    per-site marginal (p0, p1); `farr` is the dense 2^n array of f-values
    (0 at any excluded label, e.g. the mixed sector's all-ones point --
    "the small correction from the excluded all-ones label" the task calls
    out, negligible at O(3^{-n}) relative weight). """
    psi0 = (0 - 0.25)/np.sqrt(3.0/16)
    psi1 = (1 - 0.25)/np.sqrt(3.0/16)
    T = np.array([[p0, p1], [p0*psi0, p1*psi1]])
    A = farr.reshape((2,)*n).astype(np.float64)
    for ax in range(n):
        A = np.moveaxis(A, ax, 0)
        A = np.tensordot(T, A, axes=(1, 0))
        A = np.moveaxis(A, 0, ax)
    return A


# --------------------------------------------------------------------- driver
def analyze(n, sector, edge_list, parent, depth, verbose=True):
    N = 1 << n
    M = build_M_sector(n, edge_list, sector)
    parity = 0
    pi_full = stationary(n, Q, sector, parity=parity) if sector == 'same' \
        else stationary(n, Q, sector)
    idx = np.nonzero(pi_full > 0)[0]
    pi_sub = pi_full[idx]
    Msub = M[idx][:, idx]

    # detailed balance check
    Dpi = diags(pi_sub)
    DM = Dpi @ Msub
    diff = (DM - DM.T)
    db_max = float(np.abs(diff).max()) if diff.nnz else 0.0

    sqrt_pi = np.sqrt(pi_sub)
    inv_sqrt_pi = 1.0/sqrt_pi
    S = diags(sqrt_pi) @ Msub @ diags(inv_sqrt_pi)
    S = (S + S.T)*0.5

    t0 = time.perf_counter()
    evals, evecs = eigsh(S, k=KTOP, which='LA')
    t_eig = time.perf_counter() - t0
    order = np.argsort(-evals)
    evals = evals[order]
    evecs = evecs[:, order]
    nontrivial = [k for k in range(len(evals)) if evals[k] < 1 - 1e-8]
    lam = evals[nontrivial][:6]
    Y = evecs[:, nontrivial][:, :6]

    F = Y / sqrt_pi[:, None]  # f_k on the support, columns k=0,1,2,...

    def pos_of(label):
        p = np.searchsorted(idx, label)
        assert idx[p] == label, f'label {label} not in support'
        return p

    # sign convention: f_1 positive on the weight-1 (single-zero) labels on
    # average (mixed) / positive at the all-zero label (same)
    full_mask = (1 << n) - 1
    if sector == 'mixed':
        w1_labels = np.array([full_mask ^ (1 << v) for v in range(n)])
        anchor = F[[pos_of(l) for l in w1_labels], 0].mean()
    else:
        anchor = F[pos_of(0), 0]
    if anchor < 0:
        F[:, 0] *= -1
    # f_2 sign: anchor on its own largest-|value| support point
    if F.shape[1] > 1 and F[np.argmax(np.abs(F[:, 1])), 1] < 0:
        F[:, 1] *= -1

    out = dict(n=n, sector=sector, dim=int(N), sub_dim=int(len(idx)),
               db_max=db_max, wall_eig_s=t_eig,
               lam=[float(x) for x in lam],
               gap_scaled=[float((n - 1)*(1 - x)) for x in lam])

    weight = n - popcount(idx)  # Pauli weight of each support label

    def epi_abs_f(k):
        return float(np.sum(pi_sub*np.abs(F[:, k])))

    f1 = F[:, 0]
    Epi_abs_f1 = epi_abs_f(0)

    # --- item 1: amplitude at single-zero labels
    amp_rows = []
    for v in range(n):
        label = full_mask ^ (1 << v)
        fv = float(f1[pos_of(label)])
        amp_rows.append(dict(v=v, depth=int(depth[v]), f1=fv,
                              lnA=float(np.log(abs(fv)*Epi_abs_f1))))
    out['epi_abs_f1'] = Epi_abs_f1
    out['single_zero'] = amp_rows

    if sector == 'mixed':
        out['all_zero_f1'] = float(f1[pos_of(0)])
        pairs = []
        cand = [(0, 1)]
        children0 = [c for c in range(n) if parent[c] == 0]
        if len(children0) >= 2:
            pairs.append((children0[0], children0[1]))
        pairs.append((0, max(range(n), key=lambda v: depth[v])))
        deepest = [v for v in range(n) if depth[v] == max(depth)]
        if len(deepest) >= 2:
            pairs.append((deepest[0], deepest[-1]))
        wt2 = []
        for (u, w) in pairs:
            if u == w:
                continue
            label = full_mask ^ (1 << u) ^ (1 << w)
            wt2.append(dict(u=u, w=w, du=int(depth[u]), dw=int(depth[w]),
                             f1=float(f1[pos_of(label)])))
        out['weight_two'] = wt2

        # --- item 2: mass and sign of f1 by Pauli weight W
        by_w = {}
        for wv in range(0, n + 1):
            m = weight == wv
            if not np.any(m):
                continue
            mass = float(np.sum(pi_sub[m]*np.abs(f1[m])))
            mean_sign = float(np.sum(pi_sub[m]*np.sign(f1[m]))/np.sum(pi_sub[m]))
            by_w[wv] = dict(W=wv, n_labels=int(m.sum()),
                             Epi_absf1_W=mass, mean_sign=mean_sign)
        out['mass_by_weight'] = by_w

        # --- item 3: fraction of E_pi[f1^2] that is a function of W only
        total = float(np.sum(pi_sub*f1**2))
        frac_num = 0.0
        for wv, row in by_w.items():
            m = weight == wv
            pw = float(np.sum(pi_sub[m]))
            mu_w = float(np.sum(pi_sub[m]*f1[m])/pw)
            frac_num += pw*mu_w**2
        out['frac_function_of_W'] = frac_num/total

        # --- item 4: Walsh/degree expansion (mixed sector only, n=7,11,15)
        dense = np.zeros(N)
        dense[idx] = f1
        G = walsh_coeffs(dense, n)
        # degree of each coefficient S (a multi-index of 0/1 per site) = its
        # popcount, built once via np.indices rather than iterating S by hand
        deg = np.indices((2,)*n).reshape(n, -1).sum(axis=0).reshape((2,)*n)
        g2 = G**2
        deg_frac = {}
        for d in range(0, min(n, 5) + 1):
            if d < 5:
                mfrac = float(g2[deg == d].sum())
            else:
                mfrac = float(g2[deg >= 5].sum())
            deg_frac[d if d < 5 else '>=5'] = mfrac
        out['walsh_total'] = float(g2.sum())
        out['walsh_degree_fraction'] = deg_frac
        deg1 = []
        for v in range(n):
            sel = tuple(1 if k == v else 0 for k in range(n))
            deg1.append(dict(v=v, depth=int(depth[v]), g=float(G[sel])))
        out['walsh_degree1'] = deg1

        # --- item 5: local ratio structure
        ratios = []
        for v in range(n):
            p = parent[v]
            if p < 0:
                continue
            label_v = full_mask ^ (1 << v)
            label_p = full_mask ^ (1 << p)
            fv = f1[pos_of(label_v)]
            fp = f1[pos_of(label_p)]
            entry = dict(v=v, parent=p, depth=int(depth[v]), r=float(fv/fp))
            label_vp = full_mask ^ (1 << v) ^ (1 << p)
            entry['f1_wt1_v'] = float(fv)
            entry['f1_wt2_v_parent'] = float(f1[pos_of(label_vp)])
            entry['ratio_wt2_over_wt1'] = float(f1[pos_of(label_vp)]/fv)
            ratios.append(entry)
        out['local_ratios'] = ratios
    else:
        out['all_zero_f1'] = float(f1[pos_of(0)])
        root_single = full_mask ^ 1  # single-zero at root (bit 0)
        out['root_single_zero_f1'] = float(f1[pos_of(root_single)])

    return out


def main():
    all_results = {}
    for n in NS:
        edge_list, children, parent = build_tree(n, D)
        roles = site_roles(n, D)
        depth = {v: roles[v]['depth'] for v in range(n)}
        depth_arr = [depth[v] for v in range(n)]

        res_mixed = analyze(n, 'mixed', edge_list, parent, depth_arr)
        res_same = analyze(n, 'same', edge_list, parent, depth_arr)

        # same-sector parity-1 block: lambda_1 only, for the note in the task
        N = 1 << n
        M_same = build_M_sector(n, edge_list, 'same')
        pi1 = stationary(n, Q, 'same', parity=1)
        idx1 = np.nonzero(pi1 > 0)[0]
        pi1_sub = pi1[idx1]
        M1 = M_same[idx1][:, idx1]
        sqrt_pi1 = np.sqrt(pi1_sub)
        S1 = diags(sqrt_pi1) @ M1 @ diags(1.0/sqrt_pi1)
        S1 = (S1 + S1.T)*0.5
        ev1, _ = eigsh(S1, k=min(3, S1.shape[0] - 1), which='LA')
        ev1 = np.sort(ev1)[::-1]
        ev1_nt = ev1[ev1 < 1 - 1e-8]
        res_same['parity1_lambda1'] = float(ev1_nt[0]) if len(ev1_nt) else None

        print(f'n={n} mixed lam={res_mixed["lam"][:3]} '
              f'gap*(n-1)={res_mixed["gap_scaled"][:3]} db_max={res_mixed["db_max"]:.2e}')
        print(f'n={n} same  lam={res_same["lam"][:3]} '
              f'gap*(n-1)={res_same["gap_scaled"][:3]} db_max={res_same["db_max"]:.2e} '
              f'parity1_lam1={res_same["parity1_lambda1"]}')

        with open(os.path.join(RESULTS_DIR, f'eigfn_anatomy_n{n}_mixed.json'), 'w') as f:
            json.dump(res_mixed, f, indent=1)
        with open(os.path.join(RESULTS_DIR, f'eigfn_anatomy_n{n}_same.json'), 'w') as f:
            json.dump(res_same, f, indent=1)
        all_results[n] = dict(mixed=res_mixed, same=res_same)
    return all_results


if __name__ == '__main__':
    main()
