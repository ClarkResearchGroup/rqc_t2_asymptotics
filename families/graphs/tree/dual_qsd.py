#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Dual-QSD picture of the tree's mixed-sector slow mode.

Claim 1: the one-edge mixed kernel k_e, acting on subset-indicator functions
x_S(b) = 1[S subset I(b)] (I(b) = identity sites of label b), obeys a closed
"coefficient transport" rule: a boundary edge (exactly one endpoint in S)
moves mass from x_S to a mix of x_{S minus inside endpoint} (w.p. w1) and
x_{S union outside endpoint} (w.p. 1-w1); a non-boundary edge fixes x_S.
Consequently the *coefficients* c_S of f = sum_S c_S x_S evolve, under the
full layer M = (1/(n-1)) sum_e k_e, by a Markov chain P on subsets: pick an
edge uniformly, move S by the boundary rule if it is a boundary edge of S.
Empty set and V=all vertices are P-absorbing.

Claim 2: M's slow right eigenfunction f_1 (eigenvalue lambda_1) is
f_1 = sum_S c_S x_S with c a LEFT eigenvector of P at lambda_1: c|_transient
is the quasi-stationary distribution (QSD) Q of P's transient block, and
c_empty = -phi_0, c_V = -phi_V, with phi_0/phi_V the QSD's per-step
absorption flux into empty/V divided by (1 - lambda_1).

Reuses `shape_lumped.build_tree` (tree/edge construction) and
`eigfn_anatomy.build_M_sector` (the mixed-sector layer operator M) rather
than reimplementing either. Results -> results/dual_qsd/*.json (gitignored).
"""

import os
import sys
import json
import time

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigs, eigsh

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import build_tree, subtree_vertices  # noqa: E402
from families.graphs.tree.ensemble import site_roles                          # noqa: E402
from families.graphs.tree.eigfn_anatomy import build_M_sector                  # noqa: E402
from shared.kernels import edge_kernel, stationary                             # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'dual_qsd')
os.makedirs(RESULTS_DIR, exist_ok=True)

Q_LOCALDIM = 2
W1 = 1.0/(Q_LOCALDIM*Q_LOCALDIM + 1.0)  # = 1/5


# --------------------------------------------------------------- operators
def build_layer_operator(n, edge_list, K4):
    """ Generic sparse (1/(n-1)) sum_e K4(bits at e's endpoints), the same
    vectorized bit-trick as `eigfn_anatomy.build_M_sector` generalized to any
    4x4 row-stochastic kernel -- used here for the dual subset chain P (M
    itself is obtained from `build_M_sector` directly, per the task). """
    N = 1 << n
    scale = 1.0/(n - 1)
    b = np.arange(N, dtype=np.int64)
    rows_all, cols_all, data_all = [], [], []
    for (i, j) in edge_list:
        bi = (b >> i) & 1
        bj = (b >> j) & 1
        r = 2*bi + bj
        base = b & ~np.int64((1 << i) | (1 << j))
        for c in range(4):
            w = K4[r, c]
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


def apply_single_edge(n, i, j, K, f):
    """ (K_e f)(b) = sum_a k_e(bits_ij(b), bits_ij(a)) f(a), UNSCALED, one
    edge only -- for the pointwise Claim-1 check. """
    N = 1 << n
    b = np.arange(N, dtype=np.int64)
    bi = (b >> i) & 1
    bj = (b >> j) & 1
    r = 2*bi + bj
    base = b & ~np.int64((1 << i) | (1 << j))
    out = np.zeros(N)
    for c in range(4):
        w = K[r, c]
        ci, cj = c >> 1, c & 1
        a = base | (ci << i) | (cj << j)
        out += w*f[a]
    return out


def dual_kernel(w1):
    """ Kp[r,c]: coefficient-space dual of edge_kernel(2,'mixed'). Row/col
    index r=2*s_i+s_j (S's bits at the edge endpoints i,j). Both-in/both-out
    rows are absorbing; a boundary row sends S to (lose inside endpoint) w.p.
    w1, (gain outside endpoint) w.p. 1-w1. """
    Kp = np.zeros((4, 4))
    Kp[0, 0] = 1.0
    Kp[1, 0] = w1
    Kp[1, 3] = 1 - w1
    Kp[2, 0] = w1
    Kp[2, 3] = 1 - w1
    Kp[3, 3] = 1.0
    return Kp


def indicator(n, S):
    """ Dense x_S over all 2^n labels: x_S(b) = 1[S subset b]. """
    b = np.arange(1 << n, dtype=np.int64)
    return ((b & S) == S).astype(np.float64)


# ----------------------------------------------------------- Claim 1 checks
def verify_claim1(ns=(4, 5, 6)):
    K = edge_kernel(Q_LOCALDIM, 'mixed')
    out = []
    for n in ns:
        edge_list, _, _ = build_tree(n, 2)
        N = 1 << n
        max_res = 0.0
        for (i, j) in edge_list:
            for S in range(N):
                xS = indicator(n, S)
                actual = apply_single_edge(n, i, j, K, xS)
                i_in, j_in = (S >> i) & 1, (S >> j) & 1
                if i_in and not j_in:
                    pred = W1*indicator(n, S & ~(1 << i)) + (1 - W1)*indicator(n, S | (1 << j))
                elif j_in and not i_in:
                    pred = W1*indicator(n, S & ~(1 << j)) + (1 - W1)*indicator(n, S | (1 << i))
                else:
                    pred = xS
                max_res = max(max_res, float(np.max(np.abs(actual - pred))))
        out.append(dict(n=n, n_edges=len(edge_list), max_residual=max_res))
        print(f'claim1 n={n}: max residual over all edges,S = {max_res:.3e}')
    return out


def verify_MT_TP(ns=(4, 5, 6)):
    """ P as literally described (row S -> distribution over S') satisfies
    M @ T^T == T^T @ P^T, NOT T^T @ P: a coefficient c_S is the expansion
    weight of x_S, and K_e x_S = sum_S' P[S,S'] x_S' means a general
    f = sum_S c_S x_S maps to sum_S' (sum_S c_S P[S,S']) x_S' -- i.e. the
    coefficient vector transforms by P's TRANSPOSE (c -> P^T c), the
    standard forward/backward-operator duality. Both residuals are reported;
    P^T is the one that vanishes to machine precision. """
    Kp = dual_kernel(W1)
    out = []
    for n in ns:
        edge_list, _, _ = build_tree(n, 2)
        N = 1 << n
        M = build_M_sector(n, edge_list, 'mixed').toarray()
        P = build_layer_operator(n, edge_list, Kp).toarray()
        b = np.arange(N, dtype=np.int64)
        T = np.array([((b & S) == S).astype(np.float64) for S in range(N)])  # T[S,b]
        lhs = M @ T.T
        res_P = float(np.max(np.abs(lhs - T.T @ P)))
        res_PT = float(np.max(np.abs(lhs - T.T @ P.T)))
        out.append(dict(n=n, max_residual_vs_P=res_P, max_residual_vs_PT=res_PT))
        print(f'M@T^T vs T^T@P, n={n}: residual(P)={res_P:.3e} residual(P^T)={res_PT:.3e}')
    return out


def bit_reverse(S, n):
    r = 0
    for v in range(n):
        if (S >> v) & 1:
            r |= 1 << (n - 1 - v)
    return r


# --------------------------------------------------------------- QSD (P)
def compute_qsd(n, edge_list, reflect=False):
    """ reflect=True: the path's exact end-to-end mirror symmetry makes the
    top eigenvalue of P_T EXACTLY DOUBLY DEGENERATE (a "prefix" birth-death
    sub-chain and its mirror "suffix" sub-chain, each individually invariant
    and Perron at the same lambda_1) -- ARPACK then returns an arbitrary,
    generally SIGNED combination of the two, not the positive QSD Claim 2
    promises. Fix: take the top-2 eigenvectors and project onto the
    bit-reversal-symmetric combination (prefix_QSD + suffix_QSD), which is a
    sum of two disjoint-support nonnegative vectors and hence itself
    nonnegative -- this is the reported path QSD. """
    N = 1 << n
    Kp = dual_kernel(W1)
    P = build_layer_operator(n, edge_list, Kp)
    full_mask = N - 1
    mask = np.ones(N, dtype=bool)
    mask[0] = False
    mask[full_mask] = False
    idx = np.nonzero(mask)[0]
    Pt = P[idx][:, idx]
    if reflect:
        val, vec = eigs(Pt.T, k=2, which='LR')
        lam1 = float(val[0].real)
        v1 = vec[:, 0].real
        refl = np.array([bit_reverse(int(s), n) for s in idx])
        perm = np.searchsorted(idx, refl)
        assert np.all(idx[perm] == refl)
        q = v1 + v1[perm]
    else:
        val, vec = eigs(Pt.T, k=1, which='LR')
        lam1 = float(val[0].real)
        q = vec[:, 0].real
    if q.sum() < 0:
        q = -q
    q = q/q.sum()
    min_q = float(q.min())
    P0 = np.asarray(P[idx, 0].todense()).ravel()
    PV = np.asarray(P[idx, full_mask].todense()).ravel()
    phi0_flux = float(np.dot(q, P0))
    phiV_flux = float(np.dot(q, PV))
    phi0 = phi0_flux/(1 - lam1)
    phiV = phiV_flux/(1 - lam1)
    return dict(n=n, N=N, idx=idx, q=q, lam1=lam1, phi0=phi0, phiV=phiV,
                min_q=min_q, P=P, full_mask=full_mask)


def zeta_transform(n, q_full):
    """ SOS/zeta transform: z[b] = sum_{S subset b} q_full[S]. """
    z = q_full.astype(np.float64).copy()
    idxs = np.arange(len(z))
    for bit in range(n):
        m = 1 << bit
        has = (idxs & m) != 0
        z[has] = z[has] + z[idxs[has] ^ m]
    return z


def compute_f1_direct(n, edge_list, reflect=False):
    """ f_1 of M via eigsh, dense over all 2^n labels (0 at excluded
    all-ones label) -- the same construction as eigfn_anatomy.analyze.
    reflect=True (path): lambda_1 is doubly degenerate (same mirror-symmetry
    cause as compute_qsd's), so eigsh's raw top nontrivial vector is an
    arbitrary combination -- symmetrize by bit-reversal on the label b
    before fixing the sign, to match the QSD-side symmetrization. """
    M = build_M_sector(n, edge_list, 'mixed')
    pi_full = stationary(n, Q_LOCALDIM, 'mixed')
    idx = np.nonzero(pi_full > 0)[0]
    pi_sub = pi_full[idx]
    Msub = M[idx][:, idx]
    sqrt_pi = np.sqrt(pi_sub)
    S = diags(sqrt_pi) @ Msub @ diags(1.0/sqrt_pi)
    S = (S + S.T)*0.5
    evals, evecs = eigsh(S, k=4, which='LA')
    order = np.argsort(-evals)
    evals, evecs = evals[order], evecs[:, order]
    nontrivial = [k for k in range(len(evals)) if evals[k] < 1 - 1e-8]
    lam1 = float(evals[nontrivial[0]])
    y = evecs[:, nontrivial[0]]
    f1_sub = y/sqrt_pi
    f1_full = np.zeros(1 << n)
    f1_full[idx] = f1_sub
    if reflect:
        refl_idx = np.array([bit_reverse(int(b), n) for b in idx])
        perm = np.searchsorted(idx, refl_idx)
        assert np.all(idx[perm] == refl_idx)
        f1_full[idx] = f1_sub + f1_sub[perm]
    full_mask = (1 << n) - 1
    w1_labels = [full_mask ^ (1 << v) for v in range(n)]
    anchor = np.mean([f1_full[l] for l in w1_labels])
    if anchor < 0:
        f1_full = -f1_full
    return lam1, f1_full, pi_full


def wall_counts(edge_list, S_arr):
    counts = np.zeros(len(S_arr), dtype=np.int64)
    for (i, j) in edge_list:
        bi = (S_arr >> i) & 1
        bj = (S_arr >> j) & 1
        counts += (bi != bj).astype(np.int64)
    return counts


def full_analysis(n, edge_list, depth, tag):
    t0 = time.perf_counter()
    qsd = compute_qsd(n, edge_list, reflect=(tag == 'path'))
    idx, q, lam1, phi0, phiV = qsd['idx'], qsd['q'], qsd['lam1'], qsd['phi0'], qsd['phiV']
    full_mask = qsd['full_mask']

    q_full = np.zeros(1 << n)
    q_full[idx] = q
    z = zeta_transform(n, q_full)
    f = z.copy()
    f[full_mask] = 0.0  # excluded label; not used
    f_shift = z - phi0
    f_shift[full_mask] = 0.0

    lam1_direct, f1_full, pi_full = compute_f1_direct(n, edge_list, reflect=(tag == 'path'))

    Epi_f2 = float(np.sum(pi_full*f_shift**2))
    N_const = float(np.sqrt(Epi_f2))
    f1_dual = f_shift/N_const
    Epi_abs_f1 = float(np.sum(pi_full*np.abs(f1_dual)))

    # proportionality vs the direct f1
    sel = pi_full > 0
    num = float(np.sum(f_shift[sel]*f1_full[sel]))
    den = float(np.sum(f1_full[sel]**2))
    const = num/den
    resid = f_shift[sel] - const*f1_full[sel]
    denom = np.maximum(np.abs(f_shift[sel]), 1e-14)
    max_rel_dev = float(np.max(np.abs(resid)/denom))

    # (b) Q(v not in S), by vertex
    v_notin = []
    for v in range(n):
        val = float(np.sum(q[(idx & (1 << v)) == 0]))
        v_notin.append(dict(v=v, depth=int(depth[v]), Q_notin=val))

    # (c) Q by |S|
    pc = np.array([bin(s).count('1') for s in idx])
    by_size = {}
    for k in range(1, n):
        m = pc == k
        if np.any(m):
            by_size[k] = float(np.sum(q[m]))

    # (c) Q by #walls
    walls = wall_counts(edge_list, idx)
    by_walls = {}
    for w in sorted(set(walls.tolist())):
        by_walls[int(w)] = float(np.sum(q[walls == w]))

    return dict(n=n, tag=tag, lam1_P=lam1, lam1_M=lam1_direct, phi0=phi0, phiV=phiV,
                min_q=qsd['min_q'], N_const=N_const, Epi_abs_f1=Epi_abs_f1,
                proportionality_const=const, max_rel_dev=max_rel_dev,
                v_notin=v_notin, by_size=by_size, by_walls=by_walls,
                idx=idx, q=q, P=qsd['P'], full_mask=full_mask,
                wall_time_s=time.perf_counter() - t0)


def walls1_breakdown(n, edge_list, children, parent, depth, res):
    """ walls=1 subsets are exactly T_v (subtree at v) and V\\T_v, v != root.
    Group by depth[v] and report Q for each orientation. """
    idx, q = res['idx'], res['q']
    full_mask = res['full_mask']
    rows = []
    for v in range(n):
        if parent[v] < 0:
            continue
        Tv = 0
        for u in subtree_vertices(children, v):
            Tv |= (1 << u)
        comp = full_mask ^ Tv
        p1 = np.searchsorted(idx, Tv)
        p2 = np.searchsorted(idx, comp)
        q_sub = float(q[p1]) if idx[p1] == Tv else None
        q_comp = float(q[p2]) if idx[p2] == comp else None
        rows.append(dict(v=v, depth=int(depth[v]), size=int(bin(Tv).count('1')),
                          Q_subtree=q_sub, Q_complement=q_comp))
    return rows


def flux_breakdown(n, res):
    idx, q, P, full_mask = res['idx'], res['q'], res['P'], res['full_mask']
    into_empty, into_V = [], []
    for v in range(n):
        s1 = 1 << v
        p1 = np.searchsorted(idx, s1)
        qv = float(q[p1]) if idx[p1] == s1 else 0.0
        p_to0 = float(P[s1, 0])
        into_empty.append(dict(v=v, Q=qv, flux=qv*p_to0))

        sV = full_mask ^ (1 << v)
        pV = np.searchsorted(idx, sV)
        qV = float(q[pV]) if idx[pV] == sV else 0.0
        p_toV = float(P[sV, full_mask])
        into_V.append(dict(v=v, Q=qV, flux=qV*p_toV))
    return into_empty, into_V


def build_path(n):
    edges = [(i, i + 1) for i in range(n - 1)]
    parent = [-1] + list(range(n - 1))
    children = [[] for _ in range(n)]
    for v in range(1, n):
        children[v - 1].append(v)
    depth = list(range(n))
    return edges, children, parent, depth


def to_jsonable(d):
    out = {}
    for k, v in d.items():
        if isinstance(v, np.ndarray):
            continue  # skip big arrays (idx,q) from the json dump
        if k == 'P':
            continue
        out[k] = v
    return out


def main():
    all_out = {}

    all_out['claim1'] = verify_claim1()
    all_out['claim1_MT_TP'] = verify_MT_TP()

    tree_results = {}
    walls1 = {}
    fluxes = {}
    for n in (7, 11, 15):
        edge_list, children, parent = build_tree(n, 2)
        roles = site_roles(n, 2)
        depth = [roles[v]['depth'] for v in range(n)]
        res = full_analysis(n, edge_list, depth, tag='tree')
        print(f"tree n={n}: lam1_P={res['lam1_P']:.6f} lam1_M={res['lam1_M']:.6f} "
              f"phi0={res['phi0']:.6e} phiV={res['phiV']:.6e} min_q={res['min_q']:.3e} "
              f"const={res['proportionality_const']:.6f} max_rel_dev={res['max_rel_dev']:.3e} "
              f"wall_s={res['wall_time_s']:.1f}")
        tree_results[n] = res
        walls1[n] = walls1_breakdown(n, edge_list, children, parent, depth, res)
        fluxes[n] = flux_breakdown(n, res)
        with open(os.path.join(RESULTS_DIR, f'dual_qsd_tree_n{n}.json'), 'w') as f:
            json.dump(to_jsonable(res), f, indent=1)

    path_results = {}
    for n in (7, 15):
        edge_list, children, parent, depth = build_path(n)
        res = full_analysis(n, edge_list, depth, tag='path')
        print(f"path n={n}: lam1_P={res['lam1_P']:.6f} phi0={res['phi0']:.6e} "
              f"phiV={res['phiV']:.6e}")
        path_results[n] = res
        with open(os.path.join(RESULTS_DIR, f'dual_qsd_path_n{n}.json'), 'w') as f:
            json.dump(to_jsonable(res), f, indent=1)

    # dump walls1 / flux tables
    with open(os.path.join(RESULTS_DIR, 'dual_qsd_walls1.json'), 'w') as f:
        json.dump(walls1, f, indent=1)
    with open(os.path.join(RESULTS_DIR, 'dual_qsd_flux.json'), 'w') as f:
        json.dump(fluxes, f, indent=1)
    with open(os.path.join(RESULTS_DIR, 'dual_qsd_claims.json'), 'w') as f:
        json.dump(dict(claim1=all_out['claim1'], claim1_MT_TP=all_out['claim1_MT_TP']), f, indent=1)

    return tree_results, path_results, walls1, fluxes


if __name__ == '__main__':
    main()
