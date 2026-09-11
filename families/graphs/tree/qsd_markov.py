#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Tree-Markov-field test of the exact dual QSD Q (over subsets S, equivalently
hole sets H = V\\S -- complementation is a per-vertex bit flip, so it changes
none of the quantities below).

Reuses `dual_qsd.compute_qsd` (the exact QSD of the subset chain P) and
`shape_lumped.build_tree`/`subtree_vertices`. Results -> results/qsd_markov/.
"""

import os
import sys
import json
import itertools

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import build_tree, subtree_vertices  # noqa: E402
from families.graphs.tree.dual_qsd import compute_qsd                        # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'qsd_markov')
os.makedirs(RESULTS_DIR, exist_ok=True)


def q_full_array(n, res):
    z = np.zeros(1 << n)
    z[res['idx']] = res['q']
    return z


def group_key(labels, group):
    key = np.zeros(len(labels), dtype=np.int64)
    for k, v in enumerate(group):
        key |= ((labels >> v) & 1).astype(np.int64) << k
    return key


def joint_pmf(q_full, n, groups):
    """ ndarray of shape (2^|g| for g in groups), marginal joint over the
    listed bit-groups (sums over every other bit automatically). """
    labels = np.arange(1 << n, dtype=np.int64)
    sizes = [1 << len(g) for g in groups]
    flat = np.zeros(int(np.prod(sizes)), dtype=np.float64)
    combo = np.zeros(len(labels), dtype=np.int64)
    mult = 1
    for g, s in zip(groups, sizes):
        combo += group_key(labels, g) * mult
        mult *= s
    np.add.at(flat, combo, q_full)
    return flat.reshape(sizes)


def entropy(p):
    p = p[p > 0]
    return float(-np.sum(p * np.log(p)))


def cond_mi(joint3):
    """ joint3 shape (Ncond, NA, NB). Returns per-cond MI, TV-to-product,
    entropies, and the cond-weighted average MI. """
    ncond = joint3.shape[0]
    rows = []
    mi_avg = 0.0
    for c in range(ncond):
        pc = joint3[c]
        mass = pc.sum()
        if mass <= 0:
            rows.append(dict(cond=c, mass=0.0, MI=0.0, TV=0.0, H_A=0.0, H_B=0.0))
            continue
        pc = pc / mass
        pa = pc.sum(axis=1)
        pb = pc.sum(axis=0)
        prod = np.outer(pa, pb)
        nz = pc > 0
        mi = float(np.sum(pc[nz] * np.log(pc[nz] / prod[nz])))
        tv = float(0.5 * np.sum(np.abs(pc - prod)))
        rows.append(dict(cond=c, mass=float(mass), MI=mi, TV=tv,
                          H_A=entropy(pa), H_B=entropy(pb)))
        mi_avg += mass * mi
    return rows, mi_avg


def bond_svd(q_full, n, sub_bits, rest_bits):
    M = joint_pmf(q_full, n, [sub_bits, rest_bits])
    s = np.linalg.svd(M, compute_uv=False)
    s_norm = s / s[0]
    r3 = int(np.sum(s_norm > 1e-3))
    r6 = int(np.sum(s_norm > 1e-6))
    return s_norm, r3, r6, M


def leading_left_vecs(M, k=3):
    U, s, Vt = np.linalg.svd(M, full_matrices=False)
    return U[:, :k], s[:k]


def wall_count_local(edge_list, vlist, S):
    vset = set(vlist)
    c = 0
    for (i, j) in edge_list:
        if i in vset and j in vset:
            bi, bj = (S >> i) & 1, (S >> j) & 1
            c += (bi != bj)
    return c


def feature_table(sub_bits, root_child_edges):
    """ candidate features per subtree config a (bits over sub_bits, a[0] is
    the subtree root u): u-in-H, total holes, #walls at u's edges to its
    children (within the subtree). """
    m = len(sub_bits)
    feats = []
    for a in range(1 << m):
        u_in = a & 1
        tot = bin(a).count('1')
        walls_u = 0
        for (ci,) in root_child_edges:
            walls_u += int(((a >> 0) & 1) != ((a >> ci) & 1))
        feats.append((u_in, tot, walls_u))
    return np.array(feats, dtype=np.float64)


def correlate_feature_with_svecs(U, feats):
    out = []
    names = ['u_in_H', 'total_holes', 'walls_at_u']
    for k in range(U.shape[1]):
        row = {}
        u = U[:, k]
        for name, col in zip(names, feats.T):
            if np.std(col) == 0 or np.std(u) == 0:
                row[name] = 0.0
            else:
                row[name] = float(np.corrcoef(u, col)[0, 1])
        out.append(row)
    return out


def to_hole_labels(q_full):
    """ Q lives on S (identity sites); m_n's formula is stated over hole
    sets H = V\\S. Remap support by full-mask XOR (a per-vertex bit flip,
    so this changes only the label used below, not any probability). """
    N = len(q_full)
    full_mask = N - 1
    q_h = np.zeros(N)
    idx = np.nonzero(q_full)[0]
    q_h[full_mask ^ idx] = q_full[idx]
    return q_h


def m_n_exact(q_full):
    """ m_n = sum_{H,H'} Q(H) Q(H') q^{2|H∩H'|-n}, q=2, two independent
    copies of the SAME exact Q (H = hole sets, see `to_hole_labels`).
    Vectorized popcount via a precomputed lookup table (no per-element
    bin() calls), chunked over label pairs. """
    q_h = to_hole_labels(q_full)
    n = int(np.log2(len(q_h)))
    idx = np.nonzero(q_h > 0)[0]
    qs = q_h[idx]
    popcount_table = np.array([bin(x).count('1') for x in range(len(q_full))],
                               dtype=np.int16)
    total = 0.0
    chunk = 500
    for i0 in range(0, len(idx), chunk):
        a = idx[i0:i0 + chunk]
        qa = qs[i0:i0 + chunk]
        inter = a[:, None] & idx[None, :]
        popc = popcount_table[inter].astype(np.float64)
        w = np.exp2(2.0 * popc - n)
        total += float(np.sum((qa[:, None] * qs[None, :]) * w))
    return total


def analyze_tree(n, tag):
    edge_list, children, parent = build_tree(n, 2)
    res = compute_qsd(n, edge_list, reflect=False)
    q_full = q_full_array(n, res)
    out = dict(n=n, tag=tag, lam1=res['lam1'])

    # ---- Part 1: root conditional independence
    left_sub = subtree_vertices(children, children[0][0])
    right_sub = subtree_vertices(children, children[0][1])
    root = [0]
    j3 = joint_pmf(q_full, n, [root, left_sub, right_sub])
    rows, mi_avg = cond_mi(j3)
    out['root_MI'] = dict(rows=rows, mi_avg=mi_avg)

    # ---- depth-1 variant: cond on (u,parent(u)), MI between u's 2 children
    u = children[0][0]
    up = 0
    c1, c2 = children[u][0], children[u][1]
    sub_c1 = subtree_vertices(children, c1)
    sub_c2 = subtree_vertices(children, c2)
    j4 = joint_pmf(q_full, n, [[u, up], sub_c1, sub_c2])
    rows2, mi_avg2 = cond_mi(j4)
    out['u_children_MI'] = dict(rows=rows2, mi_avg=mi_avg2, u=u, parent=up)

    sub_u = subtree_vertices(children, u)  # includes u
    rest = [v for v in range(n) if v not in sub_u]
    j5 = joint_pmf(q_full, n, [[u, up], sub_u, rest])
    rows3, mi_avg3 = cond_mi(j5)
    out['u_subtree_vs_rest_MI'] = dict(rows=rows3, mi_avg=mi_avg3)

    # ---- Part 2: bond dimension across subtree cuts (depth-1, depth-2)
    d1 = u
    sub_d1 = subtree_vertices(children, d1)
    rest_d1 = [v for v in range(n) if v not in sub_d1]
    s1, r1_3, r1_6, M1 = bond_svd(q_full, n, sub_d1, rest_d1)

    d2 = c1
    sub_d2 = subtree_vertices(children, d2)
    rest_d2 = [v for v in range(n) if v not in sub_d2]
    s2, r2_3, r2_6, M2 = bond_svd(q_full, n, sub_d2, rest_d2)

    out['bond_depth1'] = dict(u=d1, subtree_size=len(sub_d1),
                               s_norm=s1[:8].tolist(), rank_1e3=r1_3, rank_1e6=r1_6)
    out['bond_depth2'] = dict(u=d2, subtree_size=len(sub_d2),
                               s_norm=s2[:8].tolist(), rank_1e3=r2_3, rank_1e6=r2_6)

    # ---- Part 3: message identification (depth-1 cut)
    sub_d1_ordered = [d1] + [x for x in sub_d1 if x != d1]
    child_positions = [i for i, v in enumerate(sub_d1_ordered) if v in children[d1]]
    M1_ord = joint_pmf(q_full, n, [sub_d1_ordered, rest_d1])
    U1, sv1 = leading_left_vecs(M1_ord, k=3)
    feats1 = feature_table(sub_d1_ordered, [(p,) for p in child_positions])
    corr1 = correlate_feature_with_svecs(U1, feats1)

    sub_d2_ordered = [d2] + [x for x in sub_d2 if x != d2]
    child_positions2 = [i for i, v in enumerate(sub_d2_ordered) if v in children[d2]]
    M2_ord = joint_pmf(q_full, n, [sub_d2_ordered, rest_d2])
    U2, sv2 = leading_left_vecs(M2_ord, k=3)
    feats2 = feature_table(sub_d2_ordered, [(p,) for p in child_positions2])
    corr2 = correlate_feature_with_svecs(U2, feats2)

    out['message_depth1'] = dict(sv=sv1.tolist(), corr=corr1)
    out['message_depth2'] = dict(sv=sv2.tolist(), corr=corr2)

    # ---- Part 4: m_n exact (ground truth, no Markov assumption)
    out['m_n_exact'] = m_n_exact(q_full)

    return out


def main():
    all_out = {}
    for n in (7, 15):
        print(f'--- n={n} ---')
        r = analyze_tree(n, 'tree')
        print('root MI (cond=root bit):', [(row['cond'], row['MI'], row['TV']) for row in r['root_MI']['rows']],
              'avg', r['root_MI']['mi_avg'])
        print('bond depth1 s_norm[:6]:', r['bond_depth1']['s_norm'][:6], 'rank1e-3', r['bond_depth1']['rank_1e3'])
        print('bond depth2 s_norm[:6]:', r['bond_depth2']['s_norm'][:6], 'rank1e-3', r['bond_depth2']['rank_1e3'])
        print('m_n_exact:', r['m_n_exact'])
        all_out[n] = r
        with open(os.path.join(RESULTS_DIR, f'qsd_markov_n{n}.json'), 'w') as f:
            json.dump(r, f, indent=1)
    return all_out


if __name__ == '__main__':
    main()
