#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Anatomy of m_n: which (S,S') configurations dominate the slow-mode
normalisation m_n = sum_{H,H'} Qhat(H) Qhat(H') q^{2|H cap H'| - n}
(Qhat = QSD over identity sets S, H = V\\S; q=2), and whether the QSD
balance equation closes on small |S|.

Reuses `dual_qsd.compute_qsd` (exact QSD of the dual subset chain P) and
`qsd_markov.{q_full_array,m_n_exact,to_hole_labels}` (ground-truth m_n and
the hole-label convention) rather than reimplementing either. New code
only: the by-k / by-(|S|,|S'|) decomposition of m_n, the orbit grouping of
small-S QSD values, the ratio tests, and the size-truncated closure.

Results -> results/mn_anatomy/*.json (gitignored).
"""

import os
import sys
import json
import time
import math
import itertools
from collections import deque, defaultdict

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.dual_qsd import compute_qsd, W1                    # noqa: E402
from families.graphs.tree.shape_lumped import build_tree                     # noqa: E402
from families.graphs.tree.ensemble import site_roles                         # noqa: E402
from families.graphs.tree.qsd_markov import q_full_array, m_n_exact, to_hole_labels  # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'mn_anatomy')
os.makedirs(RESULTS_DIR, exist_ok=True)

Q = 2
A_RATE = 1.0 - W1   # 0.8 = q^2/(q^2+1): "grow" (add outside vertex) rate per boundary edge
B_RATE = W1         # 0.2 = 1/(q^2+1): "shrink" (drop inside vertex) rate per boundary edge

TARGET_MN = {7: 8.6227e-2, 11: 1.0944e-2, 15: 2.6393e-3}


def write_json(name, obj):
    path = os.path.join(RESULTS_DIR, name)
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1)
    print(f'  wrote {path}', flush=True)


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    return o


# ------------------------------------------------------------- graph utils
def adjacency(n, edge_list):
    adj = [[] for _ in range(n)]
    for (i, j) in edge_list:
        adj[i].append(j)
        adj[j].append(i)
    return adj


def all_pairs_dist(n, adj):
    D = np.full((n, n), -1, dtype=np.int64)
    for s in range(n):
        D[s, s] = 0
        dq = deque([s])
        while dq:
            u = dq.popleft()
            for v in adj[u]:
                if D[s, v] < 0:
                    D[s, v] = D[s, u] + 1
                    dq.append(v)
    return D


# ------------------------------------------------ Part 1: exact decomposition
def decompose_mn(n, q_full):
    """ Exact m_n = sum_k c_k, c_k = contribution from pairs (H,H') with
    |H cap H'| = k; also the joint mass by (|S|,|S'|). O(N^2) over the
    support of Qhat (N ~ 2^n), chunked to bound memory. """
    q_h = to_hole_labels(q_full)
    idx = np.nonzero(q_h > 0)[0]
    qs = q_h[idx]
    popcount = np.array([bin(x).count('1') for x in range(len(q_full))], dtype=np.int16)
    sizeH = popcount[idx].astype(np.int64)   # |H| per idx entry

    c_k = np.zeros(n + 1)
    joint_size = np.zeros((n + 1, n + 1))    # indexed by (|S|,|S'|) = (n-|H|, n-|H'|)
    chunk = 300 if n >= 14 else 2000
    t0 = time.perf_counter()
    for i0 in range(0, len(idx), chunk):
        a = idx[i0:i0 + chunk]
        qa = qs[i0:i0 + chunk]
        sa = sizeH[i0:i0 + chunk]
        inter = a[:, None] & idx[None, :]
        popc = popcount[inter]
        w = np.exp2(2.0 * popc.astype(np.float64) - n)
        contrib = (qa[:, None] * qs[None, :]) * w
        np.add.at(c_k, popc.ravel(), contrib.ravel())
        SA = (n - sa)[:, None] * np.ones((1, len(idx)), dtype=np.int64)
        SB = (n - sizeH)[None, :] * np.ones((len(a), 1), dtype=np.int64)
        np.add.at(joint_size, (SA.ravel(), SB.ravel()), contrib.ravel())
    wall = time.perf_counter() - t0
    total = float(c_k.sum())
    order = np.argsort(-c_k)
    cum = np.cumsum(c_k[order]) / total
    return dict(total=total, c_k=c_k.tolist(), share_k=(c_k / total).tolist(),
                order_by_c_k=order.tolist(), cum_share=cum.tolist(),
                joint_size=joint_size.tolist(), wall_s=wall)


# ------------------------------------------------- Part 2: QSD by size / orbit
def qhat_by_size(n, idx, q):
    sizes = np.array([bin(int(s)).count('1') for s in idx])
    out = {}
    for s in range(1, n):
        m = sizes == s
        if np.any(m):
            out[s] = float(q[m].sum())
    return out


def orbit_signature(n, depth, D, S_bits):
    """ Automorphism-invariant-ish signature for a small vertex subset:
    sorted depths, sorted pairwise distances, and whether the induced
    subgraph is connected (edge count among the marked vertices). Verified
    below by checking that same-signature sets get matching Qhat. """
    verts = [v for v in range(n) if (S_bits >> v) & 1]
    depths = tuple(sorted(int(depth[v]) for v in verts))
    dists = tuple(sorted(int(D[u, v]) for u, v in itertools.combinations(verts, 2)))
    return (depths, dists)


def small_S_tables(n, idx, q, depth, D, smax=3):
    tables = {}
    for s in range(1, smax + 1):
        rows = []
        for combo in itertools.combinations(range(n), s):
            bits = 0
            for v in combo:
                bits |= (1 << v)
            p = np.searchsorted(idx, bits)
            qv = float(q[p]) if p < len(idx) and idx[p] == bits else 0.0
            rows.append(dict(S=combo, bits=bits, Qhat=qv,
                              sig=orbit_signature(n, depth, D, bits)))
        by_sig = defaultdict(list)
        for r in rows:
            by_sig[r['sig']].append(r['Qhat'])
        consistency = {str(sig): dict(n_sets=len(vals), min=min(vals), max=max(vals),
                                       spread_rel=(max(vals) - min(vals)) / max(abs(max(vals)), 1e-300))
                       for sig, vals in by_sig.items()}
        tables[s] = dict(rows=rows, by_sig={str(k): v for k, v in by_sig.items()},
                          consistency=consistency)
    return tables


# ------------------------------------------------- Part 3: size-truncated closure
def truncated_generator(n, edge_list, s_max):
    """ States = all subsets of size 1..s_max, dynamics = the exact P
    kernel restricted to this universe: transitions to size 0 (absorption)
    or size s_max+1 (growth beyond the truncation) are DROPPED (the
    "natural closure" -- ignore what the truncation can't see), leaving a
    sub-stochastic generator on a small state space. """
    states = []
    for s in range(1, s_max + 1):
        for combo in itertools.combinations(range(n), s):
            states.append(frozenset(combo))
    index = {s: i for i, s in enumerate(states)}
    m = len(states)
    Pt = np.zeros((m, m))
    ne = n - 1
    for i, S in enumerate(states):
        for (u, v) in edge_list:
            u_in, v_in = (u in S), (v in S)
            if u_in and not v_in:
                a, b = u, v          # a inside, b outside
            elif v_in and not u_in:
                a, b = v, u
            else:
                Pt[i, i] += 1.0 / ne  # non-boundary edge: no-op
                continue
            S_shrink = S - {a}
            S_grow = S | {b}
            if len(S_shrink) >= 1 and S_shrink in index:
                Pt[i, index[S_shrink]] += B_RATE / ne
            # else: absorbed into empty set -- dropped (leak)
            if S_grow in index:
                Pt[i, index[S_grow]] += A_RATE / ne
            # else: grows past s_max -- dropped (closure)
    return states, index, Pt


def solve_truncated_qsd(states, Pt):
    """ Left Perron eigenvector of the sub-stochastic Pt (top eigenvalue of
    Pt^T), analogous to `dual_qsd.compute_qsd`. """
    evals, evecs = np.linalg.eig(Pt.T)
    order = np.argsort(-evals.real)
    lam = float(evals[order[0]].real)
    v = evecs[:, order[0]].real
    if v.sum() < 0:
        v = -v
    v = v / v.sum()
    return lam, v


def mn_from_qhat_dict(n, qd):
    """ m_n-style sum restricted to whatever sets are keys of qd (dict
    bits->Qhat, already normalized however the caller wants), using the
    exact formula in hole-label space. """
    bits = np.array(sorted(qd.keys()), dtype=np.int64)
    qs = np.array([qd[b] for b in bits], dtype=np.float64)
    H = (( (1 << n) - 1) ^ bits)
    popcount = np.array([bin(x).count('1') for x in range((1 << n))], dtype=np.int16)
    inter = H[:, None] & H[None, :]
    popc = popcount[inter].astype(np.float64)
    w = np.exp2(2.0 * popc - n)
    return float(np.sum(qs[:, None] * qs[None, :] * w))


def truncation_test(n, edge_list, idx, q, s_max_list=(2, 3, 4)):
    full_mass_le = {}
    q_by_bits = {int(s): float(v) for s, v in zip(idx, q)}
    for s_max in s_max_list:
        states, index, Pt = truncated_generator(n, edge_list, s_max)
        lam, v = solve_truncated_qsd(states, Pt)
        qd_trunc = {}
        for st, val in zip(states, v):
            bits = 0
            for u in st:
                bits |= (1 << u)
            qd_trunc[bits] = val
        # shape comparison vs exact, renormalized to the same size range
        exact_small = {b: qv for b, qv in q_by_bits.items() if bin(b).count('1') <= s_max}
        exact_mass = sum(exact_small.values())
        exact_norm = {b: qv / exact_mass for b, qv in exact_small.items()}
        common = set(qd_trunc) & set(exact_norm)
        rel_errs = [abs(qd_trunc[b] - exact_norm[b]) / max(exact_norm[b], 1e-300) for b in common]
        mn_trunc_selfnorm = mn_from_qhat_dict(n, qd_trunc)
        full_mass_le[s_max] = dict(
            lam1_trunc=lam, exact_mass_fraction_le_smax=exact_mass,
            n_states=len(states), median_rel_err_shape=float(np.median(rel_errs)) if rel_errs else None,
            max_rel_err_shape=float(np.max(rel_errs)) if rel_errs else None,
            mn_trunc_selfnorm=mn_trunc_selfnorm,
        )
    return full_mass_le


# ------------------------------------------------- Part 4: leaf/root ratios
def ratio_tests(n, idx, q, depth, adj, lam1):
    """ Qhat({v}) / Qhat({v,w}) for v a leaf/root/internal vertex and w an
    adjacent vertex, vs. candidate closed forms. """
    rows = []
    for v in range(n):
        for w in adj[v]:
            if w <= v:
                continue
            b1 = 1 << v
            b2 = (1 << v) | (1 << w)
            p1 = np.searchsorted(idx, b1)
            p2 = np.searchsorted(idx, b2)
            q1 = float(q[p1]) if idx[p1] == b1 else None
            q2 = float(q[p2]) if idx[p2] == b2 else None
            if q1 is None or q2 is None or q2 == 0:
                continue
            ratio = q1 / q2
            rows.append(dict(v=v, w=w, depth_v=int(depth[v]), depth_w=int(depth[w]),
                              Qhat_v=q1, Qhat_vw=q2, ratio=ratio))
    candidates = dict(a_over_b=A_RATE / B_RATE, b_over_a=B_RATE / A_RATE,
                       a=A_RATE, b=B_RATE, one_over_lam1=1.0 / lam1, lam1=lam1)
    return rows, candidates


# ============================================================== driver
def analyze(n):
    edge_list, children, parent = build_tree(n, 2)
    roles = site_roles(n, 2)
    depth = [roles[v]['depth'] for v in range(n)]
    adj = adjacency(n, edge_list)
    D = all_pairs_dist(n, adj)

    t0 = time.perf_counter()
    res = compute_qsd(n, edge_list)
    idx, q, lam1 = res['idx'], res['q'], res['lam1']
    q_full = q_full_array_local(n, idx, q)

    mn_check = m_n_exact(q_full)
    rel_err_vs_tight = abs(mn_check - TARGET_MN[n]) / TARGET_MN[n]
    print(f'n={n}: m_n (this pipeline) = {mn_check:.6e}  target = {TARGET_MN[n]:.6e}  '
          f'rel_err = {rel_err_vs_tight:.2e}', flush=True)

    decomp = decompose_mn(n, q_full)
    sizes = qhat_by_size(n, idx, q)
    small = small_S_tables(n, idx, q, depth, D, smax=3)
    trunc = truncation_test(n, edge_list, idx, q, s_max_list=(2, 3, 4))
    ratios, candidates = ratio_tests(n, idx, q, depth, adj, lam1)

    out = dict(n=n, lam1=lam1, m_n_check=mn_check, m_n_target=TARGET_MN[n],
               rel_err_vs_tight=rel_err_vs_tight,
               decomp=decomp, qhat_by_size=sizes, small_S=small,
               truncation=trunc, ratios=ratios, ratio_candidates=candidates,
               wall_s=time.perf_counter() - t0)
    write_json(f'anatomy_n{n}.json', jsonable(out))
    return out


def q_full_array_local(n, idx, q):
    z = np.zeros(1 << n)
    z[idx] = q
    return z


def summarize(n, out):
    decomp = out['decomp']
    n_ = out['n']
    ck = decomp['c_k']
    top3 = decomp['order_by_c_k'][:3]
    print(f"\n=== n={n_} summary ===")
    print(f"m_n rel err vs tight table: {out['rel_err_vs_tight']:.2e}")
    print("c_k by k (share):", [(k, round(decomp['share_k'][k], 4)) for k in range(n_ + 1)])
    print("top-3 k values by share:", [(k, round(decomp['share_k'][k], 4)) for k in top3])
    print("Qhat by |S|:", {k: round(v, 5) for k, v in out['qhat_by_size'].items()})
    for s_max, r in out['truncation'].items():
        print(f"  trunc s_max={s_max}: n_states={r['n_states']} lam1_trunc={r['lam1_trunc']:.5f} "
              f"exact_mass_frac={r['exact_mass_fraction_le_smax']:.4f} "
              f"median_shape_relerr={r['median_rel_err_shape']:.3e} "
              f"mn_trunc_selfnorm={r['mn_trunc_selfnorm']:.4e} "
              f"(target {out['m_n_target']:.4e})")


def main():
    all_out = {}
    for n in (7, 11, 15):
        all_out[n] = analyze(n)
        summarize(n, all_out[n])
    return all_out


# ==========================================================================
# Follow-up: is the |S|~|S'|~n/2 saddle literally "two disjoint root
# subtrees"?  New code only; reuses build_tree/compute_qsd/m_n_exact as
# above, plus (read-only) the mn_exact.py Lanczos machinery for n=31.
# ==========================================================================
def bitwise_bilinear(qvec, n, M):
    """ sum_{S,T} qvec[S] qvec[T] prod_v M[bit_v(S), bit_v(T)], via an
    O(n * 2^n) per-bit transform (same idea as a fast subset transform,
    generalised from the {0,1} indicator kernel M instead of AND/OR). """
    y = qvec.astype(np.float64).copy()
    N = 1 << n
    idxs = np.arange(N)
    for v in range(n):
        step = 1 << v
        bit = (idxs >> v) & 1
        i0 = np.nonzero(bit == 0)[0]
        i1 = i0 | step
        a, b = y[i0], y[i1]
        y[i0] = M[0, 0] * a + M[1, 0] * b
        y[i1] = M[0, 1] * a + M[1, 1] * b
    return float(np.dot(qvec, y))


def bitwise_bilinear2(qL, qR, n, M):
    """ Same, but sum_{S,T} qL[S] qR[T] prod_v M[..] for two different
    vectors (used to isolate S in one region, T in another). """
    y = qR.astype(np.float64).copy()
    N = 1 << n
    idxs = np.arange(N)
    for v in range(n):
        step = 1 << v
        bit = (idxs >> v) & 1
        i0 = np.nonzero(bit == 0)[0]
        i1 = i0 | step
        a, b = y[i0], y[i1]
        y[i0] = M[0, 0] * a + M[1, 0] * b
        y[i1] = M[0, 1] * a + M[1, 1] * b
    return float(np.dot(qL, y))


M_AND = np.array([[1.0, 1.0], [1.0, 0.25]])   # q=2: weight q^-2 iff v in S and in T


def root_halves(n, children):
    c1, c2 = children[0]
    from families.graphs.tree.shape_lumped import subtree_vertices
    L = subtree_vertices(children, c1)
    R = subtree_vertices(children, c2)
    Lmask = sum(1 << v for v in L)
    Rmask = sum(1 << v for v in R)
    root_bit = 1
    return Lmask, Rmask, root_bit, sorted(L), sorted(R)


def complement_identity_check(n, q_full, idx):
    """ Q(S) =? q^{2|S|-n} Q(V\\S) (normalised QSD, q=2). """
    full_mask = (1 << n) - 1
    popcount = np.array([bin(x).count('1') for x in range(1 << n)])
    errs = []
    for S in idx:
        Sc = full_mask ^ int(S)
        qSc = q_full[Sc]
        if qSc <= 0:
            continue
        pred = q_full[S]
        actual = (2.0 ** (2 * popcount[S] - n)) * qSc
        errs.append(abs(pred - actual) / max(abs(pred), 1e-300))
    errs = np.array(errs)
    return dict(median_rel_err=float(np.median(errs)), max_rel_err=float(np.max(errs)),
                n_checked=len(errs))


def and_form_check(n, q_full, mn_true):
    """ m_n =? sum_{S,T} Q(S)Q(T) q^{-2|S cap T|} (no q^n prefactor) --
    the "typical large S,T" rewrite via the complement identity. """
    and_total = bitwise_bilinear(q_full, n, M_AND)
    return dict(and_total=and_total, m_n_true=mn_true,
                rel_err=abs(and_total - mn_true) / mn_true)

def and_k_decomposition(n, q_full, idx):
    """ Exact split of the AND-form sum by k=|S cap T|. """
    popcount = np.array([bin(x).count('1') for x in range(1 << n)], dtype=np.int16)
    qs = q_full[idx]
    c_k = np.zeros(n + 1)
    chunk = 300 if n >= 14 else 2000
    for i0 in range(0, len(idx), chunk):
        a = idx[i0:i0 + chunk]
        qa = qs[i0:i0 + chunk]
        inter = a[:, None] & idx[None, :]
        popc = popcount[inter]
        w = np.exp2(-2.0 * popc.astype(np.float64))
        contrib = (qa[:, None] * qs[None, :]) * w
        np.add.at(c_k, popc.ravel(), contrib.ravel())
    total = float(c_k.sum())
    return dict(c_k=c_k.tolist(), share_k=(c_k / total).tolist(), total=total)


def top_pairs_root_restricted(n, q_full, Lmask, Rmask, root_bit, topk=10):
    """ Top (S,T) contributions to the AND-form sum, restricted to
    S subset of L+root, T subset of R+root (and the mirror) -- the
    "two disjoint halves plus root" manifold. Exhaustive since
    |L+root| = |R+root| = (n+1)/2, so 2^{(n+1)/2} per side. """
    Lroot = Lmask | root_bit
    Rroot = Rmask | root_bit
    labelsL = np.array([s for s in range(1 << n) if (s & ~Lroot) == 0 and s != 0])
    labelsR = np.array([s for s in range(1 << n) if (s & ~Rroot) == 0 and s != 0])
    qL = q_full[labelsL]
    qR = q_full[labelsR]
    inter = labelsL[:, None] & labelsR[None, :]
    popc = np.array([bin(int(x)).count('1') for x in inter.ravel()]).reshape(inter.shape)
    w = np.exp2(-2.0 * popc.astype(np.float64))
    C = (qL[:, None] * qR[None, :]) * w
    flat = C.ravel()
    order = np.argsort(-flat)[:topk]
    rows = []
    for o in order:
        i, j = np.unravel_index(o, C.shape)
        S, T = int(labelsL[i]), int(labelsR[j])
        rows.append(dict(S_bits=S, T_bits=T,
                          S_verts=sorted(v for v in range(n) if (S >> v) & 1),
                          T_verts=sorted(v for v in range(n) if (T >> v) & 1),
                          Qhat_S=float(q_full[S]), Qhat_T=float(q_full[T]),
                          k=int(bin(S & T).count('1')), contribution=float(flat[o])))
    return rows, float(C.sum())


def root_split_shares(n, q_full, Lmask, Rmask, root_bit, mn_true):
    Lroot = Lmask | root_bit
    Rroot = Rmask | root_bit
    idxs = np.arange(1 << n)
    qA = np.where((idxs & ~Lroot) == 0, q_full, 0.0)   # S subset L+root
    qB = np.where((idxs & ~Rroot) == 0, q_full, 0.0)   # T subset R+root
    share_LR = bitwise_bilinear2(qA, qB, n, M_AND)
    share_RL = bitwise_bilinear2(qB, qA, n, M_AND)
    both_share = (share_LR + share_RL) / mn_true

    L, Lr = Lmask, Lmask | root_bit
    R, Rr = Rmask, Rmask | root_bit
    pairs = [(L, R), (L, Rr), (Lr, R), (Lr, Rr)]
    exact8 = 0.0
    for (S, T) in pairs + [(b, a) for (a, b) in pairs]:
        k = bin(S & T).count('1')
        exact8 += q_full[S] * q_full[T] * (0.25 ** k)
    return dict(share_disjoint_or_mirrored=both_share, share_exact8=exact8 / mn_true,
                Qhat_L=float(q_full[L]), Qhat_Lroot=float(q_full[Lr]),
                Qhat_R=float(q_full[R]), Qhat_Rroot=float(q_full[Rr]))


def cumulative_subset_qhat(n, q_full, Lmask, root_bit):
    """ Qhat(S subset L) and Qhat(S subset L+root) -- cumulative sums,
    equal to the zeta-transform value z(b) at the label b whose ZERO bits
    are exactly R+root (resp. R) in the route_b/dual_qsd f1 convention. """
    Lroot = Lmask | root_bit
    idxs = np.arange(1 << n)
    q_S_le_L = float(q_full[(idxs & ~Lmask) == 0].sum())
    q_S_le_Lroot = float(q_full[(idxs & ~Lroot) == 0].sum())
    return dict(Qhat_S_subset_L=q_S_le_L, Qhat_S_subset_Lroot=q_S_le_Lroot)


def formula_test(n, mn_true, qL, qLroot, q_cum_L, q_cum_Lroot):
    cands = dict(Qhat_L_sq=qL ** 2, Qhat_Lroot_sq=qLroot ** 2,
                 Qhat_cumL_sq=q_cum_L ** 2, Qhat_cumLroot_sq=q_cum_Lroot ** 2)
    return {name: dict(value=v, c=mn_true / v if v > 0 else None) for name, v in cands.items()}


def root_split_analysis(n):
    from families.graphs.tree.shape_lumped import build_tree
    edge_list, children, parent = build_tree(n, 2)
    res = compute_qsd(n, edge_list)
    idx, q = res['idx'], res['q']
    q_full = q_full_array_local(n, idx, q)
    mn_true = m_n_exact(q_full)

    Lmask, Rmask, root_bit, Lverts, Rverts = root_halves(n, children)

    comp = complement_identity_check(n, q_full, idx)
    and_check = and_form_check(n, q_full, mn_true)
    and_k = and_k_decomposition(n, q_full, idx)
    top_pairs, top_pairs_total = top_pairs_root_restricted(n, q_full, Lmask, Rmask, root_bit)
    shares = root_split_shares(n, q_full, Lmask, Rmask, root_bit, mn_true)
    cum = cumulative_subset_qhat(n, q_full, Lmask, root_bit)
    formulas = formula_test(n, mn_true, shares['Qhat_L'], shares['Qhat_Lroot'],
                             cum['Qhat_S_subset_L'], cum['Qhat_S_subset_Lroot'])

    out = dict(n=n, m_n_true=mn_true, L=Lverts, R=Rverts,
               complement_identity=comp, and_form_check=and_check,
               and_k_decomposition=and_k, top_pairs_root_restricted=top_pairs,
               top_pairs_root_restricted_total_share=top_pairs_total / mn_true,
               root_split_shares=shares, cumulative_subset_qhat=cum,
               formula_candidates=formulas)
    write_json(f'rootsplit_n{n}.json', jsonable(out))
    print(f"n={n}: AND-form rel_err={and_check['rel_err']:.2e}  "
          f"share(disjoint/mirrored)={shares['share_disjoint_or_mirrored']:.4f}  "
          f"share(8 exact pairs)={shares['share_exact8']:.4f}")
    print(f"  Qhat_L={shares['Qhat_L']:.4e} Qhat_Lroot={shares['Qhat_Lroot']:.4e} "
          f"Qhat(S<=L)={cum['Qhat_S_subset_L']:.4e} Qhat(S<=Lroot)={cum['Qhat_S_subset_Lroot']:.4e}")
    for name, d in formulas.items():
        print(f"  m_n / {name} = c = {d['c']}")
    return out


def n31_lumped_cumulative(budget_s=560):
    """ Qhat(S subset L) and Qhat(S subset L+root) at n=31 via the
    converged Stab(root)-lumped Lanczos eigenvector (route B), evaluated
    at the two SPECIFIC labels via `index_of` -- the general zeta-transform
    reading of f1 (not just the single-zero query column mn_exact.py
    stores). Reuses mn_exact.py's private Lanczos helpers (read-only
    import, no edits to that file) and its saved pass-1 checkpoint. """
    import families.graphs.tree.mn_exact as mnx
    from families.graphs.tree.shape_lumped import build_tree, subtree_vertices, index_of

    n = 31
    edge_list, children, parent = build_tree(n, 2)
    Lmask, Rmask, root_bit, Lverts, Rverts = root_halves(n, children)
    full_mask = (1 << n) - 1
    b_S_le_L = full_mask ^ (Rmask | root_bit)      # zero bits = R+root -> z(b)=Qhat(S<=L)
    b_S_le_Lroot = full_mask ^ Rmask               # zero bits = R      -> z(b)=Qhat(S<=Lroot)

    ck = os.path.join(mnx.RESULTS_DIR, 'lanczos_n31_root_pass1.npz')
    if not os.path.exists(ck):
        print('  no pass1 checkpoint for n=31 root; skipping n=31 lumped query')
        return None
    d = np.load(ck)
    al0, be0 = d['al'], d['be']
    lam, c, est = mnx._ritz_top(al0, be0)

    F, S, sq, isq, pim, w0, iq, i0 = mnx._lanczos_setup(n, marked=0)
    t0 = time.perf_counter()
    al, be, y = mnx._lanczos_iter(S, w0, len(al0), t0 + budget_s, coef=c)
    if y is None:
        print('  n=31 pass2 checkpointed before finishing; not reporting')
        return None
    y = y / np.linalg.norm(y)
    f1 = y * isq
    if f1[iq] < 0:
        f1 = -f1
    phi0 = 1.0 / (2 ** n + 1)
    N = -phi0 / f1[i0]

    def qhat_at(label):
        pos = int(np.ravel_multi_index(index_of(F, label), F.dims))
        return phi0 + N * float(f1[pos])

    q_le_L = qhat_at(b_S_le_L)
    q_le_Lroot = qhat_at(b_S_le_Lroot)
    out = dict(n=n, phi0=phi0, N=N, wall_s=time.perf_counter() - t0,
               Qhat_S_subset_L=q_le_L, Qhat_S_subset_Lroot=q_le_Lroot)
    write_json('rootsplit_n31_cumulative.json', jsonable(out))
    print(f"n=31: Qhat(S<=L)={q_le_L:.4e}  Qhat(S<=Lroot)={q_le_Lroot:.4e}  "
          f"wall={out['wall_s']:.0f}s")
    return out


def followup_root_split():
    out = {}
    for n in (7, 15):
        out[n] = root_split_analysis(n)
    out[31] = n31_lumped_cumulative()
    return out


if __name__ == '__main__':
    main()
    followup_root_split()
