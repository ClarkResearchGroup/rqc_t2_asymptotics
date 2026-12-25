#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Few-wall truncation of the dual subset chain P, general q.

Reuses shape_lumped.build_tree / subtree_vertices and ensemble.site_roles
(read-only). Reimplements dual_qsd.py's dual_kernel / build_layer_operator
logic here for general q (does NOT import dual_qsd's module-level
W1/Q_LOCALDIM, which are hardcoded to q=2).

Part 1: exact full-2^n chain, q in {2,3}, small n -- checks the
Q(S) = q^{2|S|-n} Q(V\\S) identity and the phi_0 = 1/(q^n+1) form.

Part 2: the <=k-wall truncation (killed chain) at larger n, for
q in {2,3,4}, comparing mu_k and the amplitude ln A_k(v) against exact/
reference targets, to find the smallest k reproducing them.

Part 3: structure of Q on 1-wall and near-full subsets, by depth.

Results -> results/fewwall/*.json (gitignored), incrementally.
"""

import os
import sys
import json
import time
import math
import itertools

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigs

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import build_tree, subtree_vertices  # noqa: E402
from families.graphs.tree.ensemble import site_roles                          # noqa: E402

RESULTS_DIR = os.path.join(_ROOT, 'results', 'fewwall')
os.makedirs(RESULTS_DIR, exist_ok=True)


def save_json(name, obj):
    path = os.path.join(RESULTS_DIR, name)
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1)
    return path


def w1_of_q(q):
    return 1.0 / (q * q + 1.0)


def dual_kernel(w1):
    """ General-q version of dual_qsd.dual_kernel: same structure, w1 passed
    explicitly rather than the module's hardcoded q=2 constant. """
    Kp = np.zeros((4, 4))
    Kp[0, 0] = 1.0
    Kp[1, 0] = w1
    Kp[1, 3] = 1 - w1
    Kp[2, 0] = w1
    Kp[2, 3] = 1 - w1
    Kp[3, 3] = 1.0
    return Kp


# ============================================================ PART 1: exact
def build_layer_operator_full(n, edge_list, K4):
    """ Own copy of dual_qsd.build_layer_operator (generic 4x4 kernel over
    all 2^n bitmask states), so PART 1 doesn't import dual_qsd. """
    N = 1 << n
    scale = 1.0 / (n - 1)
    b = np.arange(N, dtype=np.int64)
    rows_all, cols_all, data_all = [], [], []
    for (i, j) in edge_list:
        bi = (b >> i) & 1
        bj = (b >> j) & 1
        r = 2 * bi + bj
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
            data_all.append(w[nz] * scale)
    rows = np.concatenate(rows_all)
    cols = np.concatenate(cols_all)
    data = np.concatenate(data_all)
    return coo_matrix((data, (rows, cols)), shape=(N, N)).tocsr()


def exact_chain_perron(n, edge_list, q):
    w1 = w1_of_q(q)
    N = 1 << n
    Kp = dual_kernel(w1)
    P = build_layer_operator_full(n, edge_list, Kp)
    full_mask = N - 1
    mask = np.ones(N, dtype=bool)
    mask[0] = False
    mask[full_mask] = False
    idx = np.nonzero(mask)[0]
    Pt = P[idx][:, idx]
    val, vec = eigs(Pt.T, k=1, which='LR')
    lam1 = float(val[0].real)
    Qv = vec[:, 0].real
    if Qv.sum() < 0:
        Qv = -Qv
    Qv = Qv / Qv.sum()
    P0 = np.asarray(P[idx, 0].todense()).ravel()
    phi0_flux = float(np.dot(Qv, P0))
    phi0 = phi0_flux / (1 - lam1)
    return dict(idx=idx, q=Qv, lam1=lam1, phi0=phi0, full_mask=full_mask)


def part1_identity_check(n, q, res):
    idx, Qv, full_mask = res['idx'], res['q'], res['full_mask']
    pos = {int(s): i for i, s in enumerate(idx)}
    max_rel = 0.0
    worst = None
    for i, S in enumerate(idx):
        S = int(S)
        comp = full_mask ^ S
        j = pos.get(comp)
        if j is None:
            continue
        pc = bin(S).count('1')
        pred = (q ** (2 * pc - n)) * Qv[j]
        rel = abs(Qv[i] - pred) / Qv[i]
        if rel > max_rel:
            max_rel = rel
            worst = S
    return max_rel, worst


def run_part1():
    out = {'identity_check': [], 'phi0_aside': None}
    for (q, n) in [(2, 7), (2, 11), (2, 15), (3, 7)]:
        edge_list, children, parent = build_tree(n, 2)
        t0 = time.perf_counter()
        res = exact_chain_perron(n, edge_list, q)
        max_rel, worst = part1_identity_check(n, q, res)
        row = dict(q=q, n=n, lam1=res['lam1'], phi0=res['phi0'],
                   phi0_ref_1_over_qn1=1.0 / (q ** n + 1.0),
                   max_rel_deviation=max_rel, wall_s=time.perf_counter() - t0)
        print('PART1', row)
        out['identity_check'].append(row)
        save_json('part1_progress.json', out)

    # aside: q=3, n=5
    q, n = 3, 5
    edge_list, children, parent = build_tree(n, 2)
    res = exact_chain_perron(n, edge_list, q)
    phi0 = res['phi0']
    ref_a = 1.0 / (q ** n + 1.0)
    ref_b = 1.0 / (q ** (2 * n) + 1.0)
    out['phi0_aside'] = dict(q=q, n=n, phi0=phi0, ref_qn1=ref_a, ref_q2n1=ref_b,
                              matches_qn1=abs(phi0 - ref_a) < 1e-9 * max(1, ref_a),
                              matches_q2n1=abs(phi0 - ref_b) < 1e-9 * max(1, ref_b))
    print('PART1 aside', out['phi0_aside'])
    save_json('part1.json', out)
    return out


# ==================================================== PART 2: truncation
def enumerate_states(n, k, parent, time_budget_s=120.0):
    ncut = n - 1
    state_count = sum(2 * math.comb(ncut, j) for j in range(1, k + 1))
    if state_count > 3_000_000:
        return None, state_count, 'state_count>3e6'
    if state_count * (n - 1) > 5e8:
        return None, state_count, 'projected_too_slow (state_count*(n-1)>5e8)'
    full_mask = (1 << n) - 1
    t0 = time.perf_counter()
    states = []
    checked = 0
    for j in range(1, k + 1):
        for C in itertools.combinations(range(1, n), j):
            Cset = set(C)
            color = [0] * n
            S = 1  # root (v=0), color 0, always in S
            for v in range(1, n):
                c = color[parent[v]]
                if v in Cset:
                    c ^= 1
                color[v] = c
                if c == 0:
                    S |= (1 << v)
            states.append(S)
            states.append(full_mask ^ S)
            checked += 1
            if checked % 200000 == 0 and time.perf_counter() - t0 > time_budget_s:
                return None, state_count, f'timeout_during_generation after {checked} states'
    states = sorted(set(states))
    return states, state_count, None


def build_trunc_structure(states, n, edge_list):
    """ q-independent part of the truncated transition matrix: for each edge,
    which (row,col) pairs are wall-lose / wall-gain transitions that land
    back inside the truncated support (found via searchsorted on the sorted
    `states` array -- vectorized, replacing a per-state Python dict lookup
    loop that is too slow once state_count reaches ~1e6). Reused across
    q=2,3,4 for a given (k,n): only the edge weights (w1) differ by q. Needs
    n<=63 (bitmask fits int64); n=127 configs fall back to
    `build_trunc_matrix_slow`. """
    m = len(states)
    S_arr = np.array(states, dtype=np.int64)
    diag_count = np.zeros(m)
    lose_rows_l, lose_cols_l, gain_rows_l, gain_cols_l = [], [], [], []
    for (p, c) in edge_list:
        maskp = np.int64(1 << p)
        maskc = np.int64(1 << c)
        sp = (S_arr >> p) & 1
        sc_ = (S_arr >> c) & 1
        wall = sp != sc_
        diag_count += (~wall).astype(np.float64)
        idxw = np.nonzero(wall)[0]
        if idxw.size == 0:
            continue
        Sw = S_arr[idxw]
        inside_is_p = (sp[idxw] == 1)
        S_lose = np.where(inside_is_p, Sw & ~maskp, Sw & ~maskc)
        S_gain = np.where(inside_is_p, Sw | maskc, Sw | maskp)

        pos = np.searchsorted(S_arr, S_lose)
        posc = np.clip(pos, 0, m - 1)
        found = S_arr[posc] == S_lose
        lose_rows_l.append(idxw[found]); lose_cols_l.append(posc[found])

        pos = np.searchsorted(S_arr, S_gain)
        posc = np.clip(pos, 0, m - 1)
        found = S_arr[posc] == S_gain
        gain_rows_l.append(idxw[found]); gain_cols_l.append(posc[found])

    cat = lambda lst: np.concatenate(lst) if lst else np.array([], dtype=np.int64)
    return dict(m=m, diag_count=diag_count,
                lose_rows=cat(lose_rows_l), lose_cols=cat(lose_cols_l),
                gain_rows=cat(gain_rows_l), gain_cols=cat(gain_cols_l))


def build_trunc_matrix_from_structure(struct, n, w1):
    scale = 1.0 / (n - 1)
    m = struct['m']
    rows = np.concatenate([struct['lose_rows'], struct['gain_rows'], np.arange(m)])
    cols = np.concatenate([struct['lose_cols'], struct['gain_cols'], np.arange(m)])
    data = np.concatenate([np.full(struct['lose_rows'].size, w1 * scale),
                            np.full(struct['gain_rows'].size, (1 - w1) * scale),
                            struct['diag_count'] * scale])
    return coo_matrix((data, (rows, cols)), shape=(m, m)).tocsr()


def build_trunc_matrix_slow(states, state_idx, n, edge_list, w1):
    """ Plain-Python fallback for n>63 (bitmask doesn't fit int64): only
    reached for n=127 in the grid used here, where state_count is capped
    small enough (<=~7e5, k<=3) to stay well under the 600s budget. """
    m = len(states)
    scale = 1.0 / (n - 1)
    rows, cols, data = [], [], []
    diag = np.zeros(m)
    for r, S in enumerate(states):
        for (p, c) in edge_list:
            si = (S >> p) & 1
            sj = (S >> c) & 1
            if si == sj:
                diag[r] += scale
                continue
            if si == 1:
                inside, outside = p, c
            else:
                inside, outside = c, p
            S_lose = S & ~(1 << inside)
            jidx = state_idx.get(S_lose)
            if jidx is not None:
                rows.append(r); cols.append(jidx); data.append(w1 * scale)
            S_gain = S | (1 << outside)
            jidx = state_idx.get(S_gain)
            if jidx is not None:
                rows.append(r); cols.append(jidx); data.append((1 - w1) * scale)
    nzdiag = np.nonzero(diag)[0]
    rows.extend(nzdiag.tolist())
    cols.extend(nzdiag.tolist())
    data.extend(diag[nzdiag].tolist())
    return coo_matrix((data, (rows, cols)), shape=(m, m)).tocsr()


def build_trunc_matrix(states, state_idx, n, edge_list, w1, struct=None):
    if n <= 63:
        if struct is None:
            struct = build_trunc_structure(states, n, edge_list)
        return build_trunc_matrix_from_structure(struct, n, w1)
    return build_trunc_matrix_slow(states, state_idx, n, edge_list, w1)


def top_left_eigvec(Pmat, tol=1e-13, maxit=20000):
    """ Power iteration on P^T from a uniform-positive start, NOT bare ARPACK:
    small/symmetric trees make the truncated killed chain's top eigenvalue
    degenerate across automorphism-equivalent branches (sibling subtrees),
    same phenomenon dual_qsd.py documents for the path. ARPACK's raw top
    vector in that case is an arbitrary (often sign-mixed, sometimes even
    NEGATIVE on whole leaf orbits) combination of the per-block Perron
    vectors -- confirmed empirically (flaky sign/magnitude across repeated
    runs on a tiny symmetric case). Power iteration from a positive start
    stays nonnegative every step (nonnegative matrix) and converges within
    each irreducible block to that block's own positive Perron vector,
    combined by the (fixed, symmetric) starting weights -- deterministic
    and always nonnegative, unlike raw ARPACK. """
    m = Pmat.shape[0]
    PT = Pmat.T.tocsr()
    v = np.full(m, 1.0 / m)
    lam = 1.0
    for _ in range(maxit):
        v2 = PT.dot(v)
        s = v2.sum()
        if s <= 0:
            break
        v2 = v2 / s
        diff = np.max(np.abs(v2 - v))
        v = v2
        lam = s
        if diff < tol:
            break
    # cross-check eigenvalue magnitude against ARPACK (informational only)
    try:
        val, _ = eigs(Pmat.T, k=1, which='LR', maxiter=10000)
        lam_arpack = float(val[0].real)
        if abs(lam_arpack - lam) > 1e-4:
            print(f'  [warn] power-iter lam={lam:.6f} vs ARPACK lam={lam_arpack:.6f} (using power-iter)')
    except Exception:
        pass
    if v.sum() < 0:
        v = -v
    v = v / v.sum()
    return lam, v


def split_lo_hi(states, n):
    lo = np.array([s & 0xFFFFFFFFFFFFFFFF for s in states], dtype=np.uint64)
    if n > 64:
        hi = np.array([s >> 64 for s in states], dtype=np.uint64)
    else:
        hi = np.zeros(len(states), dtype=np.uint64)
    return lo, hi


def f_exact_enum(states, Qv, phi0, n):
    """ n<=15: full zeta-transform over all 2^n labels b (own copy of the
    zeta-transform idea in dual_qsd.py, generic and not q-specific). """
    N = 1 << n
    q_full = np.zeros(N)
    for s, val in zip(states, Qv):
        q_full[s] = val
    z = q_full.copy()
    for bit in range(n):
        m = 1 << bit
        idxs = np.arange(N)
        has = (idxs & m) != 0
        z[has] = z[has] + z[idxs[has] ^ m]
    f = z - phi0
    b = np.arange(N)
    popcount = np.array([bin(int(x)).count('1') for x in range(N)])
    q_local = None
    return f, popcount


def pi_weights_exact(n, q):
    N = 1 << n
    popcount = np.array([bin(x).count('1') for x in range(N)])
    w = (q * q - 1.0) ** (n - popcount).astype(np.float64)
    w[N - 1] = 0.0
    return w


def pi_expectations_exact(states, Qv, phi0, n, q):
    f, popcount = f_exact_enum(states, Qv, phi0, n)
    w = pi_weights_exact(n, q)
    wsum = w.sum()
    Epi_f2 = float(np.sum(w * f * f) / wsum)
    N_const = math.sqrt(Epi_f2)
    Epi_absf1 = float(np.sum(w * np.abs(f)) / wsum) / N_const
    return N_const, Epi_absf1


def pi_expectations_mc(states, Qv, phi0, n, q, num_samples=20000, seed=0):
    rng = np.random.default_rng(seed)
    lo_states, hi_states = split_lo_hi(states, n)
    p1 = 1.0 / (q * q)
    f_vals = np.empty(num_samples)
    got = 0
    batch = 4096
    while got < num_samples:
        need = min(batch, num_samples - got)
        bits = rng.random((need, n)) < p1
        keep = ~bits.all(axis=1)
        bits = bits[keep]
        for row in bits:
            if got >= num_samples:
                break
            idxs = np.nonzero(row)[0]
            bval = 0
            for i in idxs:
                bval |= (1 << int(i))
            lo_b = np.uint64(bval & 0xFFFFFFFFFFFFFFFF)
            mask = (lo_states & ~lo_b) == 0
            if n > 64:
                hi_b = np.uint64(bval >> 64)
                mask &= (hi_states & ~hi_b) == 0
            fval = float(Qv[mask].sum()) - phi0
            f_vals[got] = fval
            got += 1
    Epi_f2 = float(np.mean(f_vals ** 2))
    N_const = math.sqrt(Epi_f2)
    Epi_absf1 = float(np.mean(np.abs(f_vals))) / N_const
    return N_const, Epi_absf1


def amplitude_ln_A(states, Qv, phi0, n, q, v, N_const, Epi_absf1):
    vbit = 1 << v
    Q_notin = float(sum(val for s, val in zip(states, Qv) if (s & vbit) == 0))
    A = (Q_notin - phi0) * Epi_absf1 / N_const
    return math.log(A) if A > 0 else float('-nan'), Q_notin, A


def run_one_config(k, n, q, states, state_idx, edge_list, phi0, root_v, leaf_v, struct=None):
    w1 = w1_of_q(q)
    t0 = time.perf_counter()
    Pmat = build_trunc_matrix(states, state_idx, n, edge_list, w1, struct=struct)
    t1 = time.perf_counter()
    lam_k, Qv = top_left_eigvec(Pmat)
    t2 = time.perf_counter()
    mu_k = (n - 1) * (1 - lam_k)

    use_exact = n <= 15
    if use_exact:
        N_const_e, Epi_absf1_e = pi_expectations_exact(states, Qv, phi0, n, q)
    else:
        N_const_e = Epi_absf1_e = None
    N_const_mc, Epi_absf1_mc = pi_expectations_mc(states, Qv, phi0, n, q)
    t3 = time.perf_counter()

    N_const = N_const_e if use_exact else N_const_mc
    Epi_absf1 = Epi_absf1_e if use_exact else Epi_absf1_mc

    lnA_root, Qroot, Aroot = amplitude_ln_A(states, Qv, phi0, n, q, root_v, N_const, Epi_absf1)
    lnA_leaf, Qleaf, Aleaf = amplitude_ln_A(states, Qv, phi0, n, q, leaf_v, N_const, Epi_absf1)

    row = dict(k=k, n=n, q=q, state_count=len(states), lam_k=lam_k, mu_k=mu_k,
               N_const_mc=N_const_mc, Epi_absf1_mc=Epi_absf1_mc,
               N_const_exact=N_const_e, Epi_absf1_exact=Epi_absf1_e,
               lnA_root=lnA_root, lnA_leaf=lnA_leaf,
               Q_notin_root=Qroot, Q_notin_leaf=Qleaf,
               build_s=t1 - t0, eig_s=t2 - t1, pi_s=t3 - t2)
    return row, Qv


def run_part2(part1_out):
    aside = part1_out['phi0_aside']
    use_qn1 = aside['matches_qn1']
    phi0_form = 'qn1' if use_qn1 else ('q2n1' if aside['matches_q2n1'] else 'neither')

    grid_ns = [7, 15, 31, 63, 127]
    ks = [1, 2, 3, 4]
    results = []
    skipped = []
    truncated_Q_cache = {}  # (k,n,q) -> (states, Qv) for later Part 3 use (q=2 only, largest k)

    ref_mu = {
        2: {7: 0.3443, 15: 0.3331, 31: 0.3377},
        3: {7: 0.5448, 15: 0.5517, 31: 0.5523},
        4: {7: 0.6645, 15: 0.6716, 31: 0.6717},
    }
    ref_lnA = {7: (0.87, 1.74), 15: (2.74, 4.42), 31: (4.35, 7.00)}

    for n in grid_ns:
        edge_list, children, parent = build_tree(n, 2)
        roles = site_roles(n, 2)
        depths = {v: roles[v]['depth'] for v in range(n)}
        root_v = 0
        leaf_v = max(range(n), key=lambda v: depths[v])
        phi0 = 1.0 / (2 ** n + 1) if phi0_form != 'q2n1' else None  # placeholder, recompute per q below

        qs_for_n = [2] if n > 31 else [2, 3, 4]

        for k in ks:
            states, state_count, skip_reason = enumerate_states(n, k, parent)
            if states is None:
                for q in qs_for_n:
                    skipped.append(dict(k=k, n=n, q=q, state_count=state_count, reason=skip_reason))
                    print(f'SKIP k={k} n={n} q={q}: {skip_reason} (state_count={state_count})')
                save_json('part2_skipped.json', skipped)
                continue
            state_idx = {s: i for i, s in enumerate(states)}
            struct = build_trunc_structure(states, n, edge_list) if n <= 63 else None
            for q in qs_for_n:
                phi0_q = 1.0 / (q ** n + 1.0) if phi0_form == 'qn1' else (
                    1.0 / (q ** (2 * n) + 1.0) if phi0_form == 'q2n1' else 0.0)
                t0 = time.perf_counter()
                try:
                    row, Qv = run_one_config(k, n, q, states, state_idx, edge_list,
                                              phi0_q, root_v, leaf_v, struct=struct)
                except Exception as e:
                    print(f'FAIL k={k} n={n} q={q}: {e}')
                    skipped.append(dict(k=k, n=n, q=q, state_count=state_count,
                                         reason=f'exception: {e}'))
                    save_json('part2_skipped.json', skipped)
                    continue
                wall = time.perf_counter() - t0
                row['wall_s_total'] = wall
                row['ref_mu'] = ref_mu.get(q, {}).get(n)
                row['ref_lnA'] = ref_lnA.get(n)
                row['root_v'] = root_v
                row['leaf_v'] = leaf_v
                row['leaf_depth'] = depths[leaf_v]
                print(f'PART2 k={k} n={n} q={q}: mu_k={row["mu_k"]:.4f} '
                      f'(ref {row["ref_mu"]}) lnA_root={row["lnA_root"]:.3f} '
                      f'lnA_leaf={row["lnA_leaf"]:.3f} wall={wall:.1f}s')
                results.append(row)
                save_json(f'part2_k{k}_n{n}_q{q}.json', row)
                save_json('part2_all_progress.json', results)
                if q == 2:
                    truncated_Q_cache[(k, n, q)] = (states, Qv.tolist())

    save_json('part2_skipped.json', skipped)
    save_json('part2_phi0_form.json', dict(phi0_form=phi0_form))
    return results, skipped, phi0_form, truncated_Q_cache


# ==================================================== PART 3: structure of Q
def part3_from_exact(n, q):
    edge_list, children, parent = build_tree(n, 2)
    res = exact_chain_perron(n, edge_list, q)
    idx, Qv, full_mask = res['idx'], res['q'], res['full_mask']
    pos = {int(s): i for i, s in enumerate(idx)}
    roles = site_roles(n, 2)
    depths = {v: roles[v]['depth'] for v in range(n)}

    # (a) 1-wall subsets by depth(u)
    rows_a = []
    for u in range(1, n):
        Tv = 0
        for w in subtree_vertices(children, u):
            Tv |= (1 << w)
        comp = full_mask ^ Tv
        i1 = pos.get(Tv)
        i2 = pos.get(comp)
        if i1 is None or i2 is None:
            continue
        rows_a.append(dict(u=u, depth=depths[u], Q_complement=float(Qv[i2])))

    deepest_val = max(r['Q_complement'] for r in rows_a if r['depth'] == max(rr['depth'] for rr in rows_a))
    for r in rows_a:
        r['Q_norm'] = r['Q_complement'] / deepest_val

    # (b) leaves: Q(V\{v}), pairs
    leaves = [v for v in range(n) if roles[v]['role'] == 'leaf']
    rows_b = []
    for v in leaves:
        s1 = full_mask ^ (1 << v)
        i1 = pos.get(s1)
        if i1 is None:
            continue
        rows_b.append(dict(kind='single_leaf', v=v, Q=float(Qv[i1])))
    # sibling pairs
    parent_map = {}
    for v in range(n):
        p = parent[v]
        parent_map.setdefault(p, []).append(v)
    for p, kids in parent_map.items():
        leaf_kids = [c for c in kids if roles[c]['role'] == 'leaf']
        if len(leaf_kids) >= 2:
            u, v = leaf_kids[0], leaf_kids[1]
            s2 = full_mask ^ (1 << u) ^ (1 << v)
            i2 = pos.get(s2)
            if i2 is not None:
                rows_b.append(dict(kind='sibling_leaves', u=u, v=v, Q=float(Qv[i2])))
            break
    # leaf + its parent
    for v in leaves:
        p = parent[v]
        if p < 0:
            continue
        s2 = full_mask ^ (1 << v) ^ (1 << p)
        i2 = pos.get(s2)
        if i2 is not None:
            rows_b.append(dict(kind='leaf_plus_parent', v=v, parent=p, Q=float(Qv[i2])))
            break

    return rows_a, rows_b


def part3_from_trunc(n, states, Qv_list, parent, children):
    Qv = np.array(Qv_list)
    state_idx = {s: i for i, s in enumerate(states)}
    full_mask = (1 << n) - 1
    roles = site_roles(n, 2)
    depths = {v: roles[v]['depth'] for v in range(n)}

    rows_a = []
    for u in range(1, n):
        Tv = 0
        for w in subtree_vertices(children, u):
            Tv |= (1 << w)
        comp = full_mask ^ Tv
        i2 = state_idx.get(comp)
        if i2 is None:
            continue
        rows_a.append(dict(u=u, depth=depths[u], Q_complement=float(Qv[i2])))
    if not rows_a:
        return [], []
    maxd = max(r['depth'] for r in rows_a)
    deepest_vals = [r['Q_complement'] for r in rows_a if r['depth'] == maxd]
    deepest_val = deepest_vals[0]
    for r in rows_a:
        r['Q_norm'] = r['Q_complement'] / deepest_val

    leaves = [v for v in range(n) if roles[v]['role'] == 'leaf']
    rows_b = []
    for v in leaves[:1]:
        s1 = full_mask ^ (1 << v)
        i1 = state_idx.get(s1)
        if i1 is not None:
            rows_b.append(dict(kind='single_leaf', v=v, Q=float(Qv[i1])))
    parent_map = {}
    for v in range(n):
        p = parent[v]
        parent_map.setdefault(p, []).append(v)
    for p, kids in parent_map.items():
        leaf_kids = [c for c in kids if roles[c]['role'] == 'leaf']
        if len(leaf_kids) >= 2:
            u, v = leaf_kids[0], leaf_kids[1]
            s2 = full_mask ^ (1 << u) ^ (1 << v)
            i2 = state_idx.get(s2)
            if i2 is not None:
                rows_b.append(dict(kind='sibling_leaves', u=u, v=v, Q=float(Qv[i2])))
            break
    for v in leaves:
        p = parent[v]
        s2 = full_mask ^ (1 << v) ^ (1 << p)
        i2 = state_idx.get(s2)
        if i2 is not None:
            rows_b.append(dict(kind='leaf_plus_parent', v=v, parent=p, Q=float(Qv[i2])))
            break
    return rows_a, rows_b


def run_part3(truncated_Q_cache):
    out = {}
    rows_a15, rows_b15 = part3_from_exact(15, 2)
    out['n15_exact'] = dict(walls1_by_depth=rows_a15, near_full=rows_b15)
    save_json('part3_progress.json', out)

    # largest-k truncated Q at n=31 and n=63 (q=2), from cache
    for n in (31, 63):
        best = None
        for (k, nn, q), (states, Qv_list) in truncated_Q_cache.items():
            if nn == n and q == 2:
                if best is None or k > best[0]:
                    best = (k, states, Qv_list)
        if best is None:
            out[f'n{n}_trunc'] = None
            continue
        k, states, Qv_list = best
        edge_list, children, parent = build_tree(n, 2)
        rows_a, rows_b = part3_from_trunc(n, states, Qv_list, parent, children)
        out[f'n{n}_trunc'] = dict(k_used=k, walls1_by_depth=rows_a, near_full=rows_b)
        save_json('part3_progress.json', out)

    save_json('part3.json', out)
    return out


def main():
    part1_out = run_part1()
    results2, skipped2, phi0_form, tcache = run_part2(part1_out)
    part3_out = run_part3(tcache)
    save_json('summary_meta.json', dict(phi0_form=phi0_form, n_configs=len(results2),
                                         n_skipped=len(skipped2)))
    print('DONE')


if __name__ == '__main__':
    main()
