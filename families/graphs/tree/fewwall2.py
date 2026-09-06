#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
QSD-sums-only amplitude, on top of fewwall.py's truncated dual chain.

fewwall.py's ln A_k(v) uses pi-expectations E_pi[f_1^2], E_pi|f_1| computed
either by exact enumeration over 2^n labels (n<=15) or by Monte Carlo
(n>=23), and the MC estimate fails at n>=23 (dominated by exponentially rare
large-identity-set labels).  This module replaces both pi-expectations with
closed-form sums over the truncated QSD support alone (no label sampling),
per the "Amplitude as QSD statistics" derivation in working_notes.md:

  hole form Q^(H) := Q(V\\H) (same numbers as fewwall's Qv, H = full^S)
  m_n   = sum_{H,H'} Q^(H) Q^(H') q^{2|H (cap) H'| - n}   (double sum over
          the truncated support; chunked + vectorized bit ops)
  phi_0 = sum_H Q^(H) q^{-2|H^c|}                          (H^c = S)
  N^2   = q^{-n} m_n - phi_0^2
  f_1(b_v) = (Q^(v in H) - phi_0)/N     [Q^(v in H) = Q(v not in S), fewwall's
             Q_notin, already computed by fewwall.amplitude_ln_A]
  E_pi|f_1| ~ 2 theta phi_0 / N, theta = 0.47 (measured at n=15)
  ln A(v) = ln f_1(b_v) + ln(2 theta phi_0 / N)

Reuses fewwall.py's enumeration/truncated-chain/QSD code verbatim (does not
edit fewwall.py). Results -> results/fewwall/fewwall2_*.json.
"""

import os
import sys
import json
import time
import math

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import build_tree              # noqa: E402
from families.graphs.tree.ensemble import site_roles                  # noqa: E402
from families.graphs.tree import fewwall as fw                        # noqa: E402

RESULTS_DIR = fw.RESULTS_DIR  # results/fewwall/ (same dir as fewwall.py)
THETA = 0.47

# ---------------------------------------------------------------- popcount
_POP16 = np.array([bin(i).count('1') for i in range(1 << 16)], dtype=np.int64)


def _popcount_u64(arr):
    """ Vectorized popcount of a uint64 array (any shape), via 16-bit
    lookup table (4 gathers), not GMP-style int128 pairwise construction. """
    a = arr
    out = _POP16[(a & np.uint64(0xFFFF)).astype(np.int64)].copy()
    for shift in (16, 32, 48):
        out += _POP16[((a >> np.uint64(shift)) & np.uint64(0xFFFF)).astype(np.int64)]
    return out


def save_json(name, obj):
    path = os.path.join(RESULTS_DIR, name)
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1)
    return path


# --------------------------------------------------------- m_n / phi_0
def phi0_from_qsd(states, Qv, n, q):
    """ phi_0 = sum_H Q^(H) q^{-2|H^c|}, H^c = S -> popcount(S). """
    pcS = np.array([bin(s).count('1') for s in states], dtype=np.float64)
    return float(np.sum(np.asarray(Qv) * (q ** (-2.0 * pcS))))


def compute_m_n(states, Qv, n, q, max_pairs=4.5e9, chunk_rows=1500):
    """ m_n = sum_{H,H'} Q^(H) Q^(H') q^{2|H cap H'| - n}, H = full_mask^S,
    chunked + vectorized (uint64 lo/hi halves, SWAR-table popcount).

    EMPIRICAL FINDING (see fewwall.md): the task's suggested restriction
    (drop states with popcount(H) below n/2-12) does NOT give the safe,
    cheap truncation it looks like. Checked directly against the full sum
    at n=31,k=3 (9050 states, full sum feasible): the pairwise exponent
    q^{2|H cap H'|-n} does suppress the very-smallest-|H| tail (dropping it
    changes m_n by <1e-9 relative, matching the task's bound), but it does
    NOT concentrate the sum near large |H| either -- keeping only the
    largest-|H| half of the states recovers just 34% of m_n, and keeping
    only the largest-|H| 2% (naively "restricting to |H|>=n/2-12", which
    for n=31 keeps all but the smallest 2%) is a no-op, not a speedup. The
    mass is spread over a broad popcount(H) band with no compressible tail
    on the large-|H| side, so no cheap subset reproduces m_n once the full
    O(m^2) sum stops being affordable. Given that, this function does the
    FULL double sum whenever total pairs <= max_pairs (~4.5e9, chunked so
    memory stays bounded -- covers every (n,k,q) in the task's grid up to
    n=31,k=4 in a couple of minutes; n=63 (both k) and n=127,k=3 exceed it
    and are skipped, reported via mu_k/structure only) and otherwise
    returns (None, meta)
    with the pair count and a `skipped` reason, rather than report a number
    from a subset shown above to be unreliable. """
    m = len(states)
    full_mask = (1 << n) - 1
    lo_full = np.uint64(full_mask & 0xFFFFFFFFFFFFFFFF)
    hi_full = np.uint64((full_mask >> 64) & 0xFFFFFFFFFFFFFFFF) if n > 64 else np.uint64(0)
    lo = np.array([int(s) & 0xFFFFFFFFFFFFFFFF for s in states], dtype=np.uint64)
    hi = np.array([int(s) >> 64 for s in states], dtype=np.uint64) if n > 64 else np.zeros(m, dtype=np.uint64)
    Hlo = lo ^ lo_full
    Hhi = hi ^ hi_full
    Qv = np.asarray(Qv, dtype=np.float64)

    total_pairs = m * m
    if total_pairs > max_pairs:
        return None, dict(kept=0, total=m, pairs_summed=0, skipped=True,
                           reason=f'{m}^2={total_pairs:.2e} pairs exceeds max_pairs={max_pairs:.1e}; '
                                  f'no cheap subset of this support reproduces m_n (see docstring)')

    # |H cap H'| in [0,n] takes only n+1 distinct values, so bin Q_i*Q_j by
    # popcount into a length-(n+1) histogram (bincount per chunk) and take
    # one dot product with a precomputed q^{2p-n} table at the end, instead
    # of n^2 transcendental q**(...) calls -- ~2 orders of magnitude faster
    # than the naive elementwise power for the state counts here.
    qpow = q ** (2.0 * np.arange(n + 1, dtype=np.float64) - n)
    hist = np.zeros(n + 1, dtype=np.float64)
    chunk = max(1, min(chunk_rows, m))
    for start in range(0, m, chunk):
        end = min(start + chunk, m)
        and_lo = Hlo[start:end][:, None] & Hlo[None, :]
        and_hi = Hhi[start:end][:, None] & Hhi[None, :]
        pc = (_popcount_u64(and_lo) + _popcount_u64(and_hi)).ravel()
        w = (Qv[start:end][:, None] * Qv[None, :]).ravel()
        hist += np.bincount(pc, weights=w, minlength=n + 1)[:n + 1]
    m_n = float(np.dot(hist, qpow))
    meta = dict(kept=m, total=m, pairs_summed=int(total_pairs), skipped=False,
                note='full double sum (histogram-by-popcount + one dot product)')
    return m_n, meta


def Q_notin(states, Qv, v):
    vbit = 1 << v
    return float(sum(val for s, val in zip(states, Qv) if (s & vbit) == 0))


def qsd_amplitude(states, Qv, n, q, root_v, leaf_v):
    phi0_qsd = phi0_from_qsd(states, Qv, n, q)
    phi0_closed = 1.0 / (q ** n + 1.0)
    # Use the closed form (exact, topology-independent per dual_qsd.md,
    # verified there to 1e-17) in the amplitude formula itself -- the
    # QSD-sum reconstruction phi0_qsd is reported only as a diagnostic of
    # how well the truncated support resolves it (see fewwall.md: it tracks
    # the closed form at n=7,15,31 but is thrown off at n=23, an incomplete
    # tree where a single wall near the root already excludes close to half
    # the vertices, and floored by float64 precision at n=63,127).
    phi0 = phi0_closed
    m_n, m_n_meta = compute_m_n(states, Qv, n, q)
    if m_n is None:
        N2 = float('nan')
    else:
        N2 = (q ** (-n)) * m_n - phi0 ** 2
    N = math.sqrt(N2) if N2 == N2 and N2 > 0 else float('nan')
    out = dict(phi0=phi0, phi0_qsd=phi0_qsd, phi0_ref_qn1=phi0_closed, m_n=m_n, N=N,
               m_n_meta=m_n_meta)
    for name, v in (('root', root_v), ('leaf', leaf_v)):
        Qnot = Q_notin(states, Qv, v)
        f1 = (Qnot - phi0) / N if N == N else float('nan')
        Epi_absf1_theta = 2.0 * THETA * phi0 / N if N == N else float('nan')
        lnA_theta = (math.log(f1) + math.log(Epi_absf1_theta)
                     if (f1 == f1 and f1 > 0 and Epi_absf1_theta > 0) else float('nan'))
        out[f'Q_notin_{name}'] = Qnot
        out[f'f1_{name}'] = f1
        out[f'lnA_theta_{name}'] = lnA_theta
    out['Epi_absf1_theta'] = 2.0 * THETA * phi0 / N if N == N else float('nan')
    return out


def exact_pi_amplitude(states, Qv, n, q, phi0, root_v, leaf_v):
    """ n<=15 only: exact E_pi|f_1|, N via fewwall.pi_expectations_exact
    (full 2^n zeta-transform enumeration over labels b -- exact, not MC),
    reused verbatim; shows the theta=0.47 approximation's error directly. """
    N_exact, Epi_absf1_exact = fw.pi_expectations_exact(states, Qv, phi0, n, q)
    out = dict(N_exact=N_exact, Epi_absf1_exact=Epi_absf1_exact)
    for name, v in (('root', root_v), ('leaf', leaf_v)):
        lnA, Qnot, A = fw.amplitude_ln_A(states, Qv, phi0, n, q, v, N_exact, Epi_absf1_exact)
        out[f'lnA_exact_{name}'] = lnA
    return out


# --------------------------------------------------------- driver
GRID = [  # (n, ks, qs)
    (7,   [3, 4], [2, 3, 4]),
    (15,  [3, 4], [2, 3, 4]),
    (23,  [3, 4], [2, 3, 4]),
    (31,  [3, 4], [2, 3, 4]),
    (63,  [3, 4], [2]),
    (127, [2, 3], [2]),
]

TIME_BUDGET_S = 2400.0  # n=31,k=4 full m_n sums take ~100s each x 3 q's


def run_config(n, k, q, edge_list, parent, root_v, leaf_v, depths):
    tag = f'k{k}_n{n}_q{q}'
    out_path = os.path.join(RESULTS_DIR, f'fewwall2_{tag}.json')
    if os.path.exists(out_path):
        with open(out_path) as f:
            return json.load(f), True

    states, state_count, skip_reason = fw.enumerate_states(n, k, parent)
    if states is None:
        row = dict(k=k, n=n, q=q, skipped=True, reason=skip_reason, state_count=state_count)
        save_json(f'fewwall2_{tag}.json', row)
        return row, False

    state_idx = {s: i for i, s in enumerate(states)}
    w1 = fw.w1_of_q(q)
    struct = fw.build_trunc_structure(states, n, edge_list) if n <= 63 else None
    t0 = time.perf_counter()
    Pmat = fw.build_trunc_matrix(states, state_idx, n, edge_list, w1, struct=struct)
    lam_k, Qv = fw.top_left_eigvec(Pmat)
    mu_k = (n - 1) * (1 - lam_k)
    t1 = time.perf_counter()

    amp = qsd_amplitude(states, Qv, n, q, root_v, leaf_v)
    t2 = time.perf_counter()

    row = dict(k=k, n=n, q=q, state_count=len(states), mu_k=mu_k, lam_k=lam_k,
               root_v=root_v, leaf_v=leaf_v, leaf_depth=depths[leaf_v],
               eig_s=t1 - t0, amp_s=t2 - t1)
    row.update(amp)

    if n <= 15:
        row.update(exact_pi_amplitude(states, Qv, n, q, amp['phi0'], root_v, leaf_v))

    m_n_str = f'{amp["m_n"]:.4e}' if amp['m_n'] is not None else 'SKIPPED(' + amp['m_n_meta'].get('reason', '')[:40] + ')'
    print(f'[fewwall2] {tag}: mu_k={mu_k:.4f} phi0={amp["phi0"]:.4e} '
          f'(ref {amp["phi0_ref_qn1"]:.4e}) m_n={m_n_str} N={amp["N"]:.4e} '
          f'lnA_theta root/leaf={amp["lnA_theta_root"]:.3f}/{amp["lnA_theta_leaf"]:.3f} '
          f'wall={t2 - t0:.1f}s')
    save_json(f'fewwall2_{tag}.json', row)
    return row, False


def run_part3_structure(n, q, edge_list, children, parent):
    """ rho_j = Q^(H_{j+1})/Q^(H_j) for complete subtrees of height j (from
    the deepest available seed leaf's ancestor chain), Q^(v in H) for root
    and deepest leaf, and which |H| sizes dominate m_n -- from the largest-k
    truncated Q available for this (n,q). """
    ks = [3, 4, 2, 1]  # k=3 first: full m_n sum stays fast there; k=4 can
    # take many minutes once |states| exceeds a few thousand (see
    # compute_m_n's docstring), which the structural read (rho_j, top |H|
    # sizes) does not need.
    states = Qv = k_used = None
    for k in ks:
        p, sc, reason = fw.enumerate_states(n, k, parent)
        if p is not None and sc * (n - 1) <= 5e8:
            states = p
            k_used = k
            break
    if states is None:
        return None
    state_idx = {s: i for i, s in enumerate(states)}
    w1 = fw.w1_of_q(q)
    struct = fw.build_trunc_structure(states, n, edge_list) if n <= 63 else None
    Pmat = fw.build_trunc_matrix(states, state_idx, n, edge_list, w1, struct=struct)
    _, Qv = fw.top_left_eigvec(Pmat)

    roles = site_roles(n, 2)
    depths = {v: roles[v]['depth'] for v in range(n)}
    leaf_v = max(range(n), key=lambda v: depths[v])
    # ancestor chain of the deepest leaf: v, parent(v), ..., root
    chain = []
    v = leaf_v
    while True:
        chain.append(v)
        if v == 0:
            break
        v = parent[v]
    chain = list(reversed(chain))  # root .. leaf
    full_mask = (1 << n) - 1

    rho_rows = []
    prevQ = None
    for j, u in enumerate(chain):
        Tv = 0
        for w in fw.subtree_vertices(children, u):
            Tv |= (1 << w)
        H = full_mask ^ Tv  # hole set = everything outside subtree(u)
        i = state_idx.get(H)
        Qh = float(Qv[i]) if i is not None else None
        row = dict(j=j, u=u, depth=depths[u], H_popcount=bin(H).count('1'), Q_H=Qh)
        if prevQ is not None and Qh is not None and prevQ != 0:
            row['rho_prev'] = Qh / prevQ
        rho_rows.append(row)
        prevQ = Qh

    root_v, leaf_v0 = 0, leaf_v
    Q_root = Q_notin(states, Qv, root_v)
    Q_leaf = Q_notin(states, Qv, leaf_v0)

    # m_n itself is a diagnostic aside here (the qsd_amplitude() call already
    # reports it at the k the main grid ran); cap the pair budget hard so a
    # k=4 support here can't turn a "structure" pass into a multi-minute one.
    m_n, meta = compute_m_n(states, Qv, n, q, max_pairs=3e8)
    Sarr = states
    pcH = np.array([bin(((1 << n) - 1) ^ s).count('1') for s in Sarr])
    buckets = {}
    idxs = np.nonzero(pcH >= 0)[0]
    # bucket total Q mass (not m_n contribution directly) by |H| to report
    # "which sizes carry it" qualitatively
    for p in np.unique(pcH):
        buckets[int(p)] = float(np.sum(np.asarray(Qv)[pcH == p]))
    top_sizes = sorted(buckets.items(), key=lambda kv: -kv[1])[:6]

    return dict(k_used=k_used, rho_chain=rho_rows, Q_root=Q_root, Q_leaf=Q_leaf,
                m_n=m_n, m_n_meta=meta, top_H_sizes_by_Qmass=top_sizes)


def main():
    t_start = time.perf_counter()
    all_rows = []
    for (n, ks, qs) in GRID:
        edge_list, children, parent = build_tree(n, 2)
        roles = site_roles(n, 2)
        depths = {v: roles[v]['depth'] for v in range(n)}
        root_v = 0
        leaf_v = max(range(n), key=lambda v: depths[v])
        for k in ks:
            for q in qs:
                if time.perf_counter() - t_start > TIME_BUDGET_S:
                    print(f'[fewwall2] time budget hit, stopping before k={k} n={n} q={q}')
                    save_json('fewwall2_all_progress.json', all_rows)
                    return
                row, cached = run_config(n, k, q, edge_list, parent, root_v, leaf_v, depths)
                all_rows.append(row)
                save_json('fewwall2_all_progress.json', all_rows)

    # Part 3 structure, n=31,63, q=2 and q=4
    part3 = {}
    for n in (31, 63):
        for q in (2, 4):
            if time.perf_counter() - t_start > TIME_BUDGET_S:
                break
            edge_list, children, parent = build_tree(n, 2)
            key = f'n{n}_q{q}'
            print(f'[fewwall2] part3 structure {key}')
            part3[key] = run_part3_structure(n, q, edge_list, children, parent)
            save_json('fewwall2_part3.json', part3)

    save_json('fewwall2_part3.json', part3)
    print('[fewwall2] DONE')


if __name__ == '__main__':
    main()
