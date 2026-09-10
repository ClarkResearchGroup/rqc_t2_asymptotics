#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The SAME-sign slow eigenfunction f_1^same, expressed as explicit QSD moments
via the site-local inverse of prop:sectorsim's transform, verified exactly
at n=7,11,15 (q=2) against eigfn_anatomy's f_1^same(0)=1.182/1.553/1.858 and
E_pi|f_1^same|=0.888/0.879/0.884 (weight_profile.py part1.json), then
evaluated with fewwall.py's truncated (<=k-wall) QSD at n=23,31,63.

Derivation (see weak_qsd.md for the write-up). weight_profile.py's Part 2
shows f_mixed = M_n f_same, M_n = m(q)^{tensor n}, m(q)=[[1,-1],[q+1,q-1]]
(prop:sectorsim). Inverting site-locally with minv=m(q)^{-1}: minv[a,1] =
1/(2q) for BOTH rows a=0,1 (the "identity-forced" column of the adjugate is
q-independent-per-row), and the row sum minv[a,0]+minv[a,1] = (1/2)(-1)^a.
Writing f_mixed(b) = sum_S Q(S) x_S(b) - phi_0 (dual_qsd.md; x_S(b) =
1[S subset I(b)]) and applying minv to every site of b:

  f_1^same(a) = (1/N)[ sum_H Q^(H) (1/2)^{|H|}(-1)^{|H cap A|}
                              (1/(2q))^{n-|H|}  -  phi_0 (1/2)^n(-1)^{|A|} ]

H = V minus S (fewwall/dual_qsd hole-set convention, Q^(H):=Q(S)), A = {v: a_v=1}.
At a=0 every sign is +1:

  f_1^same(0) = (1/N)[ sum_H Q^(H) (1/2)^{|H|} (1/(2q))^{n-|H|} - phi_0 (1/2)^n ]

N = sqrt(E_pi_same[bracket(a)^2]) is itself a QSD PAIRWISE moment: pi_same's
even-parity block is an iid product across sites (weights p=(q+1)/2 for
a_v=0, r=(q-1)/2 for a_v=1; p+r=q, p-r=1), so for any two hole sets H,H' the
pi_same-average sign match is the closed form (q^{n-d}+q^d)/(q^n+1),
d=|H xor H'|. That gives

  N^2 = sum_{H,H'} Q^(H)Q^(H') w(H)w(H') (q^{n-d}+q^d)/(q^n+1)
        - 2 phi_0 (1/2)^n sum_H Q^(H) w(H) (q^{n-|H|}+q^{|H|})/(q^n+1)
        + phi_0^2 (1/4)^n,   w(H) = (1/2)^{|H|}(1/(2q))^{n-|H|}

Both formulas are pure QSD sums, computed here from fewwall.py's truncated
chain exactly as fewwall2.py computes its mixed-sector m_n, with
popcount(H xor H') replacing popcount(H cap H'). Reuses dual_qsd.py
(exact QSD + zeta transform, for the n<=15 check), weight_profile.py
(transform_site_local, exact_same, for an independent check of the same
inversion), and fewwall.py (enumerate_states / build_trunc_matrix /
top_left_eigvec, for the truncated chain) verbatim; does not edit them.

ONE CORRECTION found and fixed by the roundtrip check in exact_check():
"sum_S Q(S) x_S(b) - phi_0" is the closed FORMULA for f_mixed at every b,
but the actual eigenvector is zero at b=all-ones (I(b)=V, the excluded
absorbing identity-Pauli point where pi_mixed=0 -- a separate eigenvalue-1
eigenvector, not part of this eigenspace at all), where the formula would
naively give 1-phi_0 (Q sums to 1). M_n^{-1} mixes every input coordinate
into every output one, so this single wrong entry leaks a spurious CONSTANT
into every bracket(a): since minv's identity-forced column is q-independent-
per-row (1/(2q) on both rows), the leaked term is C = (1 - phi_0)*(1/(2q))^n
added to *every* a alike. bracket_physical(a) = bracket_naive(a) - C fixes
it exactly (verified to 1e-13 against the true eigenvector, see below).

Results -> results/weak_qsd/*.json.
"""

import os
import sys
import json
import time
import itertools

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import build_tree              # noqa: E402
from families.graphs.tree.ensemble import site_roles                  # noqa: E402
from families.graphs.tree import dual_qsd as dq                       # noqa: E402
from families.graphs.tree import fewwall as fw                        # noqa: E402
from families.graphs.tree import weight_profile as wp                 # noqa: E402
from shared.kernels import stationary                                 # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'weak_qsd')
os.makedirs(RESULTS_DIR, exist_ok=True)

Q_DEFAULT = 2
EPI_ABS_F1_FLAT = 0.884  # mean of the n=7,11,15 exact values (0.888,0.879,0.884);
# see weak_qsd.md: this quantity is EMPIRICALLY FLAT in n (unlike f_1(0)), so it
# is used as the large-n proxy in place of an expensive/biased few-wall label
# enumeration (see note in main()).


def save_json(name, obj):
    path = os.path.join(RESULTS_DIR, name)
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1)
    return path


def m_inv(q):
    m = np.array([[1.0, -1.0], [q + 1.0, q - 1.0]])
    return np.linalg.inv(m)


def popcount_arr(states):
    return np.array([bin(int(s)).count('1') for s in states], dtype=np.float64)


def leak_const(phi0, n, q):
    """ C = (1-phi_0)*(1/(2q))^n, the constant every naive bracket(a) must
    be shifted by (see module docstring). Q(S) sums to 1 over the transient
    support (exact or truncated alike), so this is topology- and
    truncation-independent given phi_0. """
    return (1.0 - phi0) * ((1.0 / (2.0 * q)) ** n)


# ------------------------------------------------------------- (*) bracket
def bracket0(states, Qv, phi0, n, q):
    """ f_1^same(0)*N, exact formula (*) (physical, leak-corrected): states
    are S (fewwall/dual_qsd convention), H = V\\S, |H| = n - |S|. """
    pcS = popcount_arr(states)
    cH, cS = 0.5, 1.0 / (2.0 * q)
    terms = np.asarray(Qv, dtype=np.float64) * (cH ** (n - pcS)) * (cS ** pcS)
    naive = float(np.sum(terms)) - phi0 * (cH ** n)
    return naive - leak_const(phi0, n, q)


def bracket_at(states, Qv, phi0, n, q, Amask):
    """ f_1^same(a)*N for one label a with identity-set A=Amask (bitmask). """
    S_arr = np.array([int(s) for s in states], dtype=np.int64)
    Hc_arr = ((1 << n) - 1) ^ S_arr  # H
    d = np.bitwise_count(Hc_arr & np.int64(Amask)).astype(np.float64)  # |H cap A|
    pcS = np.bitwise_count(S_arr).astype(np.float64)
    cH, cS = 0.5, 1.0 / (2.0 * q)
    terms = np.asarray(Qv, dtype=np.float64) * (cH ** (n - pcS)) * (cS ** pcS) * ((-1.0) ** d)
    Apc = bin(Amask).count('1')
    return float(np.sum(terms)) - phi0 * (cH ** n) * ((-1.0) ** Apc)


# ------------------------------------------------------------- (**) N^2
def second_moment(states, Qv, phi0, n, q, max_pairs=4.5e9, chunk=1200):
    """ N^2 = E_pi_same[bracket(a)^2], exact formula (**), via the pairwise
    QSD sum (histogram-by-popcount(H xor H'), same trick as
    fewwall2.compute_m_n but with XOR in place of AND). Returns (N2, meta);
    N2=None if the O(m^2) sum exceeds max_pairs (matches fewwall2's own
    threshold and precedent for skipping n=63,k=3/4 -- no cheap subset of
    this support reproduces the full pairwise sum, see fewwall2.py). """
    m = len(states)
    total_pairs = m * m
    if total_pairs > max_pairs:
        return None, dict(skipped=True, pairs=total_pairs, kept=m)
    S_arr = np.array([int(s) for s in states], dtype=np.int64)
    pcS = np.bitwise_count(S_arr).astype(np.float64)
    cH, cS = 0.5, 1.0 / (2.0 * q)
    W = np.asarray(Qv, dtype=np.float64) * (cH ** (n - pcS)) * (cS ** pcS)
    qn1 = q ** n + 1.0
    dgrid = np.arange(n + 1, dtype=np.float64)
    dpow = (q ** (n - dgrid) + q ** dgrid) / qn1
    hist = np.zeros(n + 1, dtype=np.float64)
    for start in range(0, m, chunk):
        end = min(start + chunk, m)
        x = S_arr[start:end][:, None] ^ S_arr[None, :]
        d = np.bitwise_count(x).ravel()
        w = (W[start:end][:, None] * W[None, :]).ravel()
        hist += np.bincount(d, weights=w, minlength=n + 1)[:n + 1]
    term1 = float(np.dot(hist, dpow))
    cross = float(np.sum(W * (q ** (n - pcS) + q ** pcS) / qn1))
    N2_naive = term1 - 2.0 * phi0 * (0.5 ** n) * cross + (phi0 ** 2) * (0.5 ** (2 * n))
    # leak correction (see module docstring/leak_const): bracket_physical =
    # bracket_naive - C, C constant in a, so E[bracket_physical^2] =
    # E[bracket_naive^2] - 2*C*E[bracket_naive] + C^2; E[bracket_naive] =
    # cross - phi0*(1/2)^n (E_pi_same,0[chi_V]=1 on the even-parity block).
    C = leak_const(phi0, n, q)
    mean_naive = cross - phi0 * (0.5 ** n)
    N2 = N2_naive - 2.0 * C * mean_naive + C ** 2
    return N2, dict(skipped=False, pairs=int(total_pairs), kept=m,
                     N2_naive=N2_naive, leak_const=C, mean_naive=mean_naive)


# ================================================== Part 1: exact n<=15 check
def exact_check(n, q=Q_DEFAULT):
    edge_list, children, parent = build_tree(n, 2)
    roles = site_roles(n, 2)
    depth = [roles[v]['depth'] for v in range(n)]

    # exact (untruncated) QSD, reused verbatim
    qsd = dq.compute_qsd(n, edge_list, reflect=False)
    states, Qv, phi0 = qsd['idx'], qsd['q'], qsd['phi0']
    phi0_closed = 1.0 / (2.0 ** n + 1.0)

    B0 = bracket0(states, Qv, phi0_closed, n, q)
    N2_pairwise, meta = second_moment(states, Qv, phi0_closed, n, q)
    f1_0_pairwise = B0 / np.sqrt(N2_pairwise) if N2_pairwise and N2_pairwise > 0 else None

    # independent check: apply minv site-locally to the FULL f_mixed array
    # (dual_qsd's exact zeta transform + weight_profile's transform code),
    # reused verbatim, direction reversed (mixed -> same) from Part 2's file.
    _, f1_mixed_full, pi_mixed_full = dq.compute_f1_direct(n, edge_list, reflect=False)
    q_full = np.zeros(1 << n)
    q_full[states] = Qv
    z = dq.zeta_transform(n, q_full)
    f_mixed_raw_full = z - phi0_closed  # unnormalised sum_S Q(S) x_S(b) - phi_0
    f_mixed_raw_full[-1] = 0.0  # leak fix: zero the excluded all-ones label
    # (I(b)=V is the absorbing identity Pauli, pi_mixed=0 there, and the
    # true eigenvector is zero there too -- the naive closed form gives
    # 1-phi_0 instead; see module docstring / leak_const)

    minv = m_inv(q)
    B_full = wp.transform_site_local(f_mixed_raw_full, n, minv)

    pi_same_full = stationary(n, q, 'same', parity=0)
    N2_direct = float(np.sum(pi_same_full * B_full ** 2))
    Epi_abs_direct = float(np.sum(pi_same_full * np.abs(B_full))) / np.sqrt(N2_direct)
    f1_0_direct = float(B_full[0]) / np.sqrt(N2_direct)

    # ground truth from exact_same (eigfn_anatomy convention)
    res_same = wp.exact_same(n, q, edge_list, parity=0)
    pos0 = int(np.searchsorted(res_same['idx'], 0))
    f1_0_truth = float(res_same['f1'][pos0])
    Epi_abs_truth = float(np.sum(res_same['pi'] * np.abs(res_same['f1'])))

    out = dict(n=n, q=q, phi0_closed=phi0_closed, phi0_qsd_check=phi0,
               B0=B0, N2_pairwise=N2_pairwise, f1_0_pairwise=f1_0_pairwise,
               N2_direct=N2_direct, f1_0_direct=f1_0_direct,
               Epi_abs_f1_direct=Epi_abs_direct,
               f1_0_truth=f1_0_truth, Epi_abs_f1_truth=Epi_abs_truth,
               rel_err_pairwise_vs_truth=(abs(f1_0_pairwise - f1_0_truth) / f1_0_truth
                                           if f1_0_pairwise else None),
               rel_err_direct_vs_truth=abs(f1_0_direct - f1_0_truth) / f1_0_truth,
               rel_err_pairwise_vs_direct=(abs(f1_0_pairwise - f1_0_direct) / f1_0_direct
                                            if f1_0_pairwise else None))
    print(f'exact n={n}: f1(0) truth={f1_0_truth:.4f} direct={f1_0_direct:.4f} '
          f'pairwise={f1_0_pairwise:.4f} | E|f1| truth={Epi_abs_truth:.4f} '
          f'direct={Epi_abs_direct:.4f}', flush=True)
    return out


def dominant_holes(n=15, q=Q_DEFAULT):
    """ Contribution to bracket0's sum, by |H| and by wall-count, n=15 exact. """
    edge_list, children, parent = build_tree(n, 2)
    qsd = dq.compute_qsd(n, edge_list, reflect=False)
    states, Qv = qsd['idx'], qsd['q']
    phi0 = 1.0 / (2.0 ** n + 1.0)
    pcS = popcount_arr(states)
    cH, cS = 0.5, 1.0 / (2.0 * q)
    term = np.asarray(Qv) * (cH ** (n - pcS)) * (cS ** pcS)
    C = leak_const(phi0, n, q)
    B0 = float(np.sum(term)) - phi0 * (cH ** n) - C
    Hsize = (n - pcS).astype(int)
    walls = dq.wall_counts(edge_list, states)

    by_size = {}
    for h in range(0, n + 1):
        m = Hsize == h
        if np.any(m):
            by_size[h] = dict(term_sum=float(np.sum(term[m])),
                               frac_of_B0=float(np.sum(term[m]) / B0), n_states=int(np.sum(m)))
    by_walls = {}
    for w in sorted(set(walls.tolist())):
        m = walls == w
        by_walls[int(w)] = dict(term_sum=float(np.sum(term[m])),
                                 frac_of_B0=float(np.sum(term[m]) / B0), n_states=int(np.sum(m)))
    leak = dict(term_sum=-C - phi0 * (cH ** n), frac_of_B0=(-C - phi0 * (cH ** n)) / B0,
                note='phi_0 and leak-correction terms, not attached to any H')
    return dict(n=n, q=q, B0=B0, by_H_size=by_size, by_walls=by_walls, leak_and_phi0=leak)


# ================================================== Part 2: truncated grid
GRID = [(7, 3), (7, 4), (15, 3), (15, 4), (23, 3), (23, 4), (31, 3), (31, 4), (63, 3)]
TIME_BUDGET_S = 2200.0


def run_trunc_config(n, k, q=Q_DEFAULT):
    tag = f'trunc_n{n}_k{k}_q{q}'
    out_path = os.path.join(RESULTS_DIR, f'{tag}.json')
    if os.path.exists(out_path):
        with open(out_path) as f:
            return json.load(f)

    edge_list, children, parent = build_tree(n, 2)
    states, state_count, skip_reason = fw.enumerate_states(n, k, parent)
    if states is None:
        row = dict(n=n, k=k, q=q, skipped=True, reason=skip_reason, state_count=state_count)
        save_json(f'{tag}.json', row)
        return row

    state_idx = {s: i for i, s in enumerate(states)}
    w1 = fw.w1_of_q(q)
    t0 = time.perf_counter()
    struct = fw.build_trunc_structure(states, n, edge_list) if n <= 63 else None
    Pmat = fw.build_trunc_matrix(states, state_idx, n, edge_list, w1, struct=struct)
    lam_k, Qv = fw.top_left_eigvec(Pmat)
    t1 = time.perf_counter()

    phi0 = 1.0 / (float(q) ** n + 1.0)
    B0 = bracket0(states, Qv, phi0, n, q)
    N2, meta = second_moment(states, Qv, phi0, n, q)
    t2 = time.perf_counter()

    f1_0 = B0 / np.sqrt(N2) if (N2 is not None and N2 > 0) else None
    row = dict(n=n, k=k, q=q, state_count=len(states), lam_k=lam_k,
               phi0=phi0, B0=B0, N2=N2, N2_meta=meta, f1_0=f1_0,
               f1_0_squared=(f1_0 ** 2 if f1_0 else None),
               weak_amp_f1_0_Eabs=(f1_0 * EPI_ABS_F1_FLAT if f1_0 else None),
               eig_s=t1 - t0, moment_s=t2 - t1)
    print(f'[weak_qsd] {tag}: states={len(states)} f1_0={f1_0} '
          f'(N2 {"OK" if N2 is not None else "SKIPPED"}) eig_s={t1-t0:.1f} '
          f'moment_s={t2-t1:.1f}', flush=True)
    save_json(f'{tag}.json', row)
    return row


def main():
    t_start = time.perf_counter()
    print('=== exact checks (n=7,11,15, q=2) ===', flush=True)
    exact_out = {}
    for n in (7, 11, 15):
        exact_out[n] = exact_check(n)
    save_json('exact_check.json', exact_out)

    print('=== dominant hole sets (n=15) ===', flush=True)
    dom = dominant_holes(15)
    save_json('dominant_holes_n15.json', dom)

    print('=== truncated QSD grid ===', flush=True)
    grid_out = []
    for (n, k) in GRID:
        if time.perf_counter() - t_start > TIME_BUDGET_S:
            print('time budget hit, stopping', flush=True)
            break
        grid_out.append(run_trunc_config(n, k))
        save_json('grid_progress.json', grid_out)
    save_json('grid.json', grid_out)
    print('DONE', flush=True)


if __name__ == '__main__':
    main()
