#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Per-level ratio rho_j = Q^(H_{j+1})/Q^(H_j) of the one-wall complete-subtree
hole-set family (H_j = subtree of height j, Q^(H)=Q(V\\H)), exact (n=7,11,15
q=2; n=7,11 q=3) and truncated Q_k (k=3,4; n=15,31,63; k=3 n=127).

Reuses dual_qsd.py / fewwall.py / fewwall2.py verbatim (exact_chain_perron,
enumerate_states/build_trunc_matrix/top_left_eigvec, w1_of_q, compute_m_n).
Results -> results/rho_level/*.json (gitignored), incremental.
"""
import os, sys, json, time, math
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import build_tree, subtree_vertices  # noqa: E402
from families.graphs.tree.ensemble import site_roles                          # noqa: E402
from families.graphs.tree import fewwall as fw                                # noqa: E402
from families.graphs.tree import fewwall2 as fw2                              # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'rho_level')
os.makedirs(RESULTS_DIR, exist_ok=True)


def save_json(name, obj):
    with open(os.path.join(RESULTS_DIR, name), 'w') as f:
        json.dump(obj, f, indent=1)


def height_of(n):
    return int(round(math.log2(n + 1))) - 1


def one_wall_table(n, idx, Qv, children):
    """ rows keyed by j = h - depth(u) (j=0 deepest leaf, complete subtree of
    height j); Q_hole = Q^(H_j) = Q(V\\subtree) [fewwall's Q_complement],
    Q_subtree = Q(subtree) itself. """
    full_mask = (1 << n) - 1
    pos = {int(s): i for i, s in enumerate(idx)}
    roles = site_roles(n, 2)
    depths = {v: roles[v]['depth'] for v in range(n)}
    h = height_of(n)
    by_j = {}
    for u in range(1, n):
        Tv = 0
        for w in subtree_vertices(children, u):
            Tv |= (1 << w)
        comp = full_mask ^ Tv
        i1, i2 = pos.get(Tv), pos.get(comp)
        if i1 is None or i2 is None:
            continue
        j = h - depths[u]
        by_j.setdefault(j, []).append((float(Qv[i1]), float(Qv[i2]), bin(Tv).count('1')))
    table = []
    for j in sorted(by_j):
        vals = by_j[j]
        Qs = float(np.mean([v[0] for v in vals]))
        Qh = float(np.mean([v[1] for v in vals]))
        table.append(dict(j=j, size=vals[0][2], n_config=len(vals),
                           Q_subtree=Qs, Q_hole=Qh))
    for i in range(len(table) - 1):
        table[i]['rho'] = table[i + 1]['Q_hole'] / table[i]['Q_hole']
    return table


# ------------------------------------------------------------- exact (q=2,3)
def run_exact():
    out = {}
    for q, ns in [(2, (7, 11, 15)), (3, (7, 11))]:
        for n in ns:
            edge_list, children, parent = build_tree(n, 2)
            t0 = time.perf_counter()
            res = fw.exact_chain_perron(n, edge_list, q)
            idx, Qv = res['idx'], res['q']
            table = one_wall_table(n, idx, Qv, children)

            # m_n decomposition: restrict double sum to wall<=1 / wall<=2
            from families.graphs.tree.dual_qsd import build_layer_operator, dual_kernel, wall_counts
            walls = wall_counts(edge_list, idx)
            full_idx = idx.tolist()
            def restricted_mn(wmax):
                sel = walls <= wmax
                sub_states = [int(s) for s, m in zip(full_idx, sel) if m]
                sub_Q = [float(v) for v, m in zip(Qv, sel) if m]
                m_val, meta = fw2.compute_m_n(sub_states, sub_Q, n, q)
                return m_val, meta, len(sub_states)
            m1, meta1, cnt1 = restricted_mn(1)
            m2, meta2, cnt2 = restricted_mn(2)
            m_full, meta_full, cnt_full = restricted_mn(n)  # full: wall<=n always true

            row = dict(n=n, q=q, lam1=res['lam1'], phi0=res['phi0'],
                       one_wall_table=table,
                       m_wall_le1=m1, cnt_wall_le1=cnt1,
                       m_wall_le2=m2, cnt_wall_le2=cnt2,
                       m_full=m_full, cnt_full=cnt_full,
                       wall_s=time.perf_counter() - t0)
            print(f'EXACT q={q} n={n}: rho={[r.get("rho") for r in table]} '
                  f'm_full={m_full:.6e} frac_wall1={m1/m_full:.4f} frac_wall2={m2/m_full:.4f} '
                  f'({row["wall_s"]:.1f}s)')
            out[f'q{q}_n{n}'] = row
            save_json('exact_progress.json', out)
    save_json('exact.json', out)
    return out


# ---------------------------------------------------------- truncated Q_k
def run_trunc():
    out = {}
    configs = [(3, 15), (4, 15), (3, 31), (4, 31), (3, 63), (4, 63), (3, 127)]
    for k, n in configs:
        for q in (2, 3, 4):
            edge_list, children, parent = build_tree(n, 2)
            t0 = time.perf_counter()
            states, state_count, err = fw.enumerate_states(n, k, parent)
            if states is None:
                print(f'SKIP k={k} n={n} q={q}: {err}')
                out[f'k{k}_n{n}_q{q}'] = dict(skipped=err, state_count=state_count)
                save_json('trunc_progress.json', out)
                continue
            state_idx = {s: i for i, s in enumerate(states)}
            w1 = fw.w1_of_q(q)
            Pmat = fw.build_trunc_matrix(states, state_idx, n, edge_list, w1)
            lam_k, Qv = fw.top_left_eigvec(Pmat)
            table = one_wall_table(n, np.array(states, dtype=np.int64), Qv, children)

            # deepest-leaf marginal Q(v not in S) = Q(v in H)
            roles = site_roles(n, 2)
            leaf_v = max(range(n), key=lambda v: roles[v]['depth'])
            vbit = 1 << leaf_v
            Q_v_in_H = float(sum(val for s, val in zip(states, Qv) if (s & vbit) == 0))

            wall_s = time.perf_counter() - t0
            row = dict(k=k, n=n, q=q, state_count=len(states), lam_k=lam_k,
                       one_wall_table=table, Q_v_in_H_leaf=Q_v_in_H,
                       leaf_v=leaf_v, wall_s=wall_s)
            print(f'TRUNC k={k} n={n} q={q}: rho={[r.get("rho") for r in table]} '
                  f'Q(v in H)={Q_v_in_H:.4e} states={len(states)} ({wall_s:.1f}s)')
            out[f'k{k}_n{n}_q{q}'] = row
            save_json('trunc_progress.json', out)
    save_json('trunc.json', out)
    return out


def main():
    exact_out = run_exact()
    trunc_out = run_trunc()
    save_json('summary_meta.json', dict(n_exact=len(exact_out), n_trunc=len(trunc_out)))
    print('DONE')


if __name__ == '__main__':
    main()
