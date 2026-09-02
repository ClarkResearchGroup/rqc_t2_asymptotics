#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Read off the SHAPE of the dominant label-kernel eigenvector for X^{5,3}
(n=24, q=2) from the late-depth lumped b=0 deviation, within the
Stab(0)-invariant block (PATTERN.md items 14, 18, 19).

Owned by this task only: does not touch lumped.py/orbits.py/autgroup.py.
Reuses their public entry points exactly as lumped.py's run() does:
  autgroup.automorphism_generators, shared.orbits.stab_orbits,
  shared.orbits.build_lumped_chain.

Method: propagate the b=0 deviation d = m - pi to depth T (past the rate
plateau, ~T=300 for this chain per lumped.py's own flat-rate reports), then
read v_o = d_o / |o| (per-label deviation, constant on the orbit) and
normalize so max|v_o| = 1. At large T this deviation is proportional to the
dominant eigenvector's coefficient at b=0 times its value at each label
(power iteration), so its SHAPE across orbits is the eigenvector's shape.

Per-orbit structural invariants of the rep's ones-set:
  w         -- Hamming weight |rep|.
  a, b_side -- ones-count on each side of the graph's bipartition (X^{5,3} is
               bipartite here, PGL group_kind); a+b_side = w.
  ind_edges -- number of graph edges with both endpoints in the ones-set.

Tests weight-only dependence (spread per w), then whether (a,b_side) or
ind_edges explains the residual spread, and compares the weight profile
against the complete-graph closed form u_1(a) = sqrt(n) G(y) (shape only).
"""

import json
import os
import time

import numpy as np

from shared.orbits import build_lumped_chain, stab_orbits
from families.graphs.lps import autgroup
from families.graphs.lps import ensemble as lps_ensemble

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')

P, R = 5, 3
Q = 2
B = 0
T_PROP = 300


# ------------------------------------------------------------- graph helpers
def _bipartition(n, edges):
    """ 2-coloring of the (bipartite) graph by BFS; returns array side[i] in
    {0,1} for site i in 0..n-1. """
    adj = [[] for _ in range(n)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    side = np.full(n, -1, dtype=int)
    for start in range(n):
        if side[start] != -1:
            continue
        side[start] = 0
        stack = [start]
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if side[v] == -1:
                    side[v] = 1 - side[u]
                    stack.append(v)
                else:
                    assert side[v] != side[u], 'graph is not bipartite'
    return side


def _ones_sites(label, n):
    """ Sites (0-indexed, site 0 = MSB) whose bit is 1 in `label`. """
    return [i for i in range(n) if (label >> (n - 1 - i)) & 1]


def _induced_edges(ones_set, edge_pairs_by_site):
    ones = set(ones_set)
    count = 0
    for i in ones:
        for j in edge_pairs_by_site[i]:
            if j in ones and j > i:
                count += 1
    return count


# ---------------------------------------------------------------------- run
def compute_shape(sector, t_prop=T_PROP, verbose=True):
    edges = lps_ensemble.edges(P, R)
    n = lps_ensemble.n_qubits(P, R)
    assert (n, len(edges)) == (24, 72), (n, len(edges))

    side = _bipartition(n, edges)
    adj = [[] for _ in range(n)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)

    t0 = time.time()
    aut_gens = autgroup.automorphism_generators(P, R)
    reps, counts, orbit_of, stab = stab_orbits(n, aut_gens, B)
    n_orbits = len(reps)
    if verbose:
        print(f'orbits: {n_orbits} ({time.time()-t0:.2f}s), '
              f'|Stab(0)|={stab.shape[0]}')

    chain = build_lumped_chain(n, edges, stab, Q, sector, B)
    if verbose:
        print(f'chain built, M.nnz={chain.M.nnz}')

    pi_mass = chain.pi_mass
    b_orbit = int(chain.orbit_of[B])
    d = np.zeros(n_orbits)
    d[b_orbit] = 1.0
    d -= pi_mass

    t0 = time.time()
    tvd_hist = []
    for t in range(1, t_prop + 1):
        d = d @ chain.M
        if t % 50 == 0 or t == t_prop:
            tvd = float(np.maximum(d, 0.0).sum())
            tvd_hist.append((t, tvd))
            if verbose:
                print(f'  T={t}: tvd={tvd:.6e}')
    if verbose:
        print(f'propagated to T={t_prop} in {time.time()-t0:.2f}s')

    reps_int = reps.astype(np.int64)
    v = d / counts  # per-label deviation, constant on the orbit
    scale = np.max(np.abs(v))
    v_norm = v / scale

    records = []
    for idx in range(n_orbits):
        rep = int(reps_int[idx])
        ones = _ones_sites(rep, n)
        w = len(ones)
        a_side = int(np.sum(side[ones] == 0)) if ones else 0
        b_side = w - a_side
        ind_e = _induced_edges(ones, adj)
        records.append(dict(
            rep_hex=hex(rep), w=w, orbit_size=int(counts[idx]),
            v=float(v_norm[idx]), a_side=a_side, b_side=b_side,
            ind_edges=ind_e,
        ))

    return dict(
        n=n, sector=sector, b=B, t_prop=t_prop, n_orbits=n_orbits,
        tvd_history=tvd_hist, scale_v=float(scale),
        records=records,
    )


# ------------------------------------------------------------- analysis
def _weight_profile(records):
    by_w = {}
    for r in records:
        by_w.setdefault(r['w'], []).append(r)
    table = []
    for w in sorted(by_w):
        vs = np.array([r['v'] for r in by_w[w]])
        sizes = np.array([r['orbit_size'] for r in by_w[w]])
        mean_w = float(np.sum(vs * sizes) / np.sum(sizes))
        spread = float(vs.max() - vs.min())
        table.append(dict(
            w=w, n_orbits=len(by_w[w]), mean_v=mean_w,
            min_v=float(vs.min()), max_v=float(vs.max()), spread=spread,
        ))
    return table


def _residual_by_key(records, keyfn, label):
    """ For each weight, group by (a_side,b_side) or ind_edges; report
    within-weight spread after grouping, vs raw within-weight spread. """
    by_w = {}
    for r in records:
        by_w.setdefault(r['w'], []).append(r)
    out = []
    for w in sorted(by_w):
        recs = by_w[w]
        raw_spread = max(r['v'] for r in recs) - min(r['v'] for r in recs)
        groups = {}
        for r in recs:
            groups.setdefault(keyfn(r), []).append(r['v'])
        group_spreads = [max(vs) - min(vs) for vs in groups.values()]
        max_group_spread = max(group_spreads) if group_spreads else 0.0
        out.append(dict(w=w, n_groups=len(groups), raw_spread=raw_spread,
                         max_within_group_spread=max_group_spread))
    return out


def G_complete(y, q=2):
    ybar = (q - 1) / (2 * q)
    return ((y - ybar) / np.sqrt(ybar * (1 - ybar))
             * (q**2 - 1) / (q * (2 * y + q - 1)))


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)
    for sector in ('same', 'mixed'):
        print(f'\n=== sector={sector} ===')
        result = compute_shape(sector)
        records = result['records']

        wt = _weight_profile(records)
        by_side = _residual_by_key(
            records, lambda r: (r['a_side'], r['b_side']), 'bipartition')
        by_edges = _residual_by_key(
            records, lambda r: r['ind_edges'], 'ind_edges')

        n = result['n']
        for row in wt:
            y = row['w'] / n
            row['G_complete_shape'] = float(G_complete(y))

        argmax_idx = int(np.argmax([abs(r['v']) for r in records]))
        argmax_rec = records[argmax_idx]

        result['weight_profile'] = wt
        result['residual_by_bipartition'] = by_side
        result['residual_by_ind_edges'] = by_edges
        result['argmax'] = argmax_rec

        max_abs_v = max(abs(r['v']) for r in records)
        print(f'weight-profile table (w, n_orbits, mean_v, spread):')
        for row in wt:
            print(f"  w={row['w']:2d}  n_orb={row['n_orbits']:5d}  "
                  f"mean_v={row['mean_v']:+.4f}  spread={row['spread']:.4f}  "
                  f"(rel {row['spread']/max_abs_v:.4f})  "
                  f"G_shape={row['G_complete_shape']:+.4f}")
        print(f'argmax orbit: {argmax_rec}')

        path = os.path.join(RESULTS_DIR, f'evec_shape_{sector}.json')
        with open(path, 'w') as f:
            json.dump(result, f, indent=1)
        print(f'wrote {path}')


if __name__ == '__main__':
    main()
