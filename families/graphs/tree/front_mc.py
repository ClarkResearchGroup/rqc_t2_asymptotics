#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Front-propagation Monte Carlo for the mixed-sector Pauli-support chain on
the BFS binary tree (`shape_lumped.build_tree`).

State: boolean array z[replica, site], True = non-identity ("excited").
One layer: pick one of the n-1 edges uniformly at random (per replica,
independently); if both endpoints are identity (False,False), do nothing;
else resample the pair jointly:
    (True,True)   w.p. w0 = (q^2-1)/(q^2+1)
    (True,False)  w.p. w1 = 1/(q^2+1)
    (False,True)  w.p. w1
(no (False,False) outcome once the pair is touched and was not already
(False,False)). Start from z = single probe site excited.

Usage:
    python front_mc.py --q 2 --n 15 --probe leaf --R 200000 --tmax 60 \
        --seed 0 --out results/front_mc/q2_n15_leaf.npz

Records, at ring-unit checkpoints t = 0, 0.25, 0.5, ..., tmax (t = layers /
(n-1)):
  - S(t) = sum_w |P(w identity at t) - 1/q^2|  over ALL sites w
  - D_w(t) = P(w identity at t) - 1/q^2 for: every site at distance 2h from
    the probe (h = tree height, i.e. the farthest sites), and the probe's
    parent (if probe is not the root)
and, tracked every layer (not just checkpoints):
  - tau_w, the first-arrival layer (as a ring-unit time) at each farthest
    site, per replica (for the arrival-time distribution).
"""
import argparse
import os
import time

import numpy as np

import shape_lumped as SL


def tree_distances(edges, n, src):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    dist = [-1] * n
    dist[src] = 0
    frontier = [src]
    while frontier:
        nxt = []
        for u in frontier:
            for v in adj[u]:
                if dist[v] == -1:
                    dist[v] = dist[u] + 1
                    nxt.append(v)
        frontier = nxt
    return dist


def run(q, n, probe, R, tmax, seed, out_path, record_dt=0.25):
    rng = np.random.default_rng(seed)
    edges, children, parent = SL.build_tree(n)
    edges_arr = np.array(edges, dtype=np.int64)
    n_edges = len(edges)
    assert n_edges == n - 1

    probe_v = (n - 1) if probe == 'leaf' else 0
    dist = tree_distances(edges, n, probe_v)
    hmax = max(dist)
    farthest = [w for w in range(n) if dist[w] == hmax]
    parent_v = parent[probe_v]  # -1 if probe is root

    q2 = q * q
    w0 = (q2 - 1) / (q2 + 1)
    w1 = 1.0 / (q2 + 1)
    inv_q2 = 1.0 / q2

    z = np.zeros((R, n), dtype=bool)
    z[:, probe_v] = True

    n_layers = int(round(tmax * n_edges))
    checkpoint_layers = sorted(set(
        int(round(k * record_dt * n_edges))
        for k in range(int(round(tmax / record_dt)) + 1)
    ))
    checkpoint_set = set(checkpoint_layers)

    times_rec = []
    S_rec = []
    D_far_rec = []   # P(identity) at farthest sites, averaged over that set
    D_par_rec = []   # P(identity) at probe's parent (None if probe is root)

    # Track first-arrival time at the farthest sites AND at the probe's
    # parent (needed for R_w's post-arrival decomposition at the parent too).
    watch_sites = list(farthest) + ([parent_v] if parent_v >= 0 else [])
    n_watch = len(watch_sites)
    n_far = len(farthest)
    watch_idx = np.array(watch_sites, dtype=np.int64)
    tau_watch = np.full((R, n_watch), np.nan)  # ring-unit arrival time
    arrived = np.zeros((R, n_watch), dtype=bool)
    farthest_idx = np.array(farthest, dtype=np.int64)

    rows = np.arange(R)

    def record(layer):
        ident = ~z
        p_ident = ident.mean(axis=0)  # (n,)
        S = np.abs(p_ident - inv_q2).sum()
        D_far = p_ident[farthest_idx].mean() - inv_q2
        D_par = (p_ident[parent_v] - inv_q2) if parent_v >= 0 else np.nan
        times_rec.append(layer / n_edges)
        S_rec.append(S)
        D_far_rec.append(D_far)
        D_par_rec.append(D_par)

    if 0 in checkpoint_set:
        record(0)

    t0 = time.time()
    for layer in range(1, n_layers + 1):
        eidx = rng.integers(0, n_edges, size=R)
        u = edges_arr[eidx, 0]
        v = edges_arr[eidx, 1]
        zu = z[rows, u]
        zv = z[rows, v]
        active = zu | zv
        n_active = int(active.sum())
        if n_active:
            draws = rng.random(n_active)
            new_u = draws < (w0 + w1)          # True for outcomes (T,T),(T,F)
            new_v = (draws < w0) | (draws >= w0 + w1)  # (T,T) or (F,T)
            au = u[active]
            av = v[active]
            arows = rows[active]
            z[arows, au] = new_u
            z[arows, av] = new_v

        # first-arrival tracking on farthest sites + probe's parent
        not_yet = ~arrived
        if not_yet.any():
            now_true = z[:, watch_idx]
            newly = now_true & not_yet
            if newly.any():
                t_ring = layer / n_edges
                idx_r, idx_c = np.nonzero(newly)
                tau_watch[idx_r, idx_c] = t_ring
                arrived[idx_r, idx_c] = True

        if layer in checkpoint_set:
            record(layer)

    wall = time.time() - t0
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    np.savez_compressed(
        out_path,
        q=q, n=n, probe=probe, R=R, tmax=tmax, seed=seed,
        hmax=hmax, n_farthest=len(farthest), parent_v=parent_v,
        times=np.array(times_rec), S=np.array(S_rec),
        D_far=np.array(D_far_rec), D_par=np.array(D_par_rec),
        tau_far=tau_watch[:, :n_far],
        tau_par=(tau_watch[:, n_far] if parent_v >= 0 else
                 np.full(R, np.nan)),
        wall=wall,
    )
    print(f"done q={q} n={n} probe={probe} R={R} tmax={tmax} "
          f"hmax={hmax} n_far={len(farthest)} wall={wall:.1f}s -> {out_path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--q', type=int, required=True)
    ap.add_argument('--n', type=int, required=True)
    ap.add_argument('--probe', choices=['leaf', 'root'], required=True)
    ap.add_argument('--R', type=int, required=True)
    ap.add_argument('--tmax', type=float, default=60.0)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--out', type=str, required=True)
    args = ap.parse_args()
    run(args.q, args.n, args.probe, args.R, args.tmax, args.seed, args.out)


if __name__ == '__main__':
    main()
