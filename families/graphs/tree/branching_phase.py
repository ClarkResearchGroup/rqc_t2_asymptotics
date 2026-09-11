#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Branching-phase Monte Carlo: same chain as front_mc.py (shape_lumped
complete binary tree, per-layer single-edge resample with w0/w1), started
from a single excited ROOT site. Tracks, at ring-unit checkpoints:
  Z_t   = number of excited (True) sites
  F_t   = front radius = max BFS-depth among True sites (0 if none)
  W_t   = number of "wall" edges (edges with exactly one True endpoint)
per replica, vectorised over R replicas with numpy, same style as
front_mc.py. The run is cut once the population's front radius approaches
the complete tree's boundary (h-2), to stay in the pure branching regime.

Usage:
    python branching_phase.py --q 2 --h 12 --R 50000 --seed 0 \
        --out results/branching_phase/q2_h12.npz
"""
import argparse
import os
import time

import numpy as np

import shape_lumped as SL


def bfs_depth(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    depth = [-1] * n
    depth[0] = 0
    frontier = [0]
    while frontier:
        nxt = []
        for u in frontier:
            for v in adj[u]:
                if depth[v] == -1:
                    depth[v] = depth[u] + 1
                    nxt.append(v)
        frontier = nxt
    return np.array(depth, dtype=np.int64)


def run(q, h, R, seed, out_path, record_dt=0.1, stop_margin=2,
        max_ring_units=200.0, wall_cap=550.0):
    n = 2 ** (h + 1) - 1
    rng = np.random.default_rng(seed)
    edges, children, parent = SL.build_tree(n, d=2)
    edges_arr = np.array(edges, dtype=np.int64)
    n_edges = len(edges)
    assert n_edges == n - 1
    depth = bfs_depth(n, edges)

    q2 = q * q
    w0 = (q2 - 1) / (q2 + 1)
    w1 = 1.0 / (q2 + 1)

    z = np.zeros((R, n), dtype=bool)
    z[:, 0] = True  # root excited

    stop_depth = h - stop_margin
    dt_layers = max(1, int(round(record_dt * n_edges)))

    rows = np.arange(R)
    eu = edges_arr[:, 0]
    ev = edges_arr[:, 1]
    depth_u = depth[eu]
    depth_v = depth[ev]

    times_rec = []
    Zmean_rec = []
    Zvar_rec = []
    Fmean_rec = []
    Fmax_rec = []
    Wmean_rec = []
    Z_sample_rec = []  # full Z vector at each checkpoint, for tail fits

    def record(layer):
        Z = z.sum(axis=1)
        front = np.where(Z > 0, (depth[None, :] * z).max(axis=1), 0)
        wall = (z[:, eu] != z[:, ev]).sum(axis=1)
        times_rec.append(layer / n_edges)
        Zmean_rec.append(Z.mean())
        Zvar_rec.append(Z.var())
        Fmean_rec.append(front.mean())
        Fmax_rec.append(front.max())
        Wmean_rec.append(wall.mean())
        Z_sample_rec.append(Z.copy())
        return front

    front0 = record(0)

    t0 = time.time()
    layer = 0
    stopped_reason = 'max_ring_units'
    while True:
        layer += 1
        eidx = rng.integers(0, n_edges, size=R)
        u = edges_arr[eidx, 0]
        v = edges_arr[eidx, 1]
        zu = z[rows, u]
        zv = z[rows, v]
        active = zu | zv
        n_active = int(active.sum())
        if n_active:
            draws = rng.random(n_active)
            new_u = draws < (w0 + w1)
            new_v = (draws < w0) | (draws >= w0 + w1)
            au = u[active]
            av = v[active]
            arows = rows[active]
            z[arows, au] = new_u
            z[arows, av] = new_v

        if layer % dt_layers == 0:
            front = record(layer)
            t_ring = layer / n_edges
            wall = time.time() - t0
            if front.mean() >= stop_depth:
                stopped_reason = 'front_mean_reached_boundary'
                break
            if t_ring >= max_ring_units:
                stopped_reason = 'max_ring_units'
                break
            if wall >= wall_cap:
                stopped_reason = 'wall_cap'
                break

    wall = time.time() - t0
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    np.savez_compressed(
        out_path,
        q=q, h=h, n=n, R=R, seed=seed, record_dt=record_dt,
        stop_margin=stop_margin, stopped_reason=stopped_reason,
        times=np.array(times_rec),
        Zmean=np.array(Zmean_rec), Zvar=np.array(Zvar_rec),
        Fmean=np.array(Fmean_rec), Fmax=np.array(Fmax_rec),
        Wmean=np.array(Wmean_rec),
        Z_sample=np.array(Z_sample_rec),  # (n_checkpoints, R)
        wall=wall,
    )
    print(f"done q={q} h={h} n={n} R={R} steps={layer} "
          f"t_final={times_rec[-1]:.3f} reason={stopped_reason} "
          f"wall={wall:.1f}s -> {out_path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--q', type=int, required=True)
    ap.add_argument('--h', type=int, required=True)
    ap.add_argument('--R', type=int, required=True)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--record_dt', type=float, default=0.1)
    ap.add_argument('--out', type=str, required=True)
    args = ap.parse_args()
    run(args.q, args.h, args.R, args.seed, args.out, record_dt=args.record_dt)


if __name__ == '__main__':
    main()
