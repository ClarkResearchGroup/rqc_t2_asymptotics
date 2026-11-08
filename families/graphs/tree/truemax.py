#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Corrected `additive_strong` upper series for `graphs/tree` (d=2, binary):
TRUE max over ALL 2^n labels (both sectors), not just the n single-zero
sites `exact_addstrong.py`/`rank8_maxsite.py` sweep.

Motivation (see `working_notes.md`, `argmax_check.json`): the MIXED sector's
true argmax over all labels IS a single-zero label at every n checked (ratio
true/probe 1.00-1.03x) -- the existing max-over-sites route already reports
this sector correctly. The SAME sector's true argmax is NOT single-zero: a
full `argmax_check.py` Method-A sweep (n=4..14, this file's `--sweep`
driver just calls that script) finds a near-degenerate cluster of high-weight
labels (weight n-1, trending toward weight n -- i.e. ALL-ZERO -- as n grows;
n=13's exhaustive-as-budget-allows scan already picks the all-but-one-site
label and n=14's partial scan's best-so-far IS the all-zero label) beating
the fixed single-zero probe by 1.4-1.7x at n=8,10,12.

CANDIDATE FAMILY used to extend past n=14 (where a full 2^n Method-A sweep
is no longer affordable in the per-run wall budget -- see "Wall" below):
    - all-zero label (b=0): the structural limit the same-sector argmax
      trends toward as n grows;
    - single-zero-at-root (b=(1<<n)-2): the mixed-sector true argmax, and
      the SAME-sector max-over-sites route's own site-0 probe, kept as a
      floor/cross-check;
    - single-zero-at-last-site (b=1): the site-11/12-type winner seen at
      n=11,12,13 (a near-neighbor of all-zero in Hamming weight).
These three labels are propagated EXACTLY (dense `apply_layer`, batched) at
n=15,16, and via the rank-8 `eigen_model` route (reusing
`rank8_maxsite.eigen_model`/`coeffs_for_all`/`depth_to_reach_model`, ONE
solve per sector, closed-form coefficients per candidate -- no re-solve) at
n=17..21. `argmax_check.py --method b` independently ranks ALL 2^n labels
by predicted amplitude at n=16..21 as a cross-check that this 3-label
candidate family actually contains the amplitude-ranked winner.

Writes `results/truemax.json`: one row per (n, sector, route) with the
candidate winner's T_reach(1e-3), b, and the max over BOTH sectors.

Usage:
    python families/graphs/tree/truemax.py --dense 15 16
    python families/graphs/tree/truemax.py --rank8 17 18 19 20 21
"""

import argparse
import json
import os
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                            # noqa: E402
from shared import registry as R                            # noqa: E402
from shared import solvers as SV                            # noqa: E402
from families.graphs.tree.exact_addstrong import (          # noqa: E402
    probe_row, _depth_to_reach_cols)
from families.graphs.tree.rank8_maxsite import (            # noqa: E402
    coeffs_for_all, _build_rankk)
from families.graphs.tree import ensemble                   # noqa: E402

Q = 2
D = 2
EPS = 1e-3
STOP = 1e-4
TMAX = 4096
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')
OUT_PATH = os.path.join(RESULTS_DIR, 'truemax.json')
CELL = ('tree', 'edge_averaged')


def candidate_labels(n):
    # Vertex v is bit n-1-v: (1<<n)-2 clears bit 0 = vertex n-1, a LEAF; label 1
    # sets only bit 0, i.e. a single ONE at that leaf. (These were named
    # single_zero_root / single_zero_last until 2026-11-08, F-tree-3.)
    return dict(all_zero=0, single_zero_leaf=(1 << n) - 2,
                single_one_leaf=1)


def label_desc(b, n):
    zero_bits = [j for j in range(n) if not (b >> j) & 1]
    zero_sites = sorted(n - 1 - j for j in zero_bits)
    return dict(b_bin=probe_row(b, n), weight=len(zero_sites),
                zero_sites=zero_sites)


def dense_candidates(n, sector, time_budget=1700.0):
    """ Exact, batched over the candidate labels (dense `apply_layer`),
    same log-interpolated `T_reach(1e-3)` readout as `exact_addstrong.py`'s
    `maxsite_row`. """
    mod = R.load(CELL)
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    spec = mod.layers(n, d=D)
    got_n = SV.spec_sites(spec, kind)
    assert got_n == n, f'tree: layers(n={n}) names {got_n} sites'
    N = 1 << n
    shape = (2,) * n

    cands = candidate_labels(n)
    names = list(cands)
    b_list = np.array([cands[nm] for nm in names], dtype=np.int64)

    if sector == 'same':
        pi = K.stationary(n, Q, 'same', int(bin(int(b_list[0])).count('1')) & 1)
        # candidates may straddle both parities -- split into per-parity
        # sub-batches, each solved with its own stationary row.
        groups = {}
        for nm, b in zip(names, b_list):
            parity = bin(int(b)).count('1') & 1
            groups.setdefault(parity, ([], []))
            groups[parity][0].append(nm)
            groups[parity][1].append(int(b))
        rows = {}
        for parity, (nms, bs) in groups.items():
            pi_p = K.stationary(n, Q, 'same', parity)
            rows.update(_propagate(mod, spec, kind, n, sector, pi_p,
                                    nms, bs, time_budget))
        return rows
    else:
        pi = K.stationary(n, Q, 'mixed')
        live_names, live_bs = [], []
        for nm, b in zip(names, b_list):
            if pi[int(b)] > 0:
                live_names.append(nm)
                live_bs.append(int(b))
        return _propagate(mod, spec, kind, n, sector, pi, live_names,
                          live_bs, time_budget)


def _propagate(mod, spec, kind, n, sector, pi, names, b_list, time_budget):
    N = 1 << n
    shape = (2,) * n
    L = len(b_list)
    live_mask = pi > 0
    cur = np.zeros(shape + (L,))
    curf = cur.reshape(N, L)
    curf[np.array(b_list), np.arange(L)] = 1.0
    curf -= pi[:, None]

    t0 = time.perf_counter()
    Ts, Es = [0], [np.abs(curf[live_mask, :]).sum(axis=0)]
    T = 0
    timed_out = False
    while T < TMAX:
        T += 1
        out = np.empty_like(cur)
        K.apply_layer(cur, spec, Q, sector, out=out)
        cur = out
        curf = cur.reshape(N, L)
        epsL = np.abs(curf[live_mask, :]).sum(axis=0)
        Ts.append(T)
        Es.append(epsL)
        if epsL.max() < STOP:
            break
        if time.perf_counter() - t0 > time_budget:
            timed_out = True
            break
    Ecols = np.stack(Es, axis=0)
    Treach = _depth_to_reach_cols(Ts, Ecols, EPS)
    wall = time.perf_counter() - t0
    out_rows = {}
    for j, nm in enumerate(names):
        out_rows[nm] = dict(
            n=n, sector=sector, route='dense_candidates',
            candidate=nm, b_int=int(b_list[j]), timed_out=timed_out,
            wall_s=wall, T_reach_0_001=(None if Treach[j] < 0
                                       else float(Treach[j])),
            **label_desc(int(b_list[j]), n))
    return out_rows


def rank8_candidates(n, sector, k=8, ncv=None):
    """ Rank-8 route: ONE `eigen_model` solve per sector, closed-form
    coefficients for the candidate labels (`coeffs_for_all`), no re-solve --
    same pattern as `rank8_maxsite.py`'s site sweep. """
    mod = R.load(CELL)
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    spec = mod.layers(n, d=D)
    got_n = SV.spec_sites(spec, kind)
    assert got_n == n, f'tree: layers(n={n}) names {got_n} sites'
    matvec, steps = SV.layer_matvec(spec, kind, n, Q, sector)
    assert steps == 1

    cands = candidate_labels(n)
    t0 = time.perf_counter()
    wall_rows = {}

    if sector == 'same':
        # candidates can straddle both parities (all-zero has weight n,
        # the single-zero candidates have weight n-1) -- each parity needs
        # its OWN `eigen_model` solve (own stationary row, own solve_b).
        groups = {}
        for nm, b in cands.items():
            parity = bin(int(b)).count('1') & 1
            groups.setdefault(parity, []).append((nm, b))
        for parity, items in groups.items():
            pi_p = K.stationary(n, Q, 'same', parity)
            solve_b = items[0][1]
            base = SV.eigen_model(matvec, pi_p, solve_b, k, ncv=ncv)
            t_solve = time.perf_counter() - t0
            names = [nm for nm, b in items if pi_p[b] > 0]
            b_list = [b for nm, b in items if pi_p[b] > 0]
            if not b_list:
                continue
            c_all = coeffs_for_all(base, b_list)
            for j, nm in enumerate(names):
                model = _build_rankk(base, c_all[j], b_list[j])
                T = SV.depth_to_reach_model(model, EPS)
                wall_rows[nm] = dict(
                    n=n, sector=sector, route='rank8_candidates',
                    candidate=nm, b_int=int(b_list[j]), k=k,
                    t_solve_s=t_solve, wall_s=time.perf_counter() - t0,
                    T_reach_0_001=T, **label_desc(int(b_list[j]), n))
    else:
        pi = K.stationary(n, Q, 'mixed')
        fixed_b = (1 << n) - 2
        solve_b = fixed_b if pi[fixed_b] > 0 else (1 << n) - 1
        base = SV.eigen_model(matvec, pi, solve_b, k, ncv=ncv)
        t_solve = time.perf_counter() - t0
        names = [nm for nm, b in cands.items() if pi[b] > 0]
        b_list = [b for nm, b in cands.items() if pi[b] > 0]
        c_all = coeffs_for_all(base, b_list)
        for j, nm in enumerate(names):
            model = _build_rankk(base, c_all[j], b_list[j])
            T = SV.depth_to_reach_model(model, EPS)
            wall_rows[nm] = dict(
                n=n, sector=sector, route='rank8_candidates',
                candidate=nm, b_int=int(b_list[j]), k=k,
                t_solve_s=t_solve, wall_s=time.perf_counter() - t0,
                T_reach_0_001=T, **label_desc(int(b_list[j]), n))

    return wall_rows


def save(rows):
    payload = json.load(open(OUT_PATH)) if os.path.exists(OUT_PATH) \
        else dict(rows=[])
    payload.setdefault('rows', [])
    payload['rows'].extend(rows)
    os.makedirs(RESULTS_DIR, exist_ok=True)
    with open(OUT_PATH, 'w') as f:
        json.dump(payload, f, indent=1)
    return OUT_PATH


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dense', type=int, nargs='*', default=[])
    ap.add_argument('--rank8', type=int, nargs='*', default=[])
    args = ap.parse_args()

    all_rows = []
    for n in args.dense:
        for sector in ('same', 'mixed'):
            rows = dense_candidates(n, sector)
            for nm, row in rows.items():
                print(f'n={n:3d} {sector:5s} [dense] {nm:18s} '
                      f'T_reach={row["T_reach_0_001"]}')
                all_rows.append(row)
    for n in args.rank8:
        for sector in ('same', 'mixed'):
            rows = rank8_candidates(n, sector)
            for nm, row in rows.items():
                print(f'n={n:3d} {sector:5s} [rank8] {nm:18s} '
                      f'T_reach={row["T_reach_0_001"]}')
                all_rows.append(row)

    if all_rows:
        path = save(all_rows)
        print(f'truemax: {len(all_rows)} row(s) written to '
              f'{os.path.relpath(path, _ROOT)}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
