#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact (no eigen-truncation) `additive_strong` depth-to-reach for
`graphs/tree`, `d=2` (binary), `n = 4..16`, MAX OVER SINGLE-ZERO SITES.

Adapted from `families/graphs/random_regular/exact_addstrong.py`'s
`--maxsite-job` machinery: propagate the deviation row `w_T = (K^T)^T
(delta_b - pi)` layer by layer with `shared.kernels.apply_layer` (via
`shared.solvers.layer_matvec`, built from this family's DECLARED
`LAYER_RULE` and layer spec), reading `eps(T) = sum_a |w_T(a)|` at every `T`.

NO SEED.  Unlike `random_regular`, this family names one canonical,
deterministic graph at each `n` (`ensemble.py`'s BFS-fill construction) --
so unlike `random_regular`'s driver, there is no seed loop and no
per-`(n, seed)` job file; one job per `n` covers the whole family.

QUERY ROWS: EVERY SINGLE-ZERO LABEL, BATCHED.  This family is NOT
vertex-transitive (`ensemble.py`'s module docstring): root, internal and
leaf sites are structurally different, so which site the query probe sits
on matters. Rather than a fixed default probe plus a separate site sweep
(random_regular's two-track approach), this driver goes straight to the
max-over-sites route for every `n`: the `n` single-zero deviation rows
`b_site(k) = ((1<<n)-1) ^ (1<<k)` for `k = 0..n-1`, propagated TOGETHER as a
trailing batch axis through `shared.kernels.apply_layer` (same pattern as
`random_regular.exact_addstrong.maxsite_row` and
`families/graphs/argmax_check.py`'s Method A). Every single-zero label has
the same popcount (`n-1`), hence the same `same`-sector parity and the same
stationary row `pi` -- one `pi` serves the whole batch in both sectors.

RECORDED PER SITE: `T_reach`, and the site's ROLE (root / internal / leaf)
and DEPTH from `ensemble.site_roles`, so the max-over-sites number carries
not just an index but a structural label of what kind of site attained it.

COST.  `O(T_reach * n * 2^n)` per `(n, sector)` -- the wall is `2^n`
memory/time, not the mixture (linear in `n-1` edges), matching
`hypercube`/`cayley`/`random_regular`. `n=16` expected ~1-2 min per sector
per the task brief.

Usage:
    python families/graphs/tree/exact_addstrong.py --n 4 6 8 10 12 14 16
    python families/graphs/tree/exact_addstrong.py --maxsite-job --n 16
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

from shared import kernels as K                          # noqa: E402
from shared import registry as R                          # noqa: E402
from shared import solvers as SV                          # noqa: E402

Q = 2
D = 2
NS = tuple(range(4, 17))
EPS = 1e-3
STOP = 1e-4
TMAX = 4096
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')
MAXSITE_JOB_DIR = os.path.join(RESULTS_DIR, 'exact_maxsite')
MAXSITE_PATH = os.path.join(RESULTS_DIR, 'exact_addstrong_maxsite.json')

CELL = ('tree', 'edge_averaged')


def probe_row(b, n):
    return format(b, f'0{n}b')


def single_zero_label(n, site):
    """ `b_site(k) = ((1<<n)-1) ^ (1<<k)`, the label with exactly bit `k`
    clear. Same convention as `random_regular.exact_addstrong`. Bit `k` is
    graph VERTEX `n-1-k` (`shared/orbits.py` BIT CONVENTION), so `site` here
    is a bit index; per-site rows carry the vertex separately (F-tree-3). """
    return ((1 << n) - 1) ^ (1 << site)


def _depth_to_reach_cols(Tarr, Ecols, target):
    """ `SV.depth_to_reach`'s log-interpolated readout, applied per COLUMN of
    `Ecols` (shape `(len(Tarr), L)`) -- identical to
    `random_regular.exact_addstrong._depth_to_reach_cols`, duplicated here
    (not imported cross-family) since this family owns its own driver file.
    """
    Tarr = np.asarray(Tarr, float)
    L = Ecols.shape[1]
    out = np.full(L, -1.0)
    below = Ecols <= target
    for j in range(L):
        idx = np.flatnonzero(below[:, j])
        if idx.size == 0:
            continue
        i = int(idx[0])
        if i == 0:
            out[j] = float(Tarr[0])
            continue
        lo, hi = float(Ecols[i - 1, j]), float(Ecols[i, j])
        if lo <= 0.0 or hi <= 0.0:
            out[j] = float(Tarr[i])
            continue
        f = (np.log(lo) - np.log(target))/(np.log(lo) - np.log(hi))
        out[j] = float(Tarr[i - 1] + f*(Tarr[i] - Tarr[i - 1]))
    return out


def maxsite_row(mod, n, sector, tmax=TMAX, time_budget=580.0):
    """ MAX-OVER-SITES `T_reach(1e-3)`, batched over all `n` single-zero
    sites at once. See module docstring; mirrors
    `random_regular.exact_addstrong.maxsite_row` with the seed removed and
    per-site ROLE/DEPTH annotations added from `ensemble.site_roles`. """
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    spec = mod.layers(n, d=D)
    got_n = SV.spec_sites(spec, kind)
    assert got_n == n, f'tree: layers(n={n}) names {got_n} sites'
    N = 1 << n
    shape = (2,) * n
    if sector == 'same':
        parity = (n - 1) & 1          # every single-zero label has weight n-1
        pi = K.stationary(n, Q, 'same', parity)
    else:
        pi = K.stationary(n, Q, 'mixed')
    b_list = np.array([single_zero_label(n, site) for site in range(n)],
                      dtype=np.int64)
    assert np.all(pi[b_list] > 0), (
        f'tree n={n} {sector}: a single-zero label is not live')
    L = n
    live_mask = pi > 0

    cur = np.zeros(shape + (L,))
    curf = cur.reshape(N, L)
    curf[b_list, np.arange(L)] = 1.0
    curf -= pi[:, None]

    t0 = time.perf_counter()
    Ts, Es = [0], [np.abs(curf[live_mask, :]).sum(axis=0)]
    T = 0
    timed_out = False
    while T < tmax:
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
    wall = time.perf_counter() - t0

    Ecols = np.stack(Es, axis=0)          # (len(Ts), L)
    Treach = _depth_to_reach_cols(Ts, Ecols, EPS)
    roles = mod.site_roles(n, d=D)
    per_site = [dict(site=site, vertex=n - 1 - site,
                     b_int=int(b_list[site]),
                     b=probe_row(int(b_list[site]), n),
                     role=roles[n - 1 - site]['role'],
                     depth=roles[n - 1 - site]['depth'],
                     T_reach_0_001=(None if Treach[site] < 0
                                    else float(Treach[site])),
                     eps_final=float(Ecols[-1, site]))
               for site in range(L)]
    reached = [r for r in per_site if r['T_reach_0_001'] is not None]
    if reached:
        argmax = max(reached, key=lambda r: r['T_reach_0_001'])
        max_over_sites = argmax['T_reach_0_001']
        argmax_site = argmax['site']
        argmax_vertex = argmax['vertex']
        argmax_role = argmax['role']
        argmax_depth = argmax['depth']
    else:
        max_over_sites = None
        argmax_site = None
        argmax_vertex = None
        argmax_role = None
        argmax_depth = None
    site0 = per_site[0]['T_reach_0_001']       # bit 0 == vertex n-1, a LEAF

    return dict(
        n=n, d=D, sector=sector, eps=EPS,
        route='dense_2n_maxsite', timed_out=timed_out, wall_s=wall,
        T_final=int(Ts[-1]), eps_final_max=float(Ecols[-1, :].max()),
        T_reach_site0=site0,
        T_reach_max_over_sites=max_over_sites,
        argmax_site=argmax_site, argmax_vertex=argmax_vertex,
        argmax_role=argmax_role,
        argmax_depth=argmax_depth,
        spread=(None if site0 is None or max_over_sites is None
               else max_over_sites - site0),
        per_site=per_site)


def run_maxsite_job(n):
    """ ONE `n` job, both sectors, writing its OWN file under
    `MAXSITE_JOB_DIR` (`n<n>.json`) -- safe for concurrent processes, same
    pattern as `random_regular.exact_addstrong.run_maxsite_job` minus the
    seed. """
    os.makedirs(MAXSITE_JOB_DIR, exist_ok=True)
    mod = R.load(CELL)
    info = mod.instance_info(n, d=D)
    rows = []
    for sector in ('same', 'mixed'):
        row = maxsite_row(mod, n, sector)
        row['instance_info'] = info
        rows.append(row)
        print(f'maxsite-job n={n:3d} {sector:5s} '
              f'site0={row["T_reach_site0"]!r} '
              f'max_over_sites={row["T_reach_max_over_sites"]!r} '
              f'argmax_site={row["argmax_site"]} ({row["argmax_role"]}, '
              f'depth={row["argmax_depth"]}) '
              f'wall={row["wall_s"]:.1f}s'
              + (' TIMED OUT' if row['timed_out'] else ''))
    out_path = os.path.join(MAXSITE_JOB_DIR, f'n{n}.json')
    with open(out_path, 'w') as f:
        json.dump(dict(n=n, rows=rows), f, indent=1)
    print(f'wrote {out_path}')
    return 0


def merge():
    """ Rebuild `results/exact_addstrong_maxsite.json` from every file under
    `results/exact_maxsite/` -- idempotent, same schema
    `random_regular.exact_addstrong._save_maxsite` writes minus `seed`. """
    import glob
    files = sorted(glob.glob(os.path.join(MAXSITE_JOB_DIR, '*.json')))
    rows = []
    for fp in files:
        with open(fp) as f:
            payload = json.load(f)
        rows.extend(payload['rows'])
    key = lambda r: (r['n'], r['sector'])
    have = {}
    dedup = []
    for r in rows:
        k = key(r)
        if k in have:
            dedup[have[k]] = r
        else:
            have[k] = len(dedup)
            dedup.append(r)
    dedup.sort(key=key)
    out = dict(
        generated_by='families/graphs/tree/exact_addstrong.py --merge',
        route='dense_2n_maxsite', eps=EPS, q=Q, d=D,
        n_files_merged=len(files), rows=dedup)
    with open(MAXSITE_PATH, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'merged {len(files)} files, {len(dedup)} rows -> {MAXSITE_PATH}')
    return MAXSITE_PATH


def run_serial(ns):
    os.makedirs(RESULTS_DIR, exist_ok=True)
    mod = R.load(CELL)
    rows = []
    for n in ns:
        info = mod.instance_info(n, d=D)
        for sector in ('same', 'mixed'):
            row = maxsite_row(mod, n, sector)
            row['instance_info'] = info
            rows.append(row)
            print(f'n={n:3d} {sector:5s} '
                  f'site0={row["T_reach_site0"]!r} '
                  f'max_over_sites={row["T_reach_max_over_sites"]!r} '
                  f'argmax_site={row["argmax_site"]} ({row["argmax_role"]}, '
                  f'depth={row["argmax_depth"]}) '
                  f'wall={row["wall_s"]:.1f}s')
    out = dict(
        generated_by='families/graphs/tree/exact_addstrong.py',
        q=Q, d=D, eps=EPS, route='dense_2n_maxsite',
        eps_unit='sum_a |w_T(a)| = 2*TVD',
        rows=rows)
    with open(MAXSITE_PATH, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'wrote {MAXSITE_PATH}')
    return 0


def _parse_args():
    ap = argparse.ArgumentParser()
    ap.add_argument('--maxsite-job', action='store_true',
                    help='single --n job, both sectors, writing its own '
                         'file under results/exact_maxsite/ (safe for '
                         'concurrent processes)')
    ap.add_argument('--merge', action='store_true',
                    help='rebuild exact_addstrong_maxsite.json from '
                         'results/exact_maxsite/*.json and exit')
    ap.add_argument('--n', type=int, nargs='*', default=None)
    return ap.parse_args()


if __name__ == '__main__':
    args = _parse_args()
    if args.merge:
        raise SystemExit(0 if merge() else 1)
    if args.maxsite_job:
        assert args.n and len(args.n) == 1, '--maxsite-job needs one --n'
        raise SystemExit(run_maxsite_job(args.n[0]))
    raise SystemExit(run_serial(args.n if args.n else list(NS)))
