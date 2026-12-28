#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact (no eigen-truncation) `additive_strong` depth-to-reach for
`graphs/random_regular`, `d=3`, seeds `0, 1, 2, 3`, `n = 6, 8, 10, 12, 14, 16`.

Mirrors `families/graphs/hypercube/exact_addstrong.py`: propagate the
deviation row `w_T = (K^T)^T (delta_b - pi)` layer by layer with
`shared.kernels.apply_layer` (via `shared.solvers.layer_matvec`, built from
this family's DECLARED `LAYER_RULE` and layer spec -- no second copy of a
layer rule), and read `eps(T) = sum_a |w_T(a)|` (`= 2*TVD`) at every `T` via
`shared.solvers.exact_l1_curve`, with `T_reach(eps=1e-3)` off the curve via
`shared.solvers.depth_to_reach` -- the SAME interpolation the rank-r route
uses, so a difference between the two numbers is not an artefact of two
interpolation rules.

WHY THIS FAMILY NEEDS ITS OWN DRIVER, NOT A GENERIC ONE.  Every other
`graphs/*` family names one canonical graph at each `n`; `layers(n)` alone
selects it.  `graphs/random_regular` names an INSTANCE, keyed by `(d, seed)`
(`families/graphs/random_regular/ensemble.py`'s module docstring), so this
driver loops seeds explicitly and every row records its own `seed` -- a
number from this family is not reproducible without it.

QUERY ROW.  `b = (1<<n) - 2`, the rank-r driver's fixed probe
(`families/graphs/lps/rank_r_sweep_local.py`'s `run_one`) -- the single-zero
label with bit 0 clear. Also swept: EVERY single-zero label `b_site(k) =
((1<<n)-1) ^ (1<<k)` for `k = 0, ..., n-1` (`b_site(0)` is exactly the default
probe), but only at `n <= 12` -- this family is NOT vertex-transitive
(unlike every other `graphs/*` family but `lps`'s general instances), so
different bit positions are genuinely inequivalent and the choice of site
matters; the site-sweep records how much.

COST.  `O(T_reach * n * 2^n)` per `(n, seed, sector)` -- the wall is `2^n`
memory/time, not the mixture (linear in `n*d/2` edges), matching
`hypercube`/`cayley`. `n=16` is ~5s per `(seed, sector)`, per the hypercube
script's own note; `n=6..16` x 4 seeds x 2 sectors is the bulk of the wall
here. Not attempted past `n=16` for the same reason `hypercube` stops there.
"""

import argparse
import json
import os
import sys
import time

import networkx as nx
import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                         # noqa: E402
from shared import registry as R                        # noqa: E402
from shared import solvers as SV                        # noqa: E402

Q = 2
D = 3
SEEDS = (0, 1, 2, 3)
NS = (6, 8, 10, 12, 14, 16)
SITE_SWEEP_NS = (6, 8, 10, 12)                # "at n <= 12 only" per handover
EPS = 1e-3
STOP = 1e-4
TMAX = 4096
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')
MAXSITE_PATH = os.path.join(RESULTS_DIR, 'exact_addstrong_maxsite.json')

CELL = ('random_regular', 'edge_averaged')


def probe_row(b, n):
    return format(b, f'0{n}b')


def single_zero_label(n, site):
    """ `b_site(k) = ((1<<n)-1) ^ (1<<k)`, the label with exactly bit `k`
    clear. `site=0` reproduces the fixed probe `(1<<n)-2` exactly. """
    return ((1 << n) - 1) ^ (1 << site)


def _matvec_and_pi(mod, n, seed, sector, b):
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    spec = mod.layers(n, d=D, seed=seed)
    got_n = SV.spec_sites(spec, kind)
    assert got_n == n, f'random_regular: layers(n={n}) names {got_n} sites'
    matvec, steps = SV.layer_matvec(spec, kind, n, Q, sector)
    assert steps == 1, f'random_regular: expected one layer per call, got {steps}'
    if sector == 'same':
        pi = K.stationary(n, Q, 'same', int(bin(b).count('1')) & 1)
    else:
        pi = K.stationary(n, Q, 'mixed')
        if pi[b] <= 0:
            b = (1 << n) - 1
    assert pi[b] > 0, f'random_regular n={n} {sector}: query row b={b} is not live'
    return matvec, pi, b


def exact_row(mod, n, seed, sector, b, tag):
    matvec, pi, b_live = _matvec_and_pi(mod, n, seed, sector, b)
    t0 = time.perf_counter()
    T, E = SV.exact_l1_curve(matvec, pi, b_live, TMAX, stop=STOP)
    wall = time.perf_counter() - t0
    reached = float(E[-1]) < EPS
    T_reach = SV.depth_to_reach(T, E, EPS) if reached else None

    sparse = {}
    for i in range(0, len(T), 10):
        sparse[str(int(T[i]))] = float(E[i])
    cross = np.flatnonzero(E <= EPS)
    if cross.size:
        i = int(cross[0])
        for j in (i - 1, i):
            if 0 <= j < len(T):
                sparse[str(int(T[j]))] = float(E[j])

    return dict(
        family='graphs/random_regular', n=n, d=D, seed=seed, sector=sector,
        b=probe_row(b_live, n), b_int=int(b_live), tag=tag,
        T_reach_0_001=T_reach,
        eps_curve=dict(sorted(sparse.items(), key=lambda kv: int(kv[0]))),
        eps_final=float(E[-1]), T_final=int(T[-1]), reached_eps=reached,
        route='dense_2n_deviation', wall_s=wall)


def _depth_to_reach_cols(Tarr, Ecols, target):
    """ `SV.depth_to_reach`'s log-interpolated readout, applied per COLUMN of
    `Ecols` (shape `(len(Tarr), L)`) instead of once -- same formula, batched,
    so the maxsite route's `T_reach` is not a coarser (integer-only) readout
    than the fixed-probe route's. Returns a length-`L` array with `-1` where
    the column never reaches `target` inside `Tarr`. """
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


def maxsite_row(mod, n, seed, sector, tmax=TMAX, time_budget=580.0):
    """ MAX-OVER-SITES `T_reach(1e-3)`, batched: propagate the `n` single-zero
    deviation rows (one per site, `single_zero_label(n, site)` for
    `site = 0..n-1`) TOGETHER as a trailing batch axis through
    `shared.kernels.apply_layer` (pattern mirrored from
    `families/graphs/argmax_check.py`'s `method_a`: the applier already
    supports a batch axis, so this is the SAME layer rule call as the
    single-column route, not a second copy of it).

    Every single-zero label has the SAME popcount (`n - 1`), hence the SAME
    `same`-sector parity and the SAME stationary row `pi` -- one `pi` serves
    the whole batch in both sectors, unlike a generic label sweep.

    COST: `O(T_reach * n * 2^n)` for the WHOLE batch (`n` columns), i.e. the
    same total work as calling `exact_row` once per site -- batching saves
    Python-level overhead, not asymptotic work. `n = 16`'s worst single-column
    wall (`~9s`, mixed sector, per `results/exact_addstrong.json`) times `n =
    16` columns is `~150s`; a `time_budget` guard stops a runaway seed short
    of the 600s process cap instead of timing out mid-write.
    """
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    spec = mod.layers(n, d=D, seed=seed)
    got_n = SV.spec_sites(spec, kind)
    assert got_n == n, f'random_regular: layers(n={n}) names {got_n} sites'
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
        f'random_regular n={n} {sector}: a single-zero label is not live')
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
    per_site = [dict(site=site, b_int=int(b_list[site]),
                     b=probe_row(int(b_list[site]), n),
                     T_reach_0_001=(None if Treach[site] < 0
                                    else float(Treach[site])),
                     eps_final=float(Ecols[-1, site]))
               for site in range(L)]
    reached = [r for r in per_site if r['T_reach_0_001'] is not None]
    if reached:
        argmax = max(reached, key=lambda r: r['T_reach_0_001'])
        max_over_sites = argmax['T_reach_0_001']
        argmax_site = argmax['site']
    else:
        max_over_sites = None
        argmax_site = None
    site0 = per_site[0]['T_reach_0_001']       # site 0 == the fixed probe

    return dict(
        n=n, d=D, seed=seed, sector=sector, eps=EPS,
        route='dense_2n_maxsite', timed_out=timed_out, wall_s=wall,
        T_final=int(Ts[-1]), eps_final_max=float(Ecols[-1, :].max()),
        T_reach_site0=site0,
        T_reach_max_over_sites=max_over_sites,
        argmax_site=argmax_site,
        spread=(None if site0 is None or max_over_sites is None
               else max_over_sites - site0),
        per_site=per_site)


def _save_maxsite(rows):
    payload = (json.load(open(MAXSITE_PATH)) if os.path.exists(MAXSITE_PATH)
              else dict(rows=[]))
    payload.setdefault('rows', [])
    # key on (n, seed, sector): a re-run of the same triple replaces its row
    # instead of duplicating it.
    key = lambda r: (r['n'], r['seed'], r['sector'])
    have = {key(r): i for i, r in enumerate(payload['rows'])}
    for r in rows:
        k = key(r)
        if k in have:
            payload['rows'][have[k]] = r
        else:
            have[k] = len(payload['rows'])
            payload['rows'].append(r)
    payload['generated_by'] = 'families/graphs/random_regular/exact_addstrong.py --maxsite'
    payload['route'] = 'dense_2n_maxsite'
    payload['eps'] = EPS
    payload['q'], payload['d'] = Q, D
    with open(MAXSITE_PATH, 'w') as f:
        json.dump(payload, f, indent=1)
    return MAXSITE_PATH


def run_maxsite(ns, seeds):
    mod = R.load(CELL)
    rows = []
    for n in ns:
        for seed in seeds:
            info = mod.instance_info(n, d=D, seed=seed)
            for sector in ('same', 'mixed'):
                row = maxsite_row(mod, n, seed, sector)
                row['instance_info'] = info
                rows.append(row)
                print(f'maxsite n={n:3d} seed={seed} {sector:5s} '
                      f'site0={row["T_reach_site0"]!r} '
                      f'max_over_sites={row["T_reach_max_over_sites"]!r} '
                      f'argmax_site={row["argmax_site"]} '
                      f'wall={row["wall_s"]:.1f}s'
                      + (' TIMED OUT' if row['timed_out'] else ''))
                path = _save_maxsite(rows)
    print(f'wrote {path}')
    return 0


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)
    mod = R.load(CELL)

    rows = []
    for n in NS:
        for seed in SEEDS:
            info = mod.instance_info(n, d=D, seed=seed)
            for sector in ('same', 'mixed'):
                b = (1 << n) - 2
                row = exact_row(mod, n, seed, sector, b, tag='fixed_probe_site0')
                row['instance_info'] = info
                rows.append(row)
                print(f'n={n:3d} seed={seed} {sector:5s} '
                      f'T_reach(1e-3)={row["T_reach_0_001"]} '
                      f'wall={row["wall_s"]:.3f}s  girth={info["girth"]} '
                      f'gap={D - info["second_largest_abs_eigenvalue"]:.3f}')

    site_rows = []
    for n in SITE_SWEEP_NS:
        for seed in SEEDS:
            info = mod.instance_info(n, d=D, seed=seed)
            for sector in ('same', 'mixed'):
                # SAME single-zero-label set the old per-site loop built
                # (`single_zero_label(n, site)` for site=0..n-1), propagated
                # as one batch call instead of `n` serial `exact_row` calls
                # -- F-rr-speed-1, measured 4.2x at n=12 mixed (4.748s ->
                # 1.130s), same operator, same `SV.depth_to_reach`
                # log-interpolation formula (`_depth_to_reach_cols` applies
                # it per column), no change to any T_reach value.
                row = maxsite_row(mod, n, seed, sector)
                site0 = row['T_reach_site0']
                max_over_sites = row['T_reach_max_over_sites']
                site_rows.append(dict(
                    n=n, d=D, seed=seed, sector=sector,
                    T_reach_site0=site0,
                    T_reach_max_over_sites=max_over_sites,
                    spread=row['spread'],
                    per_site=row['per_site'], instance_info=info))
                print(f'site-sweep n={n:3d} seed={seed} {sector:5s} '
                      f'site0={site0} max_over_sites={max_over_sites}')

    out = dict(
        generated_by='families/graphs/random_regular/exact_addstrong.py',
        networkx_version=nx.__version__,
        q=Q, d=D, seeds=list(SEEDS), eps=EPS, route='dense_2n_deviation',
        eps_unit='sum_a |w_T(a)| = 2*TVD (same convention as '
                 'families/graphs/lps/rank_r_sweep_local.py)',
        b_rule='(1<<n) - 2, the rank-r driver\'s fixed probe row = '
               'single_zero_label(n, site=0)',
        rows=rows,
        site_sweep_note='at n <= 12 only: the single-zero label at every '
                        'site, both sectors, comparing max over sites to '
                        'the site-0 (fixed-probe) value, since this family '
                        'is not vertex-transitive and different sites are '
                        'genuinely inequivalent',
        site_sweep=site_rows)
    out_path = os.path.join(RESULTS_DIR, 'exact_addstrong.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'wrote {out_path}')
    return 0


MAXSITE_JOB_DIR = os.path.join(RESULTS_DIR, 'exact_maxsite')


def run_maxsite_job(n, seed):
    """ ONE (n, seed) job, both sectors, writing its OWN file under
    `MAXSITE_JOB_DIR` (`n<n>_seed<seed>.json`) -- unlike `run_maxsite`'s
    `_save_maxsite`, which read-modify-writes the single shared
    `exact_addstrong_maxsite.json` and is therefore UNSAFE for concurrent
    processes (a race on that read-modify-write would drop rows). Intended
    caller: `run_seeds.py`'s parallel driver, one process per (n, seed). A
    later merge step folds every file in `MAXSITE_JOB_DIR` back into
    `exact_addstrong_maxsite.json` (same schema `_save_maxsite` writes, so
    existing consumers of that file need no change).

    `D != 3` (module-global, set from `--d` in `__main__` before this is
    called): writes to a SEPARATE per-degree directory
    (`results/exact_maxsite_d<D>/`), never `MAXSITE_JOB_DIR` -- that
    directory is glob-merged whole by `run_seeds.py --merge` into the
    shared, d=3-only `exact_addstrong_maxsite.json` (keyed by `(n, seed,
    sector)`, no `d` in the key), so a d=4/5 file landing there would
    silently collide with a same-`(n,seed)` d=3 row. """
    job_dir = MAXSITE_JOB_DIR if D == 3 else os.path.join(
        RESULTS_DIR, f'exact_maxsite_d{D}')
    os.makedirs(job_dir, exist_ok=True)
    mod = R.load(CELL)
    info = mod.instance_info(n, d=D, seed=seed)
    rows = []
    for sector in ('same', 'mixed'):
        row = maxsite_row(mod, n, seed, sector)
        row['instance_info'] = info
        rows.append(row)
        print(f'maxsite-job n={n:3d} d={D} seed={seed} {sector:5s} '
              f'site0={row["T_reach_site0"]!r} '
              f'max_over_sites={row["T_reach_max_over_sites"]!r} '
              f'argmax_site={row["argmax_site"]} '
              f'attempts={info["attempts"]} '
              f'wall={row["wall_s"]:.1f}s'
              + (' TIMED OUT' if row['timed_out'] else ''))
    out_path = os.path.join(job_dir, f'n{n}_seed{seed}.json')
    with open(out_path, 'w') as f:
        json.dump(dict(n=n, d=D, seed=seed, rows=rows), f, indent=1)
    print(f'wrote {out_path}')
    return 0


def _parse_args():
    ap = argparse.ArgumentParser()
    ap.add_argument('--maxsite', action='store_true',
                    help='max-over-sites route (dense_2n_maxsite) instead of '
                         'the default fixed-probe + n<=12 site-sweep run')
    ap.add_argument('--maxsite-job', action='store_true',
                    help='single (--n, --seed) maxsite job, both sectors, '
                         'writing its own file under results/exact_maxsite/ '
                         '(safe for concurrent processes) -- for '
                         'run_seeds.py')
    ap.add_argument('--n', type=int, nargs='*', default=None,
                    help='--maxsite: restrict to these n (default 6..16 '
                         'even). --maxsite-job: exactly one n')
    ap.add_argument('--seed', type=int, nargs='*', default=None,
                    help='--maxsite: restrict to these seeds (default '
                         '0..3). --maxsite-job: exactly one seed')
    ap.add_argument('--d', type=int, default=None,
                    help='graph degree, default 3 (module-level D). '
                         'Overrides the module-global D used by every '
                         'route below it was read at call time, not bound '
                         'at def time -- same pattern as ensemble.py\'s '
                         'DEFAULT_D). n*d must stay even.')
    return ap.parse_args()


if __name__ == '__main__':
    args = _parse_args()
    if args.d is not None:
        D = args.d
    if args.maxsite_job:
        assert args.n and len(args.n) == 1, '--maxsite-job needs one --n'
        assert args.seed and len(args.seed) == 1, (
            '--maxsite-job needs one --seed')
        raise SystemExit(run_maxsite_job(args.n[0], args.seed[0]))
    if args.maxsite:
        os.makedirs(RESULTS_DIR, exist_ok=True)
        ns = args.n if args.n else list(NS)
        seeds = args.seed if args.seed else list(SEEDS)
        raise SystemExit(run_maxsite(ns, seeds))
    raise SystemExit(main())
