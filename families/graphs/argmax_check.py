#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Is the fixed probe `b = (1<<n) - 2` actually the argmax over labels for
`additive_strong`, per family?

Every additive_strong number on record for `hypercube`, `prism`, `cayley` and
`random_regular` comes from ONE query row, the rank-r driver's fixed probe
(`families/graphs/lps/rank_r_sweep_local.py`'s `run_one`) -- chosen because it
is convenient (never the mixed sector's absorbing all-ones label), not because
it was shown to maximise `TVD(K^T(b,.), pi)`.  On `path`/`cycle`/`complete`/
`lps` the true argmax IS a single-zero label (weight-1 Pauli) by a symmetry
argument in `theory/`; this script checks whether the same holds on the four
families that have never been checked.

TWO METHODS.

Method A (exact, `n` small enough that `2^n x 2^n` fits): propagate the FULL
deviation matrix at once -- every column `b` is `e_b - pi(b)` -- through the
family's own layer, in CHUNKS of `b` (chunk size controls peak memory, not
total work: the work is the same as running `exact_l1_curve` once per label).
`shared.kernels.apply_layer` already supports a trailing batch axis (`_spread`
only ever indexes the first two axes after `moveaxis`; anything trailing is
carried along), so this is the SAME applier `exact_l1_curve` uses, called on a
batch instead of a single column -- no second copy of the layer rule.  Same
sector needs two independent batches (the two parity blocks have different
stationary rows); mixed sector is one batch, `K.valid_rows` already excluding
the absorbing all-ones label.

`T_reach` per column is read at INTEGER granularity here (first `T` with
`eps <= 1e-3`), not log-interpolated like `shared.solvers.depth_to_reach` --
correct interpolation for `N` columns at once is a marginal refinement on a
question this script only needs to answer to a factor, not a digit, and every
comparison below is a ratio.

Method B (eigen readout, PATTERN 14): solve `shared.solvers.eigen_model` ONCE
(basis `W`, eigenvalues `lam` -- both independent of the query label), then get
every label's coefficient `c_r(b)` on eigenvector `r` in closed form instead of
resolving per label.  Derivation: `eigen_model` builds, for one query `b`,
`y0 = w0[live]/sqrt(pi[live])`, `w0 = e_b - pi`, `c = V.T @ y0`, and stores
`W[:, r] = sqrt(pi) * V[:, r]` (zero off the live block).  So `V[a,r] =
W[a,r]/sqrt(pi[a])` on live `a`, and

    c_r(b) = V[b,r]*(1 - pi[b])/sqrt(pi[b]) - sum_{a != b} V[a,r]*sqrt(pi[a])
           = W[b,r]/pi[b] - sum_a W[a,r]                      (all live a)
           = W[b,r]/pi[b] - s_r,     s_r := column-sum of W[:, r].

`s_r` is `k` scalars, computed once; `W[b,r]/pi[b]` is one elementwise divide
over ALL `b` at once.  So `c_r(.)` for every label costs `O(N k)`, not
`O(N)` eigen-solves.  The predicted amplitude of row `b` at the top cluster of
(near-)degenerate leading eigenvalues is

    amp(b) = | sum_{r in cluster} c_r(b) * norm_r |,
    norm_r := sum_{live a} max(W[a,r], 0)   ("positive-part" L1 norm of v_r),

dropping the common `lam_1^T` factor since only the ARGMAX over `b` is wanted.
This is `O(N k)` total, so it reaches `n = 16` where Method A cannot.

Usage:
    python families/graphs/argmax_check.py --family prism --n 10 --method a
    python families/graphs/argmax_check.py --family random_regular --n 16 \
        --seed 0 --method b
    python families/graphs/argmax_check.py --all     # the whole battery
"""

import argparse
import json
import os
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                          # noqa: E402
from shared import registry as R                          # noqa: E402
from shared import solvers as SV                          # noqa: E402

Q = 2
EPS = 1e-3
STOP = 1e-4
HERE = os.path.dirname(os.path.abspath(__file__))

CELLS = {
    'hypercube': ('hypercube', 'edge_averaged'),
    'prism': ('prism', 'edge_averaged'),
    'cayley': ('cayley', 'edge_averaged'),
    'random_regular': ('random_regular', 'edge_averaged'),
    'cycle': ('cycle', 'edge_averaged'),
    'path': ('path', 'edge_averaged'),
    'tree': ('tree', 'edge_averaged'),
    'clique_path': ('clique_path', 'edge_averaged'),
}

FAMILY_FOLDER = {
    'hypercube': 'hypercube', 'prism': 'prism', 'cayley': 'cayley',
    'random_regular': 'random_regular', 'cycle': 'cycle', 'path': 'path',
    'tree': 'tree', 'clique_path': 'clique_path',
}


def results_dir(family):
    d = os.path.join(HERE, FAMILY_FOLDER[family], 'results')
    os.makedirs(d, exist_ok=True)
    return d


def working_notes_path(family):
    return os.path.join(HERE, FAMILY_FOLDER[family], 'working_notes.md')


def get_spec(mod, family, n, seed=None):
    if family == 'random_regular':
        return mod.layers(n, d=3, seed=(0 if seed is None else seed))
    return mod.layers(n)


def label_desc(b, n):
    """ Human description of a label: which sites carry the '0' projector
    (Pauli weight in the mixed sector). Site i is bit n-1-i (apply_layer's
    convention). """
    zero_bits = [j for j in range(n) if not (b >> j) & 1]
    zero_sites = sorted(n - 1 - j for j in zero_bits)
    w = len(zero_sites)
    if w == 0:
        desc = 'all-ones (identity / absorbing label)'
    elif w == n:
        desc = 'all-zero'
    elif w == 1:
        desc = f'single-zero at site {zero_sites[0]} (weight-1 Pauli)'
    else:
        desc = f'weight-{w} (zeros at sites {zero_sites})'
    return dict(b_int=int(b), b_hex=hex(int(b)), b_bin=format(b, f'0{n}b'),
                weight=w, zero_sites=zero_sites, desc=desc)


def is_single_zero(b, n):
    zero_bits = [j for j in range(n) if not (b >> j) & 1]
    return len(zero_bits) == 1


# --------------------------------------------------------------- Method A
def method_a(family, n, sector, seed=None, chunk=512, tmax=2000,
             time_budget=480.0):
    cell = CELLS[family]
    mod = R.load(cell)
    spec = get_spec(mod, family, n, seed)
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    assert kind == 'layer', f'{family}: unexpected LAYER_KIND {kind}'
    got_n = SV.spec_sites(spec, kind)
    assert got_n == n, f'{family}: layers({n}) names {got_n} sites'
    layers_list = [spec]
    shape = (2,) * n
    N = 1 << n

    if sector == 'same':
        groups = []
        for parity in (0, 1):
            pi_vec = K.stationary(n, Q, 'same', parity)
            labels = np.flatnonzero(pi_vec > 0)
            groups.append((pi_vec, labels))
    else:
        pi_vec = K.stationary(n, Q, 'mixed')
        labels = K.valid_rows(n, 'mixed')
        groups = [(pi_vec, labels)]

    t_start = time.perf_counter()
    timed_out = False
    all_b, all_Treach = [], []
    snap = {2 * n: {}, 4 * n: {}}

    for pi_vec, labels in groups:
        live_mask = pi_vec > 0
        for start in range(0, len(labels), chunk):
            batch = labels[start:start + chunk]
            L = len(batch)
            cur = np.zeros(shape + (L,))
            curf = cur.reshape(N, L)
            curf[batch, np.arange(L)] = 1.0
            curf -= pi_vec[:, None]

            Treach = np.full(L, -1, dtype=np.int64)
            reached = np.zeros(L, dtype=bool)
            T = 0
            while T < tmax:
                T += 1
                out = np.empty_like(cur)
                K.apply_layer(cur, layers_list[0], Q, sector, out=out)
                cur = out
                curf = cur.reshape(N, L)
                epsL = np.abs(curf[live_mask, :]).sum(axis=0)
                if T in snap:
                    for j, b in enumerate(batch):
                        snap[T][int(b)] = float(epsL[j])
                newly = (~reached) & (epsL <= EPS)
                if newly.any():
                    Treach[newly] = T
                    reached |= newly
                if reached.all() or epsL.max() < STOP:
                    break
                if time.perf_counter() - t_start > time_budget:
                    timed_out = True
                    break
            all_b.extend(int(b) for b in batch)
            all_Treach.extend(int(t) for t in Treach)
            if timed_out:
                break
        if timed_out:
            break

    all_b = np.array(all_b, dtype=np.int64)
    all_T = np.array(all_Treach, dtype=np.int64)
    live = all_T >= 0
    if live.any():
        true_max_T = int(all_T[live].max())
        argmax_b = int(all_b[live][np.argmax(all_T[live])])
    else:
        true_max_T, argmax_b = None, None

    probe_b = (1 << n) - 2
    zero_b = 0
    idx_probe = np.flatnonzero(all_b == probe_b)
    idx_zero = np.flatnonzero(all_b == zero_b)
    probe_T = int(all_T[idx_probe[0]]) if idx_probe.size and all_T[idx_probe[0]] >= 0 else None
    zero_T = int(all_T[idx_zero[0]]) if idx_zero.size and all_T[idx_zero[0]] >= 0 else None

    snap_argmax = {}
    for T_key, d in snap.items():
        if d:
            bb = max(d, key=d.get)
            snap_argmax[str(T_key)] = dict(b=bb, eps=d[bb],
                                            **label_desc(bb, n))

    wall = time.perf_counter() - t_start
    return dict(
        method='A_exact', family=family, n=n, sector=sector, seed=seed,
        eps=EPS, timed_out=timed_out, wall_s=wall,
        n_labels_scanned=int(len(all_b)),
        true_max_T_reach=true_max_T,
        argmax_label=(label_desc(argmax_b, n) if argmax_b is not None else None),
        probe_label=dict(b=probe_b, T_reach=probe_T, **label_desc(probe_b, n)),
        zero_label=dict(b=zero_b, T_reach=zero_T, **label_desc(zero_b, n)),
        probe_is_argmax=(argmax_b == probe_b) if argmax_b is not None else None,
        snapshot_argmax=snap_argmax,
        ratio_true_over_probe=(
            (true_max_T / probe_T) if (true_max_T and probe_T) else None))


# --------------------------------------------------------------- Method B
def method_b(family, n, sector, seed=None, k=8, cluster_rtol=1e-6,
             time_budget=480.0):
    cell = CELLS[family]
    mod = R.load(cell)
    spec = get_spec(mod, family, n, seed)
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    got_n = SV.spec_sites(spec, kind)
    assert got_n == n
    matvec, steps = SV.layer_matvec(spec, kind, n, Q, sector)
    assert steps == 1

    t0 = time.perf_counter()
    probe_b = (1 << n) - 2
    if sector == 'same':
        pi = K.stationary(n, Q, 'same', int(bin(probe_b).count('1')) & 1)
    else:
        pi = K.stationary(n, Q, 'mixed')
        if pi[probe_b] <= 0:
            probe_b = (1 << n) - 1
    model = SV.eigen_model(matvec, pi, probe_b, k)
    W, lam = model.W, model.lam
    live = model.live

    s_r = W.sum(axis=0)                      # (k,), column sums over live a
    norm_r = np.maximum(W, 0.0).sum(axis=0)   # (k,), positive-part L1 norm

    lam1 = float(lam[0])
    cluster = np.flatnonzero(
        np.abs(lam - lam1) <= cluster_rtol * max(abs(lam1), 1e-300))

    N = 1 << n
    c_all = np.zeros((N, len(cluster)))
    for jj, r in enumerate(cluster):
        col = np.zeros(N)
        col[live] = W[live, r] / pi[live] - s_r[r]
        c_all[:, jj] = col
    amp = np.abs(c_all @ norm_r[cluster])
    amp[~live] = -np.inf

    order = np.argsort(-amp)
    top5 = []
    for b in order[:5]:
        if not np.isfinite(amp[b]):
            continue
        top5.append(dict(amp=float(amp[b]), **label_desc(int(b), n)))

    amp_probe = float(amp[probe_b])
    amp_max = float(amp[order[0]])
    single_zero_labels = [((1 << n) - 1) ^ (1 << site) for site in range(n)]
    single_zero_in_top5 = any(int(b) in single_zero_labels for b in order[:5])

    wall = time.perf_counter() - t0
    return dict(
        method='B_eigen', family=family, n=n, sector=sector, seed=seed, k=k,
        lam_cluster=[float(x) for x in lam[cluster]], wall_s=wall,
        top5=top5,
        single_zero_in_top5=single_zero_in_top5,
        probe_amp=amp_probe, max_amp=amp_max,
        ratio_max_over_probe=(amp_max / amp_probe if amp_probe > 0 else None))


# --------------------------------------------------------------- driver
def append_notes(family, lines):
    path = working_notes_path(family)
    stamp = time.strftime('%Y-%m-%d')
    with open(path, 'a') as f:
        f.write(f'\n## {stamp} argmax_check.py\n\n')
        for line in lines:
            f.write(line + '\n')


def save(family, tag, rows):
    path = os.path.join(results_dir(family), 'argmax_check.json')
    payload = json.load(open(path)) if os.path.exists(path) else dict(rows=[])
    payload.setdefault('rows', [])
    payload['rows'].extend(rows)
    with open(path, 'w') as f:
        json.dump(payload, f, indent=1)
    return path


def run_one(family, n, method, sector, seed=None):
    fn = method_a if method == 'a' else method_b
    row = fn(family, n, sector, seed=seed)
    print(f'{family:15s} n={n:3d} seed={seed} {sector:5s} [{method}] '
          + json.dumps({k: v for k, v in row.items()
                        if k not in ('snapshot_argmax', 'top5')})[:300])
    return row


def battery():
    jobs = []
    for n in (8,):
        for s in ('same', 'mixed'):
            jobs.append(('hypercube', n, 'a', s, None))
    for n in (8, 10, 12):
        for s in ('same', 'mixed'):
            jobs.append(('prism', n, 'a', s, None))
    for n in (6,):
        for s in ('same', 'mixed'):
            jobs.append(('cayley', n, 'a', s, None))
    for n in (8, 10, 12):
        for seed in (0, 1):
            for s in ('same', 'mixed'):
                jobs.append(('random_regular', n, 'a', s, seed))
    for n in (8, 12):
        for s in ('same', 'mixed'):
            jobs.append(('cycle', n, 'a', s, None))
    for n in (8,):
        for s in ('same', 'mixed'):
            jobs.append(('path', n, 'a', s, None))
    for s in ('same', 'mixed'):
        jobs.append(('prism', 16, 'b', s, None))
        jobs.append(('random_regular', 16, 'b', s, 0))
    return jobs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--family', choices=sorted(CELLS))
    ap.add_argument('--n', type=int)
    ap.add_argument('--seed', type=int, default=None)
    ap.add_argument('--method', choices=('a', 'b'))
    ap.add_argument('--sector', choices=('same', 'mixed', 'both'),
                    default='both')
    ap.add_argument('--all', action='store_true')
    args = ap.parse_args()

    if args.all:
        jobs = battery()
    else:
        assert args.family and args.n and args.method
        sectors = ('same', 'mixed') if args.sector == 'both' else (args.sector,)
        jobs = [(args.family, args.n, args.method, s, args.seed)
                for s in sectors]

    by_family = {}
    for family, n, method, sector, seed in jobs:
        row = run_one(family, n, method, sector, seed)
        by_family.setdefault(family, []).append(row)

    for family, rows in by_family.items():
        path = save(family, None, rows)
        lines = [f'argmax_check: {len(rows)} row(s) written to '
                 f'`{os.path.relpath(path, _ROOT)}`.']
        for row in rows:
            if row['method'] == 'A_exact':
                verdict = ('single-zero is the argmax' if row['probe_is_argmax']
                           else 'single-zero is NOT the argmax')
                lines.append(
                    f"- n={row['n']} {row['sector']}"
                    f"{' seed='+str(row['seed']) if row['seed'] is not None else ''}: "
                    f"{verdict}. true_max_T={row['true_max_T_reach']} "
                    f"probe_T={row['probe_label']['T_reach']} "
                    f"argmax={row['argmax_label']['desc'] if row['argmax_label'] else None}")
            else:
                verdict = ('single-zero is in the top-5 predicted amplitude'
                           if row['single_zero_in_top5'] else
                           'single-zero is NOT in the top-5 predicted amplitude')
                lines.append(
                    f"- n={row['n']} {row['sector']}"
                    f"{' seed='+str(row['seed']) if row['seed'] is not None else ''} "
                    f"[eigen k={row['k']}]: {verdict}. "
                    f"ratio_max/probe={row['ratio_max_over_probe']}")
        append_notes(family, lines)

    return 0


if __name__ == '__main__':
    raise SystemExit(main())
