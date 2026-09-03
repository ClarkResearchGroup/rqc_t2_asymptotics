#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Tests the "local mixing factor depends on degree, not expansion class"
hypothesis against R(n) = measured additive_strong depth / MC worst-site
cover time, stored per-family/per-n in
`figures/lightcone_vs_measured.json` (`ratio_n`/`ratio`) with the raw
cover-time curves in `families/graphs/lightcone/results/lightcone_cover.json`
(`results`).

For every (family, n) with both a measured ratio and a graph realization,
computes mean/max degree from that family's own `ensemble.edges(n, ...)`
(NOT re-derived analytically, so `clique_path`'s degree heterogeneity and
`star`/`complete`'s O(n) hub/all-degree are exact, not approximated).

`clique_path` special case: multiple `(m, k)` instances can share one `n`
(e.g. `(2,4)` and `(4,2)` both give `n=8`). `lvm['families']['clique_path']`
sorts `ratio_n`/`ratio` STABLY by `n` from the original
`CLIQUE_PATH_INSTANCES` order (restricted to `n<=49`, where exact measured_g
exists) — this script reconstructs that exact order from
`lcc['results']['clique_path']` (which preserves `CLIQUE_PATH_INSTANCES`
order and carries `m`/`k` fields) so `ratio[i]` is matched to the right
`(m, k)` instance index-for-index, not just by `n`.

Three analyses, per the request:
  1. tabulate R(n), mean degree, max degree, n for every family/n (`rows`
     in the output JSON).
  2. matched-n comparison (n=16, 20, 22, 24) plus a per-family fit
     R(n) = Rinf + a/n and R(n) = Rinf + a/ln(n); correlate Rinf (and
     R at each family's largest checked n) against mean degree, max
     degree, and a binary expansion-class label (cycle/prism/tree = 0,
     the rest = 1).
  3. the "fixed decay per gate touching a site" candidate: T ~ cover +
     (n/2) ln(1/eps) / (c * deg), i.e. T/n = A * cover/n + B with A, B
     fit per family; checks whether B * mean_degree clusters near a
     shared ln(1/eps)/c-like constant.
"""
import json
import os
import sys
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

RESULTS_DIR = os.path.join(HERE, 'results')
OUT_PATH = os.path.join(RESULTS_DIR, 'mixing_factor.json')

EPS = 0.001  # matches lightcone_vs_measured.json's "eps" field

# cycle/prism/tree: no expansion (ring-like or bounded-degree tree, degree
# O(1) and NOT an expander family); everything else here either is an
# expander (hypercube, random_regular, cayley) or has unbounded degree
# somewhere (star's hub, complete, clique_path's interior-clique sites).
EXPANSION_CLASS = {
    'cycle': 0, 'prism': 0, 'tree': 0,
    'hypercube': 1, 'star': 1, 'complete': 1, 'random_regular': 1,
    'cayley': 1, 'clique_path': 1,
    # d=4/d=5 degree-vs-expansion-class test (README "Does the local mixing
    # factor track degree"): same Ramanujan-conditioned expander class as
    # d=3's random_regular, just a different fixed degree.
    'random_regular_d4': 1, 'random_regular_d5': 1,
}


def get_edges(fam, n, extra=None):
    if fam == 'cycle':
        from families.graphs.cycle import ensemble as m
        return m.edges(n)
    if fam == 'prism':
        from families.graphs.prism import ensemble as m
        return m.edges(n)
    if fam == 'hypercube':
        from families.graphs.hypercube import ensemble as m
        return m.edges(n)
    if fam == 'star':
        from families.graphs.star import ensemble as m
        return m.edges(n)
    if fam == 'complete':
        from families.graphs.complete import ensemble as m
        return m.edges(n)
    if fam == 'tree':
        # lightcone_cover.py's own tree_edges(n, d=2) inline builder (ported
        # here rather than imported, matching that module's own note about
        # not importing families/graphs/tree while it was concurrently
        # written) -- root 0, BFS, each parent gets up to 2 children.
        edges = []
        queue = [0]
        next_id = 1
        while queue and next_id < n:
            p = queue.pop(0)
            remaining = n - next_id
            nchild = min(2, remaining)
            for _ in range(nchild):
                edges.append((p, next_id))
                queue.append(next_id)
                next_id += 1
        return edges
    if fam == 'random_regular':
        from families.graphs.random_regular import ensemble as m
        return m.edges(n, d=3, seed=0)  # regular -> degree stats seed-independent
    if fam in ('random_regular_d4', 'random_regular_d5'):
        from families.graphs.random_regular import ensemble as m
        return m.edges(n, d=int(fam[-1]), seed=0)
    if fam == 'cayley':
        from families.graphs.cayley import ensemble as m
        return m.edges(n, instance='sym_tc')
    if fam == 'clique_path':
        from families.graphs.clique_path import ensemble as cp
        m_, k_ = extra
        return cp.edges(m_ * k_, m=m_, k=k_)
    raise ValueError(fam)


def degree_stats(edges, n):
    deg = np.zeros(n, dtype=np.int64)
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    return float(deg.mean()), int(deg.max()), int(len(edges))


def r_squared(y, yhat):
    y = np.asarray(y, dtype=float)
    ss_res = np.sum((y - yhat) ** 2)
    ss_tot = np.sum((y - y.mean()) ** 2)
    return float(1.0 - ss_res / ss_tot) if ss_tot > 0 else float('nan')


def linfit(x, y):
    A = np.vstack([x, np.ones_like(x)]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    yhat = A @ coef
    return float(coef[0]), float(coef[1]), r_squared(y, yhat)


def main():
    lvm = json.load(open(os.path.join(ROOT, 'figures/lightcone_vs_measured.json')))
    lcc = json.load(open(os.path.join(RESULTS_DIR, 'lightcone_cover.json')))

    # --- clique_path (m,k) reconstruction: see module docstring. ---
    cp_sorted = sorted(
        [r for r in lcc['results']['clique_path'] if r['n'] <= 49],
        key=lambda r: r['n'])
    cp_mk_by_index = [(r['m'], r['k']) for r in cp_sorted]
    cp_cover_by_index = [r['worst_site_cover_mean'] for r in cp_sorted]

    cover_lookup = {}
    for fam, rowlist in lcc['results'].items():
        if fam == 'clique_path':
            continue
        for r in rowlist:
            cover_lookup[(fam, r['n'])] = r['worst_site_cover_mean']

    rows = []
    for fam, v in lvm['families'].items():
        ns, ratios = v['ratio_n'], v['ratio']
        for i, n in enumerate(ns):
            n = int(n)
            extra = cp_mk_by_index[i] if fam == 'clique_path' else None
            try:
                edges = get_edges(fam, n, extra)
            except Exception as e:
                print(f'  SKIP {fam} n={n}: {e}', file=sys.stderr)
                continue
            mean_deg, max_deg, E = degree_stats(edges, n)
            cover = (cp_cover_by_index[i] if fam == 'clique_path'
                      else cover_lookup.get((fam, n)))
            rows.append({
                'family': fam, 'n': n, 'ratio': ratios[i],
                'mean_degree': mean_deg, 'max_degree': max_deg,
                'edges': E, 'cover_worst_site': cover,
                'm_k': list(extra) if extra else None,
            })

    # --- (2) per-family R(n) fits + matched-n table ---
    by_fam = defaultdict(list)
    for row in rows:
        by_fam[row['family']].append(row)

    r_fits = {}
    for fam, rl in by_fam.items():
        rl = sorted(rl, key=lambda r: r['n'])
        if len(rl) < 2:
            continue
        ns = np.array([r['n'] for r in rl], dtype=float)
        rs = np.array([r['ratio'] for r in rl], dtype=float)
        a1, b1, r2_1 = linfit(1.0 / ns, rs)
        a2, b2, r2_2 = linfit(1.0 / np.log(ns), rs)
        r_fits[fam] = {
            'inv_n': {'Rinf': b1, 'a': a1, 'r2': r2_1},
            'inv_ln_n': {'Rinf': b2, 'a': a2, 'r2': r2_2},
            'mean_degree_last': rl[-1]['mean_degree'],
            'max_degree_last': rl[-1]['max_degree'],
            'n_last': rl[-1]['n'],
            'ratio_last': rl[-1]['ratio'],
        }

    fams_list = list(r_fits.keys())
    Rinf_1n = np.array([r_fits[f]['inv_n']['Rinf'] for f in fams_list])
    Rinf_ln = np.array([r_fits[f]['inv_ln_n']['Rinf'] for f in fams_list])
    meandeg_last = np.array([r_fits[f]['mean_degree_last'] for f in fams_list])
    maxdeg_last = np.array([r_fits[f]['max_degree_last'] for f in fams_list])
    Rlast = np.array([r_fits[f]['ratio_last'] for f in fams_list])
    expclass = np.array([EXPANSION_CLASS[f] for f in fams_list], dtype=float)

    def corr(a, b):
        return float(np.corrcoef(a, b)[0, 1])

    correlations = {
        'families_order': fams_list,
        'Rinf_1n_vs_mean_degree': corr(Rinf_1n, meandeg_last),
        'Rinf_1n_vs_max_degree': corr(Rinf_1n, maxdeg_last),
        'Rinf_1n_vs_expansion_class': corr(Rinf_1n, expclass),
        'Rinf_ln_vs_mean_degree': corr(Rinf_ln, meandeg_last),
        'Rinf_ln_vs_max_degree': corr(Rinf_ln, maxdeg_last),
        'Rlast_vs_mean_degree': corr(Rlast, meandeg_last),
        'Rlast_vs_max_degree': corr(Rlast, maxdeg_last),
        'Rlast_vs_expansion_class': corr(Rlast, expclass),
    }

    matched_n = {}
    for target_n in (16, 20, 22, 24):
        matched_n[str(target_n)] = [
            {'family': r['family'], 'ratio': r['ratio'],
             'mean_degree': r['mean_degree'], 'max_degree': r['max_degree']}
            for r in rows if r['n'] == target_n
        ]

    # --- (3) T/n = A*cover/n + B fit; T = ratio * cover = measured g(n) ---
    t_fits = {}
    for fam, rl in by_fam.items():
        rl = [r for r in rl if r['cover_worst_site'] is not None]
        if len(rl) < 2:
            continue
        ns = np.array([r['n'] for r in rl], dtype=float)
        covers = np.array([r['cover_worst_site'] for r in rl], dtype=float)
        Ts = np.array([r['ratio'] * r['cover_worst_site'] for r in rl], dtype=float)
        A, B, r2 = linfit(covers / ns, Ts / ns)
        t_fits[fam] = {'A': A, 'B': B, 'r2': r2, 'n_points': len(rl),
                        'mean_degree_last': r_fits[fam]['mean_degree_last'] if fam in r_fits else None,
                        'B_times_mean_degree': B * r_fits[fam]['mean_degree_last'] if fam in r_fits else None}

    out = {
        'eps': EPS,
        'ln_1_over_eps': float(np.log(1.0 / EPS)),
        'rows': rows,
        'per_family_R_fits': r_fits,
        'correlations': correlations,
        'matched_n_comparison': matched_n,
        'per_family_T_fits': t_fits,
    }
    os.makedirs(RESULTS_DIR, exist_ok=True)
    json.dump(out, open(OUT_PATH, 'w'), indent=1)
    print(f'wrote {OUT_PATH}: {len(rows)} rows, {len(r_fits)} families fit')
    for fam in fams_list:
        rf = r_fits[fam]
        tf = t_fits.get(fam, {})
        print(f"{fam:15s} Rinf(1/n)={rf['inv_n']['Rinf']:.3f}  "
              f"meandeg(last)={rf['mean_degree_last']:.2f}  "
              f"A={tf.get('A', float('nan')):.3f} B={tf.get('B', float('nan')):.3f}")
    print('correlations:', json.dumps(correlations, indent=1))


if __name__ == '__main__':
    main()
