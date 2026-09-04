#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Driver for `shape_lumped`: exact `additive_strong` max-over-single-zero-sites
for `graphs/tree`, one job per `(n, sector)`.

ONE REPRESENTATIVE PER SITE ORBIT.  `T_reach` for the single-zero label at `v`
depends only on `v`'s `Aut(tree)`-orbit, so the max over all `n` sites is the
max over orbit representatives.  Orbits are read off the rooted-tree recursion
`key(root) = ('root',)`, `key(c) = (key(parent(c)), isoclass(c))`: an
automorphism can carry `c` to `c'` exactly when it carries their parents to
each other and their subtrees are isomorphic.

Also runs the ALL-ZERO query label, which `truemax.py` found to be the
same-sector argmax over all `2^n` labels from `n = 15` up.

Results are written after EVERY site, so a killed job keeps what it finished.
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

from families.graphs.tree import shape_lumped as SL            # noqa: E402
from families.graphs.tree import ensemble as TE                # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results')


def site_orbits(n, d=2):
    """ `Aut(tree)`-orbits of the vertices, as lists of vertex ids. """
    edges, children, parent = SL.build_tree(n, d)
    iso = SL.iso_class(children, n)
    key = {}
    for u in range(n):
        key[u] = ('root',) if parent[u] == -1 else (key[parent[u]], iso[u])
    groups = {}
    for u in range(n):
        groups.setdefault(key[u], []).append(u)
    return [sorted(g) for g in groups.values()]


def dim_of(n, marked, d=2, cap=SL.SHAPE_CAP):
    _, _, _, _, expanded, roots, sz = SL.plan(n, d, 0 if marked is None else marked, cap)
    dims = (1 << len(expanded),) + tuple(sz[r] for r in roots)
    return int(np.prod(dims, dtype=object))


def run(n, sector, d=2, q=2, dtype=np.float64, budget=None, cap=SL.SHAPE_CAP,
        only=None, out=None, tmax=SL.TMAX, query='single_zero', order='cheap'):
    orbs = site_orbits(n, d)
    roles = TE.site_roles(n, d=d)
    tag = '' if query == 'single_zero' else f'_{query}'
    path = out or os.path.join(OUT, f'shape_n{n}_{sector}{tag}.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    rec = dict(generated_by='shape_lumped/run_shape.py', route='shape_lumped_exact',
               n=n, d=d, q=q, eps=SL.EPS_TARGET, stop=SL.STOP, tmax=tmax,
               sector=sector, dtype=str(np.dtype(dtype)), shape_cap=cap,
               query=query, order=order,
               n_site_orbits=len(orbs), per_orbit=[], all_zero=None)
    jobs = [(g[0], g) for g in orbs]
    jobs.sort(key=lambda t: dim_of(n, t[0], d, cap),
              reverse=(order == 'expensive'))
    if only is not None:
        jobs = [j for j in jobs if j[0] in only]
    t00 = time.perf_counter()
    for rep, grp in jobs:
        r = SL.curve(n, sector, rep, d=d, q=q, tmax=tmax, budget=budget, cap=cap,
                     dtype=dtype, verbose=True, query=query)
        r.update(orbit=grp, orbit_size=len(grp), role=roles[rep]['role'],
                 depth=roles[rep]['depth'])
        rec['per_orbit'].append(r)
        _finish(rec, t00)
        json.dump(rec, open(path, 'w'), indent=1)
    if only is None and query == 'single_zero':
        r = SL.curve(n, sector, None, d=d, q=q, tmax=tmax, budget=budget, cap=cap,
                     dtype=dtype, verbose=True, query='all_zero')
        rec['all_zero'] = r
        _finish(rec, t00)
        json.dump(rec, open(path, 'w'), indent=1)
    print(f'[done] n={n} {sector} maxsite={rec["T_reach_max_over_sites"]} '
          f'wall={rec["wall_total_s"]:.0f}s -> {path}', flush=True)
    return rec


def _finish(rec, t00):
    got = [(o['T_reach_0_001'], o) for o in rec['per_orbit']
           if o['T_reach_0_001'] is not None]
    rec['wall_total_s'] = time.perf_counter() - t00
    rec['n_orbits_done'] = len(rec['per_orbit'])
    rec['complete'] = (rec['n_orbits_done'] == rec['n_site_orbits']
                       and (rec['all_zero'] is not None
                            or rec['query'] != 'single_zero')
                       and all(o['T_reach_0_001'] is not None
                               for o in rec['per_orbit']))
    if got:
        v, o = max(got, key=lambda t: t[0])
        rec['T_reach_max_over_sites'] = v
        rec['gates_per_site'] = v/rec['n']
        rec['argmax_site'] = o['marked']
        rec['argmax_role'] = o['role']
        rec['argmax_depth'] = o['depth']
    else:
        rec['T_reach_max_over_sites'] = None


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, required=True)
    ap.add_argument('--sector', required=True, choices=('same', 'mixed'))
    ap.add_argument('--d', type=int, default=2)
    ap.add_argument('--f32', action='store_true')
    ap.add_argument('--budget', type=float, default=None)
    ap.add_argument('--cap', type=int, default=SL.SHAPE_CAP)
    ap.add_argument('--tmax', type=int, default=SL.TMAX)
    ap.add_argument('--only', type=int, nargs='*', default=None)
    ap.add_argument('--query', default='single_zero', choices=SL.QUERIES)
    ap.add_argument('--order', default='cheap', choices=('cheap', 'expensive'))
    ap.add_argument('--out', default=None)
    a = ap.parse_args(argv)
    run(a.n, a.sector, d=a.d, dtype=(np.float32 if a.f32 else np.float64),
        budget=a.budget, cap=a.cap, only=a.only, out=a.out, tmax=a.tmax,
        query=a.query, order=a.order)


if __name__ == '__main__':
    main()
