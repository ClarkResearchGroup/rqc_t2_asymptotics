#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Wall-linear ansatz test for the same-sign slow mode f_1 (pi gauge,
E_pi f_1^2 = 1): f_1(b) ~ c_0 + sum_e a_e [e in W(b)], a_e depending only on
edge depth (Aut symmetry).  See wall_reformulation_notes.md's wall
reformulation (S = W = set of edges whose endpoints disagree) and
wall_linear_tight.md for results.

Route: L2(pi) weighted-least-squares projection of f onto
span{1, N_1, .., N_h} (N_d = wall count at depth d) -- exact at n=7,11,15
(weight_profile.exact_same/exact_mixed), Aut-lumped at n=23,31
(region_profile.lumped_modes + orbit_rep_array: N_d is Aut-orbit-invariant,
so evaluating it on any one representative label of each orbit is exact for
the whole orbit). Same machinery for the leading same-sign band mode
(gap in [0.39,0.46], n=15,23) and, at n=15 only, the mixed-sector slow mode
(raw bit labels, no lumping -- that mode is not Aut(tree)-invariant, per
region_profile.py's header note).

If frac_full < 0.8: extend to degree-2 wall-pair features (adjacent,
sibling, ancestor relations, grouped by depth-pair to stay Aut-invariant)
and report the captured fraction with those added.
"""

import os
import sys
import json
import time
from itertools import combinations

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import build_tree          # noqa: E402
from families.graphs.tree.weight_profile import exact_same         # noqa: E402
from families.graphs.tree.region_profile import (                 # noqa: E402
    compute_depth, exact_mixed, lumped_modes, orbit_rep_array)

RESULTS_DIR = os.path.join(_HERE, 'results', 'wall_linear')
os.makedirs(RESULTS_DIR, exist_ok=True)


# ============================================================ tree geometry
def edge_depths(n):
    """ (parent, child, depth[child]) for every one of the n-1 edges, plus
    h = max depth. """
    edges, children, parent = build_tree(n, 2)
    depth = compute_depth(children, n)
    ed = [(parent[v], v, depth[v]) for v in range(n) if parent[v] != -1]
    h = max(depth)
    return ed, h, children, parent, depth


def wall_counts_by_depth(labels, ed, h):
    """ N[:, d-1] = number of walled edges at depth d, vectorized over the
    int64 label array `labels`. """
    labels = np.asarray(labels, dtype=np.int64).reshape(-1)
    N = np.zeros((labels.shape[0], h), dtype=np.float64)
    for (p, c, d) in ed:
        bp = (labels >> np.int64(p)) & 1
        bc = (labels >> np.int64(c)) & 1
        N[:, d - 1] += (bp ^ bc).astype(np.float64)
    return N


def pair_features(labels, ed, children, parent, depth, relation):
    """ Degree-2 wall features for `relation` in {'adjacent','sibling',
    'ancestor'}, grouped by the (unordered) depth-pair so the result is
    Aut-invariant. Returns (keys, matrix) with matrix[:, k] = count of
    walled edge-pairs of that relation & depth-pair, for key k. """
    labels = np.asarray(labels, dtype=np.int64).reshape(-1)
    wall = {}
    for (p, c, d) in ed:
        bp = (labels >> np.int64(p)) & 1
        bc = (labels >> np.int64(c)) & 1
        wall[c] = ((bp ^ bc).astype(np.float64), d)   # edge keyed by child vertex

    pairs = []   # list of (edge_child_1, edge_child_2)
    if relation == 'adjacent':
        # edge (parent[c],c) and edge (c, gc) for gc a child of c
        for c in wall:
            for gc in children[c]:
                if gc in wall:
                    pairs.append((c, gc))
    elif relation == 'sibling':
        for v in range(len(children)):
            kids = [c for c in children[v] if c in wall]
            for a, b in combinations(kids, 2):
                pairs.append((a, b))
    elif relation == 'ancestor':
        for c in wall:
            u = parent[c]
            while u != -1:
                if u in wall:
                    pairs.append((c, u))
                u = parent[u]
    else:
        raise ValueError(relation)

    acc = {}
    for (e1, e2) in pairs:
        w1, d1 = wall[e1]
        w2, d2 = wall[e2]
        key = tuple(sorted((d1, d2)))
        acc.setdefault(key, np.zeros_like(w1))
        acc[key] += w1 * w2
    keys = sorted(acc)
    if not keys:
        return [], np.zeros((labels.shape[0], 0))
    M = np.stack([acc[k] for k in keys], axis=1)
    return keys, M


# ==================================================================== fit
def wls_fit(pi, f, X):
    """ pi-weighted least squares of f onto columns of X (X[:,0]=1).
    Returns (beta, frac_captured, fitted). """
    pi = np.asarray(pi, dtype=np.float64).reshape(-1)
    f = np.asarray(f, dtype=np.float64).reshape(-1)
    XtWX = X.T @ (X * pi[:, None])
    XtWf = X.T @ (pi * f)
    beta, *_ = np.linalg.lstsq(XtWX, XtWf, rcond=None)
    fitted = X @ beta
    den = float(np.sum(pi * f * f))
    num = float(np.sum(pi * fitted * fitted))
    return beta, (num / den if den > 0 else float('nan')), fitted


def analyze_linear(pi, f, labels, ed, h):
    Nd = wall_counts_by_depth(labels, ed, h)
    tot = Nd.sum(axis=1)
    ones = np.ones(len(pi))
    X_full = np.concatenate([ones[:, None], Nd], axis=1)
    X_tot = np.stack([ones, tot], axis=1)
    beta_full, frac_full, fit_full = wls_fit(pi, f, X_full)
    beta_tot, frac_tot, _ = wls_fit(pi, f, X_tot)
    return dict(h=h, frac_full=frac_full, frac_total=frac_tot,
                c0=float(beta_full[0]), a_d=[float(x) for x in beta_full[1:]],
                c0_tot=float(beta_tot[0]), a_tot=float(beta_tot[1])), Nd, fit_full


def analyze_deg2(pi, f, labels, ed, children, parent, depth, X_lin):
    cols, keys_all = [X_lin], []
    for rel in ('adjacent', 'sibling', 'ancestor'):
        keys, M = pair_features(labels, ed, children, parent, depth, rel)
        if M.shape[1]:
            cols.append(M)
        keys_all.append((rel, keys))
    X2 = np.concatenate(cols, axis=1)
    beta, frac2, _ = wls_fit(pi, f, X2)
    return dict(frac_deg2=frac2, n_deg2_terms=X2.shape[1] - X_lin.shape[1],
                keys_by_relation=keys_all)


# =============================================================== the modes
def do_exact_same(n):
    ed, h, children, parent, depth = edge_depths(n)
    res = exact_same(n, 2, None)
    pi, f, idx = res['pi'], res['f1'], res['idx']
    stat, Nd, fit = analyze_linear(pi, f, idx, ed, h)
    out = dict(n=n, mode='same_f1', route='exact', **stat)
    if stat['frac_full'] < 0.8:
        X_lin = np.concatenate([np.ones((len(pi), 1)), Nd], axis=1)
        out['deg2'] = analyze_deg2(pi, f, idx, ed, children, parent, depth, X_lin)
    return out


def do_exact_mixed(n):
    ed, h, children, parent, depth = edge_depths(n)
    res = exact_mixed(n, 2)
    pi, f, idx = res['pi'], res['f1'], res['idx']
    stat, Nd, fit = analyze_linear(pi, f, idx, ed, h)
    out = dict(n=n, mode='mixed_f1', route='exact', **stat)
    if stat['frac_full'] < 0.8:
        X_lin = np.concatenate([np.ones((len(pi), 1)), Nd], axis=1)
        out['deg2'] = analyze_deg2(pi, f, idx, ed, children, parent, depth, X_lin)
    return out


def do_lumped_same(n, ktop=3):
    ed, h, children, parent, depth = edge_depths(n)
    F, pim, modes = lumped_modes(n, 2, ktop=ktop, sector='same')
    f = modes[0]['f'].reshape(-1)
    pi = pim.reshape(-1)
    rep = orbit_rep_array(F).reshape(-1)
    stat, Nd, fit = analyze_linear(pi, f, rep, ed, h)
    out = dict(n=n, mode='same_f1', route='lumped', dim=int(F.dim), **stat)
    if stat['frac_full'] < 0.8:
        X_lin = np.concatenate([np.ones((len(pi), 1)), Nd], axis=1)
        out['deg2'] = analyze_deg2(pi, f, rep, ed, children, parent, depth, X_lin)
    return out


def do_lumped_band(n, ktop=24):
    ed, h, children, parent, depth = edge_depths(n)
    F, pim, modes = lumped_modes(n, 2, ktop=ktop, sector='same')
    band = [m for m in modes if 0.39 <= m['gap'] <= 0.46]
    if not band:
        return dict(n=n, mode='band', route='lumped', error='no mode in gap range')
    from families.graphs.tree.shape_lumped import index_of
    zero_idx = index_of(F, 0)
    best = max(band, key=lambda m: float(
        m['f'].reshape(-1)[np.ravel_multi_index(zero_idx, F.dims)]) ** 2)
    f = best['f'].reshape(-1)
    pi = pim.reshape(-1)
    rep = orbit_rep_array(F).reshape(-1)
    stat, Nd, fit = analyze_linear(pi, f, rep, ed, h)
    out = dict(n=n, mode='band', route='lumped', gap=best['gap'],
               dim=int(F.dim), **stat)
    if stat['frac_full'] < 0.8:
        X_lin = np.concatenate([np.ones((len(pi), 1)), Nd], axis=1)
        out['deg2'] = analyze_deg2(pi, f, rep, ed, children, parent, depth, X_lin)
    return out


def _dump(name, obj):
    def conv(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        raise TypeError(type(o))
    with open(os.path.join(RESULTS_DIR, name), 'w') as fh:
        json.dump(obj, fh, indent=1, default=conv)


def main():
    out = {}
    t0 = time.perf_counter()
    for n in (7, 11, 15):
        r = do_exact_same(n)
        out[f'same_{n}'] = r
        print(f'same n={n} exact: frac_full={r["frac_full"]:.4f} '
              f'frac_total={r["frac_total"]:.4f} a_d={r["a_d"]}', flush=True)

    r = do_exact_mixed(15)
    out['mixed_15'] = r
    print(f'mixed n=15 exact: frac_full={r["frac_full"]:.4f} '
          f'frac_total={r["frac_total"]:.4f} a_d={r["a_d"]}', flush=True)

    for n in (15, 23):
        r = do_lumped_band(n)
        out[f'band_{n}'] = r
        if 'error' not in r:
            print(f'band n={n} lumped: gap={r["gap"]:.4f} '
                  f'frac_full={r["frac_full"]:.4f} a_d={r["a_d"]}', flush=True)
        else:
            print(f'band n={n}: {r["error"]}', flush=True)

    for n in (23, 31):
        t1 = time.perf_counter()
        r = do_lumped_same(n)
        r['wall_s'] = time.perf_counter() - t1
        out[f'same_{n}'] = r
        print(f'same n={n} lumped: frac_full={r["frac_full"]:.4f} '
              f'frac_total={r["frac_total"]:.4f} a_d={r["a_d"]} '
              f'wall={r["wall_s"]:.1f}s', flush=True)
        if r['wall_s'] > 600:
            print(f'n={n}: OVER 600s CAP (recorded anyway)', flush=True)

    _dump('wall_linear.json', out)
    print(f'TOTAL wall {time.perf_counter() - t0:.1f}s', flush=True)


if __name__ == '__main__':
    main()
