#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
How much of a slow/band eigenfunction's pi-variance is explained by
conditioning on a small REGION of the tree: for the root mode, the top L
levels (0..L-1); for other modes, a radius-r ball around a leaf.

Four tests, see region_profile_tight.md for results:
  1. root mode (same-sign, q=2): n=7,11,15 exact (weight_profile.exact_same),
     n=23,31 Aut-lumped (shape_lumped.py's all-zero-query orbit chain, same
     construction as same_slowmode.py). Region = Aut-orbit of the label
     restricted to levels 0..L-1 (multiset structure: two restrictions are
     the same region iff related by an automorphism of the tree), built by
     reusing shape_lumped.shapes_for/canon on a DEPTH-TRUNCATED children
     list (children of any vertex at depth >= L-1 are cut) with the FULL
     tree's iso classes (swap decisions are governed by full-subtree
     isomorphism, not by what is visible in the truncation).
  2. mixed-sector slow mode: n=7,11,15 exact. Regions are RAW bit patterns
     (no orbit quotient -- this mode is not Aut(tree)-invariant, see below):
     (a) top-L levels, (b) radius-r ball around the deepest leaf.
  3. leading same-sign band mode (gap in [0.39,0.46]): n=15,23, on the same
     Aut-lumped all-zero-query chain as test 1 (so every point is already an
     Aut-orbit and the mode is automatically the Aut-symmetric one -- no
     separate multiplet projection is needed). Region = radius-r ball around
     each deepest leaf, applied to the orbit's REPRESENTATIVE label and
     averaged over leaves (a literal Aut-orbit-of-the-ball quotient is not
     built; this is a documented proxy, see the .md epistemic note).
  4. triggered only if some region is both >90% and non-growing with n.

WHY RAW BITS SUFFICE FOR EXACT TEST 2 AND FAIL FOR THE ROOT MODE: the
same-sector root mode is Aut(tree)-invariant (pi and the operator commute
with Aut(tree) and the top eigenspace is 1-dimensional -- verified by
same_slowmode.py's lumped route reproducing eigfn_anatomy.py's exact numbers
exactly), so conditioning on the raw top-L bit pattern already gives the same
conditional expectation as conditioning on its Aut-orbit (any automorphism
maps a raw pattern and its pi-weighted completions onto another raw pattern's,
so E[f|raw pattern] is already constant on Aut-orbits). The MIXED-sector rank-1
mode is NOT Aut(tree)-invariant (its single-zero amplitude depends on depth,
per eigfn_anatomy.py's local_ratios), so for test 2 raw bit conditioning is
the right (and only sensible, task-specified) notion -- no orbit quotient is
attempted there.
"""

import os
import sys
import json
import time
from collections import deque

import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import (                  # noqa: E402
    build_tree, iso_class, shapes_for, canon,
    build as lumped_build, apply_layer as lumped_apply_layer,
    pi_mass as lumped_pi_mass, alloc_buffers, index_of)
from families.graphs.tree.ensemble import site_roles              # noqa: E402
from families.graphs.tree.weight_profile import (                # noqa: E402
    build_M_sector_q, exact_same)
from shared.kernels import edge_kernel, stationary                # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'region_profile')
os.makedirs(RESULTS_DIR, exist_ok=True)

Q = 2
D = 2
NOTIONS_JSON = os.path.join(_HERE, 'reference', 'notions.json')


# ============================================================ generic helper
def var_explained(pi, f, region_ids):
    """ Var_explained = (E_pi[(E[f|region])^2] - (E_pi f)^2) /
    (E_pi[f^2] - (E_pi f)^2). Returns (frac, Epi_f, region table: dict
    region_id -> (pi_r, mu_r)). """
    pi = np.asarray(pi, dtype=np.float64).reshape(-1)
    f = np.asarray(f, dtype=np.float64).reshape(-1)
    region_ids = np.asarray(region_ids).reshape(-1)
    Ef = float(np.sum(pi * f))
    total_c = float(np.sum(pi * f * f)) - Ef * Ef
    uniq, inv = np.unique(region_ids, return_inverse=True)
    pi_r = np.bincount(inv, weights=pi, minlength=len(uniq))
    pf_r = np.bincount(inv, weights=pi * f, minlength=len(uniq))
    mu_r = pf_r / np.where(pi_r > 0, pi_r, 1.0)
    num = float(np.sum(pi_r * mu_r * mu_r)) - Ef * Ef
    frac = num / total_c if total_c > 0 else float('nan')
    Epi_abs_cond = float(np.sum(pi_r * np.abs(mu_r)))
    return dict(frac=frac, Epi_f=Ef, n_regions=int(len(uniq)),
                Epi_abs_cond=Epi_abs_cond, uniq=uniq, mu_r=mu_r, pi_r=pi_r)


def cond_exp_at(region_ids, uniq, mu_r, target_id):
    p = np.searchsorted(uniq, target_id)
    if p >= len(uniq) or uniq[p] != target_id:
        return None
    return float(mu_r[p])


# ================================================================ tree utils
def compute_depth(children, n, root=0):
    depth = [0] * n
    seen = {root}
    stack = [root]
    while stack:
        u = stack.pop()
        for c in children[u]:
            if c not in seen:
                seen.add(c)
                depth[c] = depth[u] + 1
                stack.append(c)
    return depth


def topL_children(children, depth, n, L):
    """ Cut the children of any vertex at depth >= L-1: the truncated tree's
    vertex set is exactly {v : depth[v] < L}. """
    return [children[v] if depth[v] < L - 1 else [] for v in range(n)]


def topL_region_ids(labels, n, children, iso, depth, L):
    """ Region class of each label's restriction to levels 0..L-1, as the
    canonical shape index of the depth-truncated tree (shapes_for/canon from
    shape_lumped.py, not reimplemented). """
    trunc = topL_children(children, depth, n, L)
    shapes_t = shapes_for(trunc, iso, [0])
    return canon(np.asarray(labels, dtype=np.int64), 0, trunc, iso, shapes_t)


def ball_vertices(edge_list, n, v0, r):
    adj = [[] for _ in range(n)]
    for i, j in edge_list:
        adj[i].append(j)
        adj[j].append(i)
    dist = {v0: 0}
    q = deque([v0])
    while q:
        u = q.popleft()
        if dist[u] >= r:
            continue
        for w in adj[u]:
            if w not in dist:
                dist[w] = dist[u] + 1
                q.append(w)
    return sorted(dist.keys())


def raw_region_ids(labels, vertices):
    labels = np.asarray(labels, dtype=np.int64).reshape(-1)
    ids = np.zeros_like(labels)
    for pos, v in enumerate(vertices):
        ids |= ((labels >> np.int64(v)) & 1) << pos
    return ids


def orbit_rep_array(F):
    """ Full-label representative of every orbit, as an int64 tensor shaped
    F.dims -- built by OR-ing the (disjoint-vertex-set) factor reps, mirroring
    shape_lumped._outer's outer-product pattern. """
    dims = F.dims
    nb = len(F.expanded)
    B = 1 << nb
    bit_part = np.zeros(B, dtype=np.int64)
    for i, v in enumerate(F.expanded):
        bit_part |= ((np.arange(B, dtype=np.int64) >> i) & 1) << np.int64(v)
    rep = bit_part
    for r in F.shape_roots:
        rep = np.bitwise_or.outer(rep, F.shapes[r].rep.astype(np.int64))
    return rep.reshape(dims)


# ======================================================= lumped mode builder
def lumped_modes(n, q, ktop, sector='same'):
    """ Same Aut(tree)-lumped, all-zero-query, sqrt(pi)-symmetrized operator
    as same_slowmode.py/same_band.py; returns (F, pim, list of {lam, gap, f})
    for every non-unit mode found among the top `ktop`. """
    F = lumped_build(n, sector, None, d=2, q=q, query='all_zero', verbose=False)
    kern = edge_kernel(q, sector)
    alloc_buffers(F, np.float64)
    pim = lumped_pi_mass(F)
    sqrt_pi = np.sqrt(np.maximum(pim, 0.0))
    inv_sqrt_pi = np.where(sqrt_pi > 0, 1.0 / np.where(sqrt_pi > 0, sqrt_pi, 1.0), 0.0)
    scale = 1.0 / (n - 1)
    dim = F.dim

    def matvec(y):
        x = (sqrt_pi.reshape(-1) * y).reshape(F.dims)
        out = np.empty_like(x)
        lumped_apply_layer(F, x, out, kern)
        out *= scale
        return inv_sqrt_pi.reshape(-1) * out.reshape(-1)

    L = LinearOperator((dim, dim), matvec=matvec, dtype=np.float64)
    k = min(ktop, dim - 2)
    evals, evecs = eigsh(L, k=k, which='LA', tol=1e-10, maxiter=4000)
    order = np.argsort(-evals)
    evals, evecs = evals[order], evecs[:, order]
    nt = [j for j in range(len(evals)) if evals[j] < 1 - 1e-8]
    zero_idx = index_of(F, 0)

    def readout(y):
        f = np.where(sqrt_pi.reshape(-1) > 0,
                      y / np.where(sqrt_pi.reshape(-1) > 0, sqrt_pi.reshape(-1), 1.0),
                      0.0).reshape(F.dims)
        if f[zero_idx] < 0:
            f = -f
        Epi_f2 = float(np.sum(pim * f ** 2))
        return f / np.sqrt(Epi_f2)

    modes = []
    for j in nt:
        f = readout(evecs[:, j])
        lam = float(evals[j])
        modes.append(dict(lam=lam, gap=(n - 1) * (1 - lam), f=f))
    return F, pim, modes


# ============================================================== exact mixed
def exact_mixed(n, q, edge_list=None):
    """ Exact mixed-sector rank-1 slow eigenfunction f_1, same convention as
    eigfn_anatomy.analyze / weight_profile.part2 (sign-fixed positive on the
    mean of weight-1 labels). """
    from scipy.sparse import diags
    if edge_list is None:
        edge_list, _, _ = build_tree(n, 2)
    M = build_M_sector_q(n, edge_list, 'mixed', q)
    pi_full = stationary(n, q, 'mixed')
    idx = np.nonzero(pi_full > 0)[0]
    pi_sub = pi_full[idx]
    Msub = M[idx][:, idx]
    sqrt_pi = np.sqrt(pi_sub)
    S = diags(sqrt_pi) @ Msub @ diags(1.0 / sqrt_pi)
    S = (S + S.T) * 0.5
    evals, evecs = eigsh(S, k=8, which='LA')
    order = np.argsort(-evals)
    evals, evecs = evals[order], evecs[:, order]
    nt = [k for k in range(len(evals)) if evals[k] < 1 - 1e-8]
    f1 = evecs[:, nt[0]] / sqrt_pi
    full_mask = (1 << n) - 1
    w1 = np.array([full_mask ^ (1 << v) for v in range(n)])
    anchor = f1[np.searchsorted(idx, w1)].mean()
    if anchor < 0:
        f1 = -f1
    return dict(n=n, q=q, idx=idx, pi=pi_sub, f1=f1, lam1=float(evals[nt[0]]))


# =================================================================== TEST 1
def test1():
    print('=== TEST 1: root mode, same sign, q=2 ===', flush=True)
    out = {'exact': {}, 'lumped': {}}
    for n in (7, 11, 15):
        edge_list, children, parent = build_tree(n, D)
        iso = iso_class(children, n)
        depth = compute_depth(children, n)
        maxd = max(depth)
        res = exact_same(n, Q, edge_list)
        idx, pi, f1 = res['idx'], res['pi'], res['f1']
        f1_0 = float(f1[np.searchsorted(idx, 0)])
        Epi_abs_f1 = float(np.sum(pi * np.abs(f1)))
        rows = []
        for L in (1, 2, 3, 4):
            if maxd < L - 1:
                continue
            region_ids = topL_region_ids(idx, n, children, iso, depth, L)
            ve = var_explained(pi, f1, region_ids)
            r0 = topL_region_ids(np.array([0]), n, children, iso, depth, L)[0]
            pred0 = cond_exp_at(region_ids, ve['uniq'], ve['mu_r'], r0)
            rows.append(dict(L=L, n_regions=ve['n_regions'], frac=ve['frac'],
                              Epi_f=ve['Epi_f'], f1_0_region_pred=pred0,
                              f1_0_exact=f1_0, Epi_abs_f1=Epi_abs_f1,
                              Epi_abs_cond=ve['Epi_abs_cond']))
            print(f'  exact n={n} L={L}: frac={ve["frac"]:.4f} '
                  f'f1(0)={f1_0:.4f} pred={pred0:.4f}', flush=True)
        out['exact'][n] = rows

    for n in (23, 31):
        t0 = time.perf_counter()
        F, pim, modes = lumped_modes(n, Q, ktop=6, sector='same')
        f1 = modes[0]['f']
        rep = orbit_rep_array(F)
        depth = compute_depth(F.children, F.n)
        maxd = max(depth)
        f1_0 = float(f1.reshape(-1)[np.ravel_multi_index(index_of(F, 0), F.dims)])
        Epi_abs_f1 = float(np.sum(pim * np.abs(f1)))
        rows = []
        for L in (1, 2, 3, 4):
            if maxd < L - 1:
                continue
            region_ids = topL_region_ids(rep.reshape(-1), F.n, F.children, F.iso,
                                          depth, L)
            ve = var_explained(pim, f1, region_ids)
            r0 = topL_region_ids(np.array([0]), F.n, F.children, F.iso, depth, L)[0]
            pred0 = cond_exp_at(region_ids, ve['uniq'], ve['mu_r'], r0)
            rows.append(dict(L=L, n_regions=ve['n_regions'], frac=ve['frac'],
                              Epi_f=ve['Epi_f'], f1_0_region_pred=pred0,
                              f1_0_exact=f1_0, Epi_abs_f1=Epi_abs_f1,
                              Epi_abs_cond=ve['Epi_abs_cond']))
            print(f'  lumped n={n} L={L}: frac={ve["frac"]:.4f} '
                  f'f1(0)={f1_0:.4f} pred={pred0:.4f}', flush=True)
        wall = time.perf_counter() - t0
        print(f'  n={n} lumped wall={wall:.1f}s', flush=True)
        out['lumped'][n] = dict(rows=rows, wall_s=wall,
                                 lam1=modes[0]['lam'])
    return out


# =================================================================== TEST 2
def test2():
    print('=== TEST 2: mixed-sector slow mode, exact ===', flush=True)
    out = {}
    for n in (7, 11, 15):
        edge_list, children, parent = build_tree(n, D)
        depth = compute_depth(children, n)
        roles = site_roles(n, D)
        res = exact_mixed(n, Q, edge_list)
        idx, pi, f1 = res['idx'], res['pi'], res['f1']
        Epi_abs_f1 = float(np.sum(pi * np.abs(f1)))

        rows_L = []
        maxd = max(depth)
        for L in (1, 2, 3, 4):
            if maxd < L - 1:
                continue
            verts = [v for v in range(n) if depth[v] < L]
            region_ids = raw_region_ids(idx, verts)
            ve = var_explained(pi, f1, region_ids)
            rows_L.append(dict(L=L, n_regions=ve['n_regions'], frac=ve['frac'],
                                n_vertices=len(verts)))

        deepest = [v for v in range(n) if depth[v] == maxd]
        v0 = deepest[-1]
        rows_r = []
        for r in (1, 2, 3):
            verts = ball_vertices(edge_list, n, v0, r)
            region_ids = raw_region_ids(idx, verts)
            ve = var_explained(pi, f1, region_ids)
            rows_r.append(dict(r=r, n_regions=ve['n_regions'], frac=ve['frac'],
                                n_vertices=len(verts)))
        print(f'  n={n}: top-L fracs={[round(x["frac"],3) for x in rows_L]} '
              f'ball-r fracs={[round(x["frac"],3) for x in rows_r]}', flush=True)
        out[n] = dict(top_L=rows_L, ball_r=rows_r, Epi_abs_f1=Epi_abs_f1,
                      leaf_used=v0)
    return out


# =================================================================== TEST 3
def test3():
    print('=== TEST 3: leading band mode (gap 0.39-0.46), same sign ===',
          flush=True)
    out = {}
    for n in (15, 23):
        t0 = time.perf_counter()
        F, pim, modes = lumped_modes(n, Q, ktop=24, sector='same')
        band = [m for m in modes if 0.39 <= m['gap'] <= 0.46]
        if not band:
            print(f'  n={n}: NO mode in gap range 0.39-0.46 among top 24', flush=True)
            out[n] = dict(error='no mode in gap range')
            continue
        rep = orbit_rep_array(F)
        depth = compute_depth(F.children, F.n)
        deepest = [v for v in range(F.n) if depth[v] == max(depth)]

        best = None
        for m in band:
            f0 = float(m['f'].reshape(-1)[np.ravel_multi_index(index_of(F, 0), F.dims)])
            cand = dict(lam=m['lam'], gap=m['gap'], f0=f0, w=f0 * f0, f=m['f'])
            if best is None or cand['w'] > best['w']:
                best = cand
        fk = best['f']

        edge_list = _edges_of(F)
        rows = []
        for r in (1, 2, 3):
            leaf_fracs = []
            for v0 in deepest:
                verts = ball_vertices(edge_list, F.n, v0, r)
                region_ids = raw_region_ids(rep.reshape(-1), verts)
                ve = var_explained(pim, fk, region_ids)
                leaf_fracs.append(ve['frac'])
            rows.append(dict(r=r, frac_mean=float(np.mean(leaf_fracs)),
                              frac_min=float(np.min(leaf_fracs)),
                              frac_max=float(np.max(leaf_fracs)),
                              n_leaves=len(deepest)))
        wall = time.perf_counter() - t0
        print(f'  n={n}: gap={best["gap"]:.4f} f0^2={best["w"]:.4f} '
              f'ball fracs(mean)={[round(x["frac_mean"],3) for x in rows]} '
              f'wall={wall:.1f}s', flush=True)
        out[n] = dict(lam=best['lam'], gap=best['gap'], f0=best['f0'],
                      w=best['w'], n_leaves_used=len(deepest),
                      n_band_modes_in_range=len(band), rows=rows, wall_s=wall)
    return out


def _edges_of(F):
    """ Rebuild the (i, j) edge list from F.children (F does not keep the flat
    edge list itself). """
    edges = []
    for v in range(F.n):
        for c in F.children[v]:
            edges.append((v, c))
    return edges


# =================================================================== TEST 4
def test4(t1, t2):
    print('=== TEST 4: fixed-size region check ===', flush=True)
    # look for an L that is (a) >90% at every n tested and (b) not obviously
    # growing with n (fraction at n=31 not much higher than at n=7).
    by_L = {}
    for n, rows in t1['exact'].items():
        for row in rows:
            by_L.setdefault(row['L'], {})[n] = row['frac']
    for n, d in t1['lumped'].items():
        for row in d['rows']:
            by_L.setdefault(row['L'], {})[n] = row['frac']

    triggered_L = None
    for L, per_n in sorted(by_L.items()):
        ns = sorted(per_n)
        if len(ns) < 4:
            continue
        vals = [per_n[n] for n in ns]
        if all(v > 0.90 for v in vals) and (max(vals) - min(vals) < 0.05):
            triggered_L = L
            break
    if triggered_L is None:
        print('  NOT triggered: no L is >90% at every n with a stable value.',
              flush=True)
        return dict(triggered=False, by_L=by_L)

    print(f'  TRIGGERED at L={triggered_L}', flush=True)
    notions = json.load(open(NOTIONS_JSON)) if os.path.exists(NOTIONS_JSON) else {}
    slow = {(e['n'], e['q']): e for e in notions.get('slowmode', [])}
    rows = []
    for n in (23, 31):
        row = next(r for r in t1['lumped'][n]['rows'] if r['L'] == triggered_L)
        pred_f0 = row['f1_0_region_pred']
        pred_anti = pred_f0 ** 2
        pred_add = pred_f0 * row['Epi_abs_cond']
        exact_f0 = row['f1_0_exact']
        ref = slow.get((n, 2))
        exact_anti = exact_f0 ** 2
        exact_add = exact_f0 * row['Epi_abs_f1']
        notions_f0 = ref['f1_0'] if ref else None
        rows.append(dict(n=n, L=triggered_L, pred_f1_0=pred_f0,
                          exact_f1_0_lumped=exact_f0, notions_json_f1_0=notions_f0,
                          pred_anticoncentration_amp=pred_anti,
                          exact_anticoncentration_amp=exact_anti,
                          pred_additive_weak_amp=pred_add,
                          exact_additive_weak_amp=exact_add))
        print(f'  n={n}: pred f1(0)={pred_f0:.4f} vs exact(lumped)={exact_f0:.4f} '
              f'vs notions.json={notions_f0}', flush=True)
    return dict(triggered=True, L=triggered_L, rows=rows, by_L=by_L)


def _to_jsonable(o):
    if isinstance(o, dict):
        return {str(k): _to_jsonable(v) for k, v in o.items()
                if not (isinstance(k, str) and k.startswith('_'))
                and k not in ('f', 'uniq', 'mu_r', 'pi_r')}
    if isinstance(o, list):
        return [_to_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o


def main():
    t_start = time.perf_counter()
    t1 = test1()
    t2 = test2()
    t3 = test3()
    t4 = test4(t1, t2)
    out = dict(test1=t1, test2=t2, test3=t3, test4=t4)
    with open(os.path.join(RESULTS_DIR, 'region_profile.json'), 'w') as f:
        json.dump(_to_jsonable(out), f, indent=1)
    print(f'TOTAL wall {time.perf_counter() - t_start:.1f}s', flush=True)


if __name__ == '__main__':
    main()
