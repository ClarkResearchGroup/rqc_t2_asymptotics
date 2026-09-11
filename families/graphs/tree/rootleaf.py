#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Root-mode / leaf-band decomposition (rootleaf.md).

Three parts:
  (1) Band clustering from results/same_band/*.json + mixed-sector packet
      gaps from results/spectral/*.json, compared with mu_anchored's open-
      boundary leaf energy (mu_anchored.md's L,K table, p=0.4/q=2).
  (2) Two-term model eps_anti(t) = w1*exp(-mu*t) + W_leaf(n)*exp(-mu_leaf*t),
      t=T/(n-1), calibrated per-q from n=23 same_band data, W_leaf scaled by
      leaf count (n+1)/2; compared with exact T(1e-3) from reference/
      notions.json and with the full K=24 same-sign mode sum where available.
  (3) Root-mode / band-mode locality: rerun the same_slowmode operator at
      n=15,23,31,q=2, read out the top-2 modes' full eigenvectors on
      Aut(tree)-orbits, and for each orbit find the deepest wall's distance
      from the root (standard depth, root=0); report the pi-weighted E[f^2]
      mass whose walls lie entirely within the top L=1,2,3 levels.
"""

import os
import sys
import json

import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import (                  # noqa: E402
    build as lumped_build, apply_layer as lumped_apply_layer,
    pi_mass as lumped_pi_mass, alloc_buffers, index_of, build_tree)
from shared.kernels import edge_kernel                            # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'same_band')
SPECTRAL_DIR = os.path.join(_HERE, 'results', 'spectral')
NOTIONS_JSON = os.path.join(_HERE, 'reference', 'notions.json')


def load_band(n, q):
    with open(os.path.join(RESULTS_DIR, f'same_band_n{n}_q{q}.json')) as f:
        return json.load(f)


# --------------------------------------------------------------- part (1)
def part1():
    print('\n=== Part 1: band clustering ===')
    rows = []
    for n, q in [(15, 2), (19, 2), (23, 2), (15, 4), (23, 4)]:
        d = load_band(n, q)
        modes = sorted(d['modes'], key=lambda m: -m['lam'])
        mu = modes[0]['gap']
        band = [m for m in modes if 0 < m['gap'] - mu <= 0.15]  # excludes mode 1
        w_leaf = sum(m['w'] for m in band)
        n_leaf = (n + 1) // 2  # 8,10,12 leaves at n=15,19,23
        gaps = [m['gap'] for m in band]
        if band:
            mu_leaf = sum(m['gap']*m['w'] for m in band)/w_leaf
        else:
            mu_leaf = float('nan')
        rows.append(dict(n=n, q=q, mu=mu, n_band=len(band),
                          gap_lo=min(gaps) if gaps else None,
                          gap_hi=max(gaps) if gaps else None,
                          mu_leaf=mu_leaf, W_leaf=w_leaf, n_leaf=n_leaf,
                          W_per_leaf=w_leaf/n_leaf))
        print(f'n={n:2d} q={q}: mu={mu:.4f} band(excl. mode1) N={len(band)} '
              f'gaps=[{min(gaps):.3f},{max(gaps):.3f}] mu_leaf={mu_leaf:.4f} '
              f'W_leaf={w_leaf:.3f} n_leaf={n_leaf} W/leaf={w_leaf/n_leaf:.4f}')

    print('\nMixed-sector packet gaps (results/spectral, n_minus_1_times_1_minus_lam):')
    for fn in ['spectral_n15_mixed_site0.json', 'spectral_n15_mixed_site14.json',
               'spectral_n23_mixed_site0.json', 'spectral_n23_mixed_site11.json',
               'spectral_n24_mixed_site23.json']:
        path = os.path.join(SPECTRAL_DIR, fn)
        if not os.path.exists(path):
            continue
        d = json.load(open(path))
        gaps = sorted(m['n_minus_1_times_1_minus_lam'] for m in d['modes']
                       if m['n_minus_1_times_1_minus_lam'] is not None)
        packet = [g for g in gaps if 0.38 <= g <= 0.46]
        print(f"  {fn}: n={d['n']} site={d['site']} packet(0.38-0.46)={packet}")

    print('\nmu_anchored open-boundary leaf energy, p=0.4/q=2 (from mu_anchored.md):')
    print('  L=2: 0.6077   L=3: 0.4596   L=4: 0.4215  (not converged with L; '
          'q=4 open table not tabulated in mu_anchored.md)')
    return rows


# --------------------------------------------------------------- part (2)
def two_term_T(mu, mu_leaf, w1, w_per_leaf, n, target=1e-3):
    n_leaf = (n + 1)//2
    w_leaf = w_per_leaf*n_leaf

    def eps(t):
        return w1*np.exp(-mu*t) + w_leaf*np.exp(-mu_leaf*t)
    lo, hi = 0.0, 50.0
    while eps(hi) > target and hi < 1e5:
        hi *= 1.5
    from scipy.optimize import brentq
    t_star = brentq(lambda t: eps(t) - target, lo, hi, xtol=1e-10, rtol=1e-12)
    return t_star*(n - 1), t_star


def full_K24_T(n, q, target=1e-3):
    try:
        d = load_band(n, q)
    except FileNotFoundError:
        return None
    modes = d['modes']

    def eps(T):
        return sum(m['w']*m['lam']**T for m in modes)
    from scipy.optimize import brentq
    lo, hi = 0.0, 2000.0
    while eps(hi) > target and hi < 1e6:
        hi *= 1.5
    return brentq(lambda T: eps(T) - target, lo, hi, xtol=1e-6, rtol=1e-12)


def exact_T(notions, n, q, target='0.001'):
    for e in notions['crossings']:
        if e['n'] == n and e['q'] == q:
            ac = e.get('anticoncentration')
            return ac.get(target) if ac else None
    return None


def part2(band_rows):
    print('\n=== Part 2: two-term model ===')
    notions = json.load(open(NOTIONS_JSON))
    by_q = {r['q']: r for r in band_rows if r['n'] == 23}
    ns = {2: list(range(11, 32, 4)), 4: [7, 15, 23, 31]}
    print(f"{'q':>2} {'n':>3} {'exact':>9} {'2term':>9} {'2term/(n-1)':>12} "
          f"{'K24':>9} {'err_2term%':>10} {'err_K24%':>9}")
    for q, nvals in ns.items():
        cal = by_q[q]
        w1 = None
        d23 = load_band(23, q)
        w1 = max(m['w'] for m in d23['modes'] if m['gap'] == cal['mu'])
        for n in nvals:
            T_exact = exact_T(notions, n, q)
            T_2term, t_star = two_term_T(cal['mu'], cal['mu_leaf'], w1,
                                          cal['W_per_leaf'], n)
            T_k24 = full_K24_T(n, q)
            err2 = (100*(T_2term - T_exact)/T_exact) if T_exact else None
            errk = (100*(T_k24 - T_exact)/T_exact) if (T_k24 and T_exact) else None
            def fmt(x, w=9, p=2):
                return f'{x:{w}.{p}f}' if x is not None else ' '*(w-1)+'-'
            print(f'{q:>2} {n:>3} {fmt(T_exact)} {fmt(T_2term)} '
                  f'{fmt(t_star,12,4)} {fmt(T_k24)} {fmt(err2,10)} {fmt(errk,9)}')


# --------------------------------------------------------------- part (3)
def depths(n, d=2):
    _, children, parent = build_tree(n, d)
    dep = [0]*n
    for v in range(1, n):
        dep[v] = dep[parent[v]] + 1
    return dep


def slow_modes(n, q, ktop=14):
    """ Rebuild the same_slowmode.py operator, return (pim, f1, f2, F, dep). """
    F = lumped_build(n, 'same', None, d=2, q=q, query='all_zero', verbose=False)
    kern = edge_kernel(q, 'same')
    alloc_buffers(F, np.float64)
    pim = lumped_pi_mass(F)
    sqrt_pi = np.sqrt(np.maximum(pim, 0.0))
    inv_sqrt_pi = np.where(sqrt_pi > 0, 1.0/np.where(sqrt_pi > 0, sqrt_pi, 1.0), 0.0)
    scale = 1.0/(n - 1)
    dim = F.dim

    def matvec(y):
        x = (sqrt_pi.reshape(-1)*y).reshape(F.dims)
        out = np.empty_like(x)
        lumped_apply_layer(F, x, out, kern)
        out *= scale
        return inv_sqrt_pi.reshape(-1)*out.reshape(-1)

    L = LinearOperator((dim, dim), matvec=matvec, dtype=np.float64)
    k = min(ktop, dim - 2)
    evals, evecs = eigsh(L, k=k, which='LA', tol=1e-10, maxiter=4000)
    order = np.argsort(-evals)
    evals, evecs = evals[order], evecs[:, order]
    nt = [j for j in range(len(evals)) if evals[j] < 1 - 1e-8]

    zi = int(np.ravel_multi_index(index_of(F, 0), F.dims))

    def readout(y):
        f = np.where(sqrt_pi.reshape(-1) > 0,
                      y/np.where(sqrt_pi.reshape(-1) > 0, sqrt_pi.reshape(-1), 1.0),
                      0.0)
        if f[zi] < 0:
            f = -f
        Epi_f2 = float(np.sum(pim.reshape(-1)*f**2))
        return f/np.sqrt(Epi_f2)

    f1 = readout(evecs[:, nt[0]])
    mu = (n - 1)*(1 - evals[nt[0]])
    # leading band mode: largest w=f(0)^2 among modes with gap in (mu, mu+0.15]
    # (same window as same_band.py's part (a); skips near-degenerate root-swap
    # partners at gap~mu that same_slowmode.md flags for n=31).
    band_cand = [j for j in nt[1:] if 0 < (n - 1)*(1 - evals[j]) - mu <= 0.15]
    if not band_cand:
        band_cand = nt[1:2]
    f_cands = [(j, readout(evecs[:, j])) for j in band_cand]
    j2, f2 = max(f_cands, key=lambda jf: jf[1][zi]**2)
    return pim, f1, f2, F, evals[nt[0]], evals[j2]


def orbit_labels(F, n):
    """ Full-tree bitmask (as a Python int) for every orbit, aligned to F's
    flat index order (axis0 bit, then shape_roots' rep, in dims order). """
    dims = F.dims
    nb = int(np.log2(dims[0]))
    bit_verts = F.expanded  # vertices packed as axis-0 bits
    reps = [F.shapes[r].rep for r in F.shape_roots]  # each: array of bitmasks
    # build meshgrid over (bit0.., rep1, rep2, ...) matching np.reshape order
    grids = np.meshgrid(*([np.arange(dims[0])] + [np.arange(len(r)) for r in reps]),
                         indexing='ij')
    bit_idx = grids[0]
    label = np.zeros(dims, dtype=object)
    for i, v in enumerate(bit_verts):
        label = label | (((bit_idx >> i) & 1).astype(object) << int(v))
    for gi, r in enumerate(reps):
        label = label | r[grids[gi + 1]].astype(object)
    return label


def locality(n, q=2, levels=(1, 2, 3)):
    pim, f1, f2, F, lam1, lam2 = slow_modes(n, q)
    dep = depths(n)
    H = max(dep)
    labels = orbit_labels(F, n).reshape(-1)
    pim_flat = pim.reshape(-1)
    f1f = f1.reshape(-1)
    f2f = f2.reshape(-1)

    def maxdepth(lbl):
        if lbl == 0:
            return -1
        d = -1
        x = lbl
        v = 0
        while x:
            if x & 1:
                d = max(d, dep[v])
            x >>= 1
            v += 1
        return d

    def mindepth(lbl):
        if lbl == 0:
            return H + 1
        d = H + 1
        x = lbl
        v = 0
        while x:
            if x & 1:
                d = min(d, dep[v])
            x >>= 1
            v += 1
        return d

    maxd = np.array([maxdepth(int(l)) for l in labels])
    mind = np.array([mindepth(int(l)) for l in labels])

    out = dict(n=n, q=q, H=H, lam1=lam1, lam2=lam2)
    for L in levels:
        mask = maxd <= (L - 1)
        out[f'root_top{L}_pct'] = 100*float(np.sum(pim_flat[mask]*f1f[mask]**2))
        mask_leaf = mind >= (H - (L - 1))
        out[f'band_leaf{L}_pct'] = 100*float(np.sum(pim_flat[mask_leaf]*f2f[mask_leaf]**2))
        out[f'band_top{L}_pct'] = 100*float(np.sum(pim_flat[mask]*f2f[mask]**2))
    return out


def part3():
    print('\n=== Part 3: root-mode / band-mode locality (q=2) ===')
    for n in (15, 23, 31):
        r = locality(n, q=2)
        print(f"n={n}: root mode top1/2/3-level mass = "
              f"{r['root_top1_pct']:.1f}/{r['root_top2_pct']:.1f}/{r['root_top3_pct']:.1f}%  "
              f"| band mode top1/2/3 = {r['band_top1_pct']:.1f}/{r['band_top2_pct']:.1f}/"
              f"{r['band_top3_pct']:.1f}%  bottom1/2/3(near leaves) = "
              f"{r['band_leaf1_pct']:.1f}/{r['band_leaf2_pct']:.1f}/{r['band_leaf3_pct']:.1f}%")
    return None


if __name__ == '__main__':
    import time
    t0 = time.perf_counter()
    rows = part1()
    part2(rows)
    part3()
    print(f'\nTOTAL wall {time.perf_counter()-t0:.1f}s')
