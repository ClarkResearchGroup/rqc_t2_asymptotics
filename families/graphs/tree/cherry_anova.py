#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Cherry-block ANOVA (Efron-Stein) decomposition of the same-sign slow mode
f_1 (and, for comparison, the mixed-sector slow mode and the leading same-
sign band mode) on the block partition of tree/PATTERN's BFS-fill tree:
B_0 = "cherries" (deepest-level parent + its children), remaining blocks =
siblings grouped level by level up to a root singleton. See
cherry_anova_tight.md for results and the exact block counts (VERIFIED IN
CODE below, not trusted from any prose description).

PARITY CAVEAT (shared/kernels.py stationary(), 'same' sector): pi is a
product-of-site measure (site marginal (q+1)/(2q) at 0, (q-1)/(2q) at 1)
CONDITIONED on total Hamming-weight parity. The block-ANOVA decomposition
(orthogonal Hoeffding components under an unconditional product measure) is
therefore exact only up to the parity constraint's cross-block correlation,
which is O(1/n) for n sites and shrinks as n grows. Stated once; not
reproven per call site.

ROUTES USED, per block of code:
  - n=7,11,15 same-sector f_1: exact, full 2^n (weight_profile.exact_same).
  - n=15 mixed-sector f_1: exact, full 2^n (region_profile.exact_mixed),
    RAW bit regions (mode is not Aut(tree)-invariant, matching
    region_profile.py test 2's convention).
  - n=23,31 same-sector f_1: Aut-lumped EXACT for lam1/f1(0)/E|f1| (all-
    zero-query orbit chain, shape_lumped.py, same construction as
    same_slowmode.py) -- but NOT for the per-cherry h(b) table: two routes
    were tried and both failed inside the wall budget --
      (i) shape_lumped.build(..., query='single_zero', marked=<cherry leaf>)
          gives an EXACT per-cherry raw-bit resolution (validated against
          full 2^15 at n=15: frac matches to 5 decimals, see
          cherry_anova_tight.md's cross-check). At n=23 its eigsh took over
          16 CPU-minutes without converging (many near-degenerate
          eigenvalues in the larger Stab(v)-orbit space) -- ABANDONED,
          exceeds the wall budget.
      (ii) the all-zero-query orbit REPRESENTATIVE trick used by
          region_profile.py's test1/test3 (orbit_rep_array + raw_region_ids)
          is FAST but WRONG here: cross-checked against route (i)/full-2^15
          at n=15, it under-reports the cherry fraction by ~20x (0.0015 vs
          0.0302 true). It is a valid proxy for root-anchored top-L regions
          (test1) because those ARE Aut(tree)-orbits as sets; a single
          cherry among many is NOT (Aut(tree) permutes cherries), so the
          "one representative label per orbit" trick silently loses most of
          the raw-bit variation. NOT USED for f_1's h(b) table.
    Given both routes fail (too slow / wrong), n=23,31's h(000)/sqrt(E[h^2])
    is reported as IMPLIED (inverted from the known exact f_1(0) and
    N_cherry under the additive-model ansatz), not extracted. Route (ii) is
    still used, per task instruction and matching test3's own precedent, for
    the (approximate, flagged-unreliable) step-3 band-mode cherry fraction.
"""

import os
import sys
import json
import time
from itertools import product

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import build_tree, build as lumped_build  # noqa: E402
from families.graphs.tree.shape_lumped import (                                  # noqa: E402
    apply_layer as lumped_apply_layer, pi_mass as lumped_pi_mass,
    alloc_buffers, index_of)
from families.graphs.tree.region_profile import (                # noqa: E402
    compute_depth, var_explained, raw_region_ids, orbit_rep_array,
    lumped_modes, exact_mixed)
from families.graphs.tree.weight_profile import exact_same        # noqa: E402
from shared.kernels import edge_kernel                            # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'cherry_anova')
os.makedirs(RESULTS_DIR, exist_ok=True)

Q = 2
D = 2


# ============================================================ block builder
def build_blocks(n):
    """ B_0 = deepest-level (depth maxd-1) parent+children ("cherry" if it has
    children, "lone_leaf_singleton" if not -- verified in code per n, NOT
    assumed); remaining vertices grouped by parent level by level up from
    maxd-2 to 1; root is its own final singleton. Returns (blocks, maxd,
    children, parent, depth) where blocks = [{'vertices': [...], 'kind': str}].
    """
    edge_list, children, parent = build_tree(n, D)
    depth = compute_depth(children, n)
    maxd = max(depth)
    verts_at = {}
    for v in range(n):
        verts_at.setdefault(depth[v], []).append(v)

    blocks = []
    assigned = set()
    for v in sorted(verts_at.get(maxd - 1, [])):
        ch = children[v]
        if ch:
            blocks.append(dict(vertices=[v] + list(ch), kind='cherry'))
        else:
            blocks.append(dict(vertices=[v], kind='lone_leaf_singleton'))
        assigned.add(v)
        assigned.update(ch)
    for L in range(maxd - 2, 0, -1):
        by_parent = {}
        for v in sorted(verts_at.get(L, [])):
            by_parent.setdefault(parent[v], []).append(v)
        for p in sorted(by_parent):
            vs = by_parent[p]
            blocks.append(dict(vertices=vs, kind='sibling_group'))
            assigned.update(vs)
    blocks.append(dict(vertices=[0], kind='root'))
    assigned.add(0)
    assert assigned == set(range(n)), (n, sorted(assigned))
    total = sum(len(b['vertices']) for b in blocks)
    assert total == n, (n, total, blocks)
    return blocks, maxd, children, parent, depth, edge_list


# =========================================================== ANOVA on blocks
def block_anova(idx, pi, f, blocks):
    K = len(blocks)
    fracs = []
    region_tabs = []
    for b in blocks:
        rid = raw_region_ids(idx, b['vertices'])
        ve = var_explained(pi, f, rid)
        fracs.append(ve['frac'])
        region_tabs.append(ve)
    pair_pure_sum = 0.0
    pair_rows = []
    for i in range(K):
        for j in range(i + 1, K):
            verts = blocks[i]['vertices'] + blocks[j]['vertices']
            rid = raw_region_ids(idx, verts)
            ve = var_explained(pi, f, rid)
            pure = ve['frac'] - fracs[i] - fracs[j]
            pair_pure_sum += pure
            pair_rows.append(dict(i=i, j=j, joint=ve['frac'], pure=pure))
    cherry_idx = [i for i, b in enumerate(blocks) if b['kind'] == 'cherry']
    a = float(sum(fracs[i] for i in cherry_idx))
    b_sum = float(sum(fracs))
    c = float(pair_pure_sum)
    d = 1.0 - b_sum - c
    return dict(K=K, kinds=[b['kind'] for b in blocks],
                sizes=[len(b['vertices']) for b in blocks],
                fracs=fracs, a_cherry_only=a, b_all_single=b_sum,
                c_pairwise=c, d_rest=d, n_cherries=len(cherry_idx),
                pair_rows=pair_rows, region_tabs=region_tabs)


def single_site_sum(idx, pi, f, n):
    total = 0.0
    per_v = []
    for v in range(n):
        rid = raw_region_ids(idx, [v])
        ve = var_explained(pi, f, rid)
        per_v.append(ve['frac'])
        total += ve['frac']
    return total, per_v


# ================================================================== STEP 1
def step1():
    print('=== STEP 1: cherry-block ANOVA, same-sector f_1, n=7,11,15 ===',
          flush=True)
    out = {'same': {}, 'mixed15': {}}
    for n in (7, 11, 15):
        blocks, maxd, children, parent, depth, edge_list = build_blocks(n)
        res = exact_same(n, Q, edge_list)
        idx, pi, f1 = res['idx'], res['pi'], res['f1']
        anova = block_anova(idx, pi, f1, blocks)
        site_total, site_per_v = single_site_sum(idx, pi, f1, n)
        out['same'][n] = dict(anova=anova, site_degree1_sum=site_total,
                               site_per_v=site_per_v, lam1=res['lam'][0])
        print(f'  n={n} same: K={anova["K"]} cherries={anova["n_cherries"]} '
              f'a={anova["a_cherry_only"]:.4f} b={anova["b_all_single"]:.4f} '
              f'c={anova["c_pairwise"]:.4f} d={anova["d_rest"]:.4f} '
              f'site_deg1_sum={site_total:.4f}', flush=True)

    # n=15 mixed-sector, raw bits, no orbit quotient (matches test2 convention)
    blocks15, maxd, children, parent, depth, edge_list = build_blocks(15)
    resm = exact_mixed(15, Q, edge_list)
    idxm, pim, f1m = resm['idx'], resm['pi'], resm['f1']
    anovam = block_anova(idxm, pim, f1m, blocks15)
    site_total_m, site_per_v_m = single_site_sum(idxm, pim, f1m, 15)
    out['mixed15'] = dict(anova=anovam, site_degree1_sum=site_total_m,
                           site_per_v=site_per_v_m, lam1=resm['lam1'])
    print(f'  n=15 mixed: a={anovam["a_cherry_only"]:.4f} '
          f'b={anovam["b_all_single"]:.4f} c={anovam["c_pairwise"]:.4f} '
          f'd={anovam["d_rest"]:.4f} site_deg1_sum={site_total_m:.4f}',
          flush=True)
    return out


# ================================================================== STEP 2
def cherry_h_table(idx, pi, f, cherry_verts):
    """ h(b) = E[f | cherry bits=b] - E_pi[f], b in 0..7, bit convention
    bit0=parent, bit1=child_a, bit2=child_b (order = cherry_verts list
    order: [parent, child_a, child_b]). Returns (h_by_b, pi_by_b, Ef, Eh2). """
    rid = raw_region_ids(idx, cherry_verts)
    ve = var_explained(pi, f, rid)
    Ef = ve['Epi_f']
    h_by_b = {}
    pi_by_b = {}
    for b in range(1 << len(cherry_verts)):
        p = np.searchsorted(ve['uniq'], b)
        if p < len(ve['uniq']) and ve['uniq'][p] == b:
            h_by_b[b] = float(ve['mu_r'][p] - Ef)
            pi_by_b[b] = float(ve['pi_r'][p])
        else:
            h_by_b[b] = 0.0
            pi_by_b[b] = 0.0
    Eh2 = float(sum(pi_by_b[b] * h_by_b[b] ** 2 for b in h_by_b))
    return h_by_b, pi_by_b, Ef, Eh2


def additive_model_exact(h_by_b, pi_by_b, N_cherry, Eh2):
    """ Exact enumeration over N_cherry iid copies of the 8(or 4)-point
    (h, pi) law: g = sum h_c, normalized f_pred = g / sqrt(N_cherry*Eh2).
    Returns f_pred(0), E|f_pred| (exact enumeration) and the CLT normal
    approx to E|f_pred| = sqrt(2/pi) (always, since normalized to unit
    variance in the large-N_cherry limit). """
    bs = sorted(h_by_b.keys())
    hs = np.array([h_by_b[b] for b in bs])
    ps = np.array([pi_by_b[b] for b in bs])
    norm = np.sqrt(N_cherry * Eh2)
    # exact convolution via repeated outer-product enumeration (N_cherry<=8,
    # |bs|<=8 -> at most 8^8=16.7M for n=31's 8-vertex? no: N_cherry counts
    # CHERRIES not vertices; |bs| in {4,8}. cap total combos to keep <~1e6.
    total_combos = len(bs) ** N_cherry
    if total_combos > 2_000_000:
        raise ValueError(f'enumeration too large: {len(bs)}^{N_cherry}='
                          f'{total_combos}')
    g_vals = np.array([0.0])
    g_probs = np.array([1.0])
    for _ in range(N_cherry):
        g_vals = (g_vals[:, None] + hs[None, :]).reshape(-1)
        g_probs = (g_probs[:, None] * ps[None, :]).reshape(-1)
    f_pred = g_vals / norm
    Eabs_exact = float(np.sum(g_probs * np.abs(f_pred)))
    f_pred_0 = float(N_cherry * h_by_b[0]) / norm
    Eabs_clt = float(np.sqrt(2.0 / np.pi))
    return dict(f_pred_0=f_pred_0, Eabs_exact=Eabs_exact, Eabs_clt=Eabs_clt,
                anti_amp_pred=f_pred_0 ** 2,
                add_amp_pred_exact=f_pred_0 * Eabs_exact,
                add_amp_pred_clt=f_pred_0 * Eabs_clt)


def step2(step1_out):
    print('=== STEP 2: cherry h(b) table, additive-model predictions ===',
          flush=True)
    out = {}

    # --- n=15 exact ---
    blocks15, maxd15, children15, parent15, depth15, edge_list15 = build_blocks(15)
    res15 = exact_same(15, Q, edge_list15)
    idx15, pi15, f1_15 = res15['idx'], res15['pi'], res15['f1']
    cherries = [b for b in blocks15 if b['kind'] == 'cherry']
    N_cherry_15 = len(cherries)
    h0, pib0, Ef0, Eh2_0 = cherry_h_table(idx15, pi15, f1_15,
                                           cherries[0]['vertices'])
    h1, pib1, Ef1, Eh2_1 = cherry_h_table(idx15, pi15, f1_15,
                                           cherries[1]['vertices'])
    match = all(abs(h0[b] - h1[b]) < 1e-9 for b in h0)
    print(f'  n=15: cherry0 verts={cherries[0]["vertices"]} '
          f'cherry1 verts={cherries[1]["vertices"]} h-match={match} '
          f'Ef~{Ef0:.2e} Eh2={Eh2_0:.6f}', flush=True)
    add15 = additive_model_exact(h0, pib0, N_cherry_15, Eh2_0)
    f1_0_exact = float(f1_15[np.searchsorted(idx15, 0)])
    Eabs_f1_exact = float(np.sum(pi15 * np.abs(f1_15)))
    out['n15'] = dict(N_cherry=N_cherry_15, h_by_b=h0, pi_by_b=pib0,
                       Eh2=Eh2_0, cherry_vertices=cherries[0]['vertices'],
                       h_match_second_cherry=match, additive=add15,
                       f1_0_exact=f1_0_exact, Eabs_f1_exact=Eabs_f1_exact,
                       anti_amp_exact=f1_0_exact ** 2,
                       add_amp_exact=f1_0_exact * Eabs_f1_exact)
    print(f'  n=15: pred f1(0)={add15["f_pred_0"]:.4f} vs exact='
          f'{f1_0_exact:.4f}; pred E|f1|(exact enum)={add15["Eabs_exact"]:.4f} '
          f'(CLT {add15["Eabs_clt"]:.4f}) vs exact={Eabs_f1_exact:.4f}',
          flush=True)

    # --- n=11 exact (2-bit lone-leaf cherry) ---
    blocks11, maxd, children, parent, depth, edge_list = build_blocks(11)
    res11 = exact_same(11, Q, edge_list)
    idx11, pi11, f1_11 = res11['idx'], res11['pi'], res11['f1']
    cherries11 = [b for b in blocks11 if b['kind'] == 'cherry']
    N_cherry_11 = len(cherries11)
    h11, pib11, Ef11, Eh2_11 = cherry_h_table(idx11, pi11, f1_11,
                                               cherries11[0]['vertices'])
    add11 = additive_model_exact(h11, pib11, N_cherry_11, Eh2_11)
    f1_0_exact_11 = float(f1_11[np.searchsorted(idx11, 0)])
    out['n11'] = dict(N_cherry=N_cherry_11, h_by_b=h11, pi_by_b=pib11,
                       Eh2=Eh2_11, cherry_vertices=cherries11[0]['vertices'],
                       additive=add11, f1_0_exact=f1_0_exact_11)
    print(f'  n=11 (2-bit cherry): h={h11}', flush=True)

    # --- n=15 sanity cross-check of the single_zero-query lumped route ---
    p0 = min(v for v in range(15)
             if depth15[v] == maxd15 - 1 and children15[v])
    leaf0, leaf1 = children15[p0]
    F = lumped_build(15, 'same', leaf0, d=2, q=2, query='single_zero',
                      verbose=False)
    kern = edge_kernel(2, 'same')
    alloc_buffers(F, np.float64)
    pim = lumped_pi_mass(F)
    sqrt_pi = np.sqrt(np.maximum(pim, 0.0))
    inv_sqrt_pi = np.where(sqrt_pi > 0,
                            1.0 / np.where(sqrt_pi > 0, sqrt_pi, 1.0), 0.0)
    scale = 1.0 / (15 - 1)
    from scipy.sparse.linalg import eigsh, LinearOperator

    def matvec(y, F=F, kern=kern, scale=scale, sqrt_pi=sqrt_pi,
               inv_sqrt_pi=inv_sqrt_pi):
        x = (sqrt_pi.reshape(-1) * y).reshape(F.dims)
        outv = np.empty_like(x)
        lumped_apply_layer(F, x, outv, kern)
        outv *= scale
        return inv_sqrt_pi.reshape(-1) * outv.reshape(-1)
    Lop = LinearOperator((F.dim, F.dim), matvec=matvec, dtype=np.float64)
    evals, evecs = eigsh(Lop, k=6, which='LA', tol=1e-10, maxiter=4000)
    order = np.argsort(-evals)
    evals, evecs = evals[order], evecs[:, order]
    zero_idx = index_of(F, 0)
    nt = [j for j in range(len(evals)) if evals[j] < 1 - 1e-8][0]
    fF = np.where(sqrt_pi.reshape(-1) > 0,
                  evecs[:, nt] / np.where(sqrt_pi.reshape(-1) > 0,
                                          sqrt_pi.reshape(-1), 1.0),
                  0.0).reshape(F.dims)
    if fF[zero_idx] < 0:
        fF = -fF
    fF = fF / np.sqrt(float(np.sum(pim * fF ** 2)))
    bitpos = {v: i for i, v in enumerate(F.expanded)}
    cherry_verts0 = [p0, leaf0, leaf1]
    assert all(v in bitpos for v in cherry_verts0)
    rest = int(np.prod(F.dims[1:])) if len(F.dims) > 1 else 1
    axis0 = np.arange(F.dims[0])
    region0 = np.zeros(F.dims[0], dtype=np.int64)
    for pos, v in enumerate(cherry_verts0):
        region0 |= ((axis0 >> bitpos[v]) & 1) << pos
    region_ids = np.repeat(region0, rest)
    ve_sz = var_explained(pim.reshape(-1), fF.reshape(-1), region_ids)
    cross_check = dict(
        lam1_single_zero_route=float(evals[nt]), lam1_exact=res15['lam'][0],
        f1_0_single_zero_route=float(fF[zero_idx]), f1_0_exact=f1_0_exact,
        frac_single_zero_route=float(ve_sz['frac']),
        frac_exact_full2n=block_anova(idx15, pi15, f1_15,
                                       [cherries[0]])['fracs'][0])
    out['n15_single_zero_cross_check'] = cross_check
    print(f'  n=15 cross-check: lam1 {cross_check["lam1_single_zero_route"]:.6f} '
          f'vs {cross_check["lam1_exact"]:.6f}; frac '
          f'{cross_check["frac_single_zero_route"]:.4f} vs '
          f'{cross_check["frac_exact_full2n"]:.4f}', flush=True)

    # --- n=23, 31: orbit-rep proxy attempted and shown to fail; report only
    # the IMPLIED h(000)/sqrt(Eh2) via inversion of the known exact f1(0). ---
    same_slow = {23: dict(f1_0=1.716, Eabs_f1=0.885, N_cherry=4),
                 31: dict(f1_0=1.561, Eabs_f1=0.886, N_cherry=8)}
    implied = {}
    for n, d in same_slow.items():
        ratio = d['f1_0'] / np.sqrt(d['N_cherry'])   # implied h(000)/sqrt(Eh2)
        implied[n] = dict(N_cherry=d['N_cherry'], f1_0_exact_lumped=d['f1_0'],
                           Eabs_f1_exact_lumped=d['Eabs_f1'],
                           implied_h0_over_sqrtEh2=float(ratio),
                           anti_amp_exact=d['f1_0'] ** 2,
                           add_amp_exact=d['f1_0'] * d['Eabs_f1'])
    out['n23_n31_implied'] = implied
    n15_ratio = h0[0] / np.sqrt(Eh2_0)
    print(f'  n=15 EXTRACTED h(000)/sqrt(Eh2) = {n15_ratio:.4f}; '
          f'n=23 IMPLIED = {implied[23]["implied_h0_over_sqrtEh2"]:.4f}; '
          f'n=31 IMPLIED = {implied[31]["implied_h0_over_sqrtEh2"]:.4f}',
          flush=True)
    out['n15_extracted_h0_over_sqrtEh2'] = float(n15_ratio)
    return out


# ================================================================== STEP 3
def step3():
    print('=== STEP 3: cherry-only fraction, leading same-sign band mode, '
          'n=15,23 (orbit-rep PROXY, flagged unreliable per step2 '
          'cross-check) ===', flush=True)
    out = {}
    for n in (15, 23):
        t0 = time.perf_counter()
        F, pim, modes = lumped_modes(n, Q, ktop=24, sector='same')
        band = [m for m in modes if 0.39 <= m['gap'] <= 0.46]
        if not band:
            out[n] = dict(error='no mode in gap range')
            continue
        best = max(band, key=lambda m: (m['f'].reshape(-1)[
            np.ravel_multi_index(index_of(F, 0), F.dims)]) ** 2)
        fk = best['f']
        blocks, maxd, children, parent, depth, edge_list = build_blocks(n)
        cherries = [b for b in blocks if b['kind'] == 'cherry']
        rep = orbit_rep_array(F)
        fracs = []
        for cb in cherries:
            rid = raw_region_ids(rep.reshape(-1), cb['vertices'])
            ve = var_explained(pim, fk, rid)
            fracs.append(ve['frac'])
        wall = time.perf_counter() - t0
        out[n] = dict(gap=best['gap'], lam=best['lam'],
                       n_cherries=len(cherries), fracs=fracs,
                       cherry_only_sum_a=float(np.sum(fracs)),
                       wall_s=wall)
        print(f'  n={n}: gap={best["gap"]:.4f} n_cherries={len(cherries)} '
              f'sum(frac_i)={np.sum(fracs):.4f} '
              f'(mean {np.mean(fracs):.4f}, min {np.min(fracs):.4f}, '
              f'max {np.max(fracs):.4f}) wall={wall:.1f}s', flush=True)
    return out


def _to_jsonable(o):
    if isinstance(o, dict):
        return {str(k): _to_jsonable(v) for k, v in o.items()}
    if isinstance(o, list):
        return [_to_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o


def main():
    t0 = time.perf_counter()
    out = {}
    out['step1'] = step1()
    out['step2'] = step2(out['step1'])
    out['step3'] = step3()
    wall = time.perf_counter() - t0
    out['wall_s'] = wall
    with open(os.path.join(RESULTS_DIR, 'cherry_anova.json'), 'w') as f:
        json.dump(_to_jsonable(out), f, indent=1)
    print(f'TOTAL wall {wall:.1f}s', flush=True)


if __name__ == '__main__':
    main()
