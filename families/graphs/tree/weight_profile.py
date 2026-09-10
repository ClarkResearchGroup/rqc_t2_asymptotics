#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Is the same-sign slow eigenfunction f_1 (close to) a function of Hamming
weight W alone -- specifically the linear Krawtchouk mode
g(W) = (W - n*p1)/sqrt(n*p1*(1-p1)), p1 = (q-1)/(2*q) (site marginal
P(bit=1); q=2 gives p1=1/4, the task's (W-n/4)/sqrt(3n/16))?

Three parts, see families/graphs/tree/weight_profile.md for results:
  1. exact f_1 (n=7,11,15, q=2; also q=3 at n=7,11): weight-only and
     linear-mode fractions of E_pi[f_1^2]; profile E_pi[f_1|W] vs the linear
     mode; weak amplitudes f_1(0)^2, f_1(0)*E_pi|f_1|; same for f_2.
  2. transform f_same -> f_mixed via prop:sectorsim's M_n = m^{tensor n}
     (theory/convergence_reductions.tex line ~1087); reproduce the exact
     mixed rank-1 amplitude A(v); closed-form linear-mode-only prediction.
  3. larger n (23, 31 at q=2; 15, 31 at q=3,4) via the Aut-lumped all-zero-
     query operator (shape_lumped.py) -- exact for the all-zero row.

Uses build_M_sector's approach (families/graphs/tree/eigfn_anatomy.py) but
re-implemented here with q as a parameter (eigfn_anatomy.build_M_sector
hardcodes q=2) -- everything else (sign conventions, pi via
shared.kernels.stationary) matches that script exactly, for direct
comparability with its stored numbers.
"""

import os
import sys
import json
import time

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh, LinearOperator

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import (                  # noqa: E402
    build_tree, build as lumped_build, pi_mass as lumped_pi_mass)
from families.graphs.tree.shape_lumped import apply_layer as lumped_apply_layer  # noqa: E402
from families.graphs.tree.ensemble import site_roles              # noqa: E402
from shared.kernels import edge_kernel, stationary                # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'weight_profile')
os.makedirs(RESULTS_DIR, exist_ok=True)


# =========================================================== exact (full 2^n)
def build_M_sector_q(n, edge_list, sector, q):
    """ `eigfn_anatomy.build_M_sector`, q as a parameter (that module hard-
    codes q=2 at module scope). """
    N = 1 << n
    K = edge_kernel(q, sector)
    scale = 1.0/(n - 1)
    b = np.arange(N, dtype=np.int64)
    rows_all, cols_all, data_all = [], [], []
    for (i, j) in edge_list:
        bi = (b >> i) & 1
        bj = (b >> j) & 1
        r = 2*bi + bj
        base = b & ~np.int64((1 << i) | (1 << j))
        for c in range(4):
            w = K[r, c]
            nz = w != 0.0
            if not np.any(nz):
                continue
            ci, cj = c >> 1, c & 1
            newb = base[nz] | (ci << i) | (cj << j)
            rows_all.append(b[nz])
            cols_all.append(newb)
            data_all.append(w[nz]*scale)
    rows = np.concatenate(rows_all)
    cols = np.concatenate(cols_all)
    data = np.concatenate(data_all)
    return coo_matrix((data, (rows, cols)), shape=(N, N)).tocsr()


def popcount(arr):
    return np.bitwise_count(arr.astype(np.int64))


def p1_of(q):
    return (q - 1)/(2.0*q)


def krawtchouk_g(W, n, q):
    p1 = p1_of(q)
    return (W - n*p1)/np.sqrt(n*p1*(1.0 - p1))


def exact_same(n, q, edge_list=None, parity=0, ktop=8):
    """ Exact same-sector f_1, f_2 on the parity-`parity` block, sign-fixed
    (f_1(all-zero) > 0, f_2 anchored on its largest-|value| support point) --
    identical convention to eigfn_anatomy.analyze. """
    if edge_list is None:
        edge_list, _, _ = build_tree(n, 2)
    M = build_M_sector_q(n, edge_list, 'same', q)
    pi_full = stationary(n, q, 'same', parity=parity)
    idx = np.nonzero(pi_full > 0)[0]
    pi_sub = pi_full[idx]
    Msub = M[idx][:, idx]
    sqrt_pi = np.sqrt(pi_sub)
    S = diags(sqrt_pi) @ Msub @ diags(1.0/sqrt_pi)
    S = (S + S.T)*0.5
    evals, evecs = eigsh(S, k=min(ktop, S.shape[0] - 1), which='LA')
    order = np.argsort(-evals)
    evals, evecs = evals[order], evecs[:, order]
    nontrivial = [k for k in range(len(evals)) if evals[k] < 1 - 1e-8]
    lam = evals[nontrivial][:2]
    Y = evecs[:, nontrivial][:, :2]
    F = Y/sqrt_pi[:, None]
    pos0 = int(np.searchsorted(idx, 0))
    assert idx[pos0] == 0
    if F[pos0, 0] < 0:
        F[:, 0] *= -1
    if F.shape[1] > 1 and F[np.argmax(np.abs(F[:, 1])), 1] < 0:
        F[:, 1] *= -1
    weight = popcount(idx)
    return dict(n=n, q=q, idx=idx, pi=pi_sub, weight=weight,
                lam=lam.tolist(), f1=F[:, 0],
                f2=(F[:, 1] if F.shape[1] > 1 else None))


def weight_profile_stats(pi, weight, f, n, q):
    """ E_pi[f|W] table, weight-only fraction, linear-mode fraction/coeff. """
    total = float(np.sum(pi*f**2))
    wmax = int(weight.max())
    rows = []
    frac_num = 0.0
    for w in range(0, wmax + 1):
        m = weight == w
        if not np.any(m):
            continue
        pw = float(np.sum(pi[m]))
        mu_w = float(np.sum(pi[m]*f[m])/pw)
        frac_num += pw*mu_w**2
        rows.append(dict(W=w, pi_W=pw, Epi_f_given_W=mu_w))
    frac_W = frac_num/total
    g = krawtchouk_g(weight.astype(float), n, q)
    c = float(np.sum(pi*f*g))          # E_pi[f g]; g has E_pi[g^2]=1, E_pi[g]=0
    frac_lin = c*c/total
    g_of_w = {r['W']: float(krawtchouk_g(np.array([r['W']]), n, q)[0])
              for r in rows}
    for r in rows:
        gw = g_of_w[r['W']]
        r['g_W'] = gw
        r['linear_pred'] = c*gw
        r['ratio_to_linear'] = (r['Epi_f_given_W']/(c*gw)
                                 if abs(c*gw) > 1e-12 else None)
    return dict(total_Epi_f2=total, frac_function_of_W=frac_W,
                frac_linear=frac_lin, linear_coeff=c, profile=rows)


# ================================================================== Part 1
def part1(ns=(7, 11, 15), extra_q3_ns=(7, 11)):
    out = {}
    for n in ns:
        edge_list, _, _ = build_tree(n, 2)
        res = exact_same(n, 2, edge_list)
        pi, weight, f1, f2 = res['pi'], res['weight'], res['f1'], res['f2']
        stat1 = weight_profile_stats(pi, weight, f1, n, 2)
        stat2 = weight_profile_stats(pi, weight, f2, n, 2)
        f1_0 = float(f1[np.searchsorted(res['idx'], 0)])
        Epi_abs_f1 = float(np.sum(pi*np.abs(f1)))
        lin_g0 = float(krawtchouk_g(np.array([0.0]), n, 2)[0])
        lin_pred_f0 = stat1['linear_coeff']*lin_g0
        # E|g| for a Binomial(n, p1) shifted/scaled -> mean abs deviation
        from scipy.stats import binom
        p1 = p1_of(2)
        wgrid = np.arange(0, n + 1)
        pmf = binom.pmf(wgrid, n, p1)
        g_grid = krawtchouk_g(wgrid.astype(float), n, 2)
        Epi_abs_g = float(np.sum(pmf*np.abs(g_grid)))
        lin_pred_Eabs = abs(stat1['linear_coeff'])*Epi_abs_g
        out[n] = dict(
            lam1=res['lam'][0], lam2=res['lam'][1] if len(res['lam']) > 1 else None,
            f1_stats=stat1, f2_stats=stat2,
            f1_0=f1_0, sqrt_n3=float(np.sqrt(n/3.0)),
            lin_pred_f1_0=lin_pred_f0,
            Epi_abs_f1=Epi_abs_f1, Epi_abs_g=Epi_abs_g,
            lin_pred_Epi_abs_f1=lin_pred_Eabs,
            anticoncentration_amp_exact=f1_0**2,
            anticoncentration_amp_linpred=lin_pred_f0**2,
            additive_weak_amp_exact=f1_0*Epi_abs_f1,
            additive_weak_amp_linpred=lin_pred_f0*lin_pred_Eabs,
        )
        print(f'part1 n={n} q=2 done: frac_W={stat1["frac_function_of_W"]:.4f} '
              f'frac_lin={stat1["frac_linear"]:.4f}', flush=True)
    out_q3 = {}
    for n in extra_q3_ns:
        edge_list, _, _ = build_tree(n, 2)
        res = exact_same(n, 3, edge_list)
        pi, weight, f1 = res['pi'], res['weight'], res['f1']
        stat1 = weight_profile_stats(pi, weight, f1, n, 3)
        out_q3[n] = dict(lam1=res['lam'][0], f1_stats=stat1)
        print(f'part1 n={n} q=3 done: frac_W={stat1["frac_function_of_W"]:.4f} '
              f'frac_lin={stat1["frac_linear"]:.4f}', flush=True)
    return dict(q2=out, q3=out_q3)


# ================================================================== Part 2
def transform_site_local(farr, n, mat):
    """ Apply the site-local 2x2 `mat` to every one of `n` axes of a dense
    2^n array (same per-axis contraction as eigfn_anatomy.walsh_coeffs). """
    A = farr.reshape((2,)*n).astype(np.float64)
    for ax in range(n):
        A = np.moveaxis(A, ax, 0)
        A = np.tensordot(mat, A, axes=(1, 0))
        A = np.moveaxis(A, 0, ax)
    return A.reshape(-1)


def part2(ns=(7, 11, 15), q=2):
    m = np.array([[1.0, -1.0], [q + 1.0, q - 1.0]])
    out = {}
    for n in ns:
        edge_list, children, parent = build_tree(n, 2)
        roles = site_roles(n, 2)
        depth = [roles[v]['depth'] for v in range(n)]

        res_same = exact_same(n, q, edge_list, parity=0)
        f_same_full = np.zeros(1 << n)
        f_same_full[res_same['idx']] = res_same['f1']

        # exact mixed f_1, same convention as eigfn_anatomy.analyze
        M_mixed = build_M_sector_q(n, edge_list, 'mixed', q)
        pi_mixed_full = stationary(n, q, 'mixed')
        idx_m = np.nonzero(pi_mixed_full > 0)[0]
        pi_m = pi_mixed_full[idx_m]
        Msub = M_mixed[idx_m][:, idx_m]
        sqrt_pi_m = np.sqrt(pi_m)
        S = diags(sqrt_pi_m) @ Msub @ diags(1.0/sqrt_pi_m)
        S = (S + S.T)*0.5
        evals, evecs = eigsh(S, k=8, which='LA')
        order = np.argsort(-evals)
        evals, evecs = evals[order], evecs[:, order]
        nt = [k for k in range(len(evals)) if evals[k] < 1 - 1e-8]
        f_mixed_exact = (evecs[:, nt[0]]/sqrt_pi_m)
        full_mask = (1 << n) - 1
        w1 = np.array([full_mask ^ (1 << v) for v in range(n)])
        anchor = f_mixed_exact[np.searchsorted(idx_m, w1)].mean()
        if anchor < 0:
            f_mixed_exact *= -1
        f_mixed_exact_full = np.zeros(1 << n)
        f_mixed_exact_full[idx_m] = f_mixed_exact
        Epi_abs_exact = float(np.sum(pi_m*np.abs(f_mixed_exact)))

        # candidate = M_n @ f_same_full
        cand_full = transform_site_local(f_same_full, n, m)
        allones_val = float(cand_full[full_mask])
        cand_sub = cand_full[idx_m]
        norm_cand = float(np.sqrt(np.sum(pi_m*cand_sub**2)))
        cand_norm = cand_sub/norm_cand
        anchor_c = cand_norm[np.searchsorted(idx_m, w1)].mean()
        if anchor_c < 0:
            cand_norm = -cand_norm
        # residual vs exact (both unit-normalised, sign-fixed -> comparable directly)
        resid = float(np.max(np.abs(cand_norm - f_mixed_exact)))
        resid_rel_l2 = float(np.linalg.norm(cand_norm - f_mixed_exact) /
                              np.linalg.norm(f_mixed_exact))

        Epi_abs_cand = float(np.sum(pi_m*np.abs(cand_norm)))
        rows = []
        for v in range(n):
            label = full_mask ^ (1 << v)
            p = np.searchsorted(idx_m, label)
            f_ex = float(f_mixed_exact[p])
            f_ca = float(cand_norm[p])
            A_exact = abs(f_ex)*Epi_abs_exact
            A_cand = abs(f_ca)*Epi_abs_cand
            rows.append(dict(v=v, depth=depth[v], A_exact=A_exact,
                              A_from_transform=A_cand,
                              ratio=A_cand/A_exact))

        # closed-form pure-linear-mode prediction (derivation in .md): A=1
        # exactly, all n, all v. Verify numerically: transform of g_same alone.
        g_same_full = np.zeros(1 << n)
        g_same_full[res_same['idx']] = krawtchouk_g(
            res_same['weight'].astype(float), n, q)
        g_cand_full = transform_site_local(g_same_full, n, m)
        g_cand_sub = g_cand_full[idx_m]
        norm_g = float(np.sqrt(np.sum(pi_m*g_cand_sub**2)))
        g_cand_norm = g_cand_sub/norm_g
        Epi_abs_g_cand = float(np.sum(pi_m*np.abs(g_cand_norm)))
        v0_label = full_mask ^ 1
        p0 = np.searchsorted(idx_m, v0_label)
        A_linear_closed = abs(float(g_cand_norm[p0]))*Epi_abs_g_cand
        # off-shell check: is g_cand zero away from weight-(n-1) labels?
        w_labels = popcount(idx_m)
        off_shell = np.abs(g_cand_sub[w_labels != n - 1]).max()
        on_shell_spread = float(np.ptp(g_cand_sub[w_labels == n - 1]))

        out[n] = dict(
            lam_same=res_same['lam'][0],
            allones_val_of_candidate=allones_val,
            residual_max=resid, residual_rel_l2=resid_rel_l2,
            Epi_abs_f_mixed_exact=Epi_abs_exact,
            single_zero_A=rows,
            A_linear_closed_form=A_linear_closed,
            A_linear_off_shell_max=float(off_shell),
            A_linear_on_shell_spread=on_shell_spread,
        )
        print(f'part2 n={n}: residual_max={resid:.2e} '
              f'A_exact(deepest)={rows[-1]["A_exact"]:.2f} '
              f'A_linear_closed={A_linear_closed:.4f}', flush=True)
    return out


# ================================================================== Part 3
def lumped_weight_tensor(F):
    nb = len(F.expanded)
    bit_w = np.bitwise_count(np.arange(1 << nb, dtype=np.int64)).astype(np.int64)
    W = bit_w.reshape((1 << nb,) + (1,)*len(F.shape_roots))
    for ax, r in enumerate(F.shape_roots, start=1):
        shape = [1]*len(F.dims)
        shape[ax] = F.dims[ax]
        W = W + F.shapes[r].ones.reshape(shape)
    return W


def lumped_f1(n, sector, q, ktop=3, tol=1e-10, maxiter=2000):
    F = lumped_build(n, sector, None, d=2, q=q, query='all_zero', verbose=False)
    kern = edge_kernel(q, sector)
    from families.graphs.tree.shape_lumped import alloc_buffers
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
        return (inv_sqrt_pi.reshape(-1)*out.reshape(-1))

    L = LinearOperator((dim, dim), matvec=matvec, dtype=np.float64)
    evals, evecs = eigsh(L, k=min(ktop, dim - 2), which='LA',
                          tol=tol, maxiter=maxiter)
    order = np.argsort(-evals)
    evals, evecs = evals[order], evecs[:, order]
    nt = [k for k in range(len(evals)) if evals[k] < 1 - 1e-8]
    lam1 = float(evals[nt[0]])
    y1 = evecs[:, nt[0]]
    f1 = np.where(sqrt_pi.reshape(-1) > 0, y1/np.where(
        sqrt_pi.reshape(-1) > 0, sqrt_pi.reshape(-1), 1.0), 0.0)
    f1 = f1.reshape(F.dims)
    W = lumped_weight_tensor(F)
    all_zero_idx = tuple([0]*len(F.dims))
    if f1[all_zero_idx] < 0:
        f1 = -f1
    pi_t = pim
    Epi_f2 = float(np.sum(pi_t*f1**2))
    f1n = f1/np.sqrt(Epi_f2)
    wmax = int(W.max())
    rows = []
    total = float(np.sum(pi_t*f1n**2))
    frac_num = 0.0
    for w in range(0, wmax + 1):
        mask = (W == w)
        if not np.any(mask):
            continue
        pw = float(np.sum(pi_t[mask]))
        if pw <= 0:
            continue
        mu_w = float(np.sum(pi_t[mask]*f1n[mask])/pw)
        frac_num += pw*mu_w**2
        rows.append(dict(W=w, pi_W=pw, Epi_f_given_W=mu_w))
    frac_W = frac_num/total
    g = krawtchouk_g(W.astype(float), n, q)
    c = float(np.sum(pi_t*f1n*g))
    frac_lin = c*c/total
    f1_0 = float(f1n[all_zero_idx])
    Epi_abs_f1 = float(np.sum(pi_t*np.abs(f1n)))
    _p1 = p1_of(q)
    return dict(n=n, q=q, dim=int(dim), lam1=lam1, f1_0=f1_0,
                sqrt_n3=float(np.sqrt(n*_p1/(1 - _p1))),
                Epi_abs_f1=Epi_abs_f1, frac_function_of_W=frac_W,
                frac_linear=frac_lin, profile=rows)


def part3():
    out = {}
    jobs = [(23, 2), (31, 2), (15, 3), (31, 3), (15, 4), (31, 4)]
    for n, q in jobs:
        t0 = time.perf_counter()
        try:
            r = lumped_f1(n, 'same', q)
            r['wall_s'] = time.perf_counter() - t0
            out[f'{n}_{q}'] = r
            print(f'part3 n={n} q={q}: lam1={r["lam1"]:.6f} '
                  f'f1(0)/sqrt={r["f1_0"]/r["sqrt_n3"]:.4f} '
                  f'frac_W={r["frac_function_of_W"]:.3f} '
                  f'frac_lin={r["frac_linear"]:.3f} wall={r["wall_s"]:.1f}s',
                  flush=True)
        except Exception as e:
            out[f'{n}_{q}'] = dict(error=str(e))
            print(f'part3 n={n} q={q}: FAILED {e}', flush=True)
    return out


def _dump(name, obj):
    def conv(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        raise TypeError(type(o))
    with open(os.path.join(RESULTS_DIR, name), 'w') as f:
        json.dump(obj, f, indent=1, default=conv)


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if which in ('all', '1'):
        r1 = part1()
        _dump('part1.json', r1)
    if which in ('all', '2'):
        r2 = part2()
        _dump('part2.json', r2)
    if which in ('all', '3'):
        r3 = part3()
        _dump('part3.json', r3)


if __name__ == '__main__':
    main()
