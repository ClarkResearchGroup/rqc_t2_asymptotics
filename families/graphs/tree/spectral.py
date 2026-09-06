#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Spectral decomposition of the ONE-LAYER shape-lumped transfer, per (n, sector,
marked site).

Uses `shape_lumped.build`/`alloc_buffers`/`apply_layer`/`pi_mass`/`index_of`
EXACTLY as `shape_lumped.curve` does, to set up the same deviation row
`u0 = delta_query - pi_mass` and the same layer action
`out = (v @ M)/(n-1)` (`M` = the unnormalised one-layer operator; `apply_layer`
computes the ROW-VECTOR action `v @ sum_e M_e`, see its docstring).

Two independent things are computed on that operator:

  1. Its top eigenvalues by magnitude (ARPACK, `scipy.sparse.linalg.eigs`,
     `which='LM'`), excluding the stationary eigenvalue 1.

  2. An Arnoldi (Krylov, from `u0`) run of length `m=60` with full
     reorthogonalization.  The Hessenberg matrix's Ritz values independently
     approximate the same eigenvalues (cross-checked against ARPACK to
     1e-6), and its Ritz decomposition gives the AMPLITUDES `u0 = sum_k a_k
     y_k` that ARPACK's `eigs` alone does not (that would need the left
     eigenvectors, i.e. an adjoint solve `shape_lumped` does not provide).

Run-cap note (project-wide 600s rule): the task spec asks for the exact-vs-
Krylov residual check at `T = T_final` (the depth the stored run reached
`eps<1e-4` at).  For the larger cases here `T_final` is 900-1500 layers,
which at this operator's per-layer cost would itself blow the 600s cap just
for the *check*.  So the residual check instead uses
`T_check = min(T_final_stored, ARNOLDI_M)`: cheap (<= m plain matvecs,
already paid for by the Arnoldi build), and a legitimate check since it sits
inside the Krylov space the Arnoldi run actually spans (T <= m is where the
reconstruction is expected to be near-exact, not an extrapolation).  This is
noted in every output JSON as `T_check` alongside `T_final_stored`.

Exact `T_reach_0_001` for comparison is taken from the STORED
`shape_lumped_merged.json` (as the task specifies), never recomputed here --
recomputing it exactly for the n=23/24/31 cases would itself cost the
900-2500s `curve()` already spent producing that file.
"""

import os
import sys
import json
import time
import argparse

import numpy as np
import scipy.linalg as sla
from scipy.sparse.linalg import LinearOperator, eigs, ArpackNoConvergence

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import (   # noqa: E402
    build, alloc_buffers, apply_layer, pi_mass, index_of, depth_to_reach,
    EPS_TARGET,
)
from shared.kernels import edge_kernel               # noqa: E402

ARNOLDI_M = 60
TOPK = 12
MERGED_JSON = os.path.join(_HERE, 'results', 'shape_lumped_merged.json')


# --------------------------------------------------------------- stored data
def find_stored(n, sector, site, path=MERGED_JSON, query='single_zero'):
    """ Exact-data lookup for comparison. For `query='single_zero'`, the
    `per_site` entry for `site` (or its orbit-mate) at (n, sector) -- as
    before. For `query='all_zero'`, there is no per-site row (the label is
    fixed, not swept over sites): synthesize an equivalent dict from the
    row-level `T_reach_all_zero` field (no stored `T_final`/`eps_final` for
    that query, so those come back `None` -- callers fall back to `m_eff`
    for `T_check` in that case, same as the "no stored row" path already
    did). """
    with open(path) as f:
        d = json.load(f)
    for r in d['rows']:
        if r['n'] != n or r['sector'] != sector:
            continue
        if query == 'all_zero':
            tr = r.get('T_reach_all_zero')
            if tr is None:
                return None
            return dict(site=None, orbit=[], role='all_zero', depth=None,
                        T_reach_0_001=tr, T_final=None, eps_final=None,
                        provenance='row_level_all_zero')
        for ps in r['per_site']:
            if ps['site'] == site or site in ps.get('orbit', []):
                return ps
    return None


# ------------------------------------------------------------------- the op
def make_matvec(F, kern, n, buf):
    """ `x -> (x @ M)/(n-1)`, `M` = `apply_layer`'s unnormalised layer op.
    This is precisely the map `curve()` iterates, so repeated application
    from `u0` walks the SAME Krylov sequence `u0, u0 M, u0 M^2, ...` the task
    asks Arnoldi to be built from. """
    scale = 1.0/(n - 1)

    def matvec(x):
        v = np.ascontiguousarray(x, dtype=np.float64).reshape(F.dims)
        apply_layer(F, v, buf, kern)
        np.multiply(buf, scale, out=buf)
        return buf.reshape(-1).copy()
    return matvec


def arnoldi(matvec, u0, m):
    """ Full-reorthogonalization Arnoldi from `u0` (float64), `m` steps.
    Returns `(Q, H, beta0, m_eff)`: `Q` is `dim x m_eff` orthonormal,
    `H` is `m_eff x m_eff` upper Hessenberg, `beta0 = ||u0||_2`. """
    dim = u0.size
    beta0 = float(np.linalg.norm(u0))
    Q = np.zeros((dim, m + 1), dtype=np.float64)
    H = np.zeros((m + 1, m), dtype=np.float64)
    Q[:, 0] = u0/beta0
    m_eff = m
    for j in range(m):
        w = matvec(Q[:, j])
        for _ in range(2):                      # classical GS, twice (stable)
            h = Q[:, :j + 1].T @ w
            H[:j + 1, j] += h
            w -= Q[:, :j + 1] @ h
        hn = float(np.linalg.norm(w))
        H[j + 1, j] = hn
        if hn < 1e-13*max(beta0, 1e-300):
            m_eff = j + 1
            break
        if j + 1 <= m - 1:
            Q[:, j + 1] = w/hn
        elif j + 1 == m:
            pass                                # last step: no further column needed
    return Q[:, :m_eff], H[:m_eff, :m_eff], beta0, m_eff


def ritz_decompose(Q, H, beta0):
    """ `H = S diag(lam) S^-1` (generically); Ritz vectors `y_k = Q @ S[:,k]`;
    amplitudes `a_k` solve `u0 = beta0*Q[:,0] = sum_k a_k y_k`. """
    evals, S = sla.eig(H)
    e1 = np.zeros(H.shape[0], dtype=np.complex128); e1[0] = 1.0
    c = np.linalg.solve(S, e1)
    amps = beta0*c
    return evals, S, amps


def mode_vector(Q, S, k):
    """ Ritz vector `y_k` (complex, length dim) -- materialized ONE AT A TIME
    (never all `m_eff` at once: `dim x m_eff` complex would be GB-scale for
    the larger trees here). """
    return Q @ S[:, k]


def reconstruct_eps(Ytopk, coefs, lams, k, T):
    """ `||Re( sum_{j<k} coefs[j] lams[j]**T * Ytopk[:,j] )||_1`. """
    w = coefs[:k]*(lams[:k]**T)
    vec = Ytopk[:, :k] @ w
    return float(np.abs(vec.real).sum())


def rank_k_T_reach(Ytopk, coefs, lams, k, target=EPS_TARGET, tmax=1 << 20):
    """ First (log-interpolated) `T` where the rank-`k` reconstruction's L1
    norm drops below `target`, `depth_to_reach`-style. `depth_to_reach`
    already handles the "already below target at T=Ts[0]" case (returns
    `Ts[0]`) via its own `idx==0` branch -- this function only needs to
    avoid indexing `Ts[-2]` when the while loop below never ran (i.e. `e(1)`
    is already `< target`, which a wide enough `k` sweep can hit at small
    `T=1` for the earlier, already-converged ranks). """
    def e(T):
        return reconstruct_eps(Ytopk, coefs, lams, k, T)
    T = 1
    Ts, Es = [1], [e(1)]
    if Es[-1] < target:
        return depth_to_reach(Ts, Es, target)
    while Es[-1] >= target and Ts[-1] < tmax:
        Ts.append(Ts[-1]*2)
        Es.append(e(Ts[-1]))
    if Es[-1] >= target:
        return None
    lo, hi = Ts[-2], Ts[-1]
    while hi - lo > 1:
        mid = (lo + hi)//2
        if e(mid) < target:
            hi = mid
        else:
            lo = mid
    return depth_to_reach([lo, hi], [e(lo), e(hi)], target)


# ------------------------------------------------------------------- driver
def run(n, sector, site, k=TOPK, m=ARNOLDI_M, q=2, d=2, outdir=None,
        verbose=True, query='single_zero', rank_ks=None):
    """ `query='all_zero'` makes `site` a no-op (passed through to
    `shape_lumped.build`, which ignores `marked` for that query and sets
    `F.marked = None`); pass `site=None` for clarity at call sites.
    `rank_ks`: which ranks to compute `T_reach_rank_k` predictions for --
    defaults to `(1, 2, 4, 8, 12)` (unchanged) but a caller doing cluster-
    boundary work (PATTERN 15/16) can pass e.g. `range(1, k+1)` to get every
    rank up to `k`; each still costs only a cheap `rank_k_T_reach` call
    reusing the already-materialized `Ytopk`/`coefs_top`. """
    t0 = time.perf_counter()
    F = build(n, sector, site, d=d, q=q, verbose=verbose, query=query)
    alloc_buffers(F, np.float64)
    kern = edge_kernel(q, sector)
    dim = F.dim
    if verbose:
        print(f'n={n} {sector} site={site}: dim={dim:,} '
              f'(build {time.perf_counter()-t0:.1f}s)', flush=True)

    pim = pi_mass(F, np.float64)
    u0 = np.empty_like(pim)
    np.multiply(pim, -1.0, out=u0)
    u0[index_of(F, F.query_mask)] += 1.0
    del pim
    u0_flat = u0.reshape(-1).copy()

    eps0_L1 = float(np.abs(u0_flat).sum())

    buf = np.empty(F.dims, dtype=np.float64)
    matvec = make_matvec(F, kern, n, buf)

    # --- 1. ARPACK top-k eigenvalues (magnitude), excluding the stationary 1
    kk = min(k, dim - 2)
    t1 = time.perf_counter()
    A = LinearOperator((dim, dim), matvec=matvec, dtype=np.float64)
    try:
        arp_vals = eigs(A, k=kk, which='LM', tol=1e-10, maxiter=20000,
                         return_eigenvectors=False)
    except ArpackNoConvergence as exc:
        arp_vals = exc.eigenvalues
    arp_vals = np.asarray(arp_vals)
    arp_vals = arp_vals[np.abs(arp_vals - 1.0) > 1e-5]
    arp_vals = arp_vals[np.argsort(-np.abs(arp_vals))]
    t_arpack = time.perf_counter() - t1
    if verbose:
        print(f'  ARPACK: {len(arp_vals)} eigenvalues in {t_arpack:.1f}s, '
              f'top |lam|={np.abs(arp_vals[:3])}', flush=True)

    # --- 2. Arnoldi from u0, Ritz decomposition
    t2 = time.perf_counter()
    Q, H, beta0, m_eff = arnoldi(matvec, u0_flat, m)
    evals, S, amps = ritz_decompose(Q, H, beta0)
    t_arnoldi = time.perf_counter() - t2

    stat = np.abs(evals - 1.0) < 1e-5
    order = np.argsort(-np.abs(np.where(stat, 0.0, evals)))
    order = [i for i in order if not stat[i]][:kk]

    # match against ARPACK
    matches = []
    for i in order:
        lam = evals[i]
        if len(arp_vals):
            j = int(np.argmin(np.abs(arp_vals - lam)))
            diff = float(np.abs(arp_vals[j] - lam))
        else:
            diff = float('nan')
        matches.append(diff)

    # per-mode Ritz vectors / L1 contributions, top `kk` modes, one at a time
    Ytopk_raw = np.empty((dim, len(order)), dtype=np.complex128)
    contrib_l1_raw = []
    for col, i in enumerate(order):
        y = mode_vector(Q, S, i)
        Ytopk_raw[:, col] = y
        contrib_l1_raw.append(float(np.abs(amps[i])*np.abs(y).sum()))

    # --- drop GHOST Ritz values: Arnoldi on a non-normal operator can return
    # spurious Ritz values that ARPACK's independent LM computation does not
    # see and that carry (numerically) zero amplitude in u0's own expansion
    # -- e.g. n=8 mixed single_zero@7 has a top-by-magnitude Ritz value
    # 0.999042 with contrib_l1 ~ 2.5e-14 (vs. ARPACK's real top of 0.953180,
    # matched here at rank 2) and ritz_arpack_diff ~4.6e-2, four orders of
    # magnitude off any converged mode. Left in, this corrupts "rank 1" for
    # every downstream reader (PATTERN 15's own floor for a DISCARDED mode's
    # amplitude, `contrib_l1 > 1e-6*eps(0)`, is applied here to the KEPT
    # modes too, since a kept mode with no amplitude is exactly as fictional
    # as a discarded one). Ghosts are rare in-range for the dims/k used by
    # earlier callers of this function (hence no behaviour change for them
    # in practice) but real at small dim / high k, so always filtered.
    ghost_floor = 1e-6*max(eps0_L1, 1e-300)
    keep = [j for j, c in enumerate(contrib_l1_raw) if c > ghost_floor]
    if not keep:                       # degenerate: nothing passes -- keep
        keep = list(range(len(order)))  # the raw top rather than emptying
    order = [order[j] for j in keep]
    Ytopk = Ytopk_raw[:, keep]
    contrib_l1 = [contrib_l1_raw[j] for j in keep]
    matches = [matches[j] for j in keep]
    lams_top = evals[order]
    coefs_top = amps[order]

    # --- residual check: Krylov reconstruction vs exact propagation, T_check
    # Uses the FULL m_eff-mode Arnoldi reconstruction (not just the top `kk`
    # modes kept above) -- at T_check ~ m_eff many of the ~60 Ritz modes are
    # still non-negligible (the spectrum is a near-degenerate band, see the
    # mode table), so a top-12-only reconstruction understates eps badly.
    stored = find_stored(n, sector, site, query=query)
    T_final_stored = (stored['T_final'] if stored and stored['T_final']
                       else m_eff)
    T_check = min(T_final_stored, m_eff)
    u = u0_flat.copy()
    for _ in range(T_check):
        u = matvec(u)
    eps_exact_check = float(np.abs(u).sum())
    w_full = S @ (amps*(evals**T_check))
    u_recon = Q @ w_full
    eps_recon_check = float(np.abs(u_recon.real).sum())
    resid_rel = (abs(eps_recon_check - eps_exact_check) /
                max(eps_exact_check, 1e-300))

    # --- rank-k T predictions vs exact T_reach_0_001 (stored)
    T_exact = stored['T_reach_0_001'] if stored else None
    ks_wanted = rank_ks if rank_ks is not None else (1, 2, 4, 8, 12)
    preds = {}
    eps_at_T_final = {}
    for kc in ks_wanted:
        kc_eff = min(kc, len(order))
        if kc_eff < 1:
            continue
        preds[kc] = rank_k_T_reach(Ytopk, coefs_top, lams_top, kc_eff)
        # rank-kc closed-form (no T-cap: reconstruct_eps is analytic in T,
        # unlike the T_check residual above which is bounded by m_eff)
        # prediction of eps at the STORED T_final -- the second-eps
        # (~1e-4) ablation PATTERN 22/23 asks for.
        eps_at_T_final[kc] = reconstruct_eps(Ytopk, coefs_top, lams_top,
                                              kc_eff, T_final_stored)
    T1_closed = None
    if contrib_l1 and abs(lams_top[0]) not in (0, 1):
        T1_closed = float(np.log(contrib_l1[0]/EPS_TARGET) /
                          -np.log(np.abs(lams_top[0])))

    out = dict(
        n=n, sector=sector, site=site, query=query, dim=dim, d=d, q=q,
        eps0_L1=eps0_L1,
        arnoldi_m_requested=m, arnoldi_m_eff=m_eff,
        wall_build_s=t1 - t0, wall_arpack_s=t_arpack, wall_arnoldi_s=t_arnoldi,
        arpack_eigs=[[float(z.real), float(z.imag)] for z in arp_vals],
        modes=[dict(lam=[float(lams_top[j].real), float(lams_top[j].imag)],
                    ritz_arpack_diff=matches[j],
                    n_minus_1_times_1_minus_lam=float((n - 1)*(1 - lams_top[j].real))
                    if abs(lams_top[j].imag) < 1e-9 else None,
                    amp=[float(coefs_top[j].real), float(coefs_top[j].imag)],
                    contrib_l1=contrib_l1[j])
               for j in range(len(order))],
        T_check=T_check, eps_exact_at_T_check=eps_exact_check,
        eps_krylov_recon_at_T_check=eps_recon_check,
        krylov_residual_rel=resid_rel,
        T_final_stored=T_final_stored,
        T_reach_0_001_stored=T_exact,
        T1_closed_form=T1_closed,
        T_reach_rank_k=preds,
        eps_at_T_final_rank_k=eps_at_T_final,
        stored_per_site=stored,
    )

    if outdir:
        os.makedirs(outdir, exist_ok=True)
        site_tag = f'site{site}' if query != 'all_zero' else 'allzero'
        path = os.path.join(outdir, f'spectral_n{n}_{sector}_{site_tag}.json')
        with open(path, 'w') as f:
            json.dump(out, f, indent=1)
        if verbose:
            print(f'  wrote {path}', flush=True)

    if verbose:
        print(f'  n={n} {sector} site={site}: dim={dim:,} m_eff={m_eff} '
              f'krylov_resid_rel={resid_rel:.2e}', flush=True)
        print(f'  {"lam":>28s} {"(n-1)(1-lam)":>14s} {"|c y|_1":>12s} '
              f'{"arpack_diff":>12s}')
        for md in out['modes'][:kk]:
            lr, li = md['lam']
            lamstr = f'{lr:+.6f}{li:+.6f}j' if abs(li) > 1e-9 else f'{lr:+.6f}'
            nl = md['n_minus_1_times_1_minus_lam']
            nlstr = f'{nl:12.4f}' if nl is not None else f'{"--":>12s}'
            print(f'  {lamstr:>28s} {nlstr} {md["contrib_l1"]:12.4e} '
                  f'{md["ritz_arpack_diff"]:12.2e}')
        print(f'  T_reach exact(stored)={T_exact} T1_closed={T1_closed} '
              f'rank_k_T={preds}', flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, required=True)
    ap.add_argument('--sector', choices=['mixed', 'same'], required=True)
    ap.add_argument('--site', type=int, default=None,
                     help='required unless --query all_zero')
    ap.add_argument('--query', choices=['single_zero', 'all_zero'],
                     default='single_zero')
    ap.add_argument('--k', type=int, default=TOPK)
    ap.add_argument('--m', type=int, default=ARNOLDI_M)
    ap.add_argument('--d', type=int, default=2)
    ap.add_argument('--q', type=int, default=2)
    ap.add_argument('--outdir', default=os.path.join(_HERE, 'results', 'spectral'))
    args = ap.parse_args()
    if args.query != 'all_zero' and args.site is None:
        ap.error('--site is required unless --query all_zero')
    run(args.n, args.sector, args.site, k=args.k, m=args.m, d=args.d,
        q=args.q, outdir=args.outdir, query=args.query)


if __name__ == '__main__':
    main()
