#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Eigenvalue check on the exact Stab(b)-lumped chain for X^{5,3} (n=24, q=2):
is the mixed-sector single-zero row's slow local rate (0.0407, sweep T=200-
400) a genuine sub-unit eigenvalue of the label kernel, is it present in the
same-sign sector too (prop:sectorsim), and does it show up at b=0?

Owned by this script only (families/graphs/lps/eig_lumped.py); imports the
chain assembly unchanged from lumped.py/orbits.py/autgroup.py -- does not
edit them, does not use shared/solvers.py's Krylov route.

Builds four LumpedChain objects (b=0x7fffff and b=0, each sector), computes
the top-8 eigenvalues of M.T (row/left spectrum) via scipy.sparse.linalg.eigs,
projects the initial deviation row onto the top eigenvectors, and extends the
single-zero mixed row's propagation to T=1200 to see whether its local rate
holds at 0.0407 or drifts toward the bulk 0.0463.
"""

import json
import os
import time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigs

from shared.kernels import haar_row
from shared.orbits import build_lumped_chain, stab_orbits
from families.graphs.lps import autgroup
from families.graphs.lps import ensemble as lps_ensemble
from families.graphs.lps.lumped import _local_rate

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')
os.makedirs(RESULTS_DIR, exist_ok=True)

P, R, Q = 5, 3, 2
B_SINGLE_ZERO = 0x7fffff
B_ZERO = 0
K_EIG = 8
T_EXTEND = 1200
FLAT_TOL = 1e-4


def _build_chain(n, edges, aut_gens, b, sector, verbose=True):
    t0 = time.time()
    reps, counts, orbit_of, stab = stab_orbits(n, aut_gens, b)
    t_orbits = time.time() - t0
    if verbose:
        print(f'  b={b:#x} stab_order={stab.shape[0]} '
              f'n_orbits={len(reps)} ({t_orbits:.2f}s)')
    t0 = time.time()
    chain = build_lumped_chain(n, edges, stab, Q, sector, b)
    t_build = time.time() - t0
    if verbose:
        print(f'  chain built ({sector}) in {t_build:.2f}s, '
              f'M.nnz={chain.M.nnz}')
    return chain, dict(orbits_wall=t_orbits, build_wall=t_build,
                        n_orbits=len(reps), stab_order=int(stab.shape[0]))


def _top_eigs(M, k=K_EIG, verbose=True):
    """ Top-|k| eigenvalues (by magnitude) of M.T -- the row/left spectrum of
    the row-stochastic chain M (m' = m @ M means row eigenvectors of M are
    left eigenvectors, i.e. eigenvectors of M.T). Returns (vals, vecs, wall,
    method) sorted by descending |val|; vecs columns are the corresponding
    eigenvectors of M.T. Falls back to which='LR' if 'LM' does not converge. """
    n = M.shape[0]
    kk = min(k, n - 2)
    t0 = time.time()
    method = 'LM'
    try:
        vals, vecs = eigs(M.T, k=kk, which='LM', tol=1e-10, maxiter=20000)
    except Exception as exc:
        if verbose:
            print(f'  eigs(LM) failed ({exc}); retrying with which=LR')
        method = 'LR'
        vals, vecs = eigs(M.T, k=kk, which='LR', tol=1e-10, maxiter=20000)
    wall = time.time() - t0
    order = np.argsort(-np.abs(vals))
    vals = vals[order]
    vecs = vecs[:, order]
    if verbose:
        print(f'  eigs({method}) k={kk} in {wall:.2f}s: '
              + ', '.join(f'{v.real:.6f}{"+" if v.imag>=0 else ""}'
                           f'{v.imag:.2e}j' for v in vals))
    return vals, vecs, wall, method


def _overlaps(chain, vals, vecs, b_orbit, T_probe, n, verbose=True):
    """ Least-squares fit of the deviation row d_T (propagated to T=T_probe)
    onto the top eigenvector basis (columns of `vecs`, eigenvectors of M.T,
    i.e. row/left eigenvectors of M): d_T ~= sum_j c_j * vecs[:, j]. Also the
    coefficients of the INITIAL deviation d_0 = delta_b - pi_mass in the same
    basis via least squares (biorthogonality is not assumed -- vecs from a
    non-symmetric eigs is not guaranteed orthogonal, so this is a plain
    least-squares fit, robust to that). Returns dict of results. """
    n_orbits = chain.M.shape[0]
    d0 = np.zeros(n_orbits)
    d0[b_orbit] = 1.0
    d0 -= chain.pi_mass

    d = d0.copy()
    for _ in range(T_probe):
        d = d @ chain.M

    basis = vecs  # (n_orbits, k), complex
    c0, *_ = np.linalg.lstsq(basis, d0.astype(complex), rcond=None)
    cT, *_ = np.linalg.lstsq(basis, d.astype(complex), rcond=None)

    resid0 = float(np.linalg.norm(basis @ c0 - d0) / max(np.linalg.norm(d0), 1e-300))
    residT = float(np.linalg.norm(basis @ cT - d) / max(np.linalg.norm(d), 1e-300))

    dom0 = int(np.argmax(np.abs(c0)))
    domT = int(np.argmax(np.abs(cT)))
    if verbose:
        print(f'  d0 coeffs (|c|): '
              + ', '.join(f'{abs(x):.4e}' for x in c0))
        print(f'  d_T (T={T_probe}) coeffs (|c|): '
              + ', '.join(f'{abs(x):.4e}' for x in cT))
        print(f'  dominant eigenvalue at T=0: {vals[dom0]!r} '
              f'(lstsq resid={resid0:.2e})')
        print(f'  dominant eigenvalue at T={T_probe}: {vals[domT]!r} '
              f'(lstsq resid={residT:.2e})')

    return dict(
        T_probe=T_probe,
        c0_abs=[float(abs(x)) for x in c0],
        cT_abs=[float(abs(x)) for x in cT],
        c0_complex=[[float(x.real), float(x.imag)] for x in c0],
        cT_complex=[[float(x.real), float(x.imag)] for x in cT],
        lstsq_resid_rel_0=resid0,
        lstsq_resid_rel_T=residT,
        dominant_eig_idx_T0=dom0,
        dominant_eig_idx_TT=domT,
    )


def _extend_single_zero_mixed(chain, b, n, t_max=T_EXTEND, checkpoints=None,
                               verbose=True):
    """ Propagate the single-zero (b=0x7fffff) mixed-sector deviation row to
    T=t_max, reporting local rate and tvd at each checkpoint depth. Mirrors
    lumped.run()'s propagation loop exactly (same deviation-tracking, same
    stop conditions) but keeps only the checkpointed summary, not every
    depth's full state, since this run only needs to answer "does the rate
    hold at 0.0407 or drift". """
    if checkpoints is None:
        checkpoints = [400, 600, 800, 1000, 1200]
    n_orbits = chain.M.shape[0]
    b_orbit = int(chain.orbit_of[b])
    pi_mass = chain.pi_mass
    d = np.zeros(n_orbits)
    d[b_orbit] = 1.0
    d -= pi_mass

    tvd_l = []
    t0 = time.time()
    t = 0
    stop_reason = f'T_MAX={t_max}'
    while t < t_max:
        t += 1
        d = d @ chain.M
        tvd = float(np.maximum(d, 0.0).sum())
        tvd_l.append(tvd)
        if tvd < 1e-13:
            stop_reason = 'tvd < 1e-13'
            break
        if len(tvd_l) > 1 and tvd >= tvd_l[-2]:
            stop_reason = 'tvd stopped decreasing (roundoff floor)'
            break
    wall = time.time() - t0

    depths = list(range(1, len(tvd_l) + 1))
    rate = _local_rate(tvd_l)
    roundoff = np.asarray(tvd_l) < 1e-11

    report = []
    for cp in checkpoints:
        idx = cp - 1
        if idx >= len(rate):
            report.append(dict(T=cp, tvd=None, local_rate=None,
                                note='not reached (stopped early)'))
            continue
        report.append(dict(T=cp, tvd=float(tvd_l[idx]),
                            local_rate=float(rate[idx])
                            if not np.isnan(rate[idx]) else None))
    if verbose:
        print(f'  extended propagation to T={t} in {wall:.2f}s '
              f'({stop_reason})')
        for r in report:
            print(f'    T={r["T"]}: tvd={r["tvd"]}, rate={r["local_rate"]}')

    return dict(
        T_reached=t, stop_reason=stop_reason, wall=wall,
        checkpoints=report,
        depths=depths, tvd=tvd_l, local_rate=rate.tolist(),
    )


def main():
    t_script0 = time.time()
    edges = lps_ensemble.edges(P, R)
    n = lps_ensemble.n_qubits(P, R)
    assert (n, len(edges)) == (24, 72), (n, len(edges))
    aut_gens = autgroup.automorphism_generators(P, R)

    results = {}
    for tag, b in (('single_zero', B_SINGLE_ZERO), ('b0', B_ZERO)):
        results[tag] = dict(b=b, b_hex=f'{b:x}')
        for sector in ('same', 'mixed'):
            print(f'\n=== {tag} (b={b:#x}), sector={sector} ===')
            chain, meta = _build_chain(n, edges, aut_gens, b, sector)
            b_orbit = int(chain.orbit_of[b])
            vals, vecs, eig_wall, method = _top_eigs(chain.M)

            sub_unit = [v for v in vals if abs(v) < 1 - 1e-9]
            unit = [v for v in vals if abs(v) >= 1 - 1e-9]
            top_sub = sub_unit[0] if sub_unit else None
            n_1m_top = (n * (1.0 - top_sub.real)) if top_sub is not None else None

            ov = _overlaps(chain, vals, vecs, b_orbit, T_probe=300, n=n)

            sector_rec = dict(
                meta=meta,
                eig_wall=eig_wall, eig_method=method,
                eigenvalues=[[float(v.real), float(v.imag)] for v in vals],
                unit_eigenvalues=[[float(v.real), float(v.imag)] for v in unit],
                sub_unit_eigenvalues=[[float(v.real), float(v.imag)]
                                       for v in sub_unit],
                top_sub_unit_eigenvalue=(
                    [float(top_sub.real), float(top_sub.imag)]
                    if top_sub is not None else None),
                n_times_one_minus_top_sub_unit=n_1m_top,
                overlaps_T300=ov,
            )
            if tag == 'single_zero' and sector == 'mixed':
                print('\n  -- extending single-zero mixed row to T=1200 --')
                sector_rec['extended'] = _extend_single_zero_mixed(
                    chain, b, n)
            results[tag][sector] = sector_rec

    # ---- comparisons ----
    sz_same_sub = np.array([complex(*v) for v in
                             results['single_zero']['same']['sub_unit_eigenvalues']])
    sz_mixed_sub = np.array([complex(*v) for v in
                              results['single_zero']['mixed']['sub_unit_eigenvalues']])
    b0_same_sub = np.array([complex(*v) for v in
                             results['b0']['same']['sub_unit_eigenvalues']])
    b0_mixed_sub = np.array([complex(*v) for v in
                              results['b0']['mixed']['sub_unit_eigenvalues']])

    def _closest(val, arr):
        if len(arr) == 0:
            return None, None
        d = np.abs(arr - val)
        i = int(np.argmin(d))
        return complex(arr[i]), float(d[i])

    top_sz_mixed = complex(*results['single_zero']['mixed']['top_sub_unit_eigenvalue']) \
        if results['single_zero']['mixed']['top_sub_unit_eigenvalue'] else None

    comparison = {}
    if top_sz_mixed is not None:
        c_same, d_same = _closest(top_sz_mixed, sz_same_sub)
        c_b0mix, d_b0mix = _closest(top_sz_mixed, b0_mixed_sub)
        c_b0same, d_b0same = _closest(top_sz_mixed, b0_same_sub)
        comparison = dict(
            top_single_zero_mixed_eigenvalue=[top_sz_mixed.real, top_sz_mixed.imag],
            closest_in_single_zero_same=[c_same.real, c_same.imag] if c_same else None,
            gap_to_single_zero_same=d_same,
            closest_in_b0_mixed=[c_b0mix.real, c_b0mix.imag] if c_b0mix else None,
            gap_to_b0_mixed=d_b0mix,
            closest_in_b0_same=[c_b0same.real, c_b0same.imag] if c_b0same else None,
            gap_to_b0_same=d_b0same,
        )
        print('\n=== comparison ===')
        print(f'top single_zero mixed sub-unit eigenvalue: {top_sz_mixed!r}')
        print(f'  closest in single_zero SAME sector: {c_same!r} (gap {d_same:.2e})')
        print(f'  closest in b0 mixed: {c_b0mix!r} (gap {d_b0mix:.2e})')
        print(f'  closest in b0 same: {c_b0same!r} (gap {d_b0same:.2e})')

    results['comparison'] = comparison
    results['n'] = n
    results['p'], results['r'], results['q'] = P, R, Q
    results['generated_by'] = 'families/graphs/lps/eig_lumped.py'
    results['total_wall'] = time.time() - t_script0

    # split into the two files the task asked for
    single_zero_out = dict(results['single_zero'])
    single_zero_out.update(n=n, p=P, r=R, q=Q, b=B_SINGLE_ZERO,
                            b_hex=f'{B_SINGLE_ZERO:x}',
                            comparison=comparison,
                            generated_by='families/graphs/lps/eig_lumped.py',
                            total_wall=results['total_wall'])
    b0_out = dict(results['b0'])
    b0_out.update(n=n, p=P, r=R, q=Q, b=B_ZERO, b_hex='0',
                  generated_by='families/graphs/lps/eig_lumped.py',
                  total_wall=results['total_wall'])

    path_sz = os.path.join(RESULTS_DIR, 'eig_single_zero.json')
    path_b0 = os.path.join(RESULTS_DIR, 'eig_b0.json')
    with open(path_sz, 'w') as f:
        json.dump(single_zero_out, f, indent=1)
    with open(path_b0, 'w') as f:
        json.dump(b0_out, f, indent=1)
    print(f'\nwrote {path_sz}')
    print(f'wrote {path_b0}')
    print(f'total wall time: {results["total_wall"]:.2f}s')
    return results


if __name__ == '__main__':
    main()
