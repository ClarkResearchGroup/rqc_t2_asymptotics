#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Top-K=24 same-sign parity-0 band on Aut(tree)-lumped orbits, all-zero query.
Extends same_slowmode.py's operator construction (same matvec, same
sqrt(pi)-symmetrization, same readout()) from ktop=6 to ktop=24, to study
how many modes lie in a band near the top gap and how well a rank-K
truncation reconstructs the anticoncentration crossing depth T(1e-3).
See families/graphs/tree/same_band.md.
"""

import os
import sys
import json
import time

import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator
from scipy.optimize import brentq

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import (                  # noqa: E402
    build as lumped_build, apply_layer as lumped_apply_layer,
    pi_mass as lumped_pi_mass, alloc_buffers, index_of)
from shared.kernels import edge_kernel                            # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'same_band')
os.makedirs(RESULTS_DIR, exist_ok=True)


def same_band(n, q, ktop=24, tol=1e-10, maxiter=4000):
    """ Build the same Aut(tree)-lumped, all-zero-query same-sign operator
    as same_slowmode.py, Lanczos its top ktop eigenpairs, and for every
    retained (non-trivial) mode compute gap_k, the readout f_k (same
    sign-fix / normalization as same_slowmode.py), w_k = f_k(0)^2, and the
    additive-weak L1 term Epi|f_k|*|f_k(0)|. """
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
    evals, evecs = eigsh(L, k=k, which='LA', tol=tol, maxiter=maxiter)
    order = np.argsort(-evals)
    evals, evecs = evals[order], evecs[:, order]
    # exclude the unit mode(s), same threshold as same_slowmode.py
    nt = [j for j in range(len(evals)) if evals[j] < 1 - 1e-8]
    assert len(nt) >= 2, f'n={n} q={q}: only {len(nt)} non-unit modes in top {k}'

    zero_idx = index_of(F, 0)

    def readout(y):
        f = np.where(sqrt_pi.reshape(-1) > 0,
                      y/np.where(sqrt_pi.reshape(-1) > 0, sqrt_pi.reshape(-1), 1.0),
                      0.0).reshape(F.dims)
        if f[zero_idx] < 0:
            f = -f
        Epi_f2 = float(np.sum(pim*f**2))
        fn = f/np.sqrt(Epi_f2)
        return fn

    modes = []
    for j in nt:
        lam = float(evals[j])
        f = readout(evecs[:, j])
        f0 = float(f[zero_idx])
        Epi_abs_f = float(np.sum(pim*np.abs(f)))
        modes.append(dict(
            lam=lam, gap=(n - 1)*(1 - lam), f0=f0, w=f0**2,
            Epi_abs_f=Epi_abs_f, L1_term=Epi_abs_f*abs(f0)))
    return dict(n=n, q=q, dim=int(dim), k_requested=k,
                n_nontrivial=len(nt), modes=modes)


def rankK_T(modes, K, target, T_hi_init=1000.0):
    """ Solve sum_{k<K} lam_k^T * w_k == target for T via bisection/brentq,
    using only the top-K modes (modes assumed sorted by descending lam). """
    sub = modes[:K]

    def g(T):
        return sum(m['w']*m['lam']**T for m in sub) - target

    if g(0.0) <= 0:
        return None  # already below target at T=0 (shouldn't happen)
    T_hi = T_hi_init
    tries = 0
    while g(T_hi) > 0 and tries < 40:
        T_hi *= 1.6
        tries += 1
    if g(T_hi) > 0:
        return None  # never crosses within range
    return brentq(g, 0.0, T_hi, xtol=1e-6, rtol=1e-10)


def main():
    jobs = [(15, 2), (19, 2), (23, 2), (15, 4), (23, 4)]
    t_start = time.perf_counter()
    for n, q in jobs:
        t0 = time.perf_counter()
        try:
            r = same_band(n, q, ktop=24)
            wall = time.perf_counter() - t0
            r['wall_s'] = wall
            fname = os.path.join(RESULTS_DIR, f'same_band_n{n}_q{q}.json')
            with open(fname, 'w') as f:
                json.dump(r, f, indent=1)
            print(f'n={n:2d} q={q}: n_nontrivial={r["n_nontrivial"]:2d} '
                  f'wall={wall:.1f}s -> {fname}', flush=True)
            if wall > 600:
                print(f'n={n} q={q}: OVER 600s CAP (recorded anyway)', flush=True)
        except Exception as e:
            print(f'n={n} q={q}: FAILED {e}', flush=True)
    print(f'TOTAL wall {time.perf_counter()-t_start:.1f}s', flush=True)


if __name__ == '__main__':
    main()
