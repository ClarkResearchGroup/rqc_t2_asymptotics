#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Same-sign parity-0 slow mode (lambda_1, f_1, and the rank-2 correction
lambda_2/f_2) on Aut(tree)-lumped orbits, at n up to 31.  See
families/graphs/tree/same_slowmode.md.

Reuses shape_lumped.py's exact all-zero-query lumped layer (build/apply_layer/
pi_mass/index_of/alloc_buffers) the same way weight_profile.py's Part 3 does
(build the symmetrized row-action LinearOperator, eigsh which='LA'), but does
NOT edit weight_profile.py -- that module's own lumped_f1()/part3() already
run correctly (verified against n=7: f1(0)=1.182352, matching the exact
1.18235); results/weight_profile/part3.json was simply never regenerated
after an earlier fix. This script is the regeneration, extended with orbit-
level max/all-ones readout and the second mode.
"""

import os
import sys
import json
import time

import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.shape_lumped import (                  # noqa: E402
    build as lumped_build, apply_layer as lumped_apply_layer,
    pi_mass as lumped_pi_mass, alloc_buffers, index_of)
from families.graphs.tree.weight_profile import (                # noqa: E402
    krawtchouk_g, lumped_weight_tensor, p1_of)
from shared.kernels import edge_kernel                            # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'same_slowmode')
os.makedirs(RESULTS_DIR, exist_ok=True)

NOTIONS_JSON = os.path.join(_HERE, 'results', 'notions', 'notions_all.json')


def same_slowmode(n, q, ktop=6, tol=1e-10, maxiter=4000):
    """ Build the Aut(tree)-lumped, all-zero-query same-sign parity-0 layer,
    symmetrize the row action by sqrt(pi) conjugation, and Lanczos it.
    Returns lambda_1, lambda_2 and f_1, f_2 read out at all-zero / all-ones /
    the argmax orbit, plus E_pi|f_1|. """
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
    # exclude the unit mode(s): anything with eval >= 1 - 1e-8 (both +1
    # trivial-stationary copies the lumping can carry land here).
    nt = [j for j in range(len(evals)) if evals[j] < 1 - 1e-8]
    assert len(nt) >= 2, f'n={n} q={q}: only {len(nt)} non-unit modes in top {k}'
    lam1, lam2 = float(evals[nt[0]]), float(evals[nt[1]])

    def readout(y):
        f = np.where(sqrt_pi.reshape(-1) > 0,
                      y/np.where(sqrt_pi.reshape(-1) > 0, sqrt_pi.reshape(-1), 1.0),
                      0.0).reshape(F.dims)
        zero_idx = index_of(F, 0)
        if f[zero_idx] < 0:
            f = -f
        Epi_f2 = float(np.sum(pim*f**2))
        fn = f/np.sqrt(Epi_f2)
        return fn

    f1 = readout(evecs[:, nt[0]])
    f2 = readout(evecs[:, nt[1]])

    zero_idx = index_of(F, 0)
    ones_idx = index_of(F, (1 << n) - 1)
    f1_0 = float(f1[zero_idx])
    f2_0 = float(f2[zero_idx])
    f1_ones = float(f1[ones_idx])
    Epi_abs_f1 = float(np.sum(pim*np.abs(f1)))
    amax = int(np.argmax(np.abs(f1)))
    amax_idx = np.unravel_index(amax, F.dims)
    f1_max = float(f1.reshape(-1)[amax])
    W = lumped_weight_tensor(F)
    W_at_max = int(W.reshape(-1)[amax])

    p1 = p1_of(q)
    sqrt_n3 = float(np.sqrt(n*p1/(1 - p1)))

    return dict(n=n, q=q, dim=int(dim), lam1=lam1, lam2=lam2,
                n1_1mlam1=(n - 1)*(1 - lam1),
                f1_0=f1_0, f2_0=f2_0, f1_allones=f1_ones,
                Epi_abs_f1=Epi_abs_f1, sqrt_n3=sqrt_n3,
                f1_max_abs=f1_max, f1_max_abs_orbit=list(amax_idx),
                f1_max_abs_weight=W_at_max,
                anticoncentration_amp=f1_0**2,
                additive_weak_amp=f1_0*Epi_abs_f1)


def main():
    t_start = time.perf_counter()
    jobs = ([(n, 2) for n in (7, 11, 15, 19, 23, 27, 31)] +
            [(n, q) for q in (3, 4) for n in (7, 15, 23, 31)] +
            [(n, 2) for n in (16, 20, 24)])  # for part (c), vs notions_all.json
    out = {}
    for n, q in jobs:
        key = f'{n}_{q}'
        if key in out:
            continue
        t0 = time.perf_counter()
        try:
            r = same_slowmode(n, q)
            r['wall_s'] = time.perf_counter() - t0
            out[key] = r
            print(f'n={n:2d} q={q}: lam1={r["lam1"]:.6f} (n-1)(1-lam1)={r["n1_1mlam1"]:.4f} '
                  f'f1(0)={r["f1_0"]:.5f} E|f1|={r["Epi_abs_f1"]:.5f} '
                  f'lam2={r["lam2"]:.6f} f2(0)={r["f2_0"]:.5f} wall={r["wall_s"]:.1f}s',
                  flush=True)
        except Exception as e:
            out[key] = dict(error=str(e))
            print(f'n={n} q={q}: FAILED {e}', flush=True)
        if time.perf_counter() - t0 > 600:
            print(f'n={n} q={q}: OVER 600s CAP, recorded but flagged', flush=True)
            out[key]['over_cap'] = True

    # part (c): compare with results/notions/notions_all.json's lumped_extra
    # depth-1e-3 crossings, A = eps * lambda_1^{-T}
    comparison = {}
    if os.path.exists(NOTIONS_JSON):
        notions = json.load(open(NOTIONS_JSON))
        for entry in notions.get('lumped_extra', []):
            n, q = entry['n'], entry['q']
            key = f'{n}_{q}'
            if key not in out or 'error' in out[key]:
                continue
            lam1 = out[key]['lam1']
            eps = 1e-3
            row = {}
            for notion in ('anticoncentration', 'additive_weak'):
                T = entry['crossing'][notion]['0.001']
                row[notion] = dict(T_reach=T, A_from_depth=eps*lam1**(-T))
            row['f1_0_sq'] = out[key]['f1_0']**2
            row['additive_weak_amp'] = out[key]['additive_weak_amp']
            comparison[key] = row
    out['_comparison_with_notions_all'] = comparison

    def conv(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        raise TypeError(type(o))
    with open(os.path.join(RESULTS_DIR, 'same_slowmode.json'), 'w') as f:
        json.dump(out, f, indent=1, default=conv)
    print(f'TOTAL wall {time.perf_counter()-t_start:.1f}s', flush=True)


if __name__ == '__main__':
    main()
