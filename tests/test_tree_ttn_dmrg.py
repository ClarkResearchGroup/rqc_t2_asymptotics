"""
families/graphs/tree/ttn_dmrg.py at n = 7 against an independent dense route:
the 128 x 128 layer operator M = (1/(n-1)) sum_e K_e built straight from
`shared.kernels.edge_kernel`, its right eigenvectors in the label (f) gauge
from a non-symmetric dense eig -- no sqrt(d) similarity, no TTN.
"""

import math

import numpy as np
import pytest

from shared.kernels import edge_kernel, stationary
from families.graphs.tree.ttn_dmrg import run_one

N_SITES = 7


def _dense_slow_mode(q):
    n = N_SITES
    K = np.array(edge_kernel(q, 'mixed'))
    edges = [((v - 1)//2, v) for v in range(1, n)]
    N = 1 << n
    idx = np.arange(N)
    bits = (idx[:, None] >> np.arange(n)[None, :]) & 1        # vertex i = bit i
    M = np.zeros((N, N))
    for a, b in edges:
        row = 2*bits[:, a] + bits[:, b]
        for col in range(4):
            tgt = idx.copy()
            tgt = (tgt & ~((1 << a) | (1 << b))) | ((col >> 1) << a) | ((col & 1) << b)
            M[idx, tgt] += K[row, col]
    M /= (n - 1)
    assert np.allclose(M.sum(1), 1.0)
    w, V = np.linalg.eig(M)
    # fully swap-symmetric slow mode: f(b) invariant under the root swap
    perm = np.array([0, 2, 1, 5, 6, 3, 4])
    swp = np.zeros(N, dtype=int)
    for i in range(n):
        swp |= ((idx >> i) & 1) << perm[i]
    pi = stationary(n, q, 'mixed')                             # weight-only: ordering-free
    best = None
    for j in np.argsort(-w.real):
        if abs(w[j] - 1) < 1e-9:
            continue
        f = V[:, j].real
        if np.linalg.norm(f[swp] - f) < 1e-8*np.linalg.norm(f):
            best = (w[j].real, f)
            break
    lam, f = best
    f = f - pi@f
    f = f/math.sqrt(pi@(f*f))
    root = (N - 1) & ~1                                         # vertex 0 set to 0
    leaf = (N - 1) & ~(1 << (n - 1))
    return (n - 1)*(1 - lam), f[root], f[leaf], float(pi@np.abs(f))


@pytest.mark.parametrize('q', [2, 3])
def test_ttn_matches_dense_n7(q):
    E1, fr, fl, eabs = _dense_slow_mode(q)
    res, _ = run_one(N_SITES, q, chi=8, sweeps=3, mc=0, verbose=False, n_targets=(1, 1))
    assert abs(res['E_S'][0] - E1) < 1e-10
    sgn = math.copysign(1.0, fr*res['f1_root'])
    assert abs(sgn*res['f1_root'] - fr) < 1e-8*abs(fr)
    assert abs(sgn*res['f1_leaf'] - fl) < 1e-8*abs(fl)
    assert abs(res['E_abs_f1_exact'] - eabs) < 1e-10
    assert abs(res['E_f1sq_exact'] - 1.0) < 1e-10


def test_ttn_n7_reference_json():
    """reference/amplitude.json, q=2 n=7 (Route A full enumeration)."""
    res, _ = run_one(N_SITES, 2, chi=8, sweeps=3, mc=0, verbose=False)
    assert abs(res['ln_A1_root_exactabs'] - 0.8692870640297142) < 1e-8
    assert abs(res['ln_A1_leaf_exactabs'] - 1.734953362670132) < 1e-8


# ---------------------------------------------------------------- Q gauge
@pytest.mark.parametrize('n,q,chi', [(7, 2, 8), (7, 3, 8), (15, 2, 24), (15, 4, 24)])
def test_qgauge_solver_matches_psi_readout(n, q, chi):
    """ttn_qsolve (native Q-gauge solver: exact absorbing states in every
    basis, eigenvalue targeting, left+right basis selection) against the
    psi-gauge TTN + (x)Tq readout, which is exact at n <= 15. Balanced gauge
    x(S) = q^-|S| Q(S): the slow eigenvalue's condition number stays O(1)."""
    from families.graphs.tree.ttn_qsolve import (psi_reference, solve, depth_marginals,
                                                 psi_to_gauge, kappa)
    from families.graphs.tree.ttn_qgauge import QGauge
    E_ref, tp = psi_reference(n, q, chi=16)
    ref = QGauge(tp)
    A0 = psi_to_gauge(tp, 'Qb')
    tt, _, _ = solve(n, q, chi, E_ref, A0, sweeps=4, left_w=1.0)
    qg = QGauge(tt)
    assert abs(tt.E['S'][0] - E_ref) < 1e-9
    d, dr = qg.diagnostics(), ref.diagnostics()
    for key in ('Q_root_out', 'Q_leaf_out', 'p_n'):
        assert abs(d[key]/dr[key] - 1) < 1e-4, key
    assert abs(qg.m_n()/ref.m_n() - 1) < 1e-4
    assert abs(d['Q_empty']) < 1e-12 and abs(d['Q_V']) < 1e-12
    assert min(depth_marginals(qg)) > 0
    assert kappa(tt) < 10
