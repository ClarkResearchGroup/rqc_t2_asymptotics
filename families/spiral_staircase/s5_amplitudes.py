#!/usr/bin/env python3
"""PATTERN S5/S6: pointwise rank-k amplitudes of the row kernel M_t of the spiral staircase.

CONVENTION (verified by the adjoint gate).  `E.comoving_step` carries ROWS: a vector v is a
measure over output labels y, and one step is v -> v Kmat, so as a matrix  Op = Kmat^T.
Kmat(b, y) = row-stochastic per-gate kernel, K^t(b,y) = pi(y) + sum_k mu_k^t R_k(b) L_k(y):
  L_k = eigenvector of Op = comoving_step              (signed measure over y)
  R_k = eigenvector of Op^T = Kmat = adjoint step      (function of the row label b)
Adjoint step:  v -> gate_with_edge_kernel(leaf_rotate(v, +1)).  Normalised  sum_y L_k R_k = 1.
Readouts (row b):  c_diag = R(0) f(0),  A_add(b) = |R(b)| E_pi|f| (= sum|L|),
A_rel(b) = |R(b)| max|f|,  f = L/pi on supp pi.  All are invariant under the output-label
permutation R^-t (pi is permutation invariant).

Sectors: 'same' is restricted to the even-parity block (row 0, pi parity 0); 'mixed' is
restricted to the non-absorbing labels (all-ones label removed).

Usage:  s5_amplitudes.py single n q sector      -> one JSON record on stdout
        s5_amplitudes.py gates                  -> adjoint + sanity gates (laptop, n <= 10)
        s5_amplitudes.py driver q sector [nmax] -> n = 8.. each under 600 s, to a part file
        s5_amplitudes.py merge                  -> results/s5_amplitudes.json
All eigen-data: exact Arnoldi (ARPACK k=NEIG, tol 1e-13) on the matrix-free operators.
"""
import json, os, subprocess, sys, time
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigs

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')))
from shared import kernels as KK
from families.spiral_staircase import ensemble as E

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results', 's5_amplitudes.json')
PART = lambda sec, q: os.path.join(HERE, 'results', f'_s5_part_{sec}_{q}.json')
NEIG, NCV, TOL, CAP = 16, 64, 1e-13, 600
NMODES = 6          # mu_1 .. mu_6 (distinct up to complex conjugation)
USE_MODES = 14      # use only the first USE_MODES Arnoldi eigenvalues (the last ones converge worst)


def fwd_vec(v, n, q, sector):
    return E.comoving_step(v.reshape((2,) * n + (1,)), q, sector).reshape(-1)


def adj_vec(v, n, q, sector):
    """ Op^T = G^T P^-1: leaf rotation by +1, then the edge KERNEL (not transfer) on axes (0,1). """
    S = E.leaf_rotate(v.reshape((2,) * n + (1,)), +1)
    k = KK.edge_kernel(q, sector)
    a = np.moveaxis(S, (0, 1), (0, 1))
    out = np.zeros_like(S)
    for dst in range(4):
        for src in range(4):
            if k[dst, src] != 0.0:
                out[dst >> 1, dst & 1] += k[dst, src] * a[src >> 1, src & 1]
    return out.reshape(-1)


def masks(n, sector):
    N = 1 << n
    if sector == 'same':
        m = (np.bitwise_count(np.arange(N, dtype=np.int64)) & 1) == 0
    else:
        m = np.ones(N, bool); m[N - 1] = False
    return m


def pi_of(n, q, sector):
    return KK.stationary(n, q, 'same', 0) if sector == 'same' else KK.stationary(n, q, 'mixed')


def arnoldi(fn, n, q, sector, mask, seed):
    N = 1 << n
    m = mask.astype(float)
    op = LinearOperator((N, N), dtype=float, matvec=lambda v: m * fn(m * v, n, q, sector))
    v0 = m * np.random.default_rng(seed).standard_normal(N)
    w, V = eigs(op, k=NEIG, which='LM', ncv=NCV, tol=TOL, maxiter=20000, v0=v0)
    o = np.argsort(-np.abs(w))
    return w[o], V[:, o]


def ties(x, tol=1e-9):
    a = np.abs(x); mx = a.max()
    idx = np.nonzero(a >= mx * (1 - tol))[0]
    return float(mx), [int(i) for i in idx]


def lab(n, i):
    return format(i, f'0{n}b')


def readouts(n, Rv, Lv, pi, b_list):
    """ amplitudes of one mode (R, L already normalised).  Complex allowed: moduli reported. """
    supp = pi > 0
    f = np.zeros_like(Lv)
    f[supp] = Lv[supp] / pi[supp]
    absL = np.abs(Lv)
    Epi = float(absL.sum())
    fmax, fidx = ties(f)
    Rmax, Ridx = ties(Rv)
    out = dict(R0=_c(Rv[0]), R_probe=_c(Rv[(1 << n) - 2]), f0=_c(f[0]), f_probe=_c(f[(1 << n) - 2]),
               maxR=Rmax, maxR_ties=len(Ridx), maxR_argmax=[lab(n, i) for i in Ridx[:4]],
               maxf=fmax, maxf_ties=len(fidx), maxf_argmax=[lab(n, i) for i in fidx[:4]],
               Epi_abs_f=Epi, L_off_support=float(absL[~supp].max()) if (~supp).any() else 0.0,
               c_diag=_c(Rv[0] * f[0]),
               A_global_rel=Rmax * fmax)
    for b in b_list:
        tag = 'zero' if b == 0 else 'probe'
        out[f'A_add_{tag}'] = float(abs(Rv[b])) * Epi
        out[f'A_rel_{tag}'] = float(abs(Rv[b])) * fmax
    return out


def _c(z):
    z = complex(z)
    return dict(re=z.real, im=z.imag, abs=abs(z)) if abs(z.imag) > 1e-14 * max(abs(z), 1e-300) else dict(re=z.real, abs=abs(z))


def record(n, q, sector):
    t0 = time.time()
    N = 1 << n
    mask = masks(n, sector)
    pi = pi_of(n, q, sector)
    wL, VL = arnoldi(fwd_vec, n, q, sector, mask, 0)
    wR, VR = arnoldi(adj_vec, n, q, sector, mask, 1)
    # nontrivial modes, one per conjugation class, in decreasing modulus
    modes, used = [], set()
    for i in range(USE_MODES):
        mu = wL[i]
        if abs(mu) >= 1 - 1e-8:
            continue
        if any(abs(mu - np.conj(wL[j])) < 1e-9 * max(1, abs(mu)) for j in used) or i in used:
            continue
        j = int(np.argmin(np.abs(wR - mu)))
        mism = abs(wR[j] - mu)
        used.add(i)
        # real eigenvalue -> take real parts (Arnoldi returns real vectors up to rounding)
        L = VL[:, i].copy(); R = VR[:, j].copy()
        if abs(mu.imag) < 1e-12:
            L, R = L.real, R.real; mu = mu.real
        s = np.sum(L * R)
        R = R / s
        modes.append(dict(mu=mu, mism=mism, L=L, R=R, mult=int((np.abs(wL[:USE_MODES] - mu) < 1e-9).sum())))
        if len(modes) == NMODES:
            break
    unit = int((np.abs(wL) >= 1 - 1e-8).sum())
    b_list = [0] if sector == 'same' else [0, N - 2]
    m1 = abs(modes[0]['mu'])
    recs = []
    base = None
    for k, md in enumerate(modes, 1):
        r = readouts(n, md['R'], md['L'], pi, b_list)
        mu = md['mu']
        r.update(k=k, mu_re=float(np.real(mu)), mu_im=float(np.imag(mu)), mu_abs=float(abs(mu)),
                 mu_phase=float(np.angle(mu)), eig_mismatch_L_vs_R=float(md['mism']),
                 multiplicity_seen=md['mult'],
                 D_k=float(np.log(m1 / abs(mu)) / np.log(1 / m1)))
        if k == 1:
            base = r
        else:
            for key in ('c_diag', 'A_add_zero', 'A_rel_zero', 'A_add_probe', 'A_rel_probe', 'A_global_rel'):
                if key in r and key in base:
                    a = r[key]['abs'] if isinstance(r[key], dict) else r[key]
                    b = base[key]['abs'] if isinstance(base[key], dict) else base[key]
                    r['ratio_to_1_' + key] = a / b
        recs.append(r)
    return dict(family='spiral_staircase', sector=sector, notion='s5_rank_k_amplitudes', n=n, q=q,
                T='per-gate K; M_t = K^t R^-t', value=dict(modes=recs, n_unit_modulus_found=unit,
                                                          parity_block='even' if sector == 'same' else 'non-absorbing'),
                route='matrix_free_2n Arnoldi (ARPACK k=%d ncv=%d tol=%g) on comoving_step (L) and its adjoint (R)' % (NEIG, NCV, TOL),
                generated_by='families/spiral_staircase/s5_amplitudes.py', code_version=1, status='[V]',
                tolerance=1e-9, label='exact (Arnoldi to tolerance); rank-k terms of the spectral expansion',
                cost_seconds=time.time() - t0)


# ---------------------------------------------------------------- gates
def gates():
    out = {}
    rng = np.random.default_rng(5)
    for sec in ('same', 'mixed'):
        for q in (2, 3):
            n = 6
            worst = 0.0
            for _ in range(5):
                x, y = rng.standard_normal(1 << n), rng.standard_normal(1 << n)
                worst = max(worst, abs(x @ fwd_vec(y, n, q, sec) - adj_vec(x, n, q, sec) @ y))
            # dense kmat orientation: adj is Kmat, fwd is Kmat^T
            N = 1 << n
            F = np.stack([fwd_vec(np.eye(N)[j], n, q, sec) for j in range(N)], 1)
            A = np.stack([adj_vec(np.eye(N)[j], n, q, sec) for j in range(N)], 1)
            out[f'adjoint_{sec}_q{q}_n6'] = dict(max_abs_diff_inner=float(worst), dense_F_eq_A_T=float(np.abs(F - A.T).max()),
                                                 rows_of_A_sum_to_1=float(np.abs(A.sum(1) - 1).max()))
            assert worst < 1e-12 and np.abs(F - A.T).max() < 1e-12
    return out


def sanity(n=10, q=2, sector='same'):
    """ rank-1 prediction c1_diag mu1^t vs exact K^t(0,0)/pi(0) - 1 (exact row 0 iterated through Op). """
    rec = record(n, q, sector)
    m = rec['value']['modes'][0]
    c1, mu1 = m['c_diag']['re'], m['mu_re']
    pi = pi_of(n, q, sector)
    v = np.zeros(1 << n); v[0] = 1.0
    res = []
    for t in range(1, 400):
        v = fwd_vec(v, n, q, sector)           # row 0 of K^t (co-moving frame; label 0 fixed by R)
        dev = v[0] / pi[0] - 1
        if t in (10, 20, 40, 80, 120, 160, 200, 250, 300, 399):
            res.append(dict(t=t, exact_dev=float(dev), rank1=float(c1 * mu1 ** t), ratio=float(c1 * mu1 ** t / dev)))
    return dict(n=n, q=q, sector=sector, c1_diag=c1, mu1=mu1, points=res)


# ---------------------------------------------------------------- drivers
def driver(sec, q, nmax):
    path = PART(sec, q)
    recs = json.load(open(path)) if os.path.exists(path) else []
    done = {r['n'] for r in recs}
    for n in range(8, nmax + 1):
        if n in done:
            continue
        try:
            p = subprocess.run([sys.executable, __file__, 'single', str(n), str(q), sec],
                               capture_output=True, text=True, timeout=CAP,
                               env=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1'))
            r = json.loads(p.stdout.strip().splitlines()[-1])
        except subprocess.TimeoutExpired:
            recs.append(dict(family='spiral_staircase', sector=sec, notion='s5_rank_k_amplitudes', n=n, q=q,
                             status='skipped_over_cap', cost_seconds=CAP))
            json.dump(recs, open(path, 'w'), indent=1)
            break
        except Exception as e:
            print('fail', sec, q, n, e, (p.stderr[-500:] if 'p' in dir() else ''), flush=True)
            break
        recs.append(r)
        json.dump(recs, open(path, 'w'), indent=1)
        print(sec, q, n, 'mu1', r['value']['modes'][0]['mu_abs'], round(r['cost_seconds']), flush=True)


def merge():
    recs = []
    for sec in ('same', 'mixed'):
        for q in (2, 3):
            if os.path.exists(PART(sec, q)):
                recs += json.load(open(PART(sec, q)))
    json.dump(dict(records=recs, gates=gates(), sanity=sanity()), open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'single':
        print(json.dumps(record(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])))
    elif cmd == 'gates':
        print(json.dumps(gates(), indent=1)); print(json.dumps(sanity(), indent=1))
    elif cmd == 'driver':
        driver(sys.argv[3], int(sys.argv[2]), int(sys.argv[4]) if len(sys.argv) > 4 else 20)
    elif cmd == 'merge':
        merge()
