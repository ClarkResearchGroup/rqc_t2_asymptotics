#!/usr/bin/env python3
"""Top eigenvalues of the co-moving per-gate operator K = comoving_step (spiral
staircase), matrix-free via ARPACK; dense for n <= DENSE_MAX.  Also checks that K
and the helix operator K_h have the same eigenvalue moduli (n <= 10).

Usage:  spectrum.py single n q sector      -> prints one JSON record (run under timeout)
        spectrum.py check                  -> K vs K_h moduli, n = 4..10
        spectrum.py walls                  -> wall-creation test on edge_kernel
        spectrum.py driver q sector        -> n = 4.. with 600 s cap each, to a part file
        spectrum.py merge                  -> parts + wall test + K/K_h check -> results/spectrum.json
"""
import json, os, subprocess, sys, time
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigs

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')))
from shared import kernels as KK
from families.spiral_staircase import ensemble as E

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results', 'spectrum.json')
DENSE_MAX = 10
NEIG = 12
CAP = 600


def step_vec(v, n, q, sector):
    return E.comoving_step(v.reshape((2,) * n + (1,)), q, sector).reshape(-1)


HELIX_SHIFT = -1


def ring_shift(S, s):
    """ Content of site axis k moves to axis k+s (mod n). """
    n = S.ndim - 1
    perm = [0] * (n + 1); perm[n] = n
    for k in range(n):
        perm[(k + s) % n] = k
    return np.ascontiguousarray(np.transpose(S, perm))


def helix_step_vec(v, n, q, sector):
    """ K_h: gate on ring bond (0,1), then the ring shift S^-1 (axis k -> k-1); H_t = S^t K_h^t (verified vs helix_apply_gates). """
    S = KK.apply_layer(v.reshape((2,) * n + (1,)), [[(0, 1)]], q, sector)
    return ring_shift(S, HELIX_SHIFT).reshape(-1)


def dense(stepf, n, q, sector):
    N = 2 ** n
    M = np.zeros((N, N))
    for j in range(N):
        v = np.zeros(N); v[j] = 1.0
        M[:, j] = stepf(v, n, q, sector)
    return M


def top_eigs(n, q, sector):
    N = 2 ** n
    if n <= DENSE_MAX:
        ev = np.linalg.eigvals(dense(step_vec, n, q, sector))
        method = 'dense eigvals'
    else:
        op = LinearOperator((N, N), dtype=float, matvec=lambda v: step_vec(v, n, q, sector))
        ev = eigs(op, k=NEIG, which='LM', ncv=4 * NEIG, tol=1e-13, maxiter=5000,
                  v0=np.random.default_rng(0).standard_normal(N), return_eigenvectors=False)
        method = 'ARPACK eigs k=%d tol=1e-13' % NEIG
    ev = ev[np.argsort(-np.abs(ev))]
    return ev, method


def record(n, q, sector):
    t0 = time.time()
    ev, method = top_eigs(n, q, sector)
    nt = ev[np.abs(ev) < 1 - 1e-8]
    m1 = abs(nt[0])
    rest = np.abs(nt[1:])[np.abs(np.abs(nt[1:]) - m1) > 1e-7]
    m2 = float(rest[0]) if len(rest) else None
    nunit = int((np.abs(ev) >= 1 - 1e-8).sum())
    return dict(family='spiral_staircase', sector=sector, notion='spectrum_K_comoving', n=n, q=q,
                T='per-gate (K); K^(n-1) is the period operator',
                value=dict(mu1_abs=m1, c_n=n * np.log(1 / m1), cn_gap=(n - 1) * (1 - m1),
                           next_distinct_abs=m2, n_unit_modulus_found=nunit,
                           eigs=[[float(z.real), float(z.imag)] for z in nt[:8]]),
                route=('dense_2n' if n <= DENSE_MAX else 'matrix_free_2n') + ' on comoving_step: ' + method,
                generated_by='families/spiral_staircase/spectrum.py', code_version=1,
                status='[V]', tolerance=1e-12 if n <= DENSE_MAX else 1e-9,
                label='exact (dense/Arnoldi to tolerance)', cost_seconds=time.time() - t0)


def walls():
    out = {}
    for sec in ('same', 'mixed'):
        for q in (2, 3, 4):
            k = KK.edge_kernel(q, sec)
            eq, ne = (0, 3), (1, 2)
            out[f'{sec} q={q}'] = dict(
                eq_to_neq=[(b, a, float(k[b, a])) for b in eq for a in ne if k[b, a] > 0],
                eq_to_flipped_eq=[(b, a, float(k[b, a])) for b in eq for a in eq if a != b and k[b, a] > 0],
                neq_to_eq=[(b, a, float(k[b, a])) for b in ne for a in eq if k[b, a] > 0])
    return out


def check():
    res = []
    for n in range(4, 11):
        for sec in ('same', 'mixed'):
            for q in (2, 3):
                a = np.sort(np.abs(np.linalg.eigvals(dense(step_vec, n, q, sec))))[::-1]
                b = np.sort(np.abs(np.linalg.eigvals(dense(helix_step_vec, n, q, sec))))[::-1]
                res.append(dict(n=n, sector=sec, q=q, max_diff_sorted_moduli=float(np.abs(a - b).max())))
    return res


def part_path(sec, q):
    return os.path.join(HERE, 'results', f'_spectrum_part_{sec}_{q}.json')


def driver(sec, q):
    """ One (sector, q): n = 4, 5, ... each in a subprocess under a 600 s cap; first over-cap n
    is recorded as skipped and larger n are not tried. """
    path = part_path(sec, q)
    recs = json.load(open(path)) if os.path.exists(path) else []
    done = {r['n'] for r in recs}
    for n in range(4, 30):
        if n in done:
            continue
        try:
            p = subprocess.run([sys.executable, __file__, 'single', str(n), str(q), sec],
                               capture_output=True, text=True, timeout=CAP)
            r = json.loads(p.stdout.strip().splitlines()[-1])
        except subprocess.TimeoutExpired:
            recs.append(dict(family='spiral_staircase', sector=sec, notion='spectrum_K_comoving', n=n, q=q,
                             status='skipped_over_cap', cost_seconds=CAP, route='matrix_free_2n'))
            json.dump(recs, open(path, 'w'), indent=1)
            break
        recs.append(r)
        json.dump(recs, open(path, 'w'), indent=1)
        print(sec, q, n, r['value']['c_n'], round(r['cost_seconds']), flush=True)


def merge():
    recs = []
    for sec in ('same', 'mixed'):
        for q in (2, 3, 4):
            recs += json.load(open(part_path(sec, q)))
    json.dump(dict(records=recs, walls=walls(), K_vs_Kh=check()), open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'single':
        print(json.dumps(record(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])))
    elif cmd == 'check':
        print(json.dumps(check(), indent=1))
    elif cmd == 'walls':
        print(json.dumps(walls(), indent=1))
    elif cmd == 'driver':
        driver(sys.argv[3], int(sys.argv[2]))
    elif cmd == 'merge':
        merge()
