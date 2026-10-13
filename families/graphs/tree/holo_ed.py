#!/usr/bin/env python3
"""
holo_ed.py -- exact diagonalisation of the wall operator on the full (unlumped)
wall space of the finite holographic tree with h layers (n = 3*2^h - 2,
E = n - 1 edges, 2^E - 1 nonempty wall sets).

    (A u)(S) = |S| u(S) - p * sum_v deg_S(v) u(S ^ d(v)),  S != {}
    mu_n = lowest eigenvalue of A = (n-1)(1 - lambda_1).

h=2 (n=10): dense.  h=3 (n=22, 2^21 states): matrix-free ARPACK on c*I - A
(nonnegative, Perron root = c - mu_n).  Compares with the exact series from
holo_series.py (finite-h series and the h->inf series) if given.

Usage: python holo_ed.py h q1 q2 ... [--json out]
"""
import sys, json, time
import numpy as np
import scipy.sparse.linalg as sla


def tree(h):
    """Edges indexed 0..E-1; returns list of vertex boundary bitmasks."""
    verts = ['C'] + [(j, c) for j in range(3) for c in range(1, 2 ** h)]
    eidx = {}
    for j in range(3):
        for c in range(1, 2 ** h):
            eidx[(j, c)] = len(eidx)
    masks = []
    for v in verts:
        if v == 'C':
            es = [eidx[(j, 1)] for j in range(3)]
        else:
            j, c = v
            es = [eidx[(j, c)]]
            if c.bit_length() < h:
                es += [eidx[(j, 2 * c)], eidx[(j, 2 * c + 1)]]
        masks.append(sum(1 << e for e in es))
    return len(eidx), masks


def popcount(a):
    a = a.astype(np.uint32)
    c = np.zeros(a.shape, np.int8)
    for b in range(32):
        c += ((a >> b) & 1).astype(np.int8)
    return c


def mu_ed(h, q):
    p = q / (q * q + 1.0)
    E, masks = tree(h)
    N = 1 << E
    S = np.arange(N, dtype=np.uint32)
    size = popcount(S).astype(np.float64)
    ops = []
    for m in masks:
        T = S ^ np.uint32(m)
        d = popcount(S & np.uint32(m)).astype(np.float64)
        d[T == 0] = 0.0                     # absorbed hops dropped
        ops.append((T.astype(np.int64), d))
    c = float(E)

    def mv(x):
        y = (c - size) * x
        for T, d in ops:
            y += p * d * x[T]
        y[0] = 0.0
        return y

    if N <= 4096:
        M = np.column_stack([mv(np.eye(N)[:, i]) for i in range(N)])
        M = M[1:, 1:]
        ev = np.linalg.eigvals(M)
        rho = ev.real.max()
    else:
        L = sla.LinearOperator((N, N), matvec=mv, dtype=np.float64)
        v0 = np.ones(N); v0[0] = 0.0
        ev = sla.eigs(L, k=2, which='LR', v0=v0, tol=1e-14, ncv=20)[0]
        rho = ev.real.max()
    return c - rho


def series_val(coeffs, p):
    return sum(c * p ** k for k, c in enumerate(coeffs))


def main():
    h = int(sys.argv[1])
    args = [a for a in sys.argv[2:]]
    out = None
    if '--json' in args:
        out = args[args.index('--json') + 1]
        args = args[:args.index('--json')]
    qs = [float(a) for a in args]
    res = []
    for q in qs:
        t0 = time.time()
        mu = mu_ed(h, q)
        res.append(dict(q=q, p=q / (q * q + 1), mu=mu, sec=time.time() - t0))
        print(f"h={h} n={3*2**h-2} q={q} mu_n={mu:.15g}  ({time.time()-t0:.1f}s)", flush=True)
    if out:
        json.dump(dict(h=h, n=3 * 2 ** h - 2, rows=res), open(out, 'w'))


if __name__ == '__main__':
    main()
