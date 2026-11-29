#!/usr/bin/env python3
"""
Infinite-n anticoncentration amplitude of the spiral staircase, via a column
transfer matrix in the permutation (I/S) basis.

Setting.  In the helix picture the gates sweep a ring.  In the unnormalized
permutation basis a Haar gate fixes (s, s) and sends (s, t), s != t, to
w (s, s) + w (t, t), w = q/(q^2+1).  Anticoncentration is
E[Z]/E_Haar[Z] = W(T)/W(inf) with W(T) = 1^T M^T 1 summed over all 2^n
configurations.

One sweep maps the configuration sigma to y with y_j determined by
(y_{j-1}, sigma_{j+1}).  After shearing (z^r_k = y^r_{k-r}), cell (r, k)
depends on its left neighbour (r, k-1) and the cell below it, (r-1, k):
    left == below -> z = left, weight 1
    left != below -> z = left, weight w;  z = below, weight w.
For s sweeps the column state is (z^1_k .. z^s_k), dimension 2^s, and
z^0_k (the initial configuration) is summed with weight 1.  Then
lim_n (1/n) ln W(s n) = ln lam_max(s), and lam_max(inf) = (q+1)/q, the Haar
normalization.  The per-wall amplitude is
    x(s) = lam_max(s) q/(q+1) - 1,
and the free-wall tower is eps_anti ~ [(1+x)^n + (1-x)^n]/2 - 1.

Result (numerical, see theory.tex): x(s)/rho^s -> (q-1)/(q+1) = x(0), with
rho = q/(q^2-q+1).

Usage:  python column_tm.py SMAX Q[,Q...]      e.g.  python column_tm.py 22 2,3,4
Cost: O(s 2^s) per matvec; s = 22 takes ~10 s.
"""
import sys
import time

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigs


def local_rule(q):
    """ g[below_out, new, below_in, left]: the cell rule, keeping `below`. """
    w = q/(q*q + 1)
    g = np.zeros((2, 2, 2, 2))
    for b in (0, 1):
        for l in (0, 1):
            if b == l:
                g[b, l, b, l] = 1.0
            else:
                g[b, l, b, l] = w
                g[b, b, b, l] = w
    return g


def column_matvec(s, q):
    """ v (over old column bits z^1..z^s) -> T v (over new column bits). """
    g = local_rule(q)

    def apply(v):
        # axis 0 holds z^0 (initial configuration, summed with weight 1);
        # axes 1..s hold the old bits.  Step r replaces old bit r by new bit r,
        # with `below` = new bit r-1 (axis r-1).
        A = np.stack([v.reshape((2,)*s)]*2, axis=0)
        for r in range(1, s + 1):
            A = np.tensordot(g, A, axes=([2, 3], [r - 1, r]))
            A = np.moveaxis(A, [0, 1], [r - 1, r])
            if r == 1:
                A = A.sum(axis=0)[None, ...]     # sum out z^0, keep a size-1 axis 0
        return A.reshape(-1)
    return apply


def lam_max(s, q):
    if s == 0:
        return 2.0                       # sum over z^0 only
    N = 2**s
    ap = column_matvec(s, q)
    if s <= 2:
        T = np.array([ap(np.eye(N)[:, i]) for i in range(N)]).T
        return float(max(np.linalg.eigvals(T).real))
    op = LinearOperator((N, N), matvec=ap, dtype=float)
    return float(eigs(op, k=1, which='LR', tol=1e-14, v0=np.ones(N))[0][0].real)


def main():
    smax = int(sys.argv[1])
    for q in [int(x) for x in sys.argv[2].split(',')]:
        rho = q/(q*q - q + 1)
        a0 = (q - 1)/(q + 1)
        for s in range(0, smax + 1, 2):
            t = time.time()
            x = lam_max(s, q)*q/(q + 1) - 1
            print(f'q={q} s={s:2d} x/rho^s={x/rho**s:.8f}  (q-1)/(q+1)={a0:.8f}'
                  f'  {time.time() - t:.1f}s', flush=True)


if __name__ == '__main__':
    main()
