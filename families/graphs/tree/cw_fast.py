#!/usr/bin/env python3
"""cw_fast.py -- rho(theta) of the window MAP via symmetrized CG (T is reversible w.r.t. (q^2-1)^pop).
usage: cw_fast.py q w nth lo   -> results/cw/L_q{q}_w{w}.npz   (single thread)"""
import os, sys, time
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import prediction_s as PS
MU = {2: 0.337774, 3: 0.552307, 4: 0.671731}

class Fast:
    def __init__(self, q, w):
        T, A, pop = PS.build_window(q, [1] * w)
        self.n = T.shape[0]
        g = np.sqrt(float(q * q - 1)) ** pop
        G = sp.diags(g); Gi = sp.diags(1.0 / g)
        S = (G @ T @ Gi).tocsr()
        self.asym = abs(S - S.T).max()
        self.S = (0.5 * (S + S.T)).tocsr()
        self.g = g; self.A = A.tocsr()
        self.dg = -self.S.diagonal()
        # r = smallest eig of -S
        self.r = spla.eigsh(-self.S, k=1, which='SA', tol=1e-12, return_eigenvectors=False)[0]
        self.v0 = None; self.its = 0
    def rho(self, s):
        n = self.n
        Msym = (-self.S - s * sp.identity(n)).tocsr()
        dinv = 1.0 / (self.dg - s)
        Pre = spla.LinearOperator((n, n), matvec=lambda v: dinv * v, dtype=float)
        g, A = self.g, self.A
        def solve(b):
            x, info = spla.cg(Msym, g * b, rtol=1e-13, atol=0, M=Pre, maxiter=20000)
            assert info == 0, info
            return x / g
        op = spla.LinearOperator((n, n), matvec=lambda v: solve(A @ v), dtype=float)
        ev, V = spla.eigs(op, k=1, which='LR', v0=self.v0, tol=1e-11)
        self.v0 = np.real(V[:, 0])
        return float(ev[0].real)

if __name__ == '__main__':
    q, w, nth, lo = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'results', 'cw')
    t0 = time.time(); m = Fast(q, w); r = m.r
    print(f'q={q} w={w} n={m.n} r={r:.7f} asym={m.asym:.2e} build {time.time()-t0:.1f}s', flush=True)
    hi = float(sys.argv[5])
    th = np.linspace(lo, hi, nth)
    L = []
    for x in th:
        t1 = time.time(); L.append(np.log(m.rho(x))); print(f'  th={x:.5f} L={L[-1]:.9f} {time.time()-t1:.1f}s', flush=True)
        np.savez(os.path.join(OUT, f'U_q{q}_w{w}.npz'), th=th[:len(L)], L=np.array(L), r=r, mu=MU[q], n=m.n, secs=time.time() - t0)
    print('done', time.time() - t0)
