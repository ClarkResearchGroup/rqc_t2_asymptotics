#!/usr/bin/env python3
"""cw_depth.py -- window-chain rho(theta) for per-site off-spine depth profiles D=(D_0..D_{w-1}),
with exact lumping by the automorphisms of each off-spine subtree (swap of sibling subtrees).
Same dynamics as prediction_s.build_window (D=1 profile reproduces cw_fast.Fast exactly).
usage: cw_depth.py q D0,D1,... tag th1 th2 ...  -> results/cw/Dp_q{q}_{prof}_{tag}.npz  (single thread)
"""
import os, sys, time
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import prediction_s as PS


def local_tables(D):
    """local site state = bit0 spine, bit 1+t node t (heap order, m=2^D-1 nodes). Classes under sibling swaps."""
    nb = 1 << D; N = 1 << nb; m = nb - 1
    def sig(l, t):
        b = (l >> (1 + t)) & 1; c1, c2 = 2 * t + 1, 2 * t + 2
        if c1 < m:
            return (b, tuple(sorted((sig(l, c1), sig(l, c2)))))
        return (b,)
    keys = [((l & 1), sig(l, 0)) if m >= 1 else (l & 1,) for l in range(N)]
    uniq = sorted(set(keys)); kid = {k: i for i, k in enumerate(uniq)}
    cls = np.array([kid[k] for k in keys], dtype=np.int64)
    reps = np.array([keys.index(k) for k in uniq], dtype=np.int64)
    sizes = np.bincount(cls).astype(float)
    pops = np.array([bin(int(r)).count('1') for r in reps])
    return cls, reps, sizes, pops


def build_lumped(q, profile):
    w0, w1, a, rho = PS.rates(q)
    off, B = PS.window_layout(profile)
    w = len(profile)
    tabs = [local_tables(D) for D in profile]
    nc = [len(t[1]) for t in tabs]
    mult = np.ones(w, dtype=np.int64)
    for i in range(1, w): mult[i] = mult[i - 1] * nc[i - 1]
    Ntot = int(mult[-1] * nc[-1])
    masks = [(1 << (1 << D)) - 1 for D in profile]
    def idx(y):
        r = np.zeros(y.shape, dtype=np.int64)
        for i in range(w):
            r += tabs[i][0][(y >> off[i]) & masks[i]] * mult[i]
        return r
    ids = np.arange(Ntot, dtype=np.int64)
    xr = np.zeros(Ntot, dtype=np.int64); size = np.ones(Ntot); pop = np.zeros(Ntot)
    for i in range(w):
        c = (ids // mult[i]) % nc[i]
        xr |= tabs[i][1][c] << off[i]; size *= tabs[i][2][c]; pop += tabs[i][3][c]
    x = xr
    rows, cols, vals = [], [], []
    out = np.zeros(Ntot)
    def add(mask, src_ids, dst, rate):
        s = x[mask]; d = dst[mask]
        keep = s != d
        r_ = src_ids[mask][keep]
        rows.append(r_.astype(np.int32)); cols.append(idx(d[keep]).astype(np.int32)); vals.append(np.full(keep.sum(), rate))
        out[r_] += rate   # r_ unique within one call
    for (p, r_) in PS.window_edges(profile, off):
        bp = (x >> p) & 1; br = (x >> r_) & 1
        nz = (bp | br) == 1
        both = x | (1 << p) | (1 << r_)
        only_p = (x | (1 << p)) & ~(1 << r_)
        only_r = (x | (1 << r_)) & ~(1 << p)
        add(nz, ids, both, w0); add(nz, ids, only_p, w1); add(nz, ids, only_r, w1)
    pw = off[w - 1]
    bw = (x >> pw) & 1
    add(bw == 1, ids, x & ~(1 << pw), w1)
    add(bw == 0, ids, x | (1 << pw), a * rho)
    T = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(Ntot, Ntot)).tocsr()
    del rows, cols, vals
    s0 = (x >> off[0]) & 1
    new = np.zeros(Ntot, dtype=np.int64)
    new |= (1 << off[0])
    for i in range(w - 1):
        Di, Dn = profile[i], profile[i + 1]
        keep = min((1 << Di) - 1, (1 << Dn) - 1)
        if i > 0:
            new |= ((x >> off[i]) & 1) << off[i + 1]
        for t in range(keep):
            new |= ((x >> (off[i] + 1 + t)) & 1) << (off[i + 1] + 1 + t)
    act = s0 == 1
    keep1 = new | (1 << off[1]); keep0 = new
    Ar = np.concatenate([ids[act], ids[act]]).astype(np.int32)
    Ac = np.concatenate([idx(keep1[act]), idx(keep0[act])]).astype(np.int32)
    Av = np.concatenate([np.full(act.sum(), w0), np.full(act.sum(), w1)])
    out[act] += a
    A = sp.coo_matrix((Av, (Ar, Ac)), shape=(Ntot, Ntot)).tocsr()
    T = (T - sp.diags(out)).tocsr()
    return T, A, size, pop


class FastD:
    def __init__(self, q, profile, want_r=True):
        T, A, size, pop = build_lumped(q, profile)
        self.n = T.shape[0]
        g = np.sqrt(size * float(q * q - 1) ** pop)
        G = sp.diags(g); Gi = sp.diags(1.0 / g)
        S = (G @ T @ Gi).tocsr()
        self.asym = abs(S - S.T).max()
        self.S = (0.5 * (S + S.T)).tocsr()
        self.g = g; self.A = A.tocsr()
        self.dg = -self.S.diagonal()
        self.r = spla.eigsh(-self.S, k=1, which='SA', tol=1e-10, return_eigenvectors=False)[0] if want_r else float('nan')
        self.v0 = None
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
    q = int(sys.argv[1]); prof = [int(c) for c in sys.argv[2].split(',')]; tag = sys.argv[3]
    ths = [float(x) for x in sys.argv[4:]]
    D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'cw'); name = ''.join(map(str, prof))
    t0 = time.time(); m = FastD(q, prof); print(f'q={q} prof={prof} n={m.n} r={m.r:.7f} asym={m.asym:.2e} build {time.time()-t0:.1f}s', flush=True)
    L = []
    for x in ths:
        t1 = time.time(); L.append(np.log(m.rho(x))); print(f'th={x:.5f} L={L[-1]:.10f} {time.time()-t1:.1f}s', flush=True)
        np.savez(os.path.join(D, f'Dp_q{q}_{name}_{tag}.npz'), th=np.array(ths[:len(L)]), L=np.array(L), n=m.n, r=m.r, prof=np.array(prof))
