#!/usr/bin/env python3
"""cwD_lib.py -- matrix-free (tensor-structured) window-chain rho(theta) with exact sibling-swap lumping.
Same dynamics as cw_depth.build_lumped / prediction_s.build_window, but the lumped generator is never
assembled: it is a sum of per-site sparse operators (off-spine tree moves, kill at site 0, rho-closure at
the far site) plus 4x4 spine-spine pair moves, applied along tensor axes.  Local classes of a site with
off-spine depth D are indexed arithmetically: cls = spine*nsig(D) + sig, sig = (b, unordered pair of child
sigs) -> b*npair + hi(hi+1)/2 + lo.  The advance A is an index gather; K = (-T-s)^{-1} A is reduced to the
fresh-site-0 slice.  Symmetrised by G = tensor(sqrt(size*(q^2-1)^pop)).
"""
import os, sys, time
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1'); os.environ.setdefault('VECLIB_MAXIMUM_THREADS', '1')
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import prediction_s as PS


def nsig(D):
    n = 2
    for _ in range(D - 1): n = 2 * (n * (n + 1) // 2)
    return n


def enc(nb, D):
    """node-bit mask (node t at bit t, heap order, 2^D-1 nodes) -> sig id"""
    m = (1 << D) - 1
    ids = [None] * m
    for t in range(m - 1, -1, -1):
        b = (nb >> t) & 1
        c1, c2 = 2 * t + 1, 2 * t + 2
        if c1 < m:
            k = int(np.floor(np.log2(t + 1)))
            ns = nsig(D - k - 1); npair = ns * (ns + 1) // 2
            a, c = ids[c1], ids[c2]
            lo = np.minimum(a, c); hi = np.maximum(a, c)
            ids[t] = b * npair + hi * (hi + 1) // 2 + lo
            ids[c1] = ids[c2] = None
        else:
            ids[t] = b
    return ids[0]


def unpair(p):
    c = ((np.sqrt(8.0 * p + 1) - 1) // 2).astype(np.int64)
    c = np.where(c * (c + 1) // 2 > p, c - 1, c)
    c = np.where((c + 1) * (c + 2) // 2 <= p, c + 1, c)
    return p - c * (c + 1) // 2, c


def dec(sig, D):
    nb = np.zeros(sig.shape, dtype=np.int64)
    def rec(t, ids, d):
        nonlocal nb
        if d == 1:
            nb |= ids << t; return
        ns = nsig(d - 1); npair = ns * (ns + 1) // 2
        b = ids // npair; a, c = unpair(ids % npair)
        nb |= b << t
        rec(2 * t + 1, a, d - 1); rec(2 * t + 2, c, d - 1)
    rec(0, sig.astype(np.int64), D)
    return nb


def sig_tables(D):
    """size (number of bit-states in the class) and pop of off-spine sigs at depth D"""
    sz = np.array([1.0, 1.0]); pp = np.array([0, 1], dtype=np.int64)
    for d in range(2, D + 1):
        ns = nsig(d - 1); npair = ns * (ns + 1) // 2
        ids = np.arange(2 * npair, dtype=np.int64)
        b = ids // npair; a, c = unpair(ids % npair)
        sz = sz[a] * sz[c] * (1.0 + (a != c)); pp = b + pp[a] + pp[c]
    return sz, pp


def local_edges(D):
    m = (1 << D) - 1
    E = [(0, 1)]
    for t in range(m):
        for c in (2 * t + 1, 2 * t + 2):
            if c < m: E.append((1 + t, 1 + c))
    return E


def moves(bits_x, p, r, w0, w1):
    bp = (bits_x >> p) & 1; br = (bits_x >> r) & 1
    nz = (bp | br) == 1
    both = bits_x | (1 << p) | (1 << r)
    only_p = (bits_x | (1 << p)) & ~(1 << r)
    only_r = (bits_x | (1 << r)) & ~(1 << p)
    return nz, [(both, w0), (only_p, w1), (only_r, w1)]


def local_op(q, D):
    """tree-move generator on local classes (nc x nc csr, row=src), plus g (symmetrising weight)"""
    w0, w1, a, rho = PS.rates(q)
    ns = nsig(D); nc = 2 * ns
    c = np.arange(nc, dtype=np.int64)
    spine = c // ns; sig = c % ns
    x = spine | (dec(sig, D) << 1)
    rows, cols, vals = [], [], []
    out = np.zeros(nc)
    for (p, r) in local_edges(D):
        nz, mv = moves(x, p, r, w0, w1)
        for dst, rate in mv:
            keep = nz & (dst != x)
            src = c[keep]; d = dst[keep]
            cd = (d & 1) * ns + enc(d >> 1, D)
            rows.append(src); cols.append(cd); vals.append(np.full(src.size, rate))
            out[src] += rate
    M = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nc, nc)).tocsr()
    sz, pp = sig_tables(D)
    g = np.sqrt(np.tile(sz, 2) * float(q * q - 1) ** (np.tile(pp, 2) + np.repeat([0, 1], ns)))
    return M, out, g, ns


def pair_op(q):
    w0, w1, a, rho = PS.rates(q)
    P = np.zeros((4, 4))
    for src in range(4):
        bp, br = src >> 1, src & 1
        if not (bp | br): continue
        for dst, rate in ((3, w0), (2, w1), (1, w1)):
            if dst != src:
                P[src, dst] += rate; P[src, src] -= rate
    gs = np.sqrt(float(q * q - 1)) ** np.array([0, 1, 1, 2])
    return gs[:, None] * P / gs[None, :]


def pair_sparse(P4, ns_i, ns_j):
    """pair move between spine bits of two adjacent sites (classes spine*ns+sig), joint index c_i*nc_j + c_j"""
    nc_j = 2 * ns_j
    si = np.arange(ns_i)[:, None]; sj = np.arange(ns_j)[None, :]
    R, C, V = [], [], []
    for s in range(4):
        for d in range(4):
            if P4[s, d] != 0.0:
                bi, bj, di, dj = s >> 1, s & 1, d >> 1, d & 1
                R.append(((bi * ns_i + si) * nc_j + bj * ns_j + sj).ravel())
                C.append(((di * ns_i + si) * nc_j + dj * ns_j + sj).ravel())
                V.append(np.full(ns_i * ns_j, P4[s, d]))
    n = 2 * ns_i * nc_j
    return sp.coo_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(n, n)).tocsr()


class Chain:
    """V = (nc_0, nB) matrix; site 0 is the slow axis, B = sites 1..w-1 (site 1 slowest in B)."""
    def __init__(self, q, profile, verbose=True):
        t0 = time.time()
        self.q = q; self.prof = list(profile); w = self.w = len(profile)
        w0, w1, a, rho = PS.rates(q); self.w0, self.w1, self.a = w0, w1, a
        self.ns = [nsig(D) for D in profile]; self.nc = [2 * n for n in self.ns]
        self.nB = int(np.prod(self.nc[1:], dtype=np.int64)); self.N = self.nc[0] * self.nB
        cache = {}
        Sl, gl = [], []
        self.asym = 0.0
        for i, D in enumerate(profile):
            if D not in cache: cache[D] = local_op(q, D)
            M, out, g, ns = cache[D]
            Li = (M - sp.diags(out)).tocsr()
            if i == 0: Li = Li - sp.diags(np.repeat([0.0, a], ns))
            if i == w - 1:
                C2 = np.array([[-a * rho, a * rho], [w1, -w1]])
                Li = Li + sp.kron(sp.csr_matrix(C2), sp.identity(ns), format='csr')
            G = sp.diags(g); Gi = sp.diags(1.0 / g)
            Si = (G @ Li @ Gi).tocsr()
            self.asym = max(self.asym, abs(Si - Si.T).max())
            Sl.append((0.5 * (Si + Si.T)).tocsr()); gl.append(g)
        self.P4 = P4 = pair_op(q)
        self.S0 = Sl[0]
        if w == 1:
            self.g = gl[0]; self.dg = -Sl[0].diagonal(); self.f0 = self.ns[0]; self.nr = 1
            self.cg_its = 0; self.v0 = None; self.cgtol = 1e-10; self.build_secs = time.time() - t0
            if verbose: print(f'prof={self.prof} N={self.N} w=1 nnz0={self.S0.nnz} asym={self.asym:.1e} build {self.build_secs:.1f}s', flush=True)
            return
        # block B
        dimsB = self.nc[1:]
        def embed(op, k):   # op acts on B-site k (0-based within B)
            left = int(np.prod(dimsB[:k], dtype=np.int64)); right = int(np.prod(dimsB[k + 1:], dtype=np.int64))
            M = op
            if left > 1: M = sp.kron(sp.identity(left), M, format='csr')
            if right > 1: M = sp.kron(M, sp.identity(right), format='csr')
            return M.tocsr()
        SB = None
        for k in range(w - 1):
            T_ = embed(Sl[k + 1], k); SB = T_ if SB is None else SB + T_
        for k in range(w - 2):   # pair of B-sites k, k+1  (sites k+1, k+2)
            Pm = pair_sparse(P4, self.ns[k + 1], self.ns[k + 2])
            dd = dimsB[k] * dimsB[k + 1]
            left = int(np.prod(dimsB[:k], dtype=np.int64)); right = int(np.prod(dimsB[k + 2:], dtype=np.int64))
            M = Pm
            if left > 1: M = sp.kron(sp.identity(left), M, format='csr')
            if right > 1: M = sp.kron(M, sp.identity(right), format='csr')
            SB = SB + M
        self.SB = SB.tocsr()
        gB = np.ones(1)
        for i in range(1, w): gB = np.kron(gB, gl[i])
        self.g = np.kron(gl[0], gB)
        # preconditioner diagonal (negated)
        d = self.S0.diagonal()[:, None] + self.SB.diagonal()[None, :]
        nB1 = self.nB // 2 // self.ns[1]   # rest below site 1's (spine,sig)
        d4 = d.reshape(2, self.ns[0], 2, self.nB // 2)
        d4 = d4 + np.diag(P4).reshape(2, 2)[:, None, :, None]
        self.dg = -d4.reshape(-1)
        # advance maps
        self.m = [None]
        for i in range(1, w - 1):
            Df, Dt = profile[i], profile[i + 1]
            keep = min((1 << Df) - 1, (1 << Dt) - 1)
            sgt = enc(dec(np.arange(self.ns[i], dtype=np.int64), Df) & ((1 << keep) - 1), Dt)
            self.m.append(np.concatenate([sgt, self.ns[i + 1] + sgt]))
        Df, Dt = profile[0], profile[1]
        keep = min((1 << Df) - 1, (1 << Dt) - 1)
        sgt = enc(dec(np.arange(self.ns[0], dtype=np.int64), Df) & ((1 << keep) - 1), Dt)
        self.m0 = [np.concatenate([b * self.ns[1] + sgt, b * self.ns[1] + sgt]) for b in (0, 1)]
        self.f0 = self.ns[0]
        self.nr = self.nB
        self.rshape = tuple(self.nc[1:])
        self.cg_its = 0; self.v0 = None; self.cgtol = 1e-10
        self.build_secs = time.time() - t0
        if verbose: print(f'prof={self.prof} N={self.N} nr={self.nr} nnz0={self.S0.nnz} nnzB={self.SB.nnz} asym={self.asym:.1e} build {self.build_secs:.1f}s', flush=True)

    def applyS(self, v):
        if self.w == 1: return self.S0 @ v
        V = v.reshape(self.nc[0], self.nB)
        out = self.S0 @ V
        out += (self.SB @ np.ascontiguousarray(V.T)).T
        P = self.P4
        V4 = V.reshape(2, self.ns[0], 2, self.nB // 2); O4 = out.reshape(2, self.ns[0], 2, self.nB // 2)
        for s in range(4):
            bi, bj = s >> 1, s & 1
            for d_ in range(4):
                if P[s, d_] != 0.0 and not (s == d_):
                    di, dj = d_ >> 1, d_ & 1
                    O4[bi, :, bj, :] += P[s, d_] * V4[di, :, dj, :]
        # diagonal pair entries are in dg only for the preconditioner; add them to the operator here
        pd = np.diag(P)
        for s in range(4):
            if pd[s] != 0.0:
                bi, bj = s >> 1, s & 1
                O4[bi, :, bj, :] += pd[s] * V4[bi, :, bj, :]
        return out.reshape(-1)

    def gatherA(self, r):
        R3 = r.reshape(self.rshape)
        w = self.w
        res = 0
        for b, wt in ((1, self.w0), (0, self.w1)):
            ids = [self.m0[b]] + [self.m[j] for j in range(1, w - 1)]
            res = res + wt * R3[np.ix_(*ids)]
        res = np.array(res); res[:self.ns[0]] = 0.0     # act mask on c_0 (slow axis)
        return res

    def solve(self, b, s):
        g = self.g
        dinv = 1.0 / (self.dg - s)
        n = self.N
        Msym = spla.LinearOperator((n, n), matvec=lambda v: -self.applyS(v) - s * v, dtype=float)
        Pre = spla.LinearOperator((n, n), matvec=lambda v: dinv * v, dtype=float)
        cnt = [0]
        def cb(xk): cnt[0] += 1
        x, info = spla.cg(Msym, g * b, rtol=self.cgtol, atol=0, M=Pre, maxiter=20000, callback=cb)
        assert info == 0, info
        self.cg_its += cnt[0]
        return x / g

    def Kred(self, r, s):
        R = self.gatherA(r)                                     # shape (nc_0, nc_1, ..., nc_{w-2})
        b = np.broadcast_to(R[..., None], R.shape + (self.nc[self.w - 1],)).reshape(-1)
        x = self.solve(np.ascontiguousarray(b), s)
        return x[self.f0 * self.nB:(self.f0 + 1) * self.nB].copy()

    def rho(self, s, cgtol=1e-10, eigtol=1e-10, ncv=6):
        self.cgtol = cgtol; nr = self.nr
        if self.w == 1:
            b = np.repeat([0.0, self.a], self.ns[0])
            return float(self.solve(b, s)[self.f0])
        if nr <= 24:
            K = np.zeros((nr, nr))
            for j in range(nr):
                e = np.zeros(nr); e[j] = 1.0; K[:, j] = self.Kred(e, s)
            return float(np.linalg.eigvals(K).real.max())
        op = spla.LinearOperator((nr, nr), matvec=lambda v: self.Kred(v, s), dtype=float)
        ev, V = spla.eigs(op, k=1, which='LR', v0=self.v0, tol=eigtol, ncv=min(ncv, nr - 1))
        self.v0 = np.real(V[:, 0])
        return float(ev[0].real)


if __name__ == '__main__':
    q = int(sys.argv[1]); prof = [int(c) for c in sys.argv[2].split(',')]; tag = sys.argv[3]
    ths = [float(x) for x in sys.argv[4:]]
    HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'results', 'cw'); os.makedirs(OUT, exist_ok=True)
    name = ''.join(map(str, prof)); t0 = time.time()
    m = Chain(q, prof); L = []; secs = []
    for x in ths:
        t1 = time.time(); c0 = m.cg_its
        L.append(np.log(m.rho(x))); secs.append(time.time() - t1)
        print(f'th={x:.5f} L={L[-1]:.10f} {secs[-1]:.1f}s cg_its={m.cg_its-c0}', flush=True)
        np.savez(os.path.join(OUT, f'cwD_q{q}_{name}_{tag}.npz'), th=np.array(ths[:len(L)]), L=np.array(L), n=m.N, nr=m.nr, prof=np.array(prof), secs=np.array(secs), build=m.build_secs)
