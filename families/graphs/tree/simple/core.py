"""Draft explorer (experimentation copy; final file is tree_constants.py)."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(k, '1')
import math, heapq, time
from array import array
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

LMAX = 60                      # height of the (huge) complete binary tree; heap labels, root = 1


def params(q):
    p = q / (q * q + 1.0)
    t = math.sqrt((1 - 2 * p) / (1 + 2 * p))
    th = t / (1 + t)
    return dict(p=p, t=t, x=math.sqrt(t), theta=th, c=1 - 2 * th, s=math.sqrt(th * (1 - th)),
                a2=(1 - t) ** 2 * (1 + 2 * p) / 4, b2=t * (1 + 2 * p))


def edge_matrix(P, twisted=False):
    a, b = math.sqrt(P['a2']), math.sqrt(P['b2'])
    e0, v = np.array([1.0, 0, 0, 0]), np.array([0, a, a, b])
    if twisted:
        M = np.kron(np.eye(2), np.array([[P['c'], 2 * P['s']], [2 * P['s'], -P['c']]]))
        e0, v = M @ e0, M @ v
    T = np.eye(4) - np.outer(e0, e0) - np.outer(v, v)
    T[abs(T) < 1e-15] = 0
    return T


class Lumped:
    def __init__(self, q, mode, weight='energy', free=-1):
        self.P = P = params(q)
        self.root = mode == 'root'
        self.energy = weight == 'energy'
        self.free = free        # sets reaching at most this far from the seed end cost nothing
        self.T = edge_matrix(P)
        self.Tw = edge_matrix(P, True) if self.root else self.T
        self.reach, self.key_of, self.key2id, self.reps, self.rho, self.npart, self.dmax, self.diag = [], [], {}, [], [], [], [], []
        self.cost, self.done, self.rank, self.order, self.heap = [], [], [], [], []
        self.rows, self.cols, self.vals = array('i'), array('i'), array('d')
        self._add(frozenset() if self.root else frozenset([1 << LMAX]), 0.0)

    def canon(self, A):
        if self.root:
            a = 1
        else:
            cur = set(A)
            while len(cur) > 1:
                m = max(v.bit_length() for v in cur)
                cur = {v >> 1 if v.bit_length() == m else v for v in cur}
            a = cur.pop()
        act = {a}
        for v in A:
            while v not in act:
                act.add(v)
                v >>= 1
        nd = 0

        def code(v):
            nonlocal nd
            k0 = code(2 * v) if 2 * v in act else ()
            k1 = code(2 * v + 1) if 2 * v + 1 in act else ()
            if k0 != k1 and not (self.root and v == 1):
                nd += 1
                if k0 > k1:
                    k0, k1 = k1, k0
            return (int(v in A), k0, k1)
        c = code(a)
        rho = 2.0 ** nd * (1 if self.root else 2.0 ** (a.bit_length() - LMAX))
        return (a.bit_length(), c), rho

    def moves(self, A):
        E = set()
        for v in A:
            if v > 1:
                E.add((v >> 1, v))
            if v.bit_length() <= LMAX:
                E.add((v, 2 * v)); E.add((v, 2 * v + 1))
        if self.root:
            E.add((1, 2))
        d, out = 0.0, []
        for (i, j) in E:
            T = self.Tw if (self.root and i == 1 and j == 2) else self.T
            k = 2 * (i in A) + (j in A)
            d += T[k, k]
            for k2 in range(4):
                if k2 != k and T[k2, k]:
                    B = set(A)
                    B.add(i) if k2 >> 1 else B.discard(i)
                    B.add(j) if k2 & 1 else B.discard(j)
                    out.append((frozenset(B), T[k2, k]))
        return d, out

    def _reach(self, A, key):
        return max((v.bit_length() - 1 for v in A), default=-1) if self.root else LMAX + 1 - key[0]

    def diag_of(self, A):
        deg = sum((v > 1) + 2 * (v.bit_length() <= LMAX) for v in A)
        m = sum(1 for v in A if v > 1 and v >> 1 in A)
        d = (1 - self.P['a2']) * (deg - 2 * m) + (1 - self.P['b2']) * m
        if self.root:
            k = 2 * (1 in A) + (2 in A)
            d += self.Tw[k, k] - self.T[k, k]
        return d

    def _w(self, d, h, r):
        if r <= self.free:
            return 0.0
        return max(math.log(d / abs(h)), 0.05) if self.energy else 1.0

    def _add(self, A, cst, key=None, rho=None):
        if key is None:
            key, rho = self.canon(A)
        i = len(self.reps)
        self.key2id[key] = i
        self.key_of.append(key)
        self.reach.append(self._reach(A, key))
        self.reps.append(A)
        self.rho.append(rho)
        self.npart.append(len(A))
        self.dmax.append(max((v.bit_length() - 1 for v in A), default=-1))
        self.diag.append(self.diag_of(A))
        self.cost.append(cst); self.done.append(0); self.rank.append(-1)
        heapq.heappush(self.heap, (cst, i))
        return i

    def grow(self, tau):
        while self.heap and self.heap[0][0] <= tau + 1e-12:
            c, i = heapq.heappop(self.heap)
            if self.done[i] or c > self.cost[i]:
                continue
            self.done[i] = 1
            self.rank[i] = len(self.order)
            self.order.append(i)
            A = self.reps[i]
            d, mv = self.moves(A)
            acc = {}
            for B, h in mv:
                key, rho = self.canon(B)
                j = self.key2id.get(key)
                if j is None:
                    j = self._add(B, c + self._w(self.diag_of(B), h, self._reach(B, key)), key, rho)
                elif not self.done[j]:
                    w = c + self._w(self.diag[j], h, self.reach[j])
                    if w < self.cost[j]:
                        self.cost[j] = w
                        heapq.heappush(self.heap, (w, j))
                acc[j] = acc.get(j, 0.0) + h
            for j, h in acc.items():
                self.rows.append(i); self.cols.append(j); self.vals.append(h)
        return len(self.order)

    def matrix(self):
        n = len(self.order)
        rk = np.array(self.rank)
        r, cc = np.frombuffer(self.rows, np.int32), np.frombuffer(self.cols, np.int32)
        v = np.frombuffer(self.vals, np.float64)
        sr = np.sqrt(np.array(self.rho))
        c = rk[cc]
        ins = c >= 0
        L = sp.csr_matrix((v[ins] * sr[r[ins]] / sr[cc[ins]], (rk[r[ins]], c[ins])), shape=(n, n))
        order = np.array(self.order)
        return L + sp.diags(np.array(self.diag)[order]), order

    def solve(self, v0=None):
        Ls, order = self.matrix()
        if Ls.shape[0] <= 2000:
            w, V = np.linalg.eigh(Ls.toarray()); lam, y = w[0], V[:, 0]
        else:
            w, V = sla.eigsh(Ls, k=1, which='SA', tol=1e-11, v0=v0); lam, y = w[0], V[:, 0]
        g = np.sqrt(np.array(self.rho)[order]) * self.P['x'] ** np.array(self.npart)[order]
        f0 = y @ g
        return lam, f0 * f0, y * np.sign(f0), order


def mc_abs_G(ex, y, order, N=1 << 18, Dmc=6, B=None, seed=0):
    """E_pi|G| for the root mode, G(b) = sum_A (y_O/sqrt(rho_O)) psi_A(b), by Monte Carlo."""
    P = ex.P
    x, th = P['x'], P['theta']
    keep = [a for a, i in enumerate(order) if ex.dmax[i] <= Dmc]
    dropped = float(np.sum(y ** 2) - np.sum(y[keep] ** 2))
    codes = [ex.key_of[order[a]][1] for a in keep]
    coef = y[keep] / np.sqrt(np.array(ex.rho)[order[keep]])
    rng = np.random.default_rng(seed)

    def batch(Bn):
        psi_, memo = {}, {}

        def psi(d):
            if d not in psi_:
                psi_[d] = np.where(rng.random((1 << d, Bn)) < th, -1 / x, x)
            return psi_[d]

        def gam(c, d):               # sum over orbit(c) placed at each depth-d vertex; () -> 1
            if c == ():
                return 1.0
            if (c, d) not in memo:
                bit, k0, k1 = c
                g0, g1 = gam(k0, d + 1), gam(k1, d + 1)
                h = lambda g, r: g if np.isscalar(g) else g[r::2]
                out = h(g0, 0) * h(g1, 1)
                if k0 != k1:
                    out = out + h(g1, 0) * h(g0, 1)
                if bit:
                    out = out * psi(d)
                memo[(c, d)] = out
            return memo[(c, d)]
        u0 = sorted({c[1] for c in codes}); u1 = sorted({c[2] for c in codes})
        row = lambda c, r: np.ones(Bn) if c == () else gam(c, 1)[r]
        G0 = np.array([row(c, 0) for c in u0]); G1 = np.array([row(c, 1) for c in u1])
        i0 = {c: a for a, c in enumerate(u0)}; i1 = {c: a for a, c in enumerate(u1)}
        out = np.zeros(Bn)
        for r in (0, 1):
            sel = [a for a, c in enumerate(codes) if c[0] == r]
            if sel:
                C = sp.csr_matrix((coef[sel], ([i0[codes[a][1]] for a in sel], [i1[codes[a][2]] for a in sel])),
                                  shape=(len(u0), len(u1)))
                out += np.sum(G0 * (C @ G1), axis=0) * (psi(0)[0] if r else 1.0)
        return out
    vals, done = [], 0
    B = B or 256
    while done < N:
        vals.append(batch(min(B, N - done))); done += B
    G = np.concatenate(vals)
    a = np.abs(G)
    emp = [k for k, c in enumerate(codes) if c == (0, (), ())]
    EG = coef[emp[0]] if emp else 0.0
    n2 = float(np.sum(y[keep] ** 2))
    X = np.stack([G - EG, G * G - n2], 1)
    beta = np.linalg.lstsq(X - X.mean(0), a - a.mean(), rcond=None)[0]
    adj = a - X @ beta
    return float(adj.mean()), float(adj.std() / math.sqrt(len(a))), float(a.mean()), dropped


def depth(n, eps, row, c):
    """T (number of random gates) for the complete binary tree on n vertices.
    c = dict(mu, nu2, omega, wR, aR)."""
    from scipy.optimize import brentq
    E, Wb = n - 1.0, c['omega'] * (n + 1) / 4
    lr, lb = math.log1p(-c['mu'] / E), math.log1p(-c['nu2'] / E)
    if row == 'anticoncentration':
        f = lambda T: math.log(c['wR'] * math.exp(T * lr) + Wb * math.exp(T * lb)) - math.log(eps)
    else:
        f = lambda T: 0.5 * math.log(c['aR'] ** 2 * math.exp(2 * T * lr) + 2 / math.pi * Wb * math.exp(2 * T * lb)) - math.log(eps)
    hi = 1.0
    while f(hi) > 0:
        hi *= 2
    return brentq(f, 0, hi, xtol=1e-9)


def nu2_omega(q, budget=120.0, step=1.0, log=None):
    """Canopy / leaf seed: (nu2, omega) at the last checkpoint reached within `budget` CPU seconds."""
    return _run(Lumped(q, 'leaf'), budget, step, log)


def mu_wR(q, budget=120.0, step=1.0, log=None):
    return _run(Lumped(q, 'root'), budget, step, log)


def _run(ex, budget, step, log):
    t0, tau, last, hist, v0 = time.process_time(), 0.0, 0, [], None
    while time.process_time() - t0 < budget:
        tau += step
        n = ex.grow(tau)
        if n == last:
            continue
        last = n
        lam, w, y, order = ex.solve()
        hist.append((tau, n, lam, w, time.process_time() - t0))
        if log:
            print('  tau=%.1f orbits=%d lam=%.9f w=%.5f cpu=%.0fs' % hist[-1], file=log, flush=True)
    return hist, ex, y, order
