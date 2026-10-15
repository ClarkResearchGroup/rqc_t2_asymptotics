#!/usr/bin/env python3
"""
root_local.py -- root-local solver for the root bound state R of the same-sign t=2
chain on the binary tree: mu(q), w_R = f1(0)^2, and the Walsh expansion of f1 that
root_local_mc.py turns into E_pi|f1|.

OPERATOR: leaf_local.py's Walsh (particle) form.  H = sum_e T_e, T_e = 1 - Pi_e, on
finite vertex sets A, psi_A = (-1)^|A| chi_A, chi(b) = (b - theta)/s, s = sqrt(theta(1-theta)).
In the 2-site basis (empty, {i}, {j}, {ij}) of edge e = (i, j):
    Pi_e = |empty><empty| + |v><v|,  v = (0, sqrt a2, sqrt a2, sqrt b2).
E_pi f^2 = sum_A f~_A^2, f(all-zero) = sum_A f~_A x^|A|, x = sqrt(t).

WHY A SECTOR.  The root mode is NOT local in this basis: on the infinite leafless tree the
lowest Aut-invariant Walsh eigenvalue is ~1.18 at q = 2, far above mu.  At n = 15 the
exact root mode sits on 5-8 particle sets, i.e. on whole-subtree parities
tau_u = prod_{v in sub(u)} Z_v, Z = 1 - 2b = c + 2s psi (c = 1 - 2 theta).
Fix R = sub(2) (the left subtree).  Multiplication by tau_2 is unitary, and
H_R = tau_2 H tau_2 equals H except on the boundary edge (1,2), whose term becomes
T'_e = 1 - M_2 Pi_e M_2, M = [[c, 2s], [2s, -c]] (Z in the (1, psi) basis).  H_R is local
on finite particle sets, now INCLUDING the empty set (= tau_2 itself).  On the infinite
tree the excitations of different regions R are orthogonal (overlaps carry c^infinity),
so H is block-diagonal in R, and the root mode is the lowest state of the R = sub(2) block.
Root-swap symmetry acts inside this block as S = Z_1 o swap (S^2 = 1, [S, H_R] = 0);
weak_anatomy's even-parity, swap-symmetric mode is S = +1.

CONVENTION (weak_anatomy: pi restricted to the even class).  On the even class
tau_2 tau_3 = Z_1, and the mode is f1 = tau_2 G with G = sum_A F~_A psi_A local, so
    w_R = f1(0)^2 = G(0)^2,   E_pi|f1| = E_pi|G|,   sum_A F~_A^2 = 1,
up to O(c^|sub(2)|) at finite n.  (Under the full product measure the parity-definite
mode instead has w = 2 G(0)^2: the factor pi(even) = 1/2.)

GEOMETRY: heap labels (root 1, children 2v, 2v+1, depth = bit_length - 1).  hmax = None:
infinite and leafless; hmax = h: complete tree of height h, n = 2^(h+1) - 1.
Lumping: in sector 'sub2' by Stab(2) = child swaps at every non-root vertex; key =
(e(2), e(3), [1 in A]) with e(c) = 2 code(c) + [c in A], code hash-consed (unordered
children below the root).  Sector 'none' (plain Walsh, full Aut, key = 2 code(1) + [1 in A])
is kept for the finite-tree validation of the lumping.

TRUNCATION: Dijkstra from the seed (empty set for 'sub2', {root} for 'none'); a move into
B costs log(diag(B)/|H(A,B)|), floored at 0.05; states with every member at depth <= Dfull
cost only the floor.  The truncated Ls is a principal submatrix, so its lowest
eigenvalue is a rigorous upper bound on the bottom of the block (Rayleigh-Ritz).
"""
import sys, math, heapq, json, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla


def params(q):
    p = q / (q * q + 1.0)
    t = math.sqrt((1 - 2 * p) / (1 + 2 * p))
    a2 = (1 - t) ** 2 * (1 + 2 * p) / 4
    b2 = t * (1 + 2 * p)
    th = t / (1 + t)
    return dict(p=p, t=t, a2=a2, b2=b2, ab=math.sqrt(a2 * b2), x=math.sqrt(t), theta=th,
                c=1 - 2 * th, s=math.sqrt(th * (1 - th)))


def edge_T(P, boundary=False):
    """4x4 T = 1 - Pi in basis (empty, {i}, {j}, {ij}); boundary: Pi -> M_j Pi M_j."""
    a, b = math.sqrt(P['a2']), math.sqrt(P['b2'])
    e0 = np.array([1.0, 0, 0, 0])
    v = np.array([0, a, a, b])
    if boundary:
        c, s2 = P['c'], 2 * P['s']
        M1 = np.array([[c, s2], [s2, -c]])
        Mj = np.kron(np.eye(2), M1)          # index = 2*[i] + [j]
        e0, v = Mj @ e0, Mj @ v
    T = np.eye(4) - np.outer(e0, e0) - np.outer(v, v)
    T[np.abs(T) < 1e-15] = 0.0
    return T


def depth(v):
    return v.bit_length() - 1


class RootExplorer:
    def __init__(self, q, hmax=None, sector='sub2', cost_floor=0.05, Dfull=-1, E0=0.0):
        self.q, self.hmax, self.sector = q, hmax, sector
        P = params(q)
        self.P, self.x = P, P['x']
        self.floor, self.Dfull, self.E0 = cost_floor, Dfull, E0
        self.Tstd = edge_T(P)
        self.Tbnd = edge_T(P, True) if sector == 'sub2' else self.Tstd
        self.cols = {}
        for name, T in (('std', self.Tstd), ('bnd', self.Tbnd)):
            self.cols[name] = [(T[k, k], [(kk, T[kk, k]) for kk in range(4)
                                          if kk != k and T[kk, k] != 0]) for k in range(4)]
        self.tab = {}
        self.pairs = [(0, 0)]
        self.mult = [1]
        self.key2id, self.reps = {}, []
        self.cost, self.done, self.rank = [], bytearray(), []
        self.rho, self.npart, self.dmax, self.diag = [], [], [], []
        self.order, self.heap = [], []
        self.rows, self.cl, self.vals = [], [], []
        seed = frozenset() if sector == 'sub2' else frozenset([1])
        self._add(seed, 0.0)

    # ---- geometry ----
    def has_children(self, v):
        return self.hmax is None or depth(v) < self.hmax

    def edges_of(self, A):
        E = set()
        if self.sector == 'sub2':
            E.add((1, 2))
        for v in A:
            if v > 1:
                E.add((v >> 1, v))
            if self.has_children(v):
                E.add((v, 2 * v)); E.add((v, 2 * v + 1))
        return E

    # ---- canonical form ----
    def _intern(self, e1, e2):
        k = (e1, e2) if e1 <= e2 else (e2, e1)
        c = self.tab.get(k)
        if c is None:
            c = len(self.mult)
            self.tab[k] = c
            self.pairs.append(k)
            m = 2 * self.mult[k[0] >> 1] * self.mult[k[1] >> 1] if k[0] != k[1] \
                else self.mult[k[0] >> 1] ** 2
            self.mult.append(m)
        return c

    def canon(self, A):
        act = set()
        for v in A:
            v >>= 1
            while v > 1 and v not in act:
                act.add(v)
                v >>= 1
        code = {}
        for v in sorted(act, reverse=True):
            c1, c2 = 2 * v, 2 * v + 1
            code[v] = self._intern(2 * code.get(c1, 0) + (c1 in A),
                                   2 * code.get(c2, 0) + (c2 in A))
        e2 = 2 * code.get(2, 0) + (2 in A)
        e3 = 2 * code.get(3, 0) + (3 in A)
        r = int(1 in A)
        if self.sector == 'sub2':
            return (e2, e3, r), float(self.mult[e2 >> 1] * self.mult[e3 >> 1])
        if e2 == 0 and e3 == 0:
            return (0, r), 1.0
        c = self._intern(e2, e3)
        return (c, r), float(self.mult[c])

    def diag_of(self, A):
        d = 0.0
        for (i, j) in self.edges_of(A):
            k = 2 * (i in A) + (j in A)
            d += self.cols['bnd' if (i, j) == (1, 2) else 'std'][k][0]
        return d

    # ---- exploration ----
    def _add(self, A, cst, key=None, rho=None):
        if key is None:
            key, rho = self.canon(A)
        i = len(self.reps)
        self.key2id[key] = i
        self.reps.append(A)
        self.cost.append(cst)
        self.done.append(0)
        self.rank.append(-1)
        self.rho.append(rho)
        self.npart.append(len(A))
        self.dmax.append(max((depth(v) for v in A), default=-1))
        self.diag.append(self.diag_of(A))
        heapq.heappush(self.heap, (cst, i))
        return i

    def moves(self, A):
        for (i, j) in self.edges_of(A):
            k = 2 * (i in A) + (j in A)
            for kk, h in self.cols['bnd' if (i, j) == (1, 2) else 'std'][k][1]:
                B = set(A)
                if kk >> 1:
                    B.add(i)
                else:
                    B.discard(i)
                if kk & 1:
                    B.add(j)
                else:
                    B.discard(j)
                yield frozenset(B), h

    def _w(self, B, d, h):
        if max((depth(v) for v in B), default=-1) <= self.Dfull:
            return self.floor
        return max(math.log(max(d - self.E0, 1e-3) / abs(h)), self.floor)

    def _expand(self, i):
        A = self.reps[i]
        acc = {}
        c0 = self.cost[i]
        for B, h in self.moves(A):
            key, rho = self.canon(B)
            j = self.key2id.get(key)
            if j is None:
                j = self._add(B, c0 + self._w(B, self.diag_of(B), h), key, rho)
            elif not self.done[j]:
                w = self._w(self.reps[j], self.diag[j], h)
                if c0 + w < self.cost[j]:
                    self.cost[j] = c0 + w
                    heapq.heappush(self.heap, (c0 + w, j))
            acc[j] = acc.get(j, 0.0) + h
        for j, h in acc.items():
            self.rows.append(i); self.cl.append(j); self.vals.append(h)

    def grow(self, tau):
        h = self.heap
        while h and h[0][0] <= tau + 1e-12:
            c, i = heapq.heappop(h)
            if self.done[i] or c > self.cost[i]:
                continue
            self.done[i] = 1
            self.rank[i] = len(self.order)
            self.order.append(i)
            self._expand(i)
        return len(self.order)

    def matrix(self):
        n = len(self.order)
        rk = np.array(self.rank)
        ri = np.array(self.rows)
        c_all = np.array(self.cl)
        r, c = rk[ri], rk[c_all]
        v = np.array(self.vals)
        sr = np.sqrt(np.array(self.rho))
        vs = v * sr[ri] / sr[c_all]
        inside = c >= 0
        order = np.array(self.order)
        Ls = sp.csr_matrix((vs[inside], (r[inside], c[inside])), shape=(n, n)) \
            + sp.diags(np.array(self.diag)[order])
        out = ~inside
        Bnd = sp.csr_matrix((vs[out], (r[out], c_all[out])), shape=(n, len(self.reps)))
        return Ls.tocsr(), Bnd, order

    # ---- root-swap symmetry S = Z_1 o swap (sector 'sub2') ----
    def S_matrix(self, order):
        c, s2 = self.P['c'], 2 * self.P['s']
        M1 = [[c, s2], [s2, -c]]
        pos = {}
        for a, i in enumerate(order):
            pos[self.reps_key(i)] = a
        R, C, V = [], [], []
        for a, i in enumerate(order):
            e2, e3, r = self.reps_key(i)
            for rr in (0, 1):
                b = pos.get((e3, e2, rr))
                if b is not None and M1[r][rr] != 0:
                    R.append(a); C.append(b); V.append(M1[r][rr])
        n = len(order)
        return sp.csr_matrix((V, (R, C)), shape=(n, n))

    def reps_key(self, i):
        return self.canon(self.reps[i])[0]


def lowest(Ls, k=1, v0=None):
    n = Ls.shape[0]
    if n <= 3000:
        w, V = np.linalg.eigh(Ls.toarray())
        return w[:k], V[:, :k]
    if v0 is not None and len(v0) < n:
        v0 = np.concatenate([v0, np.full(n - len(v0), 1e-6)])
    w, V = sla.eigsh(Ls, k=k, which='SA', tol=1e-12, ncv=max(2 * k + 1, 30), v0=v0)
    o = np.argsort(w)
    return w[o], V[:, o]


def solve(ex, k=1, v0=None, with_S=True):
    Ls, Bnd, order = ex.matrix()
    w, V = lowest(Ls, k, v0)
    rho = np.array(ex.rho)[order]
    npart = np.array(ex.npart)[order]
    dmax = np.array(ex.dmax)[order]
    g = np.sqrt(rho) * ex.x ** npart
    S = ex.S_matrix(order) if (with_S and ex.sector == 'sub2') else None
    res = []
    for m in range(len(w)):
        y = V[:, m]
        if y @ g < 0:
            y = -y
        y = y / np.linalg.norm(y)
        f0 = float(y @ g)
        Ly = Ls @ y
        eta = float(y @ Ly)
        r2 = float(np.sum((Ly - eta * y) ** 2) + np.sum(np.asarray(Bnd.T @ y) ** 2))
        res.append(dict(lam=float(w[m]), resid=math.sqrt(r2), f0=f0, w=f0 * f0,
                        S=None if S is None else float(y @ (S @ y)),
                        f0_by_dmax={int(D): float(y[dmax == D] @ g[dmax == D]) for D in np.unique(dmax)},
                        mass_by_dmax={int(D): float(np.sum(y[dmax == D] ** 2)) for D in np.unique(dmax)},
                        mass_by_npart={int(D): float(np.sum(y[npart == D] ** 2)) for D in np.unique(npart)},
                        maxdepth=int(dmax.max())))
    return dict(n=int(Ls.shape[0]), modes=res), V


def run(q, hmax, taus, sector='sub2', Dfull=3, k=1, tmax=550, log=None, keep=False,
        nmax=None):
    t0 = time.time()
    ex = RootExplorer(q, hmax, sector=sector, Dfull=Dfull)
    hist, v0, last = [], None, 0
    V = None
    for tau in taus:
        tb = time.time()
        n = ex.grow(tau)
        if n == last:
            if not ex.heap:
                break
            continue
        last = n
        r, V = solve(ex, k=k, v0=v0, with_S=(n <= 400000))
        v0 = V[:, 0]
        r.update(tau=float(tau), t=round(time.time() - t0, 2), seen=len(ex.reps))
        hist.append(r)
        if log:
            print(json.dumps(dict(q=q, hmax=hmax, tau=float(tau), n=n, t=r['t'],
                                  lam=[m['lam'] for m in r['modes']],
                                  w=[m['w'] for m in r['modes']],
                                  S=[m['S'] for m in r['modes']],
                                  resid=r['modes'][0]['resid'],
                                  maxdepth=r['modes'][0]['maxdepth'])), file=log, flush=True)
        dt = time.time() - tb
        if time.time() - t0 + 4 * dt > tmax or not ex.heap or (nmax and n >= nmax):
            break
    return (hist, ex, V) if keep else hist


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('q', type=float)
    ap.add_argument('h', help="'inf' or tree height")
    ap.add_argument('--tmax', type=float, default=550)
    ap.add_argument('--Dfull', type=int, default=3)
    ap.add_argument('--k', type=int, default=2)
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    hmax = None if a.h == 'inf' else int(a.h)
    hist = run(a.q, hmax, np.arange(0.5, 80.0, 0.5), Dfull=a.Dfull, k=a.k, tmax=a.tmax,
               log=sys.stdout)
    if a.out:
        json.dump(dict(q=a.q, hmax=hmax, Dfull=a.Dfull, hist=hist), open(a.out, 'w'))
