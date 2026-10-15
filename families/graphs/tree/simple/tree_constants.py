#!/usr/bin/env python3
"""
tree_constants.py -- the n -> infinity constants behind the weak-row depth laws on the
binary tree, and the depth predictions T(n, eps) they give.  numpy/scipy only.

WHAT IS COMPUTED.  A random circuit applies Haar 2-qudit gates (local dimension q >= 2,
p = q/(q^2+1)) to uniformly random edges of an n-vertex complete binary tree.  The second-moment
"same-sign" label chain: bits b_v; a step picks an edge e = (i, j) and resamples (b_i, b_j)
from pi given b_i xor b_j, pi = product of Bernoulli(theta), theta/(1-theta) = t =
sqrt((1-2p)/(1+2p)).  So K = 1 - H/(n-1), H = sum_e (1 - Pi_e), Pi_e an orthogonal projection.
Two modes of H decide the convergence time:
  R (root bound state)       rate mu,  weight w_R = f1(0)^2,  a_R = f1(0) E_pi|f1|
  B (cherry band, n/4 modes) rate nu2, weight omega per cherry (a cherry = vertex with two leaf children)
(f(0) is the value at the all-zero label.)  Two-class model, N_ch = number of cherries:
  anticoncentration  K^T(0,0)/pi(0) - 1 = w_R (1-mu/(n-1))^T + omega N_ch (1-nu2/(n-1))^T = eps
  additive weak      L1 = [ a_R^2 (1-mu/(n-1))^2T + (2/pi) omega N_ch (1-nu2/(n-1))^2T ]^(1/2) = eps
The five constants are limits n -> infinity of local quantities, computed here on infinite trees.

WALSH ("PARTICLE") BASIS.  psi_A(b) = prod_{v in A} psi(b_v), psi(0) = x = sqrt(t),
psi(1) = -1/x, for finite vertex sets A.  Then E_pi f^2 = sum_A f_A^2, f(0) = sum_A f_A x^|A|, and H is
a REAL SYMMETRIC, local matrix with nonpositive off-diagonals.  Edge (i, j) acts on the 2-site basis
(empty, {i}, {j}, {ij}) as T = 1 - |0><0| - |v><v|, v = (0, a, a, b), a^2 = (1-t)^2 (1+2p)/4,
b^2 = t (1+2p).  It moves, creates and destroys particles across the edge; the vacuum is decoupled.

ONE GEOMETRY, TWO SEEDS.  Take the complete binary tree of height LMAX = 60 (heap labels, root 1,
children 2v, 2v+1); only the neighbourhood of the seed is ever reached.
 * mode 'leaf' (the canopy tree seen from a leaf): seed = one particle on a leaf.  The lowest
   state of H reachable from it has energy nu2 and, normalised, f(0)^2 = omega per cherry.
 * mode 'root': the root bound state is not local in this basis (it carries the parity
   tau = prod_{v in sub(2)} (1-2b_v) of a whole child subtree).  Conjugating H by tau (unitary) changes
   only the root edge (1,2): its Pi_e becomes M Pi_e M with M = [[c, 2s], [2s, -c]] acting on
   site 2 (c = 1-2theta, s = sqrt(theta(1-theta))).  The twisted problem is local and includes the
   empty set; seed = empty set.  Its lowest state has energy mu and f(0)^2 = w_R, and
   E_pi|f1| = E_pi|G| for G = sum_A F_A psi_A (the eigenvector itself).
Lumping.  Child swaps at every vertex (not at the root in mode 'root', which fixes sub(2))
leave H invariant.  A particle set is replaced by its orbit; key = (depth of anchor, nested
tuple code), anchor = the lowest common ancestor of the set (leaf) or the root (root); rho =
orbit size (per cherry in leaf mode) = 2^(# vertices whose two child patterns differ) [x
2^(1-level) in leaf mode].  The lumped matrix sqrt(rho_O/rho_O') sum_{B in O'} H(A_O, B) is symmetric.

TRUNCATION.  Plain k-hop ball around the seed.  In leaf mode every set whose "reach" (level of its
anchor) is at most FREE = 3 costs no hops, so the whole 15-vertex neighbourhood of the leaf (~1800
orbits) is always included; this is essential for omega (without it, omega at q = 2 stalls near
2.24) and unnecessary for the root, where it hurts.  The truncated matrix is
a principal submatrix of a symmetric operator, so its lowest eigenvalue is an upper bound on the
true one (Rayleigh-Ritz).  Lowest eigenpair: scipy eigsh (Lanczos).  Sequences in k are extrapolated
geometrically (Aitken) from the last three levels; the error shown is |extrapolated - last|.

a_R needs E|G|, done by Monte Carlo over b ~ pi: G(b) is evaluated exactly from the orbit
vector by a bottom-up recursion over the orbit codes, in batches of samples, with G and G^2 as
control variates.  Its error is statistical (printed); orbits deeper than DMC are dropped
(L2 mass m changes E|G| by at most sqrt(m); printed).

CLI:  python tree_constants.py q [budget_seconds_per_run=300] [n_samples=1000000]
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '1')
import sys, math, heapq, time
from array import array
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

LMAX, FREE, MC_HOP = 60, 3, 7


def params(q):
    p = q / (q * q + 1.0)
    t = math.sqrt((1 - 2 * p) / (1 + 2 * p))
    th = t / (1 + t)
    return dict(x=math.sqrt(t), theta=th, c=1 - 2 * th, s=math.sqrt(th * (1 - th)),
                a2=(1 - t) ** 2 * (1 + 2 * p) / 4, b2=t * (1 + 2 * p))


def edge_matrix(P, twisted=False):
    """T = 1 - Pi_e in the basis (empty, {i}, {j}, {ij}); twisted: Pi_e -> M_j Pi_e M_j."""
    a, b = math.sqrt(P['a2']), math.sqrt(P['b2'])
    e0, v = np.array([1.0, 0, 0, 0]), np.array([0, a, a, b])
    if twisted:
        M = np.kron(np.eye(2), [[P['c'], 2 * P['s']], [2 * P['s'], -P['c']]])
        e0, v = M @ e0, M @ v
    T = np.eye(4) - np.outer(e0, e0) - np.outer(v, v)
    T[abs(T) < 1e-15] = 0
    return T


class Lumped:
    """Orbit-lumped Walsh-basis operator around one seed; grow(k) adds the k-hop ball."""

    def __init__(self, q, mode):
        self.P, self.root = params(q), mode == 'root'
        self.free = -1 if self.root else FREE   # sets with reach <= free cost no hops (see TRUNCATION)
        self.T = edge_matrix(self.P)
        self.Tw = edge_matrix(self.P, True) if self.root else self.T
        self.key2id, self.code, self.reps, self.rho, self.npart, self.dmax, self.reach = {}, [], [], [], [], [], []
        self.cost, self.done, self.rank, self.order, self.heap = [], [], [], [], []
        self.rows, self.cols, self.vals = array('i'), array('i'), array('d')
        self._add(frozenset() if self.root else frozenset([1 << LMAX]), 0)

    def canon(self, A):
        """(key, rho, reach) of the orbit of A."""
        if self.root:
            a = 1
        else:                                   # lowest common ancestor of A
            cur = set(A)
            while len(cur) > 1:
                m = max(v.bit_length() for v in cur)
                cur = {v >> 1 if v.bit_length() == m else v for v in cur}
            a = cur.pop()
        act = {a}                               # A and all its ancestors up to the anchor
        for v in A:
            while v not in act:
                act.add(v)
                v >>= 1
        ndiff = 0

        def code(v):                            # nested tuple, children unordered
            nonlocal ndiff
            k0 = code(2 * v) if 2 * v in act else ()
            k1 = code(2 * v + 1) if 2 * v + 1 in act else ()
            if k0 != k1 and not (self.root and v == 1):
                ndiff += 1
                if k0 > k1:
                    k0, k1 = k1, k0
            return (int(v in A), k0, k1)
        c = code(a)
        if self.root:
            return (c,), 2.0 ** ndiff, max((v.bit_length() - 1 for v in A), default=-1)
        L = LMAX - (a.bit_length() - 1)         # level of the anchor (leaves: 0)
        return (L, c), 2.0 ** (ndiff + 1 - L), L

    def diag_of(self, A):
        deg = sum((v > 1) + 2 * (v.bit_length() <= LMAX) for v in A)
        m = sum(1 for v in A if v > 1 and v >> 1 in A)          # edges inside A
        d = (1 - self.P['a2']) * (deg - 2 * m) + (1 - self.P['b2']) * m
        if self.root:                                            # twisted root edge always acts
            k = 2 * (1 in A) + (2 in A)
            d += self.Tw[k, k] - self.T[k, k]
        return d

    def moves(self, A):
        """Off-diagonal H(B, A) for all B reached by one edge move from A."""
        E = set()
        for v in A:
            if v > 1:
                E.add((v >> 1, v))
            if v.bit_length() <= LMAX:
                E.update(((v, 2 * v), (v, 2 * v + 1)))
        if self.root:
            E.add((1, 2))
        for (i, j) in E:
            T = self.Tw if (self.root and (i, j) == (1, 2)) else self.T
            k = 2 * (i in A) + (j in A)
            for k2 in range(4):
                if k2 != k and T[k2, k]:
                    B = set(A)
                    B.add(i) if k2 >> 1 else B.discard(i)
                    B.add(j) if k2 & 1 else B.discard(j)
                    yield frozenset(B), T[k2, k]

    def _add(self, A, cost, info=None):
        key, rho, reach = info or self.canon(A)
        i = len(self.reps)
        self.key2id[key] = i
        self.code.append(key[-1])
        self.reps.append(A)
        self.rho.append(rho)
        self.npart.append(len(A))
        self.dmax.append(max((v.bit_length() - 1 for v in A), default=-1))
        self.reach.append(reach)
        self.cost.append(cost); self.done.append(0); self.rank.append(-1)
        heapq.heappush(self.heap, (cost, i))
        return i

    def grow(self, k):
        """Finalise every orbit within k hops (hops into the free region cost 0)."""
        while self.heap and self.heap[0][0] <= k:
            c, i = heapq.heappop(self.heap)
            if self.done[i] or c > self.cost[i]:
                continue
            self.done[i], self.rank[i] = 1, len(self.order)
            self.order.append(i)
            acc = {}
            for B, h in self.moves(self.reps[i]):
                key, rho, reach = info = self.canon(B)
                j = self.key2id.get(key)
                cj = c + (reach > self.free)
                if j is None:
                    j = self._add(B, cj, info)
                elif not self.done[j] and cj < self.cost[j]:
                    self.cost[j] = cj
                    heapq.heappush(self.heap, (cj, j))
                acc[j] = acc.get(j, 0.0) + h
            for j, h in acc.items():
                self.rows.append(i); self.cols.append(j); self.vals.append(h)
        return len(self.order)

    def solve(self):
        """Lowest eigenpair of the symmetric lumped matrix on the finalised orbits.
        Returns (lambda, f(0)^2, unit eigenvector y, ids of its orbits)."""
        n, order = len(self.order), np.array(self.order)
        rk, sr = np.array(self.rank), np.sqrt(np.array(self.rho))
        r, c = np.frombuffer(self.rows, np.int32), np.frombuffer(self.cols, np.int32)
        v, ok = np.frombuffer(self.vals, np.float64), rk[c] >= 0
        L = sp.csr_matrix((v[ok] * sr[r[ok]] / sr[c[ok]], (rk[r[ok]], rk[c[ok]])), shape=(n, n))
        L = L + sp.diags([self.diag_of(self.reps[i]) for i in order])
        if n <= 2000:
            w, V = np.linalg.eigh(L.toarray())
        else:
            w, V = sla.eigsh(L, k=1, which='SA', tol=1e-11)
        y = V[:, 0]
        f0 = y @ (sr[order] * self.P['x'] ** np.array(self.npart)[order])
        return float(w[0]), float(f0 * f0), y * np.sign(f0), order


def aitken(vals):
    """Geometric extrapolation from the last three values (None if not geometric)."""
    if len(vals) < 3:
        return vals[-1]
    d1, d2 = vals[-2] - vals[-3], vals[-1] - vals[-2]
    r = d2 / d1 if d1 else 2
    return vals[-1] + d2 * r / (1 - r) if 0 < r < 1 else vals[-1]


def rate_and_weight(q, mode, budget=300.0, log=None):
    """(rate, weight, error estimate, ex, y, order, history).  Grows hop level k = 1, 2, ..
    while the predicted time of the next level (4x the last) fits in `budget` CPU seconds."""
    ex, t0, hist, dt = Lumped(q, mode), time.process_time(), [], 0.0
    k = 0
    while not hist or 4 * dt + time.process_time() - t0 < budget:
        k += 1
        tb = time.process_time()
        n = ex.grow(k)
        lam, w, y, order = ex.solve()
        dt = time.process_time() - tb
        hist.append((k, n, lam, w, time.process_time() - t0))
        if log:
            print('  %s q=%g hop %d: orbits %d  lambda %.9f  weight %.5f  (%.0f s)' % ((mode, q) + hist[-1][:4] + (hist[-1][4],)), file=log, flush=True)
    lam, w = aitken([h[2] for h in hist]), aitken([h[3] for h in hist])
    err = (abs(lam - hist[-1][2]), abs(w - hist[-1][3]))
    return lam, w, err, ex, y, order


def mc_abs_G(ex, y, order, N=500000, DMC=5, seed=0):
    """E_pi|G| (value, standard error, dropped L2 mass) for the root eigenvector y over `order`."""
    x, th = ex.P['x'], ex.P['theta']
    keep = [a for a, i in enumerate(order) if ex.dmax[i] <= DMC]
    dropped = float(1 - np.sum(y[keep] ** 2))
    codes = [ex.code[order[a]] for a in keep]                  # (r, code of sub(2), code of sub(3))
    coef = y[keep] / np.sqrt(np.array(ex.rho)[order[keep]])    # F_A for every A in the orbit
    rng = np.random.default_rng(seed)

    def batch(B):
        psi_, memo = {}, {}

        def psi(d):                                            # psi_v(b_v) for all depth-d vertices
            if d not in psi_:
                psi_[d] = np.where(rng.random((1 << d, B)) < th, -1 / x, x)
            return psi_[d]

        def gam(c, d):      # sum of psi_A' over the orbit of pattern c placed at every depth-d vertex
            if c == ():
                return 1.0
            if (c, d) not in memo:
                bit, k0, k1 = c
                g0, g1 = gam(k0, d + 1), gam(k1, d + 1)
                h = lambda g, r: g if np.isscalar(g) else g[r::2]
                out = h(g0, 0) * h(g1, 1)
                if k0 != k1:
                    out = out + h(g1, 0) * h(g0, 1)
                memo[(c, d)] = out * psi(d) if bit else out
            return memo[(c, d)]
        u0, u1 = sorted({c[1] for c in codes}), sorted({c[2] for c in codes})
        row = lambda c, r: np.ones(B) if c == () else gam(c, 1)[r]
        G0, G1 = np.array([row(c, 0) for c in u0]), np.array([row(c, 1) for c in u1])
        i0, i1 = {c: a for a, c in enumerate(u0)}, {c: a for a, c in enumerate(u1)}
        G = np.zeros(B)
        for r in (0, 1):                                       # r = particle on the root
            sel = [a for a, c in enumerate(codes) if c[0] == r]
            if sel:
                C = sp.csr_matrix((coef[sel], ([i0[codes[a][1]] for a in sel], [i1[codes[a][2]] for a in sel])),
                                  shape=(len(u0), len(u1)))
                G += np.sum(G0 * (C @ G1), axis=0) * (psi(0)[0] if r else 1.0)
        return G
    G = np.concatenate([batch(min(256, N - s)) for s in range(0, N, 256)])
    a = np.abs(G)
    EG = coef[codes.index((0, (), ()))] if (0, (), ()) in codes else 0.0   # exact mean of G
    X = np.stack([G - EG, G * G - np.sum(y[keep] ** 2)], 1)              # control variates
    beta = np.linalg.lstsq(X - X.mean(0), a - a.mean(), rcond=None)[0]
    adj = a - X @ beta
    return float(adj.mean()), float(adj.std() / math.sqrt(len(a))), dropped


def constants(q, budget=300.0, N=1000000, log=None):
    """dict(mu, nu2, omega, wR, aR, errors) at local dimension q >= 2."""
    nu2, om, e_leaf, *_ = rate_and_weight(q, 'leaf', budget, log)
    mu, wR, e_root, *_ = rate_and_weight(q, 'root', budget, log)
    ex = Lumped(q, 'root')                    # E|G| converges fast in the hop level: 1795 orbits suffice (E|G| agrees to 1e-5 at hops 7-9)
    ex.grow(MC_HOP)
    _, _, y, order = ex.solve()
    E, se, dropped = mc_abs_G(ex, y, order, N)
    return dict(mu=mu, nu2=nu2, omega=om, wR=wR, aR=math.sqrt(wR) * E, E_abs_f1=E,
                err=dict(nu2=e_leaf[0], omega=e_leaf[1], mu=e_root[0], wR=e_root[1],
                         aR=math.sqrt(wR) * se, mc_dropped_mass=dropped))


def cherries(n):
    """Vertices of the heap-ordered binary tree on n vertices whose two children are leaves."""
    return sum(1 for i in range(n) if 4 * i + 3 >= n > 2 * i + 2 and 4 * i + 5 >= n)


def depth(n, eps, row, c, nch=None):
    """T (number of gates) for the n-vertex binary tree; row 'anticoncentration' or 'additive weak'."""
    from scipy.optimize import brentq
    E, Wb = n - 1.0, c['omega'] * (cherries(n) if nch is None else nch)
    lr, lb = math.log1p(-c['mu'] / E), math.log1p(-c['nu2'] / E)
    if row == 'anticoncentration':
        f = lambda T: math.log(c['wR'] * math.exp(T * lr) + Wb * math.exp(T * lb)) - math.log(eps)
    else:
        f = lambda T: 0.5 * math.log(c['aR'] ** 2 * math.exp(2 * T * lr)
                                     + 2 / math.pi * Wb * math.exp(2 * T * lb)) - math.log(eps)
    hi = 1.0
    while f(hi) > 0:
        hi *= 2
    return brentq(f, 0, hi, xtol=1e-9)


if __name__ == '__main__':
    q = float(sys.argv[1])
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 300.0
    N = int(float(sys.argv[3])) if len(sys.argv) > 3 else 1000000
    t0 = time.time()
    c = constants(q, budget, N, log=sys.stdout)
    print('q = %g   (%.0f s wall)' % (q, time.time() - t0))
    for k in ('mu', 'nu2', 'omega', 'wR', 'aR'):
        print('  %-6s %.7f +- %.1e' % (k, c[k], c['err'][k]))
    for row in ('anticoncentration', 'additive weak'):
        print('  T/(n-1), %s, eps=1e-3:' % row,
              {n: round(depth(n, 1e-3, row, c) / (n - 1), 3) for n in (15, 63, 255, 1023)})
