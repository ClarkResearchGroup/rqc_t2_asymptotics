#!/usr/bin/env python3
"""
leaf_local.py -- leaf-local solver for the cherry band of the same-sign t=2 chain
on the binary tree: nu2(q) and the per-cherry all-zero weight omega(d).

OPERATOR (the one weak_anatomy.py diagonalises).  Same-sign sector, all-zero query
row.  Its edge kernel is heat-bath resampling of (b_i,b_j) given s_e = b_i xor b_j,
under pi = product Bernoulli(theta), theta/(1-theta) = t = sqrt((1-2p)/(1+2p)),
p = q/(q^2+1) (restricted to the even parity class; that restriction only changes
local quantities by O((1-2theta)^n)).  So K = 1 - H/(n-1), H = sum_e (1 - Pi_e),
Pi_e the pi-orthogonal projection onto functions of s_e (and the other sites).
In the Walsh basis chi_A = prod_{v in A} chi_v, chi(b) = (b-theta)/sqrt(theta(1-theta)),
gauged as psi_A = (-1)^|A| chi_A, H is a real SYMMETRIC matrix on finite vertex
sets A ("particles"), local, with NONPOSITIVE off-diagonals:
    diag(A) = (1-a2) #{e : |e & A| = 1} + (1-b2) #{e : e in A}
    hop     A -> A - i + j   (i in A, j ~ i, j not in A)      -a2
    create  A -> A + j       (i in A, j ~ i, j not in A)      -sqrt(a2 b2)
    destroy A -> A - j       (i, j in A, j ~ i)               -sqrt(a2 b2)
with a2 = (1-t)^2 (1+2p)/4, b2 = t(1+2p) (2 a2 + b2 = 1).  The vacuum A = {} is the
constant (decoupled).  For f = sum_A f~_A psi_A:  E_pi f^2 = sum f~^2 and
f(all-zero) = sum_A f~_A x^|A|, x = sqrt(t).  Checked exactly against weak_anatomy
at n = 7, 15 (leaf_local_walsh_check.py: gaps, w and E|f| to 4 digits).

GEOMETRY.  The canopy tree: leaves at level 0, each level-L vertex has two
level-(L-1) children and one parent, upwards forever (Lr = None); or the complete
tree with its root at level Lr (cherry-top depth d = Lr - 1, n = 2^(Lr+1) - 1).
States are particle sets reachable from one leaf particle, lumped by automorphisms:
key = (level of the LCA a of A, canonical hash-consed code of A inside subtree(a)).
Orbit size per cherry rho(O) = 2^(1-L) * 2^(#vertices whose two child patterns differ).
Lumped L(O,O') = sum_{B in O'} H(A_O, B);  Ls = D^(1/2) L D^(-1/2), D = diag(rho), is
symmetric.  A Bloch (all-cherries-in-phase) mode y of Ls has, per cherry,
    omega = (sum_O y_O sqrt(rho_O) x^|A_O|)^2 / sum_O y_O^2 .
(Finite tree: band weight W_B = N_c * omega with N_c = 2^(Lr-1) cherries.)

TRUNCATION.  A hop into B costs log((diag(B)-E0)/|H(A,B)|) (floored at 0.05; E0 = 0 in
production); Dijkstra cost from the seed; keep cost <= tau.  States whose LCA level is
<= Lfull cost only the floor, so with Lfull = 3 every orbit inside a 15-vertex subtree
(1764 orbits) is kept: plain cost truncation starves level 3 of many-particle states and
underestimates omega by ~4% at q = 2.  (adaptive() is an alternative CIPSI-type growth;
it was no better than Dijkstra and is not used for the results.)  The truncated Ls is a principal submatrix of
a symmetric operator, so its lowest eigenvalue is >= the bottom of the canopy
symmetric-sector spectrum (Rayleigh-Ritz; rigorous upper bound on nu2 given that
nu2 is that bottom -- see leaf_local_tight.md).
"""
import sys, math, heapq, json, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

LMAX = 60


def params(q):
    p = q / (q * q + 1.0)
    t = math.sqrt((1 - 2 * p) / (1 + 2 * p))
    a2 = (1 - t) ** 2 * (1 + 2 * p) / 4
    b2 = t * (1 + 2 * p)
    return dict(p=p, t=t, a2=a2, b2=b2, ab=math.sqrt(a2 * b2), x=math.sqrt(t))


def level(v):
    return LMAX - (v.bit_length() - 1)


class Explorer:
    def __init__(self, q, Lr=None, cost_floor=0.05, E0=0.0, Lfull=-1):
        self.q, self.Lr = q, Lr
        P = params(q)
        self.a2, self.b2, self.ab, self.x = P['a2'], P['b2'], P['ab'], P['x']
        self.floor = cost_floor
        self.E0 = E0
        self.Lfull = Lfull          # states with LCA level <= Lfull cost only the floor
        self.tab = {}            # (e1,e2) sorted -> code id (>=1); 0 = empty
        self.mult = [1]          # orbit multiplicity of a code inside its subtree
        self.key2id, self.reps = {}, []
        self.cost, self.done, self.rank = [], bytearray(), []
        self.rho, self.npart, self.lev, self.diag = [], [], [], []
        self.order, self.heap = [], []
        self.rows, self.cols, self.vals = [], [], []
        leaf = 1 << LMAX
        self._add(frozenset([leaf]), 0.0)

    # ---------- geometry ----------
    def nbrs(self, v):
        L = level(v)
        out = []
        top = LMAX if self.Lr is None else self.Lr
        if L < top:
            out.append(v >> 1)
        if L > 0:
            out += [2 * v, 2 * v + 1]
        return out

    # ---------- canonical form ----------
    def _intern(self, e1, e2):
        k = (e1, e2) if e1 <= e2 else (e2, e1)
        c = self.tab.get(k)
        if c is None:
            c = len(self.mult)
            self.tab[k] = c
            m = 1
            for e in set(k):
                m *= self.mult[e >> 1]
            m *= (2 if e1 != e2 else 1) * (self.mult[e1 >> 1] if e1 == e2 else 1)
            self.mult.append(m)
        return c

    def canon(self, A):
        """(key, translated rep, rho)."""
        # LCA
        vs = list(A)
        a = vs[0]
        for v in vs[1:]:
            u, w = a, v
            while u.bit_length() > w.bit_length():
                u >>= 1
            while w.bit_length() > u.bit_length():
                w >>= 1
            while u != w:
                u >>= 1; w >>= 1
            a = u
        La = level(a)
        # active vertices: ancestors of members strictly below a, plus a
        act = set()
        for v in vs:
            while v != a:
                v >>= 1
                if v in act:
                    break
                act.add(v)
        act.add(a)
        code = {}
        for v in sorted(act, reverse=True):
            if level(v) == 0:
                code[v] = 0
                continue
            c1, c2 = 2 * v, 2 * v + 1
            e1 = 2 * code.get(c1, 0) + (c1 in A)
            e2 = 2 * code.get(c2, 0) + (c2 in A)
            code[v] = 0 if (e1 == 0 and e2 == 0) else self._intern(e1, e2)
        ca = code[a]
        key = (La, 2 * ca + (a in A))
        rho = 2.0 ** (1 - La) * self.mult[ca]
        # translate subtree(a) to the leftmost vertex of level La
        a0 = 1 << (LMAX - La)
        if a0 != a:
            rep = []
            for v in vs:
                k = v.bit_length() - a.bit_length()
                rep.append((a0 << k) | (v - (a << k)))
            rep = frozenset(rep)
        else:
            rep = A
        return key, rep, rho

    def diag_of(self, A):
        d = 0.0
        for i in A:
            for j in self.nbrs(i):
                if j in A:
                    d += 0.5 * (1 - self.b2)
                else:
                    d += 1 - self.a2
        return d

    # ---------- exploration ----------
    def _add(self, A, cst, key=None, rep=None, rho=None):
        if key is None:
            key, rep, rho = self.canon(A)
        i = len(self.reps)
        self.key2id[key] = i
        self.reps.append(rep)
        self.cost.append(cst)
        self.done.append(0)
        self.rank.append(-1)
        self.rho.append(rho)
        self.npart.append(len(rep))
        self.lev.append(key[0])
        self.diag.append(self.diag_of(rep))
        heapq.heappush(self.heap, (cst, i))
        return i

    def moves(self, A):
        a2, ab = self.a2, self.ab
        for i in A:
            for j in self.nbrs(i):
                if j in A:
                    yield A - {j}, -ab          # destroy j (edge counted from both ends)
                else:
                    yield (A - {i}) | {j}, -a2
                    yield A | {j}, -ab

    def _expand(self, i):
        A = self.reps[i]
        acc = {}
        c0 = self.cost[i]
        for B, h in self.moves(A):
            key, rep, rho = self.canon(B)
            j = self.key2id.get(key)
            if j is None:
                d = self.diag_of(rep)
                w = self.floor if key[0] <= self.Lfull else max(math.log((d - self.E0) / -h), self.floor)
                j = self._add(B, c0 + w, key, rep, rho)
            elif not self.done[j]:
                w = self.floor if self.lev[j] <= self.Lfull else \
                    max(math.log((self.diag[j] - self.E0) / -h), self.floor)
                if c0 + w < self.cost[j]:
                    self.cost[j] = c0 + w
                    heapq.heappush(self.heap, (c0 + w, j))
            acc[j] = acc.get(j, 0.0) + h
        for j, h in acc.items():
            self.rows.append(i); self.cols.append(j); self.vals.append(h)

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
        """Symmetrised lumped Ls on the finalised set; plus boundary block for residuals."""
        n = len(self.order)
        rk = np.array(self.rank)
        r = rk[np.array(self.rows)]
        c_all = np.array(self.cols)
        c = rk[c_all]
        v = np.array(self.vals)
        rho = np.array(self.rho)
        sr = np.sqrt(rho)
        ri = np.array(self.rows)
        vs = v * sr[ri] / sr[c_all]                  # Ls[A,B] = sqrt(rho_A/rho_B) L[A,B]
        inside = c >= 0
        order = np.array(self.order)
        Ls = sp.csr_matrix((vs[inside], (r[inside], c[inside])), shape=(n, n)) \
            + sp.diags(np.array(self.diag)[order])
        # boundary: Ls[B,A] for B outside = Ls[A,B] by symmetry
        out = ~inside
        Bnd = sp.csr_matrix((vs[out], (r[out], c_all[out])), shape=(n, len(self.reps)))
        return Ls, Bnd, order


def solve(ex, k=1, sigma=None):
    Ls, Bnd, order = ex.matrix()
    n = Ls.shape[0]
    asym = abs(Ls - Ls.T).max()
    if n <= 2500:
        w, V = np.linalg.eigh(Ls.toarray())
        w, V = w[:k], V[:, :k]
    else:
        if sigma is None:
            w, V = sla.eigsh(Ls, k=k, which='SA', tol=1e-13, ncv=max(2 * k + 1, 30))
        else:
            w, V = sla.eigsh(Ls, k=k, sigma=sigma, which='LM', tol=1e-13)
        o = np.argsort(w); w, V = w[o], V[:, o]
    rho = np.array(ex.rho)[order]
    npart = np.array(ex.npart)[order]
    lev = np.array(ex.lev)[order]
    g = np.sqrt(rho) * ex.x ** npart
    res = []
    for m in range(len(w)):
        y = V[:, m]
        if y @ g < 0:
            y = -y
        y = y / np.linalg.norm(y)
        f0 = float(y @ g)
        Ly = Ls @ y
        eta = float(y @ Ly)
        r2 = float(np.sum((Ly - eta * y) ** 2) + np.sum((Bnd.T @ y) ** 2))
        bylev = {}
        for L in np.unique(lev):
            bylev[int(L)] = float(y[lev == L] @ g[lev == L])
        mass_lev = {int(L): float(np.sum(y[lev == L] ** 2)) for L in np.unique(lev)}
        bynp = {int(k): float(y[npart == k] @ g[npart == k]) for k in np.unique(npart)}
        mass_np = {int(k): float(np.sum(y[npart == k] ** 2)) for k in np.unique(npart)}
        res.append(dict(lam=float(w[m]), eta=eta, resid=math.sqrt(r2), omega=f0 * f0,
                        f0=f0, f0_by_level=bylev, mass_by_level=mass_lev,
                        f0_by_npart=bynp, mass_by_npart=mass_np,
                        maxlev=int(lev.max()), positive=bool((y > -1e-12).all())))
    return dict(n=n, asym=float(asym), modes=res)


def run(q, Lr, taus, k=1, tmax=550, log=None):
    t0 = time.time()
    ex = Explorer(q, Lr)
    hist = []
    for tau in taus:
        tb = time.time()
        n = ex.grow(tau)
        r = solve(ex, k=k)
        r.update(tau=tau, t=round(time.time() - t0, 2), seen=len(ex.reps))
        hist.append(r)
        if log:
            m = r['modes']
            print(json.dumps(dict(q=q, Lr=Lr, tau=tau, n=n, t=r['t'],
                                  lam=[x['lam'] for x in m], omega=[x['omega'] for x in m],
                                  resid=[x['resid'] for x in m])), file=log, flush=True)
        dt = time.time() - tb
        if time.time() - t0 + 4 * dt > tmax:
            break
    return hist


if __name__ == '__main__':
    q = float(sys.argv[1])
    Lr = None if sys.argv[2] == 'inf' else int(sys.argv[2])
    tmax = float(sys.argv[3]) if len(sys.argv) > 3 else 550
    k = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    taus = np.arange(1.0, 60.0, 0.5)
    run(q, Lr, taus, k=k, tmax=tmax, log=sys.stdout)


# ---------------- adaptive (CIPSI-type) selection ----------------
def finalize(ex, ids):
    for i in ids:
        if ex.done[i]:
            continue
        ex.done[i] = 1
        ex.rank[i] = len(ex.order)
        ex.order.append(i)
        ex._expand(i)


def pick_mode(r, target):
    """Index of the mode to follow: lowest (target None) or eigenvalue nearest target."""
    if target is None:
        return 0
    return int(np.argmin([abs(m['lam'] - target) for m in r['modes']]))


def adaptive(ex, nmax, growth=1.5, k=1, target=None, tmax=550, t0=None, log=None, hist=None):
    """Grow the finalised set by first-order-amplitude selection of boundary states.
    Score of a boundary state B: a_B = |sum_A Ls[B,A] y_A| / (diag_B - lam); select the
    union of the top states by energy share a_B^2 (diag_B - lam) and by f(0) share
    a_B sqrt(rho_B) x^|B|.  Returns the history list."""
    t0 = t0 or time.time()
    hist = [] if hist is None else hist
    last_dt = 0.0
    while True:
        tb = time.time()
        Ls, Bnd, order = ex.matrix()
        n = Ls.shape[0]
        if n <= 2500:
            w, V = np.linalg.eigh(Ls.toarray()); w, V = w[:k], V[:, :k]
        else:
            w, V = sla.eigsh(Ls, k=k, which='SA', tol=1e-12, ncv=max(2 * k + 1, 30))
            o = np.argsort(w); w, V = w[o], V[:, o]
        r = solve_from(ex, Ls, Bnd, order, w, V)
        mi = pick_mode(r, target)
        m = r['modes'][mi]
        r.update(n=n, t=round(time.time() - t0, 2), seen=len(ex.reps), mode=mi)
        hist.append(r)
        if log:
            print(json.dumps(dict(q=ex.q, Lr=ex.Lr, n=n, t=r['t'], mode=mi,
                                  lam=[x['lam'] for x in r['modes']],
                                  omega=[x['omega'] for x in r['modes']],
                                  resid=m['resid'], f0_by_level=m['f0_by_level'])),
                  file=log, flush=True)
        dt = time.time() - tb
        if n >= nmax or time.time() - t0 + 3.5 * max(dt, last_dt) > tmax:
            break
        last_dt = dt
        y = V[:, mi]
        lam = w[mi]
        amp = np.asarray(Bnd.T @ y).ravel()            # indexed by explorer id
        cand = np.flatnonzero((amp != 0) & (np.frombuffer(ex.done, np.uint8) == 0))
        dg = np.array(ex.diag)[cand]
        a = np.abs(amp[cand]) / np.maximum(dg - lam, 1e-3)
        e_sc = a * a * (dg - lam)
        f_sc = a * np.sqrt(np.array(ex.rho)[cand]) * ex.x ** np.array(ex.npart)[cand]
        nadd = int((growth - 1) * n) + 1
        sel = set(cand[np.argsort(-e_sc)[:nadd // 2 + 1]].tolist())
        sel |= set(cand[np.argsort(-f_sc)[:nadd // 2 + 1]].tolist())
        finalize(ex, sorted(sel))
    return hist


def solve_from(ex, Ls, Bnd, order, w, V):
    rho = np.array(ex.rho)[order]
    npart = np.array(ex.npart)[order]
    lev = np.array(ex.lev)[order]
    g = np.sqrt(rho) * ex.x ** npart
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
        bylev = {int(L): float(y[lev == L] @ g[lev == L]) for L in np.unique(lev)}
        res.append(dict(lam=float(w[m]), eta=eta, resid=math.sqrt(r2), omega=f0 * f0, f0=f0,
                        f0_by_level=bylev, positive=bool((y > -1e-12).all()),
                        L1=None))
    return dict(modes=res)


def run_adaptive(q, Lr, Lfull, nmax, k=1, target=None, tmax=550, log=None, growth=1.5):
    t0 = time.time()
    ex = Explorer(q, Lr, Lfull=Lfull)
    ex.grow(0.05 * 200 if Lfull >= 0 else 10.0)      # completes all levels <= Lfull
    return ex, adaptive(ex, nmax, growth=growth, k=k, target=target, tmax=tmax, t0=t0, log=log)
