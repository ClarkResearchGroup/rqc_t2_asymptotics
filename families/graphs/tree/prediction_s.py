#!/usr/bin/env python3
"""
prediction_s.py -- per-edge front-crossing law from (a, b) alone, as a
Markov-additive process (MAP), and the Dirichlet ("v not yet hit") tail
rate on real complete trees.

Part A (window MAP).  Same window chain as front_bath2.py (spine sites
behind the historical max M, each with an off-spine subtree; rho closure at
the far spine end), generalised to a per-site off-spine depth profile
D = (D_0, ..., D_{w-1}).  Instead of front_bath2's "quasi-stationary alpha
+ phase-type phi", the per-level MGF is the Perron root rho(s) of the tilted
transfer kernel K(s) = (-T - sI)^{-1} A, where T = window generator with the
advance transitions removed (their rate kept on the diagonal) and A = the
advance transitions (window shifted by one site).  E[e^{s T_k}] ~ rho(s)^k
exactly for the model, so correlations between successive edge times along
one path are included.  Lambda(s) = ln 2 + ln rho(s) is the first-moment
(many-to-one) growth of a branching MAP.  T is similar to a symmetric
matrix (every window move is reversible w.r.t. the product measure
(q^2-1)^{|z|}, including the rho closure; the advance is a pure killing),
so the tail rate r = -max eig(T) comes from eigsh with no defectiveness.

Part B (real tree Dirichlet rate).  Complete binary tree, target vertex v
(leftmost at depth d).  Subtree(v) is pristine until v is hit, and pristine
(0,0) edges are silent, so P(v not hit by t) is the survival of the chain
on R = V \\ subtree(v) killed at rate a whenever z_parent(v) = 1.  Its decay
rate lambda_B(v) is the true (finite-tree) per-edge tail rate.  Full 2^|R|
enumeration; empty configuration excluded (unreachable).

Part C (resonance diagnostics).  hitting_mgf: exact E[e^{s tau_v}] from the
root-probe start {root}; hitting_spectrum: the Dirichlet modes and (signed)
weights of P(tau_v > t).  RegMAP: window MAP with its principal Dirichlet
mode untilted or dropped -- ill-conditioned when the window spectrum has
near-degenerate pairs (D>=2), kept only as a diagnostic.

CLI: map q profile | reg q profile [untilted|drop] | dir q h depth | gap q h.
Results: results/prediction_s/ (gitignored).  Write-up: prediction_tight.md.

Ring units throughout: every edge rings at rate 1, outcome (1,1) w.p. w0,
(1,0),(0,1) w.p. w1 each; a = w0 + w1, b = w1.
"""
import sys
import json
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import minimize_scalar, brentq

MU_TTN = {2: 0.33777405, 3: 0.55230701, 4: 0.67173073,   # ttn_dmrg_tight.md
          8: 0.84970774}   # ttn_dmrg.py n=31,63 chi=16 (this work; agree to 2e-9)


def rates(q):
    q2 = q * q
    w0 = (q2 - 1) / (q2 + 1)
    w1 = 1.0 / (q2 + 1)
    return w0, w1, w0 + w1, (q2 - 1) / q2


# ---------------------------------------------------------------- Part A
def window_layout(profile):
    """Bit offsets. Site i: spine bit at off[i], off-spine subtree nodes
    (heap order, 2^D_i - 1 of them) at off[i]+1+t."""
    off, B = [], 0
    for D in profile:
        off.append(B)
        B += 1 << D
    return off, B


def window_edges(profile, off):
    E = []
    w = len(profile)
    for i in range(w - 1):
        E.append((off[i], off[i + 1]))
    for i, D in enumerate(profile):
        m = (1 << D) - 1
        if m >= 1:
            E.append((off[i], off[i] + 1))
        for t in range(m):
            for c in (2 * t + 1, 2 * t + 2):
                if c < m:
                    E.append((off[i] + 1 + t, off[i] + 1 + c))
    return E


def build_window(q, profile, closure='rho'):
    w0, w1, a, rho = rates(q)
    off, B = window_layout(profile)
    w = len(profile)
    N = 1 << B
    x = np.arange(N, dtype=np.int64)
    rows, cols, vals = [], [], []
    out = np.zeros(N)

    def add(mask, src, dst, rate):
        s = src[mask]; d = dst[mask]
        keep = s != d
        rows.append(s[keep]); cols.append(d[keep]); vals.append(np.full(keep.sum(), rate))
        out[s[keep]] += rate

    for (p, r_) in window_edges(profile, off):
        bp = (x >> p) & 1; br = (x >> r_) & 1
        nz = (bp | br) == 1
        both = x | (1 << p) | (1 << r_)
        only_p = (x | (1 << p)) & ~(1 << r_)
        only_r = (x | (1 << r_)) & ~(1 << p)
        add(nz, x, both, w0); add(nz, x, only_p, w1); add(nz, x, only_r, w1)
    # rho closure on the far spine site
    pw = off[w - 1]
    bw = (x >> pw) & 1
    add(bw == 1, x, x & ~(1 << pw), w1)
    if closure == 'rho':
        add(bw == 0, x, x | (1 << pw), a * rho)
    T = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(N, N)).tocsr()
    # advance: spine_0 = 1 -> w0 keeps spine_0=1, w1 sets it to 0
    s0 = (x >> off[0]) & 1
    new = np.zeros(N, dtype=np.int64)
    new_spine0_bit = off[1] if w > 1 else None
    # fresh site 0: spine 1, subtree 0
    new |= (1 << off[0])
    for i in range(w - 1):
        # old site i -> new site i+1, resize subtree D_i -> D_{i+1}
        Di, Dn = profile[i], profile[i + 1]
        keep = min((1 << Di) - 1, (1 << Dn) - 1)
        if i > 0:
            new |= ((x >> off[i]) & 1) << off[i + 1]
        for t in range(keep):
            new |= ((x >> (off[i] + 1 + t)) & 1) << (off[i + 1] + 1 + t)
    act = s0 == 1
    Arows, Acols, Avals = [], [], []
    if w > 1:
        keep1 = new | (1 << off[1])
        keep0 = new
        Arows += [x[act], x[act]]; Acols += [keep1[act], keep0[act]]
        Avals += [np.full(act.sum(), w0), np.full(act.sum(), w1)]
    else:
        Arows += [x[act]]; Acols += [new[act]]; Avals += [np.full(act.sum(), a)]
    out[act] += a
    A = sp.coo_matrix((np.concatenate(Avals), (np.concatenate(Arows), np.concatenate(Acols))),
                      shape=(N, N)).tocsr()
    T = (T - sp.diags(out)).tocsr()
    # reversibility weights (product measure (q^2-1)^{|z|})
    pop = np.array([bin(int(v)).count('1') for v in x]) if N <= 1 << 16 else \
        np.unpackbits(x.view(np.uint8).reshape(-1, 8), axis=1).sum(1)
    return T, A, pop


def tail_rate_T(T, pop, q):
    """-max eig(T) via the symmetrised form."""
    g = np.sqrt(float(q * q - 1)) ** pop
    S = sp.diags(g) @ T @ sp.diags(1.0 / g)
    S = 0.5 * (S + S.T)
    n = S.shape[0]
    if n <= 3000:
        ev = np.linalg.eigvalsh(S.toarray())
        return -ev[-1]
    ev = spla.eigsh(S.tocsc(), k=1, which='LA', tol=1e-11, maxiter=200000,
                    return_eigenvectors=False)
    return float(-np.max(ev))


class MAP:
    def __init__(self, q, profile, closure='rho'):
        self.q = q
        self.profile = tuple(profile)
        self.T, self.A, self.pop = build_window(q, profile, closure)
        self.n = self.T.shape[0]
        self.r = tail_rate_T(self.T, self.pop, q)
        self._v0 = None

    def rho(self, s):
        n = self.n
        M = (-self.T - s * sp.identity(n)).tocsc()
        if n <= 2500:
            K = np.linalg.solve(M.toarray(), self.A.toarray())
            ev = np.linalg.eigvals(K)
            return float(np.max(ev.real))
        lu = spla.splu(M)
        A = self.A
        op = spla.LinearOperator((n, n), matvec=lambda v: lu.solve(A @ v), dtype=float)
        ev = spla.eigs(op, k=1, which='LM', v0=self._v0, tol=1e-10, return_eigenvectors=False)
        return float(np.max(ev.real))

    def Lam(self, s):
        return np.log(2.0) + np.log(self.rho(s))

    def speed(self):
        h = 1e-5
        d = (np.log(self.rho(h)) - np.log(self.rho(-h))) / (2 * h)
        return 1.0 / d

    def vstar(self):
        r = self.r
        f = lambda s: self.Lam(s) / s
        res = minimize_scalar(f, bounds=(1e-3, r * (1 - 1e-6)), method='bounded',
                              options={'xatol': 1e-7})
        return res.x, res.fun


class RegMAP:
    """Window MAP with the principal Dirichlet mode of T treated as the slow
    mode itself ('resonant'): its resolvent factor 1/(lam1 - s) is replaced
    by 1/lam1 (mode='untilted': passing through it costs its probability but
    earns no e^{s x} delay gain) or dropped (mode='drop').  Dense; n <= 4096."""
    def __init__(self, q, profile, mode='untilted', closure='rho'):
        T, A, pop = build_window(q, profile, closure)
        g = np.sqrt(float(q * q - 1)) ** pop
        S = (sp.diags(g) @ T @ sp.diags(1.0 / g)).toarray()
        S = 0.5 * (S + S.T)
        ev, U = np.linalg.eigh(S)
        lam = -ev[::-1]; U = U[:, ::-1]           # lam ascending: lam[0] = r
        self.lam = lam
        self.L = (U.T * g[None, :])               # U^T G
        self.R = (U / g[:, None])                 # G^{-1} U
        self.A = A.toarray()
        self.LA = self.L @ self.A
        self.mode = mode
        # stationary law of the post-advance window (s = 0 kernel)
        self.lam1 = lam[0]; self.lam2 = lam[1]

    def K(self, s):
        d = 1.0 / (self.lam - s)
        if self.mode == 'untilted':
            d[0] = 1.0 / self.lam[0]
        elif self.mode == 'drop':
            d[0] = 0.0
        return (self.R * d[None, :]) @ self.LA

    def rho(self, s):
        K = self.K(s)
        if K.shape[0] <= 1100:
            return float(np.max(np.linalg.eigvals(K).real))
        ev = spla.eigs(K, k=3, which='LR', tol=1e-10, return_eigenvectors=False)
        return float(np.max(ev.real))

    def Lam(self, s):
        return np.log(2.0) + np.log(self.rho(s))

    def vstar(self):
        f = lambda s: self.Lam(s) / s
        res = minimize_scalar(f, bounds=(1e-3, self.lam2 * (1 - 1e-6)), method='bounded',
                              options={'xatol': 1e-7})
        return res.x, res.fun

    def weight1(self):
        """Probability that an edge crossing passes through the principal
        mode (share of the s=0 kernel), stationary post-advance law."""
        K0 = self.K(0.0) if self.mode != 'untilted' else None
        d = np.zeros_like(self.lam); d[0] = 1.0 / self.lam[0]
        K1 = (self.R * d[None, :]) @ (self.L @ self.A)
        Kfull = (self.R * (1.0 / self.lam)[None, :]) @ (self.L @ self.A)
        w, V = np.linalg.eig(Kfull.T)
        pi = np.abs(V[:, np.argmax(w.real)].real); pi /= pi.sum()
        return float(pi @ K1.sum(1))


# ---------------------------------------------------------------- Part B
def complete_tree(h):
    n = (1 << (h + 1)) - 1
    parent = [-1] + [(i - 1) // 2 for i in range(1, n)]
    return n, parent


def subtree(parent, v):
    S = set()
    for i in range(len(parent)):
        j = i
        while j != -1 and j != v:
            j = parent[j]
        if j == v:
            S.add(i)
    return S


def dirichlet_rate(q, h, v, full_gap=False):
    """Decay rate of P(v not yet hit) on the complete tree of height h.
    If full_gap, instead return the spectral gap of the whole (unkilled)
    chain on nonempty configurations of the tree."""
    w0, w1, a, rho = rates(q)
    n, parent = complete_tree(h)
    if full_gap:
        R = list(range(n)); p = None
    else:
        sub = subtree(parent, v)
        R = [i for i in range(n) if i not in sub]
        p = parent[v]
    pos = {u: k for k, u in enumerate(R)}
    B = len(R)
    N = 1 << B
    x = np.arange(N, dtype=np.int64)
    edges = [(pos[parent[u]], pos[u]) for u in R if parent[u] != -1]
    rows, cols, vals = [], [], []
    out = np.zeros(N)
    for (i, j) in edges:
        bi = (x >> i) & 1; bj = (x >> j) & 1
        nz = (bi | bj) == 1
        for dst, rate in (((x | (1 << i) | (1 << j)), w0),
                          (((x | (1 << i)) & ~(1 << j)), w1),
                          (((x | (1 << j)) & ~(1 << i)), w1)):
            m = nz & (dst != x)
            rows.append(x[m]); cols.append(dst[m]); vals.append(np.full(m.sum(), rate))
            out[x[m]] += rate
    if p is not None:
        kill = ((x >> pos[p]) & 1) * a
        out += kill
    G = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(N, N)).tocsr() - sp.diags(out)
    pop = np.unpackbits(x.astype('>i8').view(np.uint8).reshape(-1, 8), axis=1).sum(1)
    g = np.sqrt(float(q * q - 1)) ** pop
    S = sp.diags(g) @ G @ sp.diags(1.0 / g)
    S = 0.5 * (S + S.T)
    S = S.tocsr()[1:, 1:]          # drop the empty configuration
    k = 2 if full_gap else 1
    # Lanczos on the top of S (S <= 0); no shift-invert (LU fill-in is
    # near-dense on hypercube-like state graphs)
    ev = spla.eigsh(S.tocsc(), k=k, which='LA', tol=1e-11, maxiter=200000,
                    return_eigenvectors=False)
    ev = np.sort(-ev)
    return float(ev[-1] if full_gap else ev[0]), B


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'map':
        q = int(sys.argv[2]); profile = [int(c) for c in sys.argv[3].split(',')]
        t0 = time.time()
        m = MAP(q, profile)
        mu = MU_TTN.get(q, float(sys.argv[4]) if len(sys.argv) > 4 else np.nan)
        sstar, vst = m.vstar()
        out = dict(q=q, profile=profile, nstates=m.n, r=m.r, speed=m.speed(),
                   sstar=sstar, vstar=vst, mu=mu,
                   Lam_mu=(m.Lam(mu) if mu < m.r else float('inf')),
                   mu_vstar=mu * vst, secs=time.time() - t0)
        print(json.dumps(out))
    elif mode == 'reg':
        q = int(sys.argv[2]); profile = [int(c) for c in sys.argv[3].split(',')]
        rmode = sys.argv[4] if len(sys.argv) > 4 else 'untilted'
        t0 = time.time()
        m = RegMAP(q, profile, rmode)
        mu = MU_TTN[q]
        sstar, vst = m.vstar()
        print(json.dumps(dict(q=q, profile=profile, mode=rmode, lam1=m.lam1, lam2=m.lam2,
                              lam3=float(m.lam[2]) if len(m.lam) > 2 else None,
                              w1=m.weight1(), sstar=sstar, vstar=vst, mu=mu,
                              Lam_mu=(m.Lam(mu) if mu < m.lam2 else float('inf')),
                              mu_vstar=mu * vst, secs=time.time() - t0)))
    elif mode == 'dir':
        q = int(sys.argv[2]); h = int(sys.argv[3]); d = int(sys.argv[4])
        v = (1 << d) - 1          # leftmost vertex at depth d
        t0 = time.time()
        lam, B = dirichlet_rate(q, h, v)
        print(json.dumps(dict(q=q, h=h, n=(1 << (h + 1)) - 1, depth=d, rest_sites=B,
                              lam_B=lam, secs=time.time() - t0)))
    elif mode == 'gap':
        q = int(sys.argv[2]); h = int(sys.argv[3])
        lam, B = dirichlet_rate(q, h, 0, full_gap=True)
        print(json.dumps(dict(q=q, h=h, gap_n=lam)))


def hitting_mgf(q, h, d, s_list):
    """E[e^{s tau_v}] for v = leftmost vertex at depth d, chain started from
    the single-site configuration {root} (root probe), exact on the complete
    tree of height h (CG on the symmetrised SPD system; valid for s < lam_B)."""
    w0, w1, a, rho = rates(q)
    n, parent = complete_tree(h)
    v = (1 << d) - 1
    sub = subtree(parent, v)
    R = [i for i in range(n) if i not in sub]
    pos = {u: k for k, u in enumerate(R)}
    B = len(R); N = 1 << B
    x = np.arange(N, dtype=np.int64)
    edges = [(pos[parent[u]], pos[u]) for u in R if parent[u] != -1]
    rows, cols, vals = [], [], []
    out = np.zeros(N)
    for (i, j) in edges:
        bi = (x >> i) & 1; bj = (x >> j) & 1
        nz = (bi | bj) == 1
        for dst, rate in (((x | (1 << i) | (1 << j)), w0),
                          (((x | (1 << i)) & ~(1 << j)), w1),
                          (((x | (1 << j)) & ~(1 << i)), w1)):
            m = nz & (dst != x)
            rows.append(x[m]); cols.append(dst[m]); vals.append(np.full(m.sum(), rate))
            out[x[m]] += rate
    out += ((x >> pos[parent[v]]) & 1) * a
    G = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(N, N)).tocsr() - sp.diags(out)
    pop = np.unpackbits(x.astype('>i8').view(np.uint8).reshape(-1, 8), axis=1).sum(1)
    g = np.sqrt(float(q * q - 1)) ** pop
    S = (sp.diags(g) @ G @ sp.diags(1.0 / g)).tocsr()
    S = 0.5 * (S + S.T)
    S = S[1:, 1:]; g1 = g[1:]
    p0 = np.zeros(N - 1); p0[(1 << pos[0]) - 1] = 1.0      # config {root}
    res = []
    for s in s_list:
        M = (-S - s * sp.identity(N - 1)).tocsr()
        y, info = spla.cg(M, g1, rtol=1e-12, maxiter=100000)
        I = (p0 / g1) @ y            # int_0^inf e^{st} P(tau>t) dt
        res.append(1.0 + s * I)
    return res


def hitting_spectrum(q, h, d, k=12):
    """Spectral decomposition of P(tau_v > t) = sum_k w_k exp(-lam_k t), root
    start, via eigsh on the symmetrised killed generator (top k modes).
    Returns lam (ascending), w, and the missing weight 1 - sum w."""
    w0, w1, a, rho = rates(q)
    n, parent = complete_tree(h)
    v = (1 << d) - 1
    sub = subtree(parent, v)
    R = [i for i in range(n) if i not in sub]
    pos = {u: kk for kk, u in enumerate(R)}
    B = len(R); N = 1 << B
    x = np.arange(N, dtype=np.int64)
    edges = [(pos[parent[u]], pos[u]) for u in R if parent[u] != -1]
    rows, cols, vals = [], [], []
    out = np.zeros(N)
    for (i, j) in edges:
        bi = (x >> i) & 1; bj = (x >> j) & 1
        nz = (bi | bj) == 1
        for dst, rate in (((x | (1 << i) | (1 << j)), w0),
                          (((x | (1 << i)) & ~(1 << j)), w1),
                          (((x | (1 << j)) & ~(1 << i)), w1)):
            m = nz & (dst != x)
            rows.append(x[m]); cols.append(dst[m]); vals.append(np.full(m.sum(), rate))
            out[x[m]] += rate
    out += ((x >> pos[parent[v]]) & 1) * a
    G = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(N, N)).tocsr() - sp.diags(out)
    pop = np.unpackbits(x.astype('>i8').view(np.uint8).reshape(-1, 8), axis=1).sum(1)
    g = np.sqrt(float(q * q - 1)) ** pop
    S = (sp.diags(g) @ G @ sp.diags(1.0 / g)).tocsr()
    S = 0.5 * (S + S.T)
    S = S[1:, 1:]; g1 = g[1:]
    p0 = np.zeros(N - 1); p0[(1 << pos[0]) - 1] = 1.0
    lv = p0 / g1; rv = g1
    if N - 1 <= 5000:
        ev, U = np.linalg.eigh(S.toarray())
        ev = ev[::-1]; U = U[:, ::-1]
    else:
        ev, U = spla.eigsh(S, k=k, which='LA', tol=1e-12, v0=lv * rv + 1e-3)
        o = np.argsort(-ev); ev = ev[o]; U = U[:, o]
    lam = -ev
    wts = (U.T @ lv) * (U.T @ rv)
    return lam, wts, 1.0 - wts.sum()
