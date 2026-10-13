#!/usr/bin/env python3
"""
leaf_local_l1.py -- L1/L2 ratio E_pi|f| / (E_pi f^2)^(1/2) of the cherry band mode on a
complete binary tree of height h (n = 2^(h+1)-1), by Monte Carlo over pi.

The mode is the canopy Bloch mode of leaf_local.py (lumped eigenvector y), placed on the
height-h tree: f = sum_O (y_O/sqrt(rho_O)) sum_{A in O} psi_A, orbits with LCA level <= h.
psi_v(b) = x if b_v = 0, -1/x if b_v = 1.  The orbit sums are evaluated by recursion over
the hash-consed subtree codes, vectorised over vertices of a level and over samples.
pi = product Bernoulli(theta) conditioned on even parity (rejection), as in weak_anatomy.

usage: leaf_local_l1.py q tau_or_n hlist nsamp [Lr]
"""
import sys, os, json, time, signal
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import leaf_local as LL


def mode_from(ex, k=1, target=None):
    r = LL.solve(ex, k=k)
    mi = LL.pick_mode(r, target)
    Ls, Bnd, order = ex.matrix()
    import scipy.sparse.linalg as sla
    if Ls.shape[0] <= 2500:
        w, V = np.linalg.eigh(Ls.toarray())
    else:
        w, V = sla.eigsh(Ls, k=k, which='SA', tol=1e-12, ncv=max(2 * k + 1, 30))
        o = np.argsort(w); w, V = w[o], V[:, o]
    y = V[:, mi]
    g = np.sqrt(np.array(ex.rho)[order]) * ex.x ** np.array(ex.npart)[order]
    if y @ g < 0:
        y = -y
    return y / np.linalg.norm(y), order, r['modes'][mi]


class Evaluator:
    def __init__(self, ex, h, b):
        """b: (S, n) labels; vertex (level l, index i) <-> column offset[l] + i."""
        self.ex, self.h = ex, h
        self.rev = {c: k for k, c in ex.tab.items()}
        self.x = ex.x
        S = b.shape[0]
        self.psi, off = {}, 0
        for l in range(h, -1, -1):
            m = 1 << (h - l)
            blk = b[:, off:off + m].T                          # (m, S)
            self.psi[l] = np.where(blk == 0, self.x, -1.0 / self.x)
            off += m
        self.memo = {}
        self.S = S

    def code(self, c, l):
        if c == 0:
            return None                                        # == 1
        key = (c, l)
        if key in self.memo:
            return self.memo[key]
        e1, e2 = self.rev[c]
        A1, A2 = self.entry(e1, l - 1), self.entry(e2, l - 1)
        def half(A, s):
            return 1.0 if A is None else A[s::2]
        if e1 == e2:
            out = _mul(half(A1, 0), half(A1, 1))
        else:
            out = _add(_mul(half(A1, 0), half(A2, 1)), _mul(half(A2, 0), half(A1, 1)))
        out = np.broadcast_to(out, (1 << (self.h - l), self.S)) if np.ndim(out) == 0 else out
        if l <= 3:
            self.memo[key] = out
        return out

    def entry(self, e, l):
        G = self.code(e >> 1, l)
        if e & 1:
            return self.psi[l] if G is None else self.psi[l] * G
        return G


def _mul(a, b):
    if isinstance(a, float) and a == 1.0:
        return b
    if isinstance(b, float) and b == 1.0:
        return a
    return a * b


def _add(a, b):
    return a + b


def sample_labels(theta, n, S, rng):
    out = []
    while sum(len(o) for o in out) < S:
        b = (rng.random((2 * S, n)) < theta).astype(np.int8)
        out.append(b[b.sum(1) % 2 == 0])
    return np.concatenate(out)[:S]


def l1_ratio(ex, y, order, h, nsamp, batch=256, seed=0):
    rng = np.random.default_rng(seed)
    theta = ex.x ** 2 / (1 + ex.x ** 2)
    n = (1 << (h + 1)) - 1
    keys = {i: k for k, i in ex.key2id.items()}
    rho = np.array(ex.rho)[order]
    F = y / np.sqrt(rho)
    terms = [(keys[i], F[r]) for r, i in enumerate(order) if keys[i][0] <= h]
    fs = []
    for s0 in range(0, nsamp, batch):
        b = sample_labels(theta, n, min(batch, nsamp - s0), rng)
        ev = Evaluator(ex, h, b)
        f = np.zeros(b.shape[0])
        for (L, e), Fo in terms:
            G = ev.entry(e, L)
            f += Fo * (G.sum(0) if G is not None else (1 << (h - L)))
        fs.append(f)
    f = np.concatenate(fs)
    Nc = 1 << (h - 1)
    m2 = np.mean(f * f)
    return dict(h=h, n=n, nsamp=len(f), Ef2_over_Nc=float(m2 / Nc),
                L1_over_L2=float(np.mean(np.abs(f)) / np.sqrt(m2)),
                se=float(np.std(np.abs(f)) / np.sqrt(m2) / np.sqrt(len(f))),
                kurt=float(np.mean(f ** 4) / m2 ** 2))


if __name__ == '__main__':
    signal.alarm(600)
    q = float(sys.argv[1]); tau = float(sys.argv[2])
    hs = [int(a) for a in sys.argv[3].split(',')]
    nsamp = int(sys.argv[4])
    Lr = int(sys.argv[5]) if len(sys.argv) > 5 else None
    t0 = time.time()
    ex = LL.Explorer(q, Lr, Lfull=3)
    ex.grow(tau)
    k, target = (1, None) if Lr is None else (4, float(sys.argv[6]))
    y, order, m = mode_from(ex, k, target)
    print(json.dumps(dict(q=q, Lr=Lr, tau=tau, orbits=len(order), lam=m['lam'], omega=m['omega'],
                          t=round(time.time() - t0, 1))), flush=True)
    res = []
    for h in hs:
        r = l1_ratio(ex, y, order, h, nsamp)
        r['t'] = round(time.time() - t0, 1)
        print(json.dumps(r), flush=True)
        res.append(r)
        tag = f"l1_q{q:g}_L{Lr if Lr else 'inf'}"
        json.dump(dict(q=q, Lr=Lr, tau=tau, lam=m['lam'], omega=m['omega'], results=res),
                  open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                    'results', 'leaf_local', tag + '.json'), 'w'))
