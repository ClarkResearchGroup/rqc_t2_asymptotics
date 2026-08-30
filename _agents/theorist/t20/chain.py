"""Exact (h, b) lumped chain for the MIXED extremal row of perfect_matching.

state: h = |support| in 1..N, b = 1{site 0 in support}.  Start (h,b) = (1,1).
Rebuilt from the combinatorics here; gated against shared/kernels.py's 2^n
route in gate.py.  Label convention follows shared.kernels: a_i = 0 means site
i IS in the Pauli support.
"""
import numpy as np
from scipy.special import gammaln


def _lgam(x):
    return gammaln(np.asarray(x, dtype=float) + 1.0)


def _ldfact_odd(m):
    """log (2m-1)!! = log (2m)! - m log2 - log m!, for integer m >= 0."""
    m = np.asarray(m, dtype=float)
    return _lgam(2*m) - m*np.log(2.0) - _lgam(m)


def match_matrix(K):
    """MATCH[g, e] = P(exactly e of the K/2 matching edges touch the marked
    set) for a uniform random perfect matching on K sites, g marked.
    K even, g = 0..K."""
    M = K//2
    g = np.arange(K + 1)[:, None]
    j = np.arange(M + 1)[None, :]          # edges wholly inside the unmarked set
    u = K - g
    t = 2*g - K + 2*j                      # marked sites left after those edges
    ok = (2*j <= u) & (t >= 0)
    with np.errstate(invalid='ignore'):
        lp = (_lgam(u) - _lgam(2*j) - _lgam(np.where(ok, u - 2*j, 0))
              + _ldfact_odd(j)
              + _lgam(g) - _lgam(np.where(ok, t, 0))
              + _ldfact_odd(np.where(ok, t//2, 0))
              - _ldfact_odd(M))
    P = np.where(ok, np.exp(lp), 0.0)
    out = np.zeros((K + 1, M + 1))
    out[:, ::-1] = 0.0
    # e = M - j
    out[:, (M - j.ravel())] = P
    out /= out.sum(1, keepdims=True)   # exact rows; kills the lgamma drift
    return out


def coin_matrix(M, q):
    """COIN[e, s] = P(sum of e iid {1,2} with P(2)=w0 equals s)."""
    w0 = (q*q - 1.0)/(q*q + 1.0)
    e = np.arange(M + 1)[:, None]
    s = np.arange(2*M + 1)[None, :]
    k = s - e                              # number of 2's
    ok = (k >= 0) & (k <= e)
    with np.errstate(invalid='ignore', divide='ignore'):
        lp = (_lgam(e) - _lgam(np.where(ok, k, 0)) - _lgam(np.where(ok, e - k, 0))
              + np.where(ok, k, 0)*np.log(w0) + np.where(ok, e - k, 0)*np.log1p(-w0))
    C = np.where(ok, np.exp(lp), 0.0)
    C /= C.sum(1, keepdims=True)
    return C


class Rest:
    """The 'other K sites' step: marked count g -> produced support size s."""
    def __init__(self, K, q):
        self.K, self.M = K, K//2
        self.MATCH = match_matrix(K)
        self.COIN = coin_matrix(self.M, q)

    def apply(self, g):
        """g: length K+1 weights over marked counts -> length 2M+1 = K+1."""
        return (g @ self.MATCH) @ self.COIN


class MixedChain:
    def __init__(self, n, q):
        assert n % 2 == 0
        self.N, self.q = n, q
        self.rest = Rest(n - 2, q)
        Q = q*q + 1.0
        self.w0, self.w1 = (q*q - 1.0)/Q, 1.0/Q
        h = np.arange(n + 1, dtype=float)
        self.h = h
        # pi on sizes, h = 1..N  (mixed stationary, all-ones label excluded)
        lp = _lgam(n) - _lgam(h) - _lgam(n - h) + h*np.log(q*q - 1.0)
        lp = lp - (n*np.log(q*q) + np.log1p(-float(q)**(-2.0*n)))
        pi = np.exp(lp)
        pi[0] = 0.0
        self.pi = pi
        self.pi1 = pi*h/n            # mass with site 0 in support
        self.pi0 = pi*(n - h)/n

    def start(self):
        p = np.zeros((self.N + 1, 2))
        p[1, 1] = 1.0
        return p

    def step(self, p):
        n = self.N
        h = self.h
        # ---- split by (touching?, h_rest)
        gT = np.zeros(n + 1)             # h_rest = 0..n-2 (tail must stay 0)
        gNT = np.zeros(n + 1)
        den = n - 1.0
        # b = 1
        w = p[:, 1]
        idx = np.arange(n + 1)
        m = idx >= 2
        np.add.at(gT, (idx[m] - 2), w[m]*(h[m] - 1.0)/den)      # j in A
        m = idx >= 1
        np.add.at(gT, (idx[m] - 1), w[m]*(n - h[m])/den)        # j not in A
        # b = 0
        w = p[:, 0]
        m = idx >= 1
        np.add.at(gT, (idx[m] - 1), w[m]*h[m]/den)              # j in A -> touching
        m = idx <= n - 2
        np.add.at(gNT, idx[m], w[m]*(n - 1.0 - h[m])/den)       # not touching
        assert gT[n - 1:].max() == 0.0 and gNT[n - 1:].max() == 0.0
        sT = self.rest.apply(gT[:n - 1])   # length n-1, s = 0..n-2
        sNT = self.rest.apply(gNT[:n - 1])
        out = np.zeros((n + 1, 2))
        s = np.arange(n - 1)
        # touching: (xi0=2,b'=1) w0 ; (1,1) w1 ; (1,0) w1
        np.add.at(out[:, 1], s + 2, sT*self.w0)
        np.add.at(out[:, 1], s + 1, sT*self.w1)
        np.add.at(out[:, 0], s + 1, sT*self.w1)
        np.add.at(out[:, 0], s, sNT)
        return out

    def tvd_full(self, p):
        return 0.5*(np.abs(p[:, 1] - self.pi1).sum()
                    + np.abs(p[:, 0] - self.pi0).sum())

    def tvd_size(self, p):
        return 0.5*np.abs(p.sum(1) - self.pi).sum()

    def mean_h(self, p):
        return float(self.h @ p.sum(1))

    def pi_mean_h(self):
        return float(self.h @ self.pi)
