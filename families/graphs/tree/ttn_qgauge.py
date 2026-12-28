#!/usr/bin/env python3
"""
Q-gauge (dual-QSD) readout of the rank-1 amplitude from a converged SymTTN
(ttn_dmrg.py).  Conventions follow dual_qsd.py:

  c = (x)Tq psi,  Tq = [[1,0],[-1,1]] diag(1/sqrt(q^2-1), 1)   (S-membership s=1)
  Q = c on nonempty proper S, normalised (sum Q = 1); c_empty/Zc = -phi0
  Z(b) = Q(S subset I(b)), I(b) = ones-set of b;  f = Z - phi0 = f1 * N
  phi0 = 1/(q^n+1);  N^2 = E_pi f^2 = (q^n m_n - 1)/(q^{2n}-1) - phi0^2
  m_n  = E_{Q x Q} q^{-2|S cap T|}
  E_pi|f| = 2 phi0 theta,  theta = P_tilt(Z > phi0) - pi(Z > phi0),
            tilt: S' ~ Q, b = 1 off S', iid pi-site values on S', reject all-ones
  Z(b)/phi0 = (1+q^-n) E_Q[q^{2|V minus U|} 1{U contains zeros(b)}]
  A1(v) = 2 phi0 (Q(v notin S) - phi0) theta / N^2

Every identity above was verified by exact enumeration at n=7 and 15 (q=2,3)
before use (ttn_dmrg_tight.md).  All contractions carry per-node log scales,
so nothing under/overflows at n=255.
"""

import os
import sys
import math
import json
import time
import argparse

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from ttn_dmrg import run_one, RESULTS_DIR, q_alpha  # noqa: E402


def tq(q):
    d1 = np.array([q*q - 1.0, 1.0])
    return np.array([[1.0, 0.0], [-1.0, 1.0]])@np.diag(1.0/np.sqrt(d1))


# ------------------------------------------------------------ contractions
def contract(tt, C, W, chunk=512):
    """psi contracted with per-site vectors W (B, n, 2) on psi's physical
    index (heap order). Returns (mantissa, log) per row: value = m*exp(log)."""
    B, n, _ = W.shape
    outm, outl = np.empty(B), np.empty(B)
    for i0 in range(0, B, chunk):
        m, l = _contract(tt, C, W[i0:i0 + chunk])
        outm[i0:i0 + chunk], outl[i0:i0 + chunk] = m, l
    return outm, outl


def _norm(x, axes):
    mx = np.max(np.abs(x), axis=axes, keepdims=True)
    mx = np.where(mx > 0, mx, 1.0)
    return x/mx, np.log(np.squeeze(mx, axis=axes))


def _contract(tt, C, W):
    h = tt.h
    B = W.shape[0]
    lo = 2**(h - 1) - 1
    phi, lg = _norm(W[:, lo:2*lo + 1, :], (2,))        # leaves: A[0] = I
    for k in range(1, h - 1):
        lo = 2**(h - 1 - k) - 1
        Wk = W[:, lo:2*lo + 1, :]                        # (B, N, 2)
        L, R = phi[:, 0::2], phi[:, 1::2]
        lgp = lg[:, 0::2] + lg[:, 1::2]
        A = tt.A[k]
        Da, Dk = A.shape[1], A.shape[3]
        Bn, Nn = L.shape[:2]
        Y = L.reshape(Bn*Nn, Da)@A.transpose(1, 0, 2, 3).reshape(Da, 2*Da*Dk)
        Y = Y.reshape(Bn*Nn, 2, Da*Dk)
        Y = np.einsum('rt,rtx->rx', Wk.reshape(Bn*Nn, 2), Y).reshape(Bn*Nn, Da, Dk)
        out = np.matmul(R.reshape(Bn*Nn, 1, Da), Y).reshape(Bn, Nn, Dk)
        phi, l2 = _norm(out, (2,))
        lg = lgp + l2
    L, R = phi[:, 0], phi[:, 1]
    val = np.einsum('rt,tab,ra,rb->r', W[:, 0, :], C, L, R)
    return val, lg[:, 0] + lg[:, 1]


def fixed(tt, C, vecs):
    """Contraction with a single product vector given as a list of n
    2-vectors (already in psi index)."""
    W = np.asarray(vecs, dtype=float)[None]
    m, l = _contract(tt, C, W)
    return float(m[0]), float(l[0])


def lsub(a, b):
    """(m,l) - (m,l) -> (m,l)."""
    L = max(a[1], b[1])
    return (a[0]*math.exp(a[1] - L) - b[0]*math.exp(b[1] - L), L)


def ratio(a, b):
    return a[0]/b[0]*math.exp(a[1] - b[1])


# --------------------------------------------------------------- the pieces
class QGauge:
    """Q as a TTN: the SymTTN bases contain the (x)u and all-ones subtree
    states exactly, so the two special c's (c_empty = -phi0 Zc on S = empty,
    c_V on S = V, the large negative mass) are removed from the ROOT tensor
    alone: psi' = psi - c_V |1..1> - c_empty q^n (x)u maps to c' = Zc Q. The
    root is then rescaled so that contracting with sum vectors gives 1:
    every Q-quantity is a plain contraction with no cancellation."""

    def __init__(self, tt, sector='S', idx=0):
        self.tt, self.q, self.n = tt, tt.q, tt.n
        C = tt.C[sector][idx]
        n, q = self.n, tt.q
        self.gauge = tt.mdl.get('gauge', 'psi')
        # per-site map from S-membership functionals to the TTN's physical index
        # 'Qb' (balanced Q gauge, ttn_qsolve.py): TTN coords x = diag(1,1/q) c
        self.T = T = (tq(q) if self.gauge == 'psi' else
                      np.diag([1.0, float(q)**q_alpha(self.gauge)]))
        k = tt.h - 2
        self.v_sum = T.T@np.array([1.0, 1.0])
        self.v_out = T.T@np.array([1.0, 0.0])       # site not in S
        self.v_in = T.T@np.array([0.0, 1.0])        # site in S
        self.basis_check = dict(u=[float(np.linalg.norm(g)) for g in tt.gb],
                                ones=[float(np.linalg.norm(e)) for e in tt.eb])
        c_all = fixed(tt, C, [self.v_sum]*n)
        c_empty = fixed(tt, C, [self.v_out]*n)
        c_V = fixed(tt, C, [self.v_in]*n)
        Zc = lsub(lsub(c_all, c_empty), c_V)
        # work in units of |Zc|
        sc = lambda a: a[0]*math.exp(a[1] - Zc[1])/abs(Zc[0])
        self.sgn = 1.0 if Zc[0] > 0 else -1.0
        cE, cV = sc(c_empty), sc(c_V)
        self.cempty_over_Zc = self.sgn*cE
        self.cV_over_Zc = self.sgn*cV
        self.call_over_Zc = self.sgn*sc(c_all)
        uu = np.einsum('s,a,b->sab', tt.mdl['u'], tt.gb[k], tt.gb[k])
        ee = np.einsum('s,a,b->sab', tt.mdl['e1'], tt.eb[k], tt.eb[k])
        # C in units of Zc: C/Zc = C*exp(-Zc_log)/|Zc_m|
        CZ = C*math.exp(-Zc[1])/abs(Zc[0])
        # S=empty is (x)e0 = q^n (x)u^-ish in psi gauge (Tq^-1 e0 = q u), (x)e0 in Q gauge
        fac = math.exp(n*math.log(q)) if self.gauge == 'psi' else 1.0
        facV = math.exp(-q_alpha(self.gauge)*n*math.log(q)) if self.gauge != 'psi' else 1.0
        CQ = CZ - cV*facV*ee - cE*fac*uu
        self.C = self.sgn*CQ
        self.phi0 = 1.0/(q**float(n) + 1.0)

    def Qfix(self, vecs_s):
        vecs = [self.T.T@np.asarray(v, float) for v in vecs_s]
        m, l = fixed(self.tt, self.C, vecs)
        return m*math.exp(l)

    def diagnostics(self):
        n = self.n
        one, out = [1.0, 1.0], [1.0, 0.0]
        inL = np.zeros(n, bool)
        stack = [1]
        while stack:
            v = stack.pop()
            if v < n:
                inL[v] = True
                stack += [2*v + 1, 2*v + 2]
        return dict(phi0=self.phi0, cempty_over_Zc=self.cempty_over_Zc,
                    cV_over_Zc=self.cV_over_Zc, call_over_Zc=self.call_over_Zc,
                    Q_total=self.Qfix([one]*n),
                    Q_empty=self.Qfix([out]*n), Q_V=self.Qfix([[0.0, 1.0]]*n),
                    Q_root_out=self.Qfix([out] + [one]*(n - 1)),
                    Q_leaf_out=self.Qfix([one]*(n - 1) + [out]),
                    p_n=self.Qfix([one if inL[i] else out for i in range(n)]),
                    basis_check=self.basis_check)

    def m_n(self):
        """E_{QxQ} q^{-2|S cap T|} by a double-layer contraction."""
        tt, q, T = self.tt, self.q, self.T
        K = np.array([[1.0, 1.0], [1.0, q**-2.0]])
        O = T.T@K@T
        Ms, lgs = [O.copy()], [0.0]
        for k in range(1, tt.h - 1):
            A = tt.A[k]
            Mp = Ms[-1]
            Mk = np.einsum('sabk,st,ac,bd,tcdl->kl', A, O, Mp, Mp, A, optimize=True)
            s = np.max(np.abs(Mk))
            Ms.append(Mk/s)
            lgs.append(2*lgs[-1] + math.log(s))
        C, Mp = self.C, Ms[-1]
        F = float(np.einsum('sab,st,ac,bd,tcd->', C, O, Mp, Mp, C, optimize=True))
        return F*math.exp(2*lgs[-1])

    # ------------------------------------------------------------ sampling
    def sample_Q(self, B, rng):
        """B draws of S ~ Q (as (B, n) 0/1 membership), top-down DFS."""
        tt, T, h, n = self.tt, self.T, self.tt.h, self.n
        sig = [T.T@np.array([1.0, 1.0])]               # sum vectors per height
        for k in range(1, h - 1):
            s = sig[-1]
            v = np.einsum('tabk,t,a,b->k', tt.A[k], self.v_sum, s, s)
            sig.append(v/np.max(np.abs(v)))
        S = np.zeros((B, n), dtype=np.int8)
        Tv = np.stack([self.v_out, self.v_in])        # [s, t]

        def pick(w):
            w = np.clip(w, 0, None)
            tot = w.sum(1)
            p1 = np.where(tot > 0, w[:, 1]/np.where(tot > 0, tot, 1), 0.5)
            return (rng.random(len(p1)) < p1).astype(np.int8)

        def node(v, k, E):
            """E (B, D_k): env on the basis of v's subtree (height k).
            Returns the sampled config vector (B, D_k)."""
            if k == 0:
                w = E@Tv.T                               # (B, 2) over s
                s = pick(w)
                S[:, v] = s
                return Tv[s]
            A = tt.A[k]
            # weight over s: E[al] A[t,a,b,al] Tv[s,t] sig[a] sig[b]
            G = np.einsum('tabk,a,b->tk', A, sig[k - 1], sig[k - 1])
            w = E@G.T@Tv.T
            s = pick(w)
            S[:, v] = s
            X = np.einsum('rk,tabk->rtab', E, A)
            X = np.einsum('rtab,rt->rab', X, Tv[s])         # (B, Da, Da)
            EL = X@sig[k - 1]
            EL /= np.maximum(np.max(np.abs(EL), 1, keepdims=True), 1e-300)
            phL = node(2*v + 1, k - 1, EL)
            ER = np.einsum('rab,ra->rb', X, phL)
            ER /= np.maximum(np.max(np.abs(ER), 1, keepdims=True), 1e-300)
            phR = node(2*v + 2, k - 1, ER)
            out = np.einsum('tabk,rt,ra,rb->rk', A, Tv[s], phL, phR)
            return out/np.maximum(np.max(np.abs(out), 1, keepdims=True), 1e-300)

        # root: weight over (s, a, b) = C[t,a,b] Tv[s,t]
        C = self.C
        k = h - 2
        w = np.einsum('tab,a,b->t', C, sig[k], sig[k])@Tv.T
        s = pick(np.tile(w, (B, 1)))
        S[:, 0] = s
        X = np.einsum('tab,rt->rab', C, Tv[s])
        EL = X@sig[k]
        EL /= np.maximum(np.max(np.abs(EL), 1, keepdims=True), 1e-300)
        phL = node(1, k, EL)
        ER = np.einsum('rab,ra->rb', X, phL)
        ER /= np.maximum(np.max(np.abs(ER), 1, keepdims=True), 1e-300)
        node(2, k, ER)
        return S

    def z_over_phi0(self, bits):
        """Z(b)/phi0 = (1+q^-n) E_Q[q^{2|V minus U|} 1{U contains zeros(b)}]."""
        q, n, T = self.q, self.n, self.T
        w0 = T.T@np.array([0.0, 1.0])
        w1 = T.T@np.array([q*q, 1.0])
        W = np.where(bits[:, :, None] == 0, w0[None, None], w1[None, None])
        m, l = contract(self.tt, self.C, W)
        return (1 + q**-float(n))*m*np.exp(l)

    def theta(self, nsamp, seed=0, chunk=4096):
        rng = np.random.default_rng(seed)
        q, n = self.q, self.n
        p0 = 1 - 1.0/q**2
        hits_t, hits_p, nt, np_ = [], [], 0, 0
        while nt < nsamp:
            B = min(chunk, nsamp - nt)
            S = self.sample_Q(B, rng)
            bits = np.ones((B, n), dtype=np.int64)
            z = (rng.random((B, n)) < p0) & (S == 1)
            bits[z] = 0
            keep = bits.sum(1) < n
            bits = bits[keep]
            hits_t.append(self.z_over_phi0(bits) > 1.0)
            nt += len(bits)
            bp = (rng.random((B, n)) >= p0).astype(np.int64)
            bp = bp[bp.sum(1) < n]
            hits_p.append(self.z_over_phi0(bp) > 1.0)
            np_ += len(bp)
        ht, hp = np.concatenate(hits_t), np.concatenate(hits_p)
        tt_, tp = ht.mean(), hp.mean()
        return dict(theta_tilt=float(tt_), theta_tilt_se=float(ht.std()/math.sqrt(len(ht))),
                    pi_Zgt=float(tp), pi_Zgt_se=float(hp.std()/math.sqrt(len(hp))),
                    theta=float(tt_ - tp),
                    theta_se=float(math.hypot(ht.std()/math.sqrt(len(ht)), hp.std()/math.sqrt(len(hp)))),
                    N=int(len(ht)))


def psi_to_Q_tensors(tt):
    """Exact change of gauge of a psi-gauge SymTTN to the Q gauge: apply Tq
    on every physical leg and re-isometrise bottom-up by QR (R carried up).
    Returns (A list, root C) of the c-state (x)Tq psi."""
    T = tq(tt.q)
    A_new, R = [np.eye(2)], T.copy()               # leaf: coords of Tq|t>
    for k in range(1, tt.h - 1):
        A = tt.A[k]
        M = np.einsum('st,xa,yb,tabk->sxyk', T, R, R, A)
        D = M.shape[1]
        Qm, Rm = np.linalg.qr(M.reshape(2*D*D, -1))
        Qm = Qm.reshape(2, D, D, -1)
        A_new.append(0.5*(Qm + Qm.transpose(0, 2, 1, 3)))
        R = Rm
    C = np.einsum('st,xa,yb,tab->sxy', T, R, R, tt.C['S'][0])
    return A_new, C/np.linalg.norm(C)


def ln_A1(qg, Qv_out, m, theta):
    q, n = qg.q, qg.n
    lphi0 = -math.log(q**float(n) + 1.0) if n*math.log(q) < 700 else -n*math.log(q)
    # N^2 = (q^n m - 1)/(q^2n - 1) - phi0^2
    if m <= 0:
        return float('nan'), float('nan')
    lqnm = n*math.log(q) + math.log(m)
    num = lqnm + math.log1p(-math.exp(-lqnm))
    lN2 = num - 2*n*math.log(q) - math.log1p(-q**(-2.0*n))
    lN2 += math.log1p(-math.exp(2*lphi0 - lN2))
    x = Qv_out - math.exp(lphi0)
    if x <= 0 or theta <= 0:
        return float('nan'), lN2           # Q corrupted: negative marginal
    return math.log(2) + lphi0 + math.log(x) + math.log(theta) - lN2, lN2


def run(n, q, chi, mix_q=1.0, tol=1e-12, nsamp=50000, sweeps=6, A_init=None, cap=600.0,
        gauge='psi', chi0=8):
    t0 = time.time()
    if gauge == 'Q' and A_init is None:
        # warm start: converged psi-gauge TTN, exactly re-gauged
        _, tp = run_one(n, q, chi0, sweeps=4, mc=0, verbose=False, mix_q=mix_q, tol=1e-10,
                        cap=cap/3, n_targets=(1, 0))
        A_init, _ = psi_to_Q_tensors(tp)
    res, tt = run_one(n, q, chi, sweeps=sweeps, mc=0, verbose=False, mix_q=0.0, tol=tol,
                      A_init=A_init, cap=cap, gauge=gauge,
                      n_targets=(1, 1) if gauge == 'psi' else (1, 0))
    qg = QGauge(tt)
    out = dict(n=n, q=q, chi=chi, gauge=gauge, mix_q=mix_q, tol=tol, E_S=res['E_S'][0],
               E_hist=res['E_hist'], dims=res['dims'], t_dmrg=time.time() - t0)
    out.update(qg.diagnostics())
    out['m_n'] = qg.m_n()
    # psi-norm route for N^2: N = 1/(Zc sqrt(q^2n - 1)) with |psi| = 1
    th = qg.theta(nsamp, seed=1)
    out.update(th)
    for name in ('root', 'leaf'):
        la, lN2 = ln_A1(qg, out['Q_%s_out' % name], out['m_n'], th['theta'])
        out['ln_A1_%s' % name] = la
    out['lnN2_mn'] = lN2
    out['wall_s'] = time.time() - t0
    return out, tt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, default=31)
    ap.add_argument('--q', type=int, default=2)
    ap.add_argument('--chi', type=int, default=8)
    ap.add_argument('--mix_q', type=float, default=1.0)
    ap.add_argument('--tol', type=float, default=1e-12)
    ap.add_argument('--nsamp', type=int, default=50000)
    ap.add_argument('--gauge', default='Q', choices=['Q', 'psi'])
    ap.add_argument('--sweeps', type=int, default=10)
    args = ap.parse_args()
    out, _ = run(args.n, args.q, args.chi, mix_q=args.mix_q if args.gauge == 'psi' else 0.0,
                 tol=args.tol, nsamp=args.nsamp, gauge=args.gauge, sweeps=args.sweeps)
    os.makedirs(RESULTS_DIR, exist_ok=True)
    fn = os.path.join(RESULTS_DIR, f'qg_{args.gauge}_q{args.q}_n{args.n}_chi{args.chi}.json')
    with open(fn, 'w') as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out), flush=True)


if __name__ == '__main__':
    main()
