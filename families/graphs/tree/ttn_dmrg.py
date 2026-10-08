#!/usr/bin/env python3
"""
Symmetric tree-tensor-network DMRG for the slow mode of the mixed-sector
layer operator on the complete binary tree n = 2^h - 1 (heap order, root 0).

Operator.  M = (1/(n-1)) sum_e K_e, K_e = shared.kernels.edge_kernel(q,'mixed')
on the edge's two bits.  K_e is reversible w.r.t. d(b) = prod_i (q^2-1)^[b_i=0],
so Kt_e = D^1/2 K_e D^-1/2 is symmetric and H = sum_e (I - Kt_e) >= 0 has
spec(M) = 1 - spec(H)/(n-1).  Ground space (E=0): the product state
(x)u, u = (sqrt(q^2-1), 1)/q, and the all-ones basis state.  Target: the lowest
state orthogonal to both, E1 = mu_n; f1(b) = psi(b)/sqrt(pi(b)) - mean, unit
pi-norm; A1(v) = |f1(b_v)| E_pi|f1|, b_v = all ones except v.

Ansatz.  The target is invariant under every child-subtree swap, so every
height-k subtree carries the SAME basis: one isometry A[k][s, a, b, alpha]
per height (symmetric in a<->b), plus a root tensor C[s, a, b] that is
symmetric (sector 'S', fully swap-symmetric states) or antisymmetric (sector
'A': odd under the root swap, even under all others).  The two sectors are
exponentially near-degenerate (ED at n=15: E1-E2 = 1e-4, 5e-7, <1e-7 at
q=2,3,4), which is why a per-vertex TTN without the symmetry cannot separate
them.  Each subtree basis always contains the exact (x)u and all-ones subtree
states, so both ground states are exactly in the ansatz and the penalty
w*(P_u + P_1) is exact.

Sweep.  To update A[k]: centre moved down a root-to-leaf spine (Schmidt bases
of the complement, "U blocks", built from the current S and A root states),
two-site problem on the spine edge above a height-k node, lowest n_targets
local states, new A[k] = top eigenvectors of their summed lower reduced
density matrix, installed at every height-k copy; blocks and root re-solved.
Energies quoted are the exact energies of the resulting symmetric TTN state
(root solve), hence variational upper bounds within each sector.

E_pi|f1| by Monte Carlo over b ~ pi, using E_pi f1 = 0 exactly (mean
subtracted by contraction):  E|f1| = 2 E_pi[max(-f1, 0)] with f1 oriented so
f1(b_root) > 0.  The negative part lives on the pi-bulk and is bounded, so its
relative variance is O(1) (0.5-0.7 at n=15, vs 1/E|f1|^2 ~ 1e2-3e4 for the
naive |f1| estimator).

Reach (ttn_dmrg_tight.md).  E1 converges to ~1e-12 at chi 16-24 for every n
up to 255.  The amplitudes do not: f1(b_v) lives on the near-all-ones corner
and E|f1| on the pi-typical bulk, and BOTH are exponentially small tails of
psi's norm (weights ~1e-18 and ~1e-13 at n=63, q=2).  They are determined only
while those weights stay above the truncation floor; past it the corner
amplitude is invisible to the variational principle and comes out
chi-unstable and jitter-sensitive (`SymTTN.jitter`).  Trustworthy amplitudes:
n <= 31, all q.  q=2 n=63 is stable under perturbation (at tol=1e-12) but still
drifts by ~0.1 in ln A1 across chi 16-32.  Options tested and kept: `mix_q` (add
Q-gauge rows to basis selection: fixes f1(b_v) at low chi, not E|f1|) and
`tol` (block-Lanczos residual; 1e-12 needed for amplitude work).
"""

import os
import sys
import json
import time
import math
import argparse

import numpy as np
import scipy.sparse.linalg as sla

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared.kernels import edge_kernel  # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'ttn_dmrg')
W_PEN = 10.0      # ground-state penalty
W_ANTI = 50.0     # penalty on the wrong swap-parity sector inside Lanczos


# ----------------------------------------------------------------- the model
def q_alpha(gauge):
    """Exponent alpha of a Q gauge, x(S) = q^(-alpha|S|) c(S)."""
    if gauge.startswith('Qa'):
        return float(gauge[2:])
    return {'Q': 0.0, 'Qb': 1.0, 'Qh': 2.0}[gauge]


def model(q, gauge='psi'):
    """gauge 'psi': symmetric Kt = D^1/2 K D^-1/2 (Hermitian DMRG).
    gauge 'Q': Kc = (Tq x Tq) Kt (Tq x Tq)^-1, the dual-QSD coefficient
    transport (c = (x)Tq psi); non-symmetric, its transient-block Perron
    vector is the QSD Q itself, so truncation acts in Q's own norm.
    gauge 'Qb': the Q gauge rescaled by diag(1, 1/q) per site (x(S) =
    q^-|S| c(S)); keeps Q-readouts positive and makes the slow eigenvalue
    well-conditioned (see ttn_qsolve.py). 'Qh': diag(1, 1/q^2) (hole-weighted).
    'Qa<alpha>' (e.g. 'Qa0.5'): diag(1, q^-alpha), any real alpha."""
    K = np.array(edge_kernel(q, 'mixed'))
    d1 = np.array([q*q - 1.0, 1.0])
    d = np.kron(d1, d1)
    Ks = np.sqrt(d)[:, None]*K/np.sqrt(d)[None, :]
    assert np.allclose(Ks, Ks.T, atol=1e-14)
    Tq = np.array([[1.0, 0.0], [-1.0, 1.0]])@np.diag(1.0/np.sqrt(d1))
    if gauge != 'psi':       # rescaled Q gauges (ttn_qsolve.py): x = diag(1, q^-alpha) c
        Tq = np.diag([1.0, float(q)**-q_alpha(gauge)])@Tq
        T2 = np.kron(Tq, Tq)
        Ks = T2@Ks@np.linalg.inv(T2)
        Ks[np.abs(Ks) < 1e-15] = 0.0
    # operator-Schmidt form Ks = sum_m lam_m V_m (x) V_m
    R = Ks.reshape(2, 2, 2, 2).transpose(0, 2, 1, 3).reshape(4, 4)
    assert np.allclose(R, R.T, atol=1e-13)
    R = 0.5*(R + R.T)
    lam, vec = np.linalg.eigh(R)
    keep = np.abs(lam) > 1e-13
    lam = lam[keep]
    V = vec[:, keep].T.reshape(-1, 2, 2)
    assert np.allclose(sum(l*np.kron(v, v) for l, v in zip(lam, V)), Ks, atol=1e-13)
    hedge = (np.eye(4) - Ks).reshape(2, 2, 2, 2)      # [s,t,s',t']
    # 'u' = the product ground state's site vector: (x)u in psi gauge, which
    # Tq maps to (x)e0 (S = empty) in the Q gauge. e1: all-ones / S = V.
    u = np.sqrt(d1)/q if gauge == 'psi' else np.array([1.0, 0.0])
    # Q (dual-QSD) gauge: c = (x) Tq psi, f = psi/sqrt(d) = zeta-transform of c
    # (f(b) = sum_{S subset I(b)} c_S), so Tq = Zinv @ diag(1/sqrt(d1)).
    return dict(q=q, lam=lam, V=V, Ks=Ks, hedge=hedge, u=u, TtT=Tq.T@Tq,
                e1=np.array([0.0, 1.0]), herm=(gauge == 'psi'), gauge=gauge)


def link_op(Hb, Ob, mdl):
    """(2D x 2D) operator on (parent site s, block a): the block's own
    Hamiltonian plus the edge joining its top site to s."""
    D = Hb.shape[0]
    B = np.kron(np.eye(2), Hb) + np.eye(2*D)
    for l, V, O in zip(mdl['lam'], mdl['V'], Ob):
        B -= l*np.kron(V, O)
    return 0.5*(B + B.T) if mdl['herm'] else B


def _eigs_lowest_nonsym(mv, N, k, v0=None, tol=1e-12):
    """Lowest-real-part eigenpairs of a non-symmetric operator (real parts
    of the Ritz vectors). Dense for small N, ARPACK otherwise."""
    if N <= 600:
        I = np.eye(N)
        M = np.stack([mv(I[:, i]) for i in range(N)], 1)
        w, X = np.linalg.eig(M)
    else:
        L = sla.LinearOperator((N, N), matvec=mv, dtype=float)
        x0 = None if v0 is None else np.asarray(v0).reshape(N, -1)[:, 0]
        w, X = sla.eigs(L, k=min(k + 2, N - 2), which='SR', v0=x0, tol=tol,
                        ncv=min(N - 1, 40), maxiter=50000)
    o = np.argsort(w.real)[:k]
    w, X = w[o], X[:, o]
    Xr = np.empty((N, k))
    for i in range(k):
        x = X[:, i]
        x = x*np.exp(-1j*np.angle(x[np.argmax(np.abs(x))]))
        Xr[:, i] = x.real/np.linalg.norm(x.real)
    return w.real, Xr


def _eigsh_lowest(mv, N, k, v0=None, tol=1e-8, max_vecs=48, max_restart=300):
    """Lowest k eigenpairs of a symmetric operator given by mv (N x N).

    Small N: dense. Otherwise restarted BLOCK Lanczos (block size k, full
    reorthogonalisation, Rayleigh-Ritz, thick restart on the k lowest Ritz
    vectors). A block method is needed because the targets come in
    exponentially near-degenerate pairs (root-symmetric / root-antisymmetric),
    on which single-vector ARPACK stalls. v0: (N,) or (N, k) start block.
    Converged when every residual ||H x - theta x|| < tol."""
    if N <= 400:
        M = np.empty((N, N))
        I = np.eye(N)
        for i in range(N):
            M[:, i] = mv(I[:, i])
        M = 0.5*(M + M.T)
        w, X = np.linalg.eigh(M)
        return w[:k], X[:, :k]
    rng = np.random.default_rng(12345)
    X = np.zeros((N, k))
    if v0 is not None:
        v0 = np.asarray(v0).reshape(N, -1)
        X[:, :min(k, v0.shape[1])] = v0[:, :k]
    X += 1e-3*np.linalg.norm(X)/math.sqrt(N*k)*rng.standard_normal((N, k)) if np.any(X) \
        else rng.standard_normal((N, k))
    X, _ = np.linalg.qr(X)
    HX = np.stack([mv(X[:, i]) for i in range(k)], 1)
    nblk = max(2, max_vecs//k)
    for it in range(max_restart):
        Q, HQ = [X], [HX]
        for j in range(nblk - 1):
            W = HQ[-1].copy()
            for _ in range(2):
                for Qi in Q:
                    W -= Qi@(Qi.T@W)
            Wq, Rr = np.linalg.qr(W)
            keep = np.abs(np.diag(Rr)) > 1e-12*max(1.0, np.abs(Rr).max())
            if not keep.any():
                break
            Wq = Wq[:, keep]
            Q.append(Wq)
            HQ.append(np.stack([mv(Wq[:, i]) for i in range(Wq.shape[1])], 1))
        Qm, HQm = np.hstack(Q), np.hstack(HQ)
        T = Qm.T@HQm
        w, Y = np.linalg.eigh(0.5*(T + T.T))
        X, HX = Qm@Y[:, :k], HQm@Y[:, :k]
        res = np.linalg.norm(HX - X*w[:k], axis=0)
        if res.max() < tol:
            break
        X, Rq = np.linalg.qr(X)          # re-orthonormalise (keeps span)
        HX = HX@np.linalg.inv(Rq)
    return w[:k], X


def _orth_append(Q, v, tol=1e-10):
    if Q is not None and Q.shape[1]:
        v = v - Q@(Q.T@v)
        v = v - Q@(Q.T@v)
    nv = np.linalg.norm(v)
    if nv < tol:
        return Q
    v = v/nv
    return v[:, None] if Q is None else np.hstack([Q, v[:, None]])


# ------------------------------------------------------------------- the TTN
class SymTTN:

    def __init__(self, h, q, chi, chiU=None, n_targets=(1, 1), verbose=True, gauge='psi'):
        self.h, self.n, self.q = h, 2**h - 1, q
        self.chi = chi
        self.chiU = chiU or chi
        self.nS, self.nA = n_targets
        self.mdl = model(q, gauge)
        self.herm = self.mdl['herm']
        self.verbose = verbose
        self.A = [np.eye(2)]            # A[0]: leaf, identity
        self.C = {'S': None, 'A': None}
        self.E = {'S': None, 'A': None}
        self.log = []
        self.rho_floor = 1e-15   # eigh path (initialisation only)
        self.tol = 1e-8          # block-Lanczos residual tolerance
        self.mix_q = 0.0         # weight of the Q-gauge rows in basis selection
        self.svd_floor = 1e-28   # SVD path: keep squared singular values > floor * total

    # ---------------------------------------------------------------- blocks
    def build_blocks(self, k0=0):
        mdl = self.mdl
        if k0 == 0:
            self.Hb = [np.zeros((2, 2))]
            self.Ob = [mdl['V'].copy()]
            self.gb = [mdl['u'].copy()]
            self.eb = [mdl['e1'].copy()]
            self.Bm = [link_op(self.Hb[0], self.Ob[0], mdl)]
            self.Gq = [mdl['TtT']/np.linalg.norm(mdl['TtT'], 2)]
            k0 = 1
        del self.Hb[k0:], self.Ob[k0:], self.gb[k0:], self.eb[k0:], self.Bm[k0:]
        del self.Gq[k0:]
        for k in range(k0, len(self.A)):
            A = self.A[k]
            D, Dk = A.shape[1], A.shape[3]
            Y = (self.Bm[k - 1]@A.reshape(2*D, D*Dk)).reshape(2, D, D, Dk)
            Hb = 2.0*np.tensordot(A, Y, axes=([0, 1, 2], [0, 1, 2]))
            self.Hb.append(0.5*(Hb + Hb.T) if self.herm else Hb)
            self.Ob.append(np.einsum('mst,sabk,tabl->mkl', mdl['V'], A, A))
            g, e = self.gb[k - 1], self.eb[k - 1]
            self.gb.append(np.einsum('sabk,s,a,b->k', A, mdl['u'], g, g))
            self.eb.append(np.einsum('sabk,s,a,b->k', A, mdl['e1'], e, e))
            self.Bm.append(link_op(self.Hb[k], self.Ob[k], mdl))
            Gp = self.Gq[k - 1]
            G = np.einsum('sabk,st,ac,bd,tcdl->kl', A, mdl['TtT'], Gp, Gp, A,
                          optimize=True)
            G = 0.5*(G + G.T)
            self.Gq.append(G/max(np.linalg.norm(G, 2), 1e-300))

    # ------------------------------------------------------ basis selection
    def _new_isometry(self, rho, k, M=None):
        """Height-k isometry from a density matrix rho on (s, a, b), a,b in
        the height-(k-1) basis -- or, preferably, from M with rho = M^T M,
        via an SVD of M, which resolves rho-weights down to ~1e-30 instead of
        eigh's ~1e-16 (the slow mode's corner and bulk tails sit far below
        1e-16 in rho-weight at n >= 63). Always contains the exact (x)u and
        all-ones subtree states. Returns (A, discarded weight fraction)."""
        mdl = self.mdl
        D = self.gb[k - 1].shape[0]
        N = 2*D*D
        Ul = np.einsum('s,a,b->sab', mdl['u'], self.gb[k - 1], self.gb[k - 1]).ravel()
        El = np.einsum('s,a,b->sab', mdl['e1'], self.eb[k - 1], self.eb[k - 1]).ravel()
        Q = _orth_append(None, Ul)
        Q = _orth_append(Q, El)
        P = np.eye(N) - Q@Q.T
        # restrict to the a<->b symmetric subspace
        sw = np.arange(N).reshape(2, D, D).transpose(0, 2, 1).ravel()
        Psym = 0.5*(np.eye(N) + np.eye(N)[sw])
        if M is not None:
            _, sv, Vt = np.linalg.svd(M@P@Psym, full_matrices=False)
            w, X = sv**2, Vt.T
            tot = max(float(np.sum(M*M)), 1e-300)
            floor = self.svd_floor
        else:
            rp = P@Psym@rho@Psym@P
            rp = 0.5*(rp + rp.T)
            w, X = np.linalg.eigh(rp)
            w, X = w[::-1], X[:, ::-1]
            tot = max(np.trace(rho), 1e-300)
            floor = self.rho_floor
        nkeep = min(self.chi - Q.shape[1], int(np.sum(w > floor*tot)))
        disc = max(0.0, float(np.sum(w[nkeep:])))/tot
        for i in range(nkeep):
            Q = _orth_append(Q, Psym@X[:, i])
        return Q.reshape(2, D, D, -1), disc

    def init_level(self, k):
        """Initial height-k isometry: exact ground states + lowest states of
        the subtree Hamiltonian (free top boundary), symmetric sector."""
        D = self.gb[k - 1].shape[0]
        N = 2*D*D
        B = self.Bm[k - 1]

        def Hsub(x):
            X = x.reshape(2, D, D)
            Y = (B@X.reshape(2*D, D)).reshape(2, D, D)
            return (Y + Y.transpose(0, 2, 1)).ravel()
        if N <= 2500:
            M = np.stack([Hsub(c) for c in np.eye(N)], 1)
            sw = np.arange(N).reshape(2, D, D).transpose(0, 2, 1).ravel()
            Psym = 0.5*(np.eye(N) + np.eye(N)[sw])
            M = Psym@M@Psym + W_ANTI*(np.eye(N) - Psym)
            w, X = np.linalg.eigh(0.5*(M + M.T))
            # pseudo-rho favouring low energy
            nk = min(N, 3*self.chi)
            rho = (X[:, :nk]*np.exp(-np.arange(nk)*0.01))@X[:, :nk].T
        else:
            rho = np.eye(N)
        A, _ = self._new_isometry(rho, k)
        return A

    # ---------------------------------------------------------- root solve
    def root_solve(self, sector, nev, v0=None, left=False):
        mdl = self.mdl
        k = self.h - 2
        D = self.gb[k].shape[0]
        N = 2*D*D
        B = self.Bm[k].T if left else self.Bm[k]
        sgn = 1.0 if sector == 'S' else -1.0
        G = np.einsum('s,a,b->sab', mdl['u'], self.gb[k], self.gb[k]).ravel()
        E1 = np.einsum('s,a,b->sab', mdl['e1'], self.eb[k], self.eb[k]).ravel()

        def mv(x):
            X = x.reshape(2, D, D)
            Xs = 0.5*(X + sgn*X.transpose(0, 2, 1))
            Y = (B@Xs.reshape(2*D, D)).reshape(2, D, D)
            Y = Y + sgn*Y.transpose(0, 2, 1)
            y = Y.ravel() + W_ANTI*(x - Xs.ravel())
            xs = Xs.ravel()
            y += W_PEN*((G@xs)*G + (E1@xs)*E1)
            return y
        if not self.herm:
            mv = self._projected(mv, G, E1)
            w, X = _eigs_lowest_nonsym(mv, N, nev, v0=v0, tol=self.tol)
        else:
            w, X = _eigsh_lowest(mv, N, nev, v0=v0, tol=self.tol)
        Cs = [X[:, i].reshape(2, D, D) for i in range(nev)]
        return w, Cs

    def _root_v0(self, sector):
        Cs = self.C.get(sector)
        if not Cs:
            return None
        D = self.gb[self.h - 2].shape[0]
        if Cs[0].shape != (2, D, D):
            return None
        return np.stack([c.ravel() for c in Cs], 1)

    def solve_roots(self):
        self.E['S'], self.C['S'] = self.root_solve('S', self.nS, v0=self._root_v0('S'))
        if not self.herm:
            CL = getattr(self, 'CL', None)
            v0 = None
            if CL and CL[0].shape == self.C['S'][0].shape:
                v0 = np.stack([c.ravel() for c in CL], 1)
            self.EL, self.CL = self.root_solve('S', self.nS, v0=v0, left=True)
        if self.nA:
            self.E['A'], self.C['A'] = self.root_solve('A', self.nA, v0=self._root_v0('A'))
        else:
            self.E['A'], self.C['A'] = np.array([]), []

    def targets(self):
        if not self.herm:           # right and left root vectors (non-Hermitian)
            return [c/np.linalg.norm(c) for c in list(self.C['S']) + list(self.CL)]
        return list(self.C['S']) + list(self.C['A'])

    # --------------------------------------------------------- spine envs
    def spine_to(self, dstop):
        """Move the centre down the spine to depth dstop. Returns
        (X_d, BU, gU, eU) for depth dstop, X_d[u, s, c, a, t]."""
        mdl = self.mdl
        Ts = self.targets()
        X = np.stack(Ts, -1)[None]                 # (1, 2, Dc, Da, T)
        BU = np.zeros((2, 2))
        HU = np.zeros((1, 1))
        gU, eU = np.ones(1), np.ones(1)
        GU = np.ones((1, 1))
        for d in range(dstop):
            k = self.h - 1 - d                     # height of spine_d
            U, _, Dc, Da, T = X.shape
            M = X.reshape(U*2*Dc, Da*T)
            W, S, Vt = np.linalg.svd(M, full_matrices=False)
            keep = min(self.chiU, int(np.sum(S > 1e-14*S[0])))
            W, R = W[:, :keep], (S[:keep, None]*Vt[:keep]).reshape(keep, Da, T)
            W4 = W.reshape(U, 2, Dc, keep)
            Bc = self.Bm[k - 1]
            Y = (BU@W.reshape(U*2, Dc*keep)).reshape(U, 2, Dc, keep)
            Y += np.matmul(Bc, W.reshape(U, 2*Dc, keep)).reshape(U, 2, Dc, keep)
            HU = np.tensordot(W4, Y, axes=([0, 1, 2], [0, 1, 2]))
            if self.herm:
                HU = 0.5*(HU + HU.T)
            OU = np.einsum('mst,uscK,utcL->mKL', mdl['V'], W4, W4)
            gU = np.einsum('uscK,u,s,c->K', W4, gU, mdl['u'], self.gb[k - 1])
            eU = np.einsum('uscK,u,s,c->K', W4, eU, mdl['e1'], self.eb[k - 1])
            BU = np.kron(HU, np.eye(2)) + np.eye(2*keep)
            for l, V, O in zip(mdl['lam'], mdl['V'], OU):
                BU -= l*np.kron(O, V)
            if self.herm:
                BU = 0.5*(BU + BU.T)
            GU = np.einsum('uscK,uv,st,cd,vtdL->KL', W4, GU, mdl['TtT'],
                           self.Gq[k - 1], W4, optimize=True)
            GU = 0.5*(GU + GU.T)
            GU /= max(np.linalg.norm(GU, 2), 1e-300)
            X = np.einsum('uAt,scaA->uscat', R, self.A[k - 1])
        self.GU = GU
        return X, BU, gU, eU

    # ---------------------------------------------------- two-site update
    def update_level(self, kl):
        """Re-optimise A[kl] (kl >= 1) with the two-site problem on the spine
        edge (height kl+1 node, height kl node)."""
        mdl = self.mdl
        d = self.h - 2 - kl                       # depth of the upper node
        X, BU, gU, eU = self.spine_to(d)
        k = kl + 1
        U, _, Dc, _, T = X.shape
        Da = self.gb[kl - 1].shape[0]
        th0 = np.einsum('uscAt,xabA->uscxabt', X, self.A[kl])
        shape = (U, 2, Dc, 2, Da, Da)
        Nloc = int(np.prod(shape))
        Bc, Ba, hedge = self.Bm[k - 1], self.Bm[kl - 1], mdl['hedge']
        G = np.einsum('u,s,c,t,a,b->usctab', gU, mdl['u'], self.gb[k - 1],
                      mdl['u'], self.gb[kl - 1], self.gb[kl - 1]).ravel()
        E1 = np.einsum('u,s,c,t,a,b->usctab', eU, mdl['e1'], self.eb[k - 1],
                       mdl['e1'], self.eb[kl - 1], self.eb[kl - 1]).ravel()
        nG, nE = np.linalg.norm(G), np.linalg.norm(E1)

        def make_mv(BU, Bc, Ba, hedge):
            def mv(x):
                Xx = x.reshape(shape)
                Xs = 0.5*(Xx + Xx.transpose(0, 1, 2, 3, 5, 4))
                y = (BU@Xs.reshape(2*U, -1)).reshape(shape)
                y += np.matmul(Bc, Xs.reshape(U, 2*Dc, 2*Da*Da)).reshape(shape)
                y += np.einsum('stxy,uxcyab->usctab', hedge, Xs)
                y4 = np.matmul(Ba, Xs.reshape(U*2*Dc, 2*Da, Da)).reshape(shape)
                y += y4 + y4.transpose(0, 1, 2, 3, 5, 4)
                y = y.ravel() + W_ANTI*(x - Xs.ravel())
                xs = Xs.ravel()
                y += W_PEN*((G@xs)*G + (E1@xs)*E1)
                return y
            return mv
        mv = make_mv(BU, Bc, Ba, hedge)
        v0 = th0.reshape(Nloc, T)
        if not self.herm:
            nR = T//2
            mvR = self._projected(mv, G, E1)
            mvL = self._projected(make_mv(BU.T, Bc.T, Ba.T, hedge.transpose(2, 3, 0, 1)), G, E1)
            w, XR = _eigs_lowest_nonsym(mvR, Nloc, nR, v0=v0[:, :nR], tol=self.tol)
            _, XL = _eigs_lowest_nonsym(mvL, Nloc, nR, v0=v0[:, nR:], tol=self.tol)
            Xl = np.hstack([XR, XL])
        else:
            w, Xl = _eigsh_lowest(mv, Nloc, T, v0=v0, tol=self.tol)
        Mst = np.vstack([Xl[:, i].reshape(U*2*Dc, 2*Da*Da) for i in range(T)])
        if self.mix_q > 0:
            Mst = np.vstack([Mst/np.linalg.norm(Mst),
                             math.sqrt(self.mix_q)*self._q_rows(Xl, U, Dc, Da, kl)])
        Anew, disc = self._new_isometry(None, kl, M=Mst)
        self._install(kl, Anew)
        self.build_blocks(kl)
        self.solve_roots()
        return w, disc, (nG, nE)

    def _projected(self, mv, G, E1):
        """Q gauge: replace the penalty by the exact transient-block
        projection (1-Pi) H (1-Pi) + W_PEN Pi, Pi onto the (normalised) local
        images of S = empty and S = V. (mv's own penalty is cancelled.)"""
        Qb = None
        for v in (G, E1):
            if np.linalg.norm(v) > 1e-8:
                Qb = _orth_append(Qb, v)

        def pm(x):
            if Qb is None:
                return mv(x)
            xp = x - Qb@(Qb.T@x)
            y = mv(xp) - W_PEN*((G@xp)*G + (E1@xp)*E1)
            return y - Qb@(Qb.T@y) + W_PEN*(Qb@(Qb.T@x))
        return pm

    def _q_rows(self, Xl, U, Dc, Da, kl):
        """Rows whose Gram is the lower-block reduced density matrix of the
        Q-gauge state (x)Tq psi, mapped back to psi coordinates: for
        C = Lup^T X Glow^1/2 = sum s_i u_i y_i^T the kept directions are
        x_i ~ X^T Lup u_i (= G^-1/2 y_i, computed without any inverse),
        weighted s_i^2. Normalised to unit Frobenius norm."""
        mdl = self.mdl

        def sqrtm(G):
            w, V = np.linalg.eigh(G)
            return (V*np.sqrt(np.clip(w, 0, None)))@V.T
        Gup = np.kron(np.kron(self.GU, mdl['TtT']), self.Gq[kl])
        Glow = np.kron(np.kron(mdl['TtT'], self.Gq[kl - 1]), self.Gq[kl - 1])
        Lup, Llow = sqrtm(Gup), sqrtm(Glow)
        rows = []
        for i in range(Xl.shape[1]):
            X = Xl[:, i].reshape(U*2*Dc, 2*Da*Da)
            C = Lup@X@Llow
            Uc, sc, _ = np.linalg.svd(C, full_matrices=False)
            xs = (X.T@(Lup@Uc)).T                   # rows x_i
            nr = np.linalg.norm(xs, axis=1)
            ok = nr > 0
            w = sc**2/np.sum(sc**2)
            rows.append(np.sqrt(w[ok])[:, None]*xs[ok]/nr[ok, None])
        M = np.vstack(rows)
        return M/np.linalg.norm(M)

    def _install(self, kl, Anew):
        """Replace A[kl] and carry the parent tensor A[kl+1] over to the new
        child basis (overlap transform + polar re-isometrisation), so the
        levels above keep their meaning instead of seeing a rotated basis."""
        Aold = self.A[kl]
        self.A[kl] = Anew
        if kl + 1 > len(self.A) - 1:
            return
        D = Aold.shape[1]
        O = Aold.reshape(2*D*D, -1).T@Anew.reshape(2*D*D, -1)     # old x new
        Au = np.einsum('sabk,aA,bB->sABk', self.A[kl + 1], O, O)
        Dn = Anew.shape[3]
        M = Au.reshape(2*Dn*Dn, -1)
        W, _, Vt = np.linalg.svd(M, full_matrices=False)
        Au = (W@Vt).reshape(2, Dn, Dn, -1)
        self.A[kl + 1] = 0.5*(Au + Au.transpose(0, 2, 1, 3))

    # --------------------------------------------------------------- driver
    def initialise(self, A_init=None):
        self.A = [np.eye(2)]
        self.build_blocks(0)
        for k in range(1, self.h - 1):
            if A_init is not None and k < len(A_init):
                A = A_init[k]
                Dp = self.gb[k - 1].shape[0]
                if A.shape[1] != Dp:
                    A = None
            else:
                A = None
            self.A.append(A if A is not None else self.init_level(k))
            self.build_blocks(k)
        self.solve_roots()

    def sweep(self, order):
        out = []
        for kl in order:
            t0 = time.time()
            w, disc, _ = self.update_level(kl)
            out.append(dict(level=kl, dim=int(self.A[kl].shape[3]), disc=disc,
                            local=[float(x) for x in w],
                            ES=[float(x) for x in self.E['S']],
                            EA=[float(x) for x in self.E['A']],
                            t=time.time() - t0))
            if self.verbose:
                print(f'   upd A[{kl}] dim {self.A[kl].shape[3]:3d} disc {disc:.1e} '
                      f'local {w[0]:.10f}  ES {self.E["S"][0]:.12f}'
                      + (f'  EA {self.E["A"][0]:.12f}' if self.nA else '')
                      + f'  ({time.time()-t0:.1f}s)', flush=True)
        self.log += out
        return out

    # ------------------------------------------------------ amplitudes
    def _scaled(self):
        u = self.mdl['u']
        As = [np.diag(1.0/u)]
        for k in range(1, self.h - 1):
            As.append(self.A[k]/u[:, None, None, None])
        return As

    def f1_normalisation(self, C):
        mdl, k = self.mdl, self.h - 2
        n, q = self.n, self.q
        ov_u = float(np.einsum('sab,s,a,b->', C, mdl['u'], self.gb[k], self.gb[k]))
        psi1 = float(np.einsum('sab,s,a,b->', C, mdl['e1'], self.eb[k], self.eb[k]))
        eps = q**(-2.0*n)
        # U(b) = (x)u(b)/sqrt(1-eps) on b != all-ones;  g = psi/U
        mu = (ov_u - q**(-float(n))*psi1)/math.sqrt(1 - eps)
        Eg2 = float(np.sum(C*C)) - psi1**2
        sig = math.sqrt(Eg2 - mu*mu)
        return mu, sig, math.sqrt(1 - eps)

    def g_config(self, C, bits):
        """g(b) = psi(b)/U(b)*sqrt(1-eps) up to the sqrt(1-eps) factor
        (applied by caller), for a batch of configs bits (B, n) in heap order;
        returns (mantissa, log-scale)."""
        As = self._scaled()
        u = self.mdl['u']
        h = self.h
        B = bits.shape[0]
        # leaves: depth h-1, heap indices 2^(h-1)-1 .. 2^h-2
        lo = 2**(h - 1) - 1
        phi = As[0][bits[:, lo:2*lo + 1]]          # (B, nleaf, 2)
        logs = np.zeros(B)
        for k in range(1, h - 1):
            dpt = h - 1 - k
            lo = 2**dpt - 1
            s = bits[:, lo:2*lo + 1]               # (B, N)
            L, R = phi[:, 0::2], phi[:, 1::2]      # (B, N, Da)
            Ak = As[k]
            Da, Dk = Ak.shape[1], Ak.shape[3]
            Bn, Nn = L.shape[:2]
            T = (L.reshape(Bn*Nn, Da)@Ak.transpose(1, 0, 2, 3).reshape(Da, 2*Da*Dk))
            T = T.reshape(Bn*Nn, 2, Da*Dk)
            T = T[np.arange(Bn*Nn), s.ravel()].reshape(Bn*Nn, Da, Dk)
            out = np.matmul(R.reshape(Bn*Nn, 1, Da), T).reshape(Bn, Nn, Dk)
            mx = np.max(np.abs(out), axis=(1, 2))
            mx = np.where(mx > 0, mx, 1.0)
            phi = out/mx[:, None, None]
            # all nodes of a level share one per-sample scale e^logs, and a
            # parent multiplies two children: true = stored * e^(2 logs_prev)
            logs = 2.0*logs + np.log(mx)
        Cs = C/u[:, None, None]
        s = bits[:, 0]
        L, R = phi[:, 0], phi[:, 1]
        val = np.einsum('ra,rab,rb->r', L, Cs[s], R)
        return val, 2.0*logs

    def amplitudes(self, sector='S', idx=0):
        C = self.C[sector][idx]
        mu, sig, c = self.f1_normalisation(C)
        n = self.n
        res = {}
        for name, v in (('root', 0), ('leaf', n - 1)):
            b = np.ones((1, n), dtype=np.int64)
            b[0, v] = 0
            val, lg = self.g_config(C, b)
            g = val[0]*math.exp(lg[0])*c
            res[name] = (g - mu)/sig
        return res, mu, sig

    def mc_abs(self, nsamp, seed=0, chunk=2048):
        """Monte Carlo over b ~ pi. Keys (mean, s.e.):
          neg   2 max(-f_S, 0), f_S oriented with f_S(b_root) > 0: = E|f_S|
          abs   |f_S| (naive estimator, heavy-tailed; for comparison)
          sq    f_S^2 (pi-sampling misses the spike: NOT a usable check of
                E f^2 = 1 at large n; the exact value is 1 by construction)
          pair  2 max(-h, 0), h = f_S(b_leaf) f_S + f_A(b_leaf) f_A: the leaf
                amplitude when the root-antisymmetric partner is degenerate
                with the slow mode (E|h| -> A1_pair(leaf))."""
        CS = self.C['S'][0]
        muS, sigS, c = self.f1_normalisation(CS)
        ampS, _, _ = self.amplitudes('S', 0)
        sgn = 1.0 if ampS['root'] > 0 else -1.0
        haveA = bool(self.nA)
        if haveA:
            CA = self.C['A'][0]
            muA, sigA, _ = self.f1_normalisation(CA)
            ampA, _, _ = self.amplitudes('A', 0)
            aS, aA = ampS['leaf'], ampA['leaf']
        rng = np.random.default_rng(seed)
        p0 = (self.q**2 - 1.0)/self.q**2
        acc = {'neg': [], 'abs': [], 'sq': [], 'pair': []}
        done = 0
        while done < nsamp:
            B = min(chunk, nsamp - done)
            bits = (rng.random((B, self.n)) >= p0).astype(np.int64)
            bits = bits[bits.sum(1) < self.n]
            val, lg = self.g_config(CS, bits)
            with np.errstate(over='ignore'):
                fS = (val*np.exp(lg)*c - muS)/sigS
            f = sgn*fS
            acc['neg'].append(2*np.maximum(-f, 0))
            acc['abs'].append(np.abs(f))
            acc['sq'].append(f*f)
            if haveA:
                val, lg = self.g_config(CA, bits)
                with np.errstate(over='ignore'):
                    fA = (val*np.exp(lg)*c - muA)/sigA
                hh = aS*fS + aA*fA
                acc['pair'].append(2*np.maximum(-hh, 0))
            done += B
        out = {}
        for key, v in acc.items():
            if not v:
                continue
            v = np.concatenate(v)
            out[key] = (float(v.mean()), float(v.std(ddof=1)/math.sqrt(len(v))))
        out['N'] = int(sum(len(v) for v in acc['neg']))
        if haveA:
            out['fA_leaf'] = float(aA)
            out['fA_root'] = float(ampA['root'])
        return out

    def exact_abs(self, sector='S', idx=0, chunk=4096):
        """E_pi|f1| and E_pi f1^2 by full enumeration (n <= 23)."""
        C = self.C[sector][idx]
        mu, sig, c = self.f1_normalisation(C)
        n, q = self.n, self.q
        tot_abs = tot_sq = 0.0
        logw1 = math.log(q*q - 1.0)
        Z = None
        allb = np.arange(2**n - 1, dtype=np.int64)          # excludes all-ones
        for i0 in range(0, len(allb), chunk):
            idx_ = allb[i0:i0 + chunk]
            bits = (idx_[:, None] >> np.arange(n)[None, :]) & 1
            val, lg = self.g_config(C, bits)
            f = ((val*np.exp(lg))*c - mu)/sig
            w = np.exp((n - bits.sum(1))*logw1 - n*logw1)   # d(b)/(q^2-1)^n
            tot_abs += float(np.sum(w*np.abs(f)))
            tot_sq += float(np.sum(w*f*f))
        Z = ((q*q)**n - 1.0)/(q*q - 1.0)**n
        return tot_abs/Z, tot_sq/Z

    def jitter(self, rel=1e-12, seed=0):
        """Precision probe: perturb every level tensor by rel-sized noise,
        re-isometrise, run one down+up sweep, return the new amplitudes."""
        rng = np.random.default_rng(seed)
        for k in range(1, len(self.A)):
            A = self.A[k]
            X = A + rel*rng.standard_normal(A.shape)
            X = 0.5*(X + X.transpose(0, 2, 1, 3))
            W, _, Vt = np.linalg.svd(X.reshape(-1, A.shape[3]), full_matrices=False)
            self.A[k] = (W@Vt).reshape(A.shape)
        self.build_blocks(0)
        self.solve_roots()
        levels = list(range(1, self.h - 1))
        self.sweep(levels[::-1])
        self.sweep(levels[1:])
        amp, _, _ = self.amplitudes('S', 0)
        return amp, float(self.E['S'][0])

# ------------------------------------------------------------ exact check
def exact_ed(n, q, k=6):
    """Full 2^n Lanczos for the reference numbers (n <= 15). Returns E list
    and the symmetric slow psi (heap order, vertex i = axis i)."""
    mdl = model(q)
    Ks = mdl['Ks']
    E = [((v - 1)//2, v) for v in range(1, n)]
    N = 1 << n

    def mv(x):
        x = x.reshape((2,)*n)
        y = np.zeros_like(x)
        for a, b in E:
            t = np.moveaxis(x, (a, b), (0, 1)).reshape(4, -1)
            y += np.moveaxis((Ks@t).reshape((2, 2) + (2,)*(n - 2)), (0, 1), (a, b))
        return y.ravel()
    L = sla.LinearOperator((N, N), matvec=mv, dtype=float)
    w, V = sla.eigsh(L, k=k, which='LA', tol=1e-14, ncv=max(40, 2*k + 1))
    o = np.argsort(-w)
    return (n - 1) - w[o], V[:, o]


# ------------------------------------------------------------------ driver
def run_one(n, q, chi, chiU=None, n_targets=(1, 1), sweeps=6, mc=100000,
            A_init=None, cap=600.0, seed=1, verbose=True, jitter=0, mix_q=0.0,
            tol=1e-8, gauge='psi'):
    t0 = time.time()
    h = int(round(math.log2(n + 1)))
    assert 2**h - 1 == n
    tt = SymTTN(h, q, chi, chiU=chiU, n_targets=n_targets, verbose=verbose, gauge=gauge)
    tt.mix_q = mix_q
    tt.tol = tol
    tt.initialise(A_init)
    levels = list(range(1, h - 1))
    hist = [float(tt.E['S'][0])]
    status = 'ok'
    for sw in range(sweeps):
        nlog = len(tt.log)
        tt.sweep(levels[::-1])
        tt.sweep(levels[1:])
        hist.append(float(tt.E['S'][0]))
        if verbose:
            print(f'  sweep {sw}: ES {tt.E["S"]}  EA {tt.E["A"]}  t={time.time()-t0:.0f}s', flush=True)
        if len(hist) > 2 and abs(hist[-1] - hist[-2]) < 1e-12:
            break
        if time.time() - t0 > 0.6*cap:
            status = 'stopped_at_time'
            break
    if gauge == 'Q':
        return dict(n=n, q=q, chi=chi, gauge='Q', E_S=[float(x) for x in tt.E['S']],
                    E_hist=hist, dims=[int(a.shape[-1]) for a in tt.A], status=status,
                    max_disc=max([r['disc'] for r in tt.log[nlog:]] or [0.0]),
                    wall_s=time.time() - t0), tt
    amp, mu, sig = tt.amplitudes('S', 0)
    res = dict(n=n, q=q, chi=chi, chiU=tt.chiU, n_targets=list(n_targets),
               E_S=[float(x) for x in tt.E['S']], E_A=[float(x) for x in tt.E['A']],
               E_hist=hist, f1_root=float(amp['root']), f1_leaf=float(amp['leaf']),
               mean_g=mu, sigma_g=sig, dims=[int(a.shape[-1]) for a in tt.A],
               max_disc=max([r['disc'] for r in tt.log[nlog:]] or [0.0]),
               status=status)
    if n <= 15:
        ea, es = tt.exact_abs()
        res['E_abs_f1_exact'], res['E_f1sq_exact'] = ea, es
        res['ln_A1_root_exactabs'] = math.log(abs(amp['root'])*ea)
        res['ln_A1_leaf_exactabs'] = math.log(abs(amp['leaf'])*ea)
    if mc and time.time() - t0 < cap - 60:
        m = tt.mc_abs(mc, seed=seed)
        res['mc'] = m
        Eabs, se = m['neg']
        res['E_abs_f1'] = Eabs
        res['E_abs_f1_se'] = se
        res['ln_A1_root'] = math.log(abs(amp['root'])*Eabs)
        res['ln_A1_leaf'] = math.log(abs(amp['leaf'])*Eabs)
        if 'pair' in m:
            res['ln_A1_leaf_pair'] = math.log(m['pair'][0])
            res['ln_A1_leaf_pair_se'] = m['pair'][1]/m['pair'][0]
    js = []
    for j in range(jitter):
        if time.time() - t0 > cap - 60:
            break
        tt.verbose = False
        a, e = tt.jitter(seed=100 + j)
        js.append(dict(f1_root=float(a['root']), f1_leaf=float(a['leaf']), E_S=e))
    if js:
        res['jitter'] = js
    res['wall_s'] = time.time() - t0
    return res, tt


def _state_path(q, n, chi, tag):
    return os.path.join(RESULTS_DIR, f'state_q{q}_n{n}_chi{chi}_{tag}.npz')


def _single(args):
    """One (n, q, chi) run in this process; writes json + tensor state."""
    A_init = None
    if args.init and os.path.exists(args.init):
        z = np.load(args.init)
        A_init = [z[f'A{k}'] for k in range(len(z.files))]
    res, tt = run_one(args.n[0], args.q[0], args.chi[0], chiU=args.chiU,
                      n_targets=(args.nS, args.nA), sweeps=args.sweeps, mc=args.mc,
                      A_init=A_init, cap=args.cap, jitter=args.jitter, verbose=args.verbose,
                      mix_q=args.mix_q)
    res['init'] = args.init
    res['mix_q'] = args.mix_q
    tag = f't{args.nS}{args.nA}' + (f'_mq{args.mix_q:g}' if args.mix_q else '')
    np.savez(_state_path(args.q[0], args.n[0], args.chi[0], tag),
             **{f'A{k}': a for k, a in enumerate(tt.A)})
    fn = os.path.join(RESULTS_DIR, f'q{args.q[0]}_n{args.n[0]}_chi{args.chi[0]}_{tag}.json')
    with open(fn, 'w') as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ('E_hist', 'mc')}), flush=True)


def main():
    """Ladder driver: for each (q, n), run chi = --chi ... in turn, each as its
    own subprocess killed at --cap seconds (a killed run is recorded as
    skipped and ends that ladder), each warm-started from the previous chi.

      python ttn_dmrg.py --q 2 3 4 --n 63 127 255 --chi 8 16 24 --mc 200000 --jitter 1
    Set OMP/OPENBLAS threads per process when running several ladders at once."""
    import subprocess
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, nargs='+', default=[15])
    ap.add_argument('--q', type=int, nargs='+', default=[2])
    ap.add_argument('--chi', type=int, nargs='+', default=[8, 16])
    ap.add_argument('--chiU', type=int, default=None)
    ap.add_argument('--nS', type=int, default=1)
    ap.add_argument('--nA', type=int, default=1)
    ap.add_argument('--sweeps', type=int, default=6)
    ap.add_argument('--mc', type=int, default=200000)
    ap.add_argument('--jitter', type=int, default=1)
    ap.add_argument('--cap', type=float, default=600.0)
    ap.add_argument('--init', type=str, default=None)
    ap.add_argument('--mix_q', type=float, default=0.0,
                    help='weight of Q-gauge rows in basis selection (0 = psi only)')
    ap.add_argument('--single', action='store_true')
    ap.add_argument('--verbose', action='store_true')
    args = ap.parse_args()
    os.makedirs(RESULTS_DIR, exist_ok=True)
    if args.single:
        return _single(args)
    tag = f't{args.nS}{args.nA}' + (f'_mq{args.mix_q:g}' if args.mix_q else '')
    for q in args.q:
        for n in args.n:
            init = None
            for chi in args.chi:
                cmd = [sys.executable, os.path.abspath(__file__), '--single',
                       '--n', str(n), '--q', str(q), '--chi', str(chi),
                       '--nS', str(args.nS), '--nA', str(args.nA),
                       '--sweeps', str(args.sweeps), '--mc', str(args.mc),
                       '--jitter', str(args.jitter), '--cap', str(args.cap),
                       '--mix_q', str(args.mix_q)]
                if args.chiU:
                    cmd += ['--chiU', str(args.chiU)]
                if init:
                    cmd += ['--init', init]
                print(f'=== q={q} n={n} chi={chi}', flush=True)
                try:
                    subprocess.run(cmd, timeout=args.cap, check=True)
                except subprocess.TimeoutExpired:
                    print(f'SKIPPED q={q} n={n} chi={chi}: over the {args.cap:.0f}s cap', flush=True)
                    with open(os.path.join(RESULTS_DIR, f'q{q}_n{n}_chi{chi}_{tag}.json'), 'w') as fh:
                        json.dump(dict(q=q, n=n, chi=chi, status='skipped_over_cap'), fh)
                    break
                init = _state_path(q, n, chi, tag)


if __name__ == '__main__':
    main()
