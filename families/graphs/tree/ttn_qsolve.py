#!/usr/bin/env python3
"""
Native Q-gauge TTN solver for the quasi-stationary measure Q of the dual
(biased-voter) chain on the complete binary tree, plus the rank-1 amplitude
readout of ttn_qgauge.py on top of it. Write-up: ttn_qgauge_tight.md.

In the raw Q gauge (c = (x)Tq psi, site index = S-membership) the edge kernel
is column-stochastic: an edge whose ends disagree becomes both-in with
probability q^2/(q^2+1), both-out otherwise; S = empty and S = V are
absorbing, and the killed operator H_T = Pi_T H Pi_T has c_T = Zc Q as its
Perron right eigenvector at E1 = mu_n.

Solver (subclass of ttn_dmrg.SymTTN, whose psi-gauge path is unchanged):
1. Gauge 'Qb' (default): x(S) = q^-|S| c(S). There the edge kernel is
   invariant under complementing every site, so x(V minus S) = x(S) and
   Q(V minus S) = q^(n - 2|S|) Q(S) exactly; the slow eigenvalue's condition
   number |r||l|/|l.r| is 1.2-5 (q=3,4, n<=31), 28 (q=2, n=31). In the raw
   gauge it is ~1e5 at n=31 and the solver does not converge at n=63.
2. Exact absorbing states in every basis, including the spine complement
   ("U") bases, so the local projected operator is exactly W^T H_T W.
3. Targeting: every local and root eigenproblem returns the real Ritz pair
   nearest E_target (mu_n from a psi-gauge run), by Krylov-Schur with thick
   restarts (_krylov_schur) or dense eig for small problems.
4. The root-swap (S/A) pair is degenerate to <1e-12 at n=31; local problems
   split it into halves localised on either side, so every Ritz vector within
   cluster_tol of the nearest is kept for basis selection.
5. Basis rows: right eigenvector, left eigenvector (left_w), and optional
   tilted rows (tilts: reduced density matrix of (x)diag(1,tau) x via Gram
   matrices; tau = q, i.e. raw Q, fixes q=4 n=31 at chi=16).

Reach: validated at n=7,15,31 (all q). At n=63 E1 converges to 1e-12 but the
Q readouts are wrong (negative marginals): the readouts need Q on near-full
sets, which carry ~1e-12 of the Qb L2 norm at n=31 and below double
precision at n=63 (ttn_qgauge_tight.md).

CLI: one (n, q, chi) solve + readout per process, warm-started from a
psi-gauge state (results/ttn_dmrg/state_*.npz) or a previous qstate_*.npz.
"""

import os
import sys
import math
import json
import time
import argparse

import numpy as np
import scipy.linalg as sl
import scipy.sparse.linalg as sla

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from ttn_dmrg import SymTTN, run_one, _orth_append, W_PEN, W_ANTI, q_alpha  # noqa: E402
from ttn_qgauge import QGauge, ln_A1, tq  # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'ttn_qgauge')


def _krylov_schur(mv, N, target, v0=None, m=24, p=6, tol=1e-10, maxit=400, nret=1):
    """Real eigenpair of a non-symmetric operator nearest `target` by
    Krylov-Schur (thick-restarted Arnoldi keeping the p Ritz values nearest
    the target). Converges the nearest real Ritz pair; also returns the
    next nret-1 nearest real Ritz pairs as they stand. Returns (thetas,
    X (N, <=nret), residual of the nearest, n_matvec)."""
    rng = np.random.default_rng(7)
    V = np.zeros((N, m + 1))
    H = np.zeros((m + 1, m))
    v = np.asarray(v0, float).ravel().copy() if v0 is not None else rng.standard_normal(N)
    if not np.linalg.norm(v) > 0:
        v = rng.standard_normal(N)
    V[:, 0] = v/np.linalg.norm(v)
    k, nmv = 0, 0

    def dist(lam):
        d = np.abs(lam - target)
        return np.where(lam.real < W_PEN/2, d, d + 1e3)
    for it in range(maxit):
        for j in range(k, m):
            w = mv(V[:, j])
            nmv += 1
            Vj = V[:, :j + 1]
            h = Vj.T@w
            w -= Vj@h
            h2 = Vj.T@w
            w -= Vj@h2
            H[:j + 1, j] += h + h2
            beta = np.linalg.norm(w)
            if beta < 1e-13*max(1.0, np.abs(H[:j + 1, j]).max()):
                w = rng.standard_normal(N)
                for _ in range(2):
                    w -= Vj@(Vj.T@w)
                beta_v = 0.0
                w /= np.linalg.norm(w)
            else:
                beta_v = beta
                w /= beta
            H[j + 1, j] = beta_v
            V[:, j + 1] = w
        Hm = H[:m, :m]
        lam = np.linalg.eigvals(Hm)
        dd = np.sort(dist(lam))
        dp = dd[min(p, m - 4) - 1]
        Tm, Z, sdim = sl.schur(Hm, output='real',
                               sort=lambda re, im: dist(np.array([re + 1j*im]))[0] <= dp*(1 + 1e-12))
        sdim = max(1, min(sdim, m - 3))
        b = H[m, :m]@Z
        ev, Y = np.linalg.eig(Tm[:sdim, :sdim])
        real = np.abs(ev.imag) <= 1e-8*np.maximum(1.0, np.abs(ev.real))
        order = np.argsort(dist(ev) + np.where(real, 0.0, 1e6))[:nret]
        order = [j for j in order if real[j]] or [int(order[0])]
        ths, ys = [], []
        for j in order:
            y = np.real(Y[:, j])
            ys.append(y/np.linalg.norm(y))
            ths.append(float(ev[j].real))
        res = abs(float(b[:sdim]@ys[0]))
        if res < tol*max(1.0, abs(ths[0])) or it == maxit - 1:
            X = V[:, :m]@(Z[:, :sdim]@np.stack(ys, 1))
            return np.array(ths), X/np.linalg.norm(X, axis=0), res, nmv
        k = sdim
        V[:, :k] = V[:, :m]@Z[:, :k]
        V[:, k] = V[:, m]
        V[:, k + 1:] = 0.0
        Hn = np.zeros_like(H)
        Hn[:k, :k] = Tm[:k, :k]
        Hn[k, :k] = b[:k]
        H = Hn


def _eig_target(mv, N, k, target, v0=None, tol=1e-12, dense_max=1200, maxit=400):
    """Real right eigenpairs of a non-symmetric operator nearest `target`
    (lowest real part if target is None), discarding the penalty modes
    (|w| >= W_PEN/2). Returns (w (k,), X (N, k)) with real unit columns."""
    if N > dense_max and target is not None:
        x0 = None if v0 is None else np.asarray(v0).reshape(N, -1)[:, 0]
        th, X, res, nmv = _krylov_schur(mv, N, target, v0=x0, tol=tol, nret=k, maxit=maxit)
        _eig_target.last = dict(res=res, nmv=nmv)
        return th, X
    if N <= dense_max:
        I = np.eye(N)
        M = np.stack([mv(I[:, i]) for i in range(N)], 1)
        w, X = np.linalg.eig(M)
    else:
        L = sla.LinearOperator((N, N), matvec=mv, dtype=float)
        x0 = None if v0 is None else np.asarray(v0).reshape(N, -1)[:, 0]
        nev = min(max(k + 4, 6), N - 2)
        w, X = sla.eigs(L, k=nev, which='SR', v0=x0, tol=tol,
                        ncv=min(N - 1, max(2*nev + 1, 40)), maxiter=50000)
    ok = (np.abs(w.imag) <= 1e-7*np.maximum(1.0, np.abs(w.real))) & (w.real < W_PEN/2)
    if not ok.any():
        ok = w.real < W_PEN/2
    idx = np.where(ok)[0]
    key = w.real[idx] if target is None else np.abs(w.real[idx] - target)
    o = idx[np.argsort(key)][:k]
    Xr = np.empty((N, len(o)))
    for i, j in enumerate(o):
        x = X[:, j]
        x = x*np.exp(-1j*np.angle(x[np.argmax(np.abs(x))]))
        Xr[:, i] = x.real/np.linalg.norm(x.real)
    return w.real[o], Xr


class QTTN(SymTTN):

    def __init__(self, h, q, chi, chiU=None, verbose=False, E_target=None, left_w=0.0,
                 gauge='Qb'):
        super().__init__(h, q, chi, chiU=chiU, n_targets=(1, 0), verbose=verbose, gauge=gauge)
        self.E_target = E_target
        self.left_w = left_w
        self.CL = None
        self.force_site = []      # extra product states forced into every basis
        self.tilts = []           # (tau, weight): basis rows from (x)diag(1,tau) x
        self.deadline = float('inf')
        self.ks_maxit = 400       # Krylov-Schur restarts per local problem
        self.hit_deadline = False
        self.fb = []
        self.n_cluster = 2        # Ritz pairs requested per local problem
        self.cluster_tol = 0.02   # keep those within this of the nearest

    # ------------------------------------------------------------ roots
    def root_solve(self, sector, nev, v0=None, left=False):
        mdl = self.mdl
        k = self.h - 2
        D = self.gb[k].shape[0]
        N = 2*D*D
        B = self.Bm[k].T if left else self.Bm[k]
        G = np.einsum('s,a,b->sab', mdl['u'], self.gb[k], self.gb[k]).ravel()
        E1 = np.einsum('s,a,b->sab', mdl['e1'], self.eb[k], self.eb[k]).ravel()

        def mv(x):
            X = x.reshape(2, D, D)
            Xs = 0.5*(X + X.transpose(0, 2, 1))
            Y = (B@Xs.reshape(2*D, D)).reshape(2, D, D)
            Y = Y + Y.transpose(0, 2, 1)
            y = Y.ravel() + W_ANTI*(x - Xs.ravel())
            xs = Xs.ravel()
            y += W_PEN*((G@xs)*G + (E1@xs)*E1)
            return y
        mv = self._projected(mv, G, E1)
        w, X = _eig_target(mv, N, nev, self.E_target, v0=v0, tol=self.tol)
        return w, [X[:, i].reshape(2, D, D) for i in range(len(w))]

    def solve_roots(self):
        self.E['S'], self.C['S'] = self.root_solve('S', 1, v0=self._root_v0('S'))
        # orient Q positive (total mass > 0)
        k = self.h - 2
        s = np.array([1.0, 1.0])
        sig = self._sum_vec(k)
        tot = float(np.einsum('sab,s,a,b->', self.C['S'][0], s, sig, sig))
        if tot < 0:
            self.C['S'] = [-c for c in self.C['S']]
        if self.left_w > 0:
            v0 = None
            if self.CL is not None and self.CL[0].shape == self.C['S'][0].shape:
                v0 = self.CL[0].ravel()
            self.EL, self.CL = self.root_solve('S', 1, v0=v0, left=True)
        self.E['A'], self.C['A'] = np.array([]), []

    def _sum_vec(self, k):
        """Coordinates of the all-ones (sum) functional on the height-k basis."""
        s = np.array([1.0, 1.0])
        sig = s
        for j in range(1, k + 1):
            sig = np.einsum('sabk,s,a,b->k', self.A[j], s, sig, sig)
        return sig

    def sweep(self, order):
        """SymTTN.sweep, but level updates stop once time.time() > deadline."""
        out = []
        for kl in order:
            if time.time() > self.deadline:
                self.hit_deadline = True
                break
            out += super().sweep([kl])
        return out

    def build_blocks(self, k0=0):
        super().build_blocks(k0)
        self.fb = [self._normalise_chain(v) for v in self.force_site]
        # Gram matrices of every subtree basis in each tilted metric
        self.Gt = []
        for tau, _ in self.tilts:
            d2 = np.diag([1.0, tau*tau])
            G = [d2/np.linalg.norm(d2, 2)]
            for k in range(1, len(self.A)):
                A = self.A[k]
                Gk = np.einsum('sabk,st,ac,bd,tcdl->kl', A, d2, G[-1], G[-1], A, optimize=True)
                Gk = 0.5*(Gk + Gk.T)
                G.append(Gk/max(np.linalg.norm(Gk, 2), 1e-300))
            self.Gt.append(G)

    def _tilt_rows(self, x, U, Dc, Da, kl, i, tau):
        """Rows whose Gram is the lower-block reduced density matrix of the
        tilted state (x)diag(1, tau) x (as SymTTN._q_rows: C = Lup X Llow =
        sum s_j u_j y_j^T, kept directions X^T Lup u_j, weights s_j^2), unit
        Frobenius norm."""
        def sqrtm(G):
            w, V = np.linalg.eigh(G)
            return (V*np.sqrt(np.clip(w, 0, None)))@V.T
        d2 = np.diag([1.0, tau*tau])
        GU = self.GUt[i] if U > 1 else np.ones((1, 1))
        Lup = sqrtm(np.kron(np.kron(GU, d2), self.Gt[i][kl]))
        Llow = sqrtm(np.kron(np.kron(d2, self.Gt[i][kl - 1]), self.Gt[i][kl - 1]))
        X = x.reshape(U*2*Dc, 2*Da*Da)
        Uc, sc, _ = np.linalg.svd(Lup@X@Llow, full_matrices=False)
        xs = (X.T@(Lup@Uc)).T
        nr = np.linalg.norm(xs, axis=1)
        ok = nr > 0
        w = sc**2/np.sum(sc**2)
        M = np.sqrt(w[ok])[:, None]*xs[ok]/nr[ok, None]
        return M/np.linalg.norm(M)

    def _normalise_chain(self, v):
        """Unit-normalised coordinates of the product state (x)v on every
        height-k basis (norm < 1 means it is not exactly in the basis)."""
        vn = v/np.linalg.norm(v)
        f = [vn.copy()]
        for k in range(1, len(self.A)):
            f.append(np.einsum('sabk,s,a,b->k', self.A[k], vn, f[-1], f[-1]))
        return f

    def _new_isometry(self, rho, k, M=None):
        """SymTTN._new_isometry (SVD path) with the force_site product states
        added to the exact (x)e0, (x)e1 subtree states."""
        mdl = self.mdl
        D = self.gb[k - 1].shape[0]
        N = 2*D*D
        Q = _orth_append(None, np.einsum('s,a,b->sab', mdl['u'], self.gb[k - 1],
                                         self.gb[k - 1]).ravel())
        Q = _orth_append(Q, np.einsum('s,a,b->sab', mdl['e1'], self.eb[k - 1],
                                      self.eb[k - 1]).ravel())
        for v, fb in zip(self.force_site, self.fb):
            vn = v/np.linalg.norm(v)
            Q = _orth_append(Q, np.einsum('s,a,b->sab', vn, fb[k - 1], fb[k - 1]).ravel(),
                             tol=1e-8)
        sw = np.arange(N).reshape(2, D, D).transpose(0, 2, 1).ravel()
        Mp = 0.5*(M + M[:, sw])
        Mp = Mp - (Mp@Q)@Q.T
        _, sv, Vt = np.linalg.svd(Mp, full_matrices=False)
        w, X = sv**2, Vt.T
        tot = max(float(np.sum(M*M)), 1e-300)
        nkeep = min(self.chi - Q.shape[1], int(np.sum(w > self.svd_floor*tot)))
        disc = max(0.0, float(np.sum(w[nkeep:])))/tot
        for i in range(nkeep):
            Q = _orth_append(Q, 0.5*(X[:, i] + X[sw, i]))
        return Q.reshape(2, D, D, -1), disc

    def targets(self):
        Ts = [self.C['S'][0]/np.linalg.norm(self.C['S'][0])]
        if self.left_w > 0 and self.CL is not None:
            Ts.append(math.sqrt(self.left_w)*self.CL[0]/np.linalg.norm(self.CL[0]))
        return Ts

    # --------------------------------------------------------- spine envs
    def spine_to(self, dstop):
        """As SymTTN.spine_to, but each complement basis is forced to contain
        the complement's exact all-out (gU) and all-in (eU) states."""
        mdl = self.mdl
        X = np.stack(self.targets(), -1)[None]
        BU = np.zeros((2, 2))
        gU, eU = np.ones(1), np.ones(1)
        fU = [np.ones(1) for _ in self.force_site]
        GUt = [np.ones((1, 1)) for _ in self.tilts]
        self.U_absorb_norms = []
        for d in range(dstop):
            k = self.h - 1 - d
            U, _, Dc, Da, T = X.shape
            M = X.reshape(U*2*Dc, Da*T)
            gv = np.einsum('u,s,c->usc', gU, mdl['u'], self.gb[k - 1]).ravel()
            ev = np.einsum('u,s,c->usc', eU, mdl['e1'], self.eb[k - 1]).ravel()
            fv = [np.einsum('u,s,c->usc', f, v, fb[k - 1]).ravel()
                  for f, v, fb in zip(fU, self.force_site, self.fb)]
            Qb = _orth_append(None, gv)
            Qb = _orth_append(Qb, ev)
            for v in fv:
                Qb = _orth_append(Qb, v/np.linalg.norm(v), tol=1e-8)
            Mp = M - Qb@(Qb.T@M)
            W, S, _ = np.linalg.svd(Mp, full_matrices=False)
            nk = min(self.chiU - Qb.shape[1], int(np.sum(S > 1e-14*max(S[0], 1e-300))))
            W = np.hstack([Qb, W[:, :max(nk, 0)]])
            keep = W.shape[1]
            R = (W.T@M).reshape(keep, Da, T)
            W4 = W.reshape(U, 2, Dc, keep)
            Bc = self.Bm[k - 1]
            Y = (BU@W.reshape(U*2, Dc*keep)).reshape(U, 2, Dc, keep)
            Y += np.matmul(Bc, W.reshape(U, 2*Dc, keep)).reshape(U, 2, Dc, keep)
            HU = np.tensordot(W4, Y, axes=([0, 1, 2], [0, 1, 2]))
            OU = np.einsum('mst,uscK,utcL->mKL', mdl['V'], W4, W4)
            gU = W.T@gv
            eU = W.T@ev
            fU = [W.T@(v/np.linalg.norm(v)) for v in fv]
            self.U_absorb_norms.append((float(np.linalg.norm(gU)), float(np.linalg.norm(eU))))
            BU = np.kron(HU, np.eye(2)) + np.eye(2*keep)
            for l, V, O in zip(mdl['lam'], mdl['V'], OU):
                BU -= l*np.kron(O, V)
            for i, (tau, _) in enumerate(self.tilts):
                G = np.einsum('uscK,uv,st,cd,vtdL->KL', W4, GUt[i], np.diag([1.0, tau*tau]),
                              self.Gt[i][k - 1], W4, optimize=True)
                G = 0.5*(G + G.T)
                GUt[i] = G/max(np.linalg.norm(G, 2), 1e-300)
            self.GUt = GUt
            X = np.einsum('uAt,scaA->uscat', R, self.A[k - 1])
        return X, BU, gU, eU

    # ---------------------------------------------------- two-site update
    def update_level(self, kl):
        mdl = self.mdl
        d = self.h - 2 - kl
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
        v0 = th0.reshape(Nloc, T)
        mvR = self._projected(make_mv(BU, Bc, Ba, hedge), G, E1)
        # the root-swap (S/A) pair is degenerate to <1e-12 at n >= 31, and the
        # local problem splits it artificially into halves localised on either
        # side; keep every Ritz vector of the near-target cluster so the new
        # basis carries the mode wherever the local solver put it
        nc = self.n_cluster
        w, XR = _eig_target(mvR, Nloc, nc, self.E_target, v0=v0[:, 0], tol=self.tol,
                            maxit=self.ks_maxit)
        sel = [i for i in range(len(w)) if abs(w[i] - w[0]) < self.cluster_tol]
        rows = [XR[:, i].reshape(U*2*Dc, 2*Da*Da) for i in sel]
        if self.left_w > 0:
            mvL = self._projected(make_mv(BU.T, Bc.T, Ba.T, hedge.transpose(2, 3, 0, 1)), G, E1)
            wl, XL = _eig_target(mvL, Nloc, nc, self.E_target,
                                 v0=v0[:, 1] if T > 1 else None, tol=self.tol, maxit=self.ks_maxit)
            sel = [i for i in range(len(wl)) if abs(wl[i] - wl[0]) < self.cluster_tol]
            rows += [math.sqrt(self.left_w)*XL[:, i].reshape(U*2*Dc, 2*Da*Da) for i in sel]
        for i, (tau, wt) in enumerate(self.tilts):
            rows.append(math.sqrt(wt)*self._tilt_rows(XR[:, 0], U, Dc, Da, kl, i, tau))
        self.cluster_sizes = getattr(self, 'cluster_sizes', []) + [len(rows)]
        Anew, disc = self._new_isometry(None, kl, M=np.vstack(rows))
        self._install(kl, Anew)
        self.build_blocks(kl)
        self.solve_roots()
        self.local_E = float(w[0])
        return w, disc, (float(np.linalg.norm(G)), float(np.linalg.norm(E1)))


# ------------------------------------------------------------------ driver
def psi_reference(n, q, chi=16, cap=200.0):
    """Psi-gauge run: E1 (to ~1e-11) and the warm-start tensors."""
    res, tp = run_one(n, q, chi, sweeps=6, mc=0, verbose=False, tol=1e-10, cap=cap,
                      n_targets=(1, 0))
    return float(res['E_S'][0]), tp


def site_map(q, gauge):
    """psi coordinates -> TTN coordinates of the given Q gauge."""
    T = tq(q)
    return np.diag([1.0, float(q)**-q_alpha(gauge)])@T


def psi_to_gauge(tt, gauge='Qb'):
    """Exact re-gauging of a psi-gauge SymTTN's isometries (as ttn_qgauge.
    psi_to_Q_tensors, with the site map of `gauge`); used as a warm start."""
    T = site_map(tt.q, gauge)
    A_new, R = [np.eye(2)], T.copy()
    for k in range(1, tt.h - 1):
        M = np.einsum('st,xa,yb,tabk->sxyk', T, R, R, tt.A[k])
        D = M.shape[1]
        Qm, Rm = np.linalg.qr(M.reshape(2*D*D, -1))
        Qm = Qm.reshape(2, D, D, -1)
        A_new.append(0.5*(Qm + Qm.transpose(0, 2, 1, 3)))
        R = Rm
    return A_new


def kappa(tt):
    """Eigenvalue condition number |r||l|/|l.r| from the root right and left
    vectors (both in the same orthonormal TTN basis)."""
    if tt.CL is None:
        return float('nan')
    r, l = tt.C['S'][0].ravel(), tt.CL[0].ravel()
    return float(np.linalg.norm(r)*np.linalg.norm(l)/abs(r@l))


def solve(n, q, chi, E_target, A_init, sweeps=8, tol=1e-10, cap=600.0, left_w=0.0,
          verbose=False, t0=None, gauge='Qb'):
    t0 = t0 or time.time()
    h = int(round(math.log2(n + 1)))
    tt = QTTN(h, q, chi, verbose=verbose, E_target=E_target, left_w=left_w, gauge=gauge)
    tt.tol = tol
    tt.initialise(A_init)
    levels = list(range(1, h - 1))
    hist = [float(tt.E['S'][0])]
    status = 'ok'
    for sw in range(sweeps):
        tt.sweep(levels[::-1])
        tt.sweep(levels[1:])
        hist.append(float(tt.E['S'][0]))
        if verbose:
            print(f'  sweep {sw}: E {hist[-1]:.12f} dE_target {hist[-1]-E_target:+.2e} '
                  f'dims {[a.shape[-1] for a in tt.A]} t={time.time()-t0:.0f}s', flush=True)
        if len(hist) > 2 and abs(hist[-1] - hist[-2]) < 1e-12:
            break
        if time.time() - t0 > 0.55*cap:
            status = 'stopped_at_time'
            break
    return tt, hist, status


def depth_marginals(qg):
    """Q(v notin S) for one vertex per depth (swap symmetry: all equal)."""
    n, h = qg.n, qg.tt.h
    one, out = [1.0, 1.0], [1.0, 0.0]
    res = []
    for dpt in range(h):
        v = 2**dpt - 1
        vecs = [one]*n
        vecs[v] = out
        res.append(qg.Qfix(vecs))
    return res


def size_hist(tt, C=None, root_out=False):
    """X(k) = sum_{|S|=k} x(S) for the TTN state (root tensor C), carrying the
    degree index through the contraction (per-level max-normalised). Returns
    (signed mantissas over k = 0..n, log scale): X(k) = m[k] exp(lg).
    In gauge alpha, h(k) = sum_{|S|=k} Q(S) = q^(alpha k) X(k) up to one
    overall constant. root_out: only S with the root not in S."""
    C = tt.C['S'][0] if C is None else C
    P = np.eye(2)                                   # leaf basis t -> degree t
    lg = 0.0
    for k in range(1, tt.h - 1):
        A = tt.A[k]
        m = P.shape[1]
        R = np.zeros((P.shape[0], P.shape[0], 2*m - 1))
        for d1 in range(m):
            R[:, :, d1:d1 + m] += P[:, d1][:, None, None]*P[None, :, :]
        out = np.zeros((A.shape[3], 2*m))
        out[:, :2*m - 1] += np.einsum('abk,abd->kd', A[0], R, optimize=True)
        out[:, 1:] += np.einsum('abk,abd->kd', A[1], R, optimize=True)
        sc = np.abs(out).max()
        P, lg = out/sc, 2*lg + math.log(sc)
    m = P.shape[1]
    R = np.zeros((P.shape[0], P.shape[0], 2*m - 1))
    for d1 in range(m):
        R[:, :, d1:d1 + m] += P[:, d1][:, None, None]*P[None, :, :]
    out = np.zeros(2*m)
    out[:2*m - 1] += np.einsum('ab,abd->d', C[0], R)
    if not root_out:
        out[1:] += np.einsum('ab,abd->d', C[1], R)
    sc = np.abs(out).max()
    return out/sc, 2*lg + math.log(sc)


def hist_record(tt):
    """ln|X(k)| + alpha k ln q (= ln h(k) + const) and signs, all S and root-out."""
    a, q = q_alpha(tt.mdl['gauge']), tt.q
    rec = {}
    for name, ro in (('h', False), ('g', True)):
        m, lg = size_hist(tt, root_out=ro)
        with np.errstate(divide='ignore'):
            lm = np.log(np.abs(m)) + lg
        rec['ln' + name] = [float(v) + a*k*math.log(q) if np.isfinite(v) else None
                            for k, v in enumerate(lm)]
        rec['lnX' + name] = [float(v) if np.isfinite(v) else None for v in lm]
        rec['sign_' + name] = [int(np.sign(v)) for v in m]
    return rec


def readout(tt, nsamp=200000, seed=1):
    qg = QGauge(tt)
    out = qg.diagnostics()
    out.pop('basis_check', None)
    out['depth_Q_out'] = depth_marginals(qg)
    out['min_marginal'] = float(min(min(x, 1 - x) for x in out['depth_Q_out']))
    out['m_n'] = qg.m_n()
    out.update(hist_record(tt))
    if nsamp <= 0:
        return out
    th = qg.theta(nsamp, seed=seed)
    out.update(th)
    for name in ('root', 'leaf'):
        la, lN2 = ln_A1(qg, out['Q_%s_out' % name], out['m_n'], th['theta'])
        out['ln_A1_%s' % name] = la
    out['lnN2'] = lN2
    # ln A1(root) up to phi0 corrections: ln(2 theta) + ln Q(root out) - ln m_n
    out['ln_A1_root_simple'] = (math.log(2*th['theta']) + math.log(out['Q_root_out'])
                                - math.log(out['m_n'])) if th['theta'] > 0 and out['m_n'] > 0 \
        and out['Q_root_out'] > 0 else float('nan')
    return out


class _PsiState:
    def __init__(self, A, q):
        self.A, self.q, self.h = A, q, len(A) + 1


def regauge(A, M):
    """Isometries of the state (x)M applied to the TTN state with isometries A
    (re-isometrised bottom-up by QR, R carried up)."""
    A_new, R = [np.eye(2)], M.copy()
    for k in range(1, len(A)):
        X = np.einsum('st,xa,yb,tabk->sxyk', M, R, R, A[k])
        D = X.shape[1]
        Qm, Rm = np.linalg.qr(X.reshape(2*D*D, -1))
        Qm = Qm.reshape(2, D, D, -1)
        A_new.append(0.5*(Qm + Qm.transpose(0, 2, 1, 3)))
        R = Rm
    return A_new


def load_init(path, q, gauge, init_gauge=None):
    """Warm-start isometries from an .npz: a psi-gauge SymTTN state written by
    ttn_dmrg.py (state_*.npz, re-gauged exactly) or a state written here
    (qstate_*.npz, used as is)."""
    z = np.load(path)
    A = [z[f'A{k}'] for k in range(len([f for f in z.files if f.startswith('A')]))]
    if os.path.basename(path).startswith('qstate_'):
        if init_gauge and init_gauge != gauge:
            return regauge(A, np.diag([1.0, float(q)**(q_alpha(init_gauge) - q_alpha(gauge))]))
        return A
    return psi_to_gauge(_PsiState(A, q), gauge)


def state_path(q, n, chi, tag=''):
    return os.path.join(RESULTS_DIR, f'qstate_q{q}_n{n}_chi{chi}{tag}.npz')


def run_single(n, q, chi, E_target, init, nsamp=200000, cap=580.0, left_w=1.0, sweeps=8,
               verbose=False, tag='', gauge='Qb', force=(), psi_chi=16, tilts=(), tol=1e-10,
               ks_maxit=400, init_gauge=None):
    """One (n, q, chi) Q-gauge solve + readout, warm-started from `init`
    (an .npz; None -> psi-gauge run at psi_chi here). Writes JSON + state."""
    t0 = time.time()
    os.makedirs(RESULTS_DIR, exist_ok=True)
    if init is None:
        E_ref, tp = psi_reference(n, q, chi=psi_chi, cap=cap/4)
        A_init = psi_to_gauge(tp, gauge)
        E_target = E_target or E_ref
    else:
        A_init = load_init(init, q, gauge, init_gauge)
    t_init = time.time() - t0
    h = int(round(math.log2(n + 1)))
    tt = QTTN(h, q, chi, verbose=verbose, E_target=E_target, left_w=left_w, gauge=gauge)
    tt.force_site = [np.array([1.0, {'sum': float(q), 'hole': 1.0/q}[f]]) for f in force]
    tt.tilts = [(float(t), float(w)) for t, w in tilts]
    tt.tol = tol
    tt.ks_maxit = ks_maxit
    tt.deadline = t0 + 0.6*cap
    tt.initialise(A_init)
    levels = list(range(1, h - 1))
    hist = [float(tt.E['S'][0])]
    status = 'ok'
    for sw in range(sweeps):
        tt.sweep(levels[::-1])
        tt.sweep(levels[1:])
        hist.append(float(tt.E['S'][0]))
        if verbose:
            print(f'  sweep {sw}: E {hist[-1]:.12f} dE_target {hist[-1]-E_target:+.2e} '
                  f'dims {[a.shape[-1] for a in tt.A]} t={time.time()-t0:.0f}s', flush=True)
        if len(hist) > 2 and abs(hist[-1] - hist[-2]) < 1e-12:
            break
        if tt.hit_deadline or time.time() - t0 > 0.45*cap:
            status = 'stopped_at_time'
            break
    np.savez(state_path(q, n, chi, tag), **{f'A{k}': a for k, a in enumerate(tt.A)})
    o = dict(n=n, q=q, chi=chi, gauge=gauge, left_w=left_w, force=list(force), init=init,
             tilts=[list(t) for t in tilts], tol=tol, ks_maxit=ks_maxit,
             E_target=E_target, t_init=t_init, kappa=kappa(tt), E1=float(tt.E['S'][0]),
             dE=float(tt.E['S'][0]) - E_target, E_hist=hist, status=status,
             dims=[int(a.shape[-1]) for a in tt.A],
             max_disc=max([r['disc'] for r in tt.log[-2*(tt.h - 2):]] or [0.0]),
             cluster_sizes=getattr(tt, 'cluster_sizes', [])[-2*(tt.h - 2):],
             t_solve=time.time() - t0)
    if time.time() - t0 < cap - 30:
        o.update(readout(tt, nsamp=nsamp))
    o['wall_s'] = time.time() - t0
    fn = os.path.join(RESULTS_DIR, f'q{q}_n{n}_chi{chi}{tag}.json')
    with open(fn, 'w') as fh:
        json.dump(o, fh, indent=1)
    print(json.dumps({k: v for k, v in o.items() if k not in ('E_hist', 'depth_Q_out')}),
          flush=True)
    return o, tt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, default=31)
    ap.add_argument('--q', type=int, default=2)
    ap.add_argument('--chi', type=int, default=16)
    ap.add_argument('--E_target', type=float, default=None)
    ap.add_argument('--init', default=None, help='psi state_*.npz or qstate_*.npz')
    ap.add_argument('--force', nargs='*', default=[], choices=['sum', 'hole'])
    ap.add_argument('--tilt', type=float, nargs='*', default=[],
                    help='e1 w1 e2 w2 ...: extra basis rows from the tilted state (x)diag(1, q^e) x '
                         '(e=-1: hole-weighted q^-2|S| Q; e=+1: raw Q), with weight w')
    ap.add_argument('--tol', type=float, default=1e-10, help='local Krylov residual tolerance')
    ap.add_argument('--init_gauge', default=None, help='gauge of a qstate_ init, if different')
    ap.add_argument('--ks_maxit', type=int, default=400, help='Krylov-Schur restarts per local solve')
    ap.add_argument('--nsamp', type=int, default=200000)
    ap.add_argument('--left_w', type=float, default=1.0)
    ap.add_argument('--gauge', default='Qb', help="Qb, Q, Qh or Qa<alpha>")
    ap.add_argument('--psi_chi', type=int, default=16)
    ap.add_argument('--sweeps', type=int, default=8)
    ap.add_argument('--cap', type=float, default=570.0)
    ap.add_argument('--tag', default='')
    ap.add_argument('--verbose', action='store_true')
    a = ap.parse_args()
    run_single(a.n, a.q, a.chi, a.E_target, a.init, nsamp=a.nsamp, cap=a.cap, left_w=a.left_w,
               sweeps=a.sweeps, verbose=a.verbose, tag=a.tag, gauge=a.gauge, force=a.force,
               psi_chi=a.psi_chi,
               tilts=[(a.q**a.tilt[i], a.tilt[i + 1]) for i in range(0, len(a.tilt), 2)],
               tol=a.tol, ks_maxit=a.ks_maxit, init_gauge=a.init_gauge)


if __name__ == '__main__':
    main()


# ------------------------------------------------------------ alpha ladder
def stitch(runs, n, q, win=8.0):
    """Stitch |S|-histograms from runs in gauges x_alpha = q^(-alpha|S|) Q.
    runs: {alpha: readout dict with lnh/lnXh/sign_h/lng/lnXg/sign_g}. A gauge's
    h(k) is trusted where it is positive and its own weighted mass X(k) is
    within 10^-win of that gauge's peak. Offsets c_alpha (ln h units) are fitted
    on overlaps, starting from the largest alpha. Returns dict with ln h(k),
    ln g(k) (root not in S), the offsets, overlap residuals, and lnT = ln sum h
    in the largest-alpha gauge's units."""
    L = win*math.log(10)
    R = {}
    for a, d in runs.items():
        arr = lambda key: np.array([np.nan if v is None else v for v in d[key]])
        r = dict(lnh=arr('lnh'), lnXh=arr('lnXh'), sh=np.array(d['sign_h']),
                 lng=arr('lng'), lnXg=arr('lnXg'), sg=np.array(d['sign_g']))
        pk = np.nanmax(r['lnXh'])
        r['ok_h'] = (r['sh'] > 0) & (r['lnXh'] >= pk - L)
        r['ok_g'] = (r['sg'] > 0) & (r['lnXg'] >= pk - L)
        r['margin'] = r['lnXh'] - pk
        R[a] = r
    al = sorted(R, reverse=True)
    R[al[0]]['c'] = 0.0
    st = np.where(R[al[0]]['ok_h'], R[al[0]]['lnh'], np.nan)
    overlaps = []
    for a in al[1:]:
        r = R[a]
        ov = r['ok_h'] & np.isfinite(st)
        if not ov.any():
            r['c'] = np.nan
            overlaps.append(dict(alpha=a, n_overlap=0))
            continue
        dl = st[ov] - r['lnh'][ov]
        r['c'] = float(np.mean(dl))
        ks = np.where(ov)[0]
        overlaps.append(dict(alpha=a, n_overlap=int(ov.sum()), k_range=[int(ks[0]), int(ks[-1])],
                             max_resid=float(np.max(np.abs(dl - r['c'])))))
        new = r['ok_h'] & ~np.isfinite(st)
        st[new] = r['lnh'][new] + r['c']
    lh, lg = np.full(n + 1, np.nan), np.full(n + 1, np.nan)
    src = [None]*(n + 1)
    for k in range(n + 1):
        # h(k) from the gauge with the largest margin at k; g(k) = h(k) times
        # that gauge's ratio g(k)/h(k) (same-gauge ratio, so no extra window)
        cand = [(R[a]['margin'][k], a) for a in al if R[a]['ok_h'][k] and np.isfinite(R[a]['c'])]
        if cand:
            _, a = max(cand)
            lh[k] = R[a]['lnh'][k] + R[a]['c']
            src[k] = a
            if R[a]['sg'][k] > 0:
                lg[k] = lh[k] + R[a]['lng'][k] - R[a]['lnh'][k]
    for k in range(n + 1):                      # complement: h(k) = q^(2k-n) h(n-k)
        if not np.isfinite(lh[k]) and np.isfinite(lh[n - k]):
            lh[k] = lh[n - k] + (2*k - n)*math.log(q)
    mx = np.nanmax(lh)
    lT = mx + math.log(np.nansum(np.exp(lh - mx)))
    return dict(alphas=al, offsets={a: R[a]['c'] for a in al}, overlaps=overlaps, lnh=lh, lng=lg,
                src=src, lnT=lT, missing_k=[k for k in range(n + 1) if not np.isfinite(lh[k])],
                Q_root_out=float(np.nansum(np.exp(lg - lT))))


def theta_two(qg_s, qg_z, zscale, nsamp, seed=1, chunk=4096):
    """theta = P_tilt(Z > phi0) - pi(Z > phi0) with S' ~ Q sampled from qg_s and
    Z(b)/phi0 evaluated in qg_z, multiplied by zscale (its normalisation fix)."""
    rng = np.random.default_rng(seed)
    n, q = qg_s.n, qg_s.q
    p0 = 1 - 1.0/q**2
    ht, hp, nt = [], [], 0
    while nt < nsamp:
        B = min(chunk, nsamp - nt)
        S = qg_s.sample_Q(B, rng)
        bits = np.ones((B, n), dtype=np.int64)
        bits[(rng.random((B, n)) < p0) & (S == 1)] = 0
        bits = bits[bits.sum(1) < n]
        ht.append(qg_z.z_over_phi0(bits)*zscale > 1.0)
        nt += len(bits)
        bp = (rng.random((B, n)) >= p0).astype(np.int64)
        bp = bp[bp.sum(1) < n]
        hp.append(qg_z.z_over_phi0(bp)*zscale > 1.0)
    ht, hp = np.concatenate(ht), np.concatenate(hp)
    se = math.hypot(ht.std()/math.sqrt(len(ht)), hp.std()/math.sqrt(len(hp)))
    return float(ht.mean() - hp.mean()), float(se)


def ladder_readout(n, q, chi, states, E_target, nsamp=100000, z_alpha=None, s_alpha=None,
                   win=8.0, seed=1):
    """Readout from an alpha ladder. states: {alpha: qstate .npz path}. Stitches
    the |S|-histograms (normalisation and Q(root notin S)), takes m_n and p_n
    from the largest alpha (renormalised by the stitched total), samples
    S' ~ Q in the smallest alpha (s_alpha) and evaluates Z(b) in z_alpha."""
    h = int(round(math.log2(n + 1)))
    tts, recs = {}, {}
    for a, path in states.items():
        tt = QTTN(h, q, chi, E_target=E_target, left_w=1.0, gauge=f'Qa{a}')
        tt.initialise(load_init(path, q, f'Qa{a}'))
        tts[a] = tt
        recs[a] = hist_record(tt) | dict(E1=float(tt.E['S'][0]), kappa=kappa(tt))
    st = stitch(recs, n, q, win=win)
    own = {}
    for a in states:                       # own sum / true total, in gauge-a units
        r = recs[a]
        lh = np.array([np.nan if v is None else v for v in r['lnh']])
        s = np.nansum(np.array(r['sign_h'])*np.exp(lh + st['offsets'][a] - st['lnT']))
        own[a] = float(s)
    a1 = max(states)
    qg1 = QGauge(tts[a1])
    d1 = qg1.diagnostics()
    m_n = qg1.m_n()*own[a1]**2
    p_n = d1['p_n']*own[a1]
    s_alpha = min(states) if s_alpha is None else s_alpha
    z_alpha = min(states) if z_alpha is None else z_alpha
    th, th_se = theta_two(QGauge(tts[s_alpha]), QGauge(tts[z_alpha]), own[z_alpha], nsamp, seed=seed)
    la, _ = ln_A1(qg1, st['Q_root_out'], m_n, th)
    simple = math.log(2*th) + math.log(st['Q_root_out']) - math.log(m_n) \
        if th > 0 and m_n > 0 and st['Q_root_out'] > 0 else float('nan')
    return dict(n=n, q=q, chi=chi, alphas=sorted(states), E1={a: recs[a]['E1'] for a in states},
                kappa={a: recs[a]['kappa'] for a in states}, overlaps=st['overlaps'],
                offsets=st['offsets'], missing_k=st['missing_k'], src=st['src'],
                lnh=[None if not np.isfinite(v) else float(v - st['lnT']) for v in st['lnh']],
                own_sum_over_T=own, Q_root_out=st['Q_root_out'], m_n=m_n, p_n=p_n,
                theta=th, theta_se=th_se, s_alpha=s_alpha, z_alpha=z_alpha,
                ln_A1_root=la, ln_A1_root_simple=simple)
