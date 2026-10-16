#!/usr/bin/env python3
"""
ttnlev_lib.py -- level-by-level symmetric tree tensor network for the canopy (Walsh form of
the same-sign t=2 operator H = sum_e T_e, see engine.py).

A block of height L is the complete binary subtree with 2^(L+1)-1 sites; V_L denotes its
automorphism-symmetric states.  V_L is a subspace of C^2 (x) Sym^2(V_{L-1}): tensors
Phi[a, i, j] (a = root occupation, i, j = states of the two child blocks), symmetric in i<->j.
A block is a dict
    c   dimension,
    H   internal Hamiltonian (all edges inside the subtree),
    n, sp   root occupation and creation operator (sm = sp^T),
    g   product vector <g|state>, g_site = (1, x) on every site (f(0) = <g|psi>);
the vacuum is basis vector 0.  The Dirichlet-L problem (canopy cut at LCA level <= L) is
H_L + (1 - a2) n_root on V_L minus the vacuum (which decouples).  Everything is an orthonormal
change of basis of a principal submatrix, so every Ritz value is a rigorous upper bound.
"""
import math, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import engine as E


class Model:
    def __init__(self, q, bottom_pot=0.0):
        self.q = q
        P = E.params(q)
        self.P = P
        self.x = P['x']
        self.a2, self.b2 = P['a2'], P['b2']
        T = E.edge_T(P)                    # index 2*parent + child
        self.T = T
        # M[g][d] : 2x2 matrix on the parent site, coefficient of E_{g d} on the child root
        self.M = [[np.array([[T[2 * al + g, 2 * be + d] for be in range(2)] for al in range(2)])
                   for d in range(2)] for g in range(2)]
        Tt = E.edge_T(P, True)
        self.Mtw = [[np.array([[Tt[2 * al + g, 2 * be + d] for be in range(2)] for al in range(2)])
                     for d in range(2)] for g in range(2)]
        self.dir = 1.0 - P['a2']           # parent edge of the top root with empty parent
        self.bottom_pot = bottom_pot


def _mat(O):
    return O


def ax_apply(X, O, axis):
    """Apply operator O (dense or sparse c x c) on tensor axis 2 (i) or 3 (j) of X[..., 2, c, c]."""
    if sp.issparse(O):
        c = O.shape[0]
        if axis == 2:
            Xt = np.moveaxis(X, -2, 0)
            sh = Xt.shape
            Y = (O @ Xt.reshape(c, -1)).reshape(sh)
            return np.moveaxis(Y, 0, -2)
        else:
            sh = X.shape
            Y = (O @ X.reshape(-1, c).T).T.reshape(sh)
            return Y
    if axis == 2:
        return O @ X
    return X @ O.T


def apply_Hint(model, ch, X, Ms=None):
    """H_P X for P = C^2 (x) V (x) V (internal edges of the parent block, no Dirichlet term).
    X shape (..., 2, c, c)."""
    Hc, n, spl = ch['H'], ch['n'], ch['sp']
    sm = spl.T
    c = ch['c']
    I = None
    out = ax_apply(X, Hc, 2) + ax_apply(X, Hc, 3)
    ops = {(1, 1): n, (1, 0): spl, (0, 1): sm}
    for axis in (2, 3):
        M = model.M if Ms is None else Ms[axis - 2]
        nX = ax_apply(X, n, axis)
        # term (0,0): M00 (x) (I - n)
        out += _a_apply(M[0][0], X - nX)
        out += _a_apply(M[1][1], nX)
        out += _a_apply(M[1][0], ax_apply(X, spl, axis))
        out += _a_apply(M[0][1], ax_apply(X, sm, axis))
    return out


def _a_apply(Ma, Y):
    """Apply 2x2 matrix Ma on the a-axis (axis -3) of Y[..., 2, c, c]."""
    out = np.empty_like(Y)
    out[..., 0, :, :] = Ma[0, 0] * Y[..., 0, :, :] + Ma[0, 1] * Y[..., 1, :, :]
    out[..., 1, :, :] = Ma[1, 0] * Y[..., 0, :, :] + Ma[1, 1] * Y[..., 1, :, :]
    return out


def apply_Hdir(model, ch, X):
    """Dirichlet-L operator: H_P + (1-a2) n_root."""
    Y = apply_Hint(model, ch, X)
    Y[..., 1, :, :] += model.dir * X[..., 1, :, :]
    return Y


def leaf_block(model):
    n = np.diag([0.0, 1.0])
    spl = np.array([[0.0, 0.0], [1.0, 0.0]])
    # a leaf has no children: no internal Hamiltonian (canopy)
    H = np.zeros((2, 2)) + model.bottom_pot * n
    g = np.array([1.0, model.x])
    return dict(c=2, H=H, n=n, sp=spl, g=g, L=0)


def sym_basis(c):
    """Orthonormal basis (d, 2, c, c) of C^2 (x) Sym^2(C^c); vacuum (0,0,0) is index 0."""
    ii, jj = np.triu_indices(c)
    order = np.lexsort((jj, ii))
    ii, jj = ii[order], jj[order]
    npair = len(ii)
    d = 2 * npair
    B = np.zeros((d, 2, c, c))
    k = np.arange(npair)
    for a in range(2):
        idx = a * npair + k
        diag = ii == jj
        B[idx[diag], a, ii[diag], jj[diag]] = 1.0
        off = ~diag
        B[idx[off], a, ii[off], jj[off]] = 1 / math.sqrt(2)
        B[idx[off], a, jj[off], ii[off]] = 1 / math.sqrt(2)
    return B


def build_level(model, ch, Cb):
    """Block whose basis vectors are the tensors Cb[k] (orthonormal, symmetric, shape (d,2,c,c))."""
    d = Cb.shape[0]
    c = ch['c']
    F = Cb.reshape(d, -1)
    HX = apply_Hint(model, ch, Cb).reshape(d, -1)
    H = F @ HX.T
    H = 0.5 * (H + H.T)
    nX = np.zeros_like(Cb)
    nX[:, 1] = Cb[:, 1]
    spX = np.zeros_like(Cb)
    spX[:, 1] = Cb[:, 0]
    n = F @ nX.reshape(d, -1).T
    spl = F @ spX.reshape(d, -1).T
    gs = np.array([1.0, model.x])
    g = np.einsum('kaij,a,i,j->k', Cb, gs, ch['g'], ch['g'])
    return dict(c=d, H=H, n=0.5 * (n + n.T), sp=spl, g=g, L=ch['L'] + 1)


def top_solve(model, ch, nev=1, v0=None, tol=1e-12, ncv=None, deflate_vac=True, verbose=False):
    """Lowest nonvacuum eigenpair(s) of the Dirichlet operator on C^2 (x) Sym^2(V), V = ch.
    Returns (w, Phis (nev,2,c,c))."""
    c = ch['c']
    N = 2 * c * c

    def sym(X):
        return 0.5 * (X + X.transpose(0, 2, 1))

    def mv(x):
        X = sym(x.reshape(2, c, c))
        if deflate_vac:
            X = X.copy()
            X[0, 0, 0] = 0.0
        Y = apply_Hdir(model, ch, X)
        Y = sym(Y)
        if deflate_vac:
            Y[0, 0, 0] = 0.0
        return Y.ravel()

    if v0 is None:
        v0 = np.zeros((2, c, c))
        v0[0, 0, 1] = v0[0, 1, 0] = 1.0
        v0 += 1e-3 * np.random.default_rng(1).standard_normal((2, c, c))
        v0 = sym(v0.reshape(2, c, c)).ravel()
    if N <= 2000:
        M = np.stack([mv(e) for e in np.eye(N)], 1)
        w, V = np.linalg.eigh(0.5 * (M + M.T))
        # discard vacuum / antisymmetric zero modes: they appear as exact zeros
        keep = w > 1e-9
        w, V = w[keep][:nev], V[:, keep][:, :nev]
    else:
        L = sla.LinearOperator((N, N), matvec=mv, dtype=float)
        w, V = sla.eigsh(L, k=nev, which='SA', v0=v0, tol=tol, ncv=ncv or max(2 * nev + 8, 14),
                         maxiter=4000)
        o = np.argsort(w)
        w, V = w[o], V[:, o]
    return w, np.stack([sym(V[:, i].reshape(2, c, c)) for i in range(nev)])


def f0_of(model, ch, Phi):
    gs = np.array([1.0, model.x])
    return float(np.einsum('aij,a,i,j->', Phi, gs, ch['g'], ch['g']))


def rdm_child(Phi):
    """Reduced density matrix of one child block (trace over root and the other child)."""
    c = Phi.shape[1]
    return np.einsum('aij,akj->ik', Phi, Phi)


def rotate(ch, W):
    """Change basis of a block: new basis vectors = columns of W (c x c'), orthonormal."""
    Hn = W.T @ (ch['H'] @ W)
    return dict(c=W.shape[1], H=0.5 * (Hn + Hn.T), n=W.T @ (ch['n'] @ W), sp=W.T @ (ch['sp'] @ W),
                g=W.T @ ch['g'], L=ch['L'])


def diag_Hdir(model, ch, dirichlet=True):
    """Diagonal of the Dirichlet operator on (a, i, j) (preconditioner only)."""
    def dg(O):
        return np.asarray(O.diagonal()).ravel() if sp.issparse(O) else np.diag(O).copy()
    hd, nd, sd = dg(ch['H']), dg(ch['n']), dg(ch['sp'])
    M = model.M
    d = np.zeros((2, ch['c'], ch['c']))
    for a in range(2):
        for ax in (0, 1):
            vec = hd.copy()
            vec += M[0][0][a, a] * (1 - nd) + M[1][1][a, a] * nd + (M[1][0][a, a] + M[0][1][a, a]) * sd
            d[a] += vec[:, None] if ax == 0 else vec[None, :]
        if dirichlet and a == 1:
            d[a] += model.dir
    return d


def top_solve_dav(model, ch, v0=None, tol=1e-10, maxit=400, maxsub=16, verbose=False, deflate_vac=True,
                  dirichlet=True, kind='canopy'):
    """Lowest nonvacuum symmetric eigenpair of the Dirichlet operator by preconditioned Davidson
    (thick restart).  Returns (lam, Phi, iterations, residual)."""
    c = ch['c']
    N = 2 * c * c
    root = (kind == 'root')
    if root:
        deflate_vac = False
        dg = diag_Hroot(model, ch).ravel()
    else:
        dg = diag_Hdir(model, ch, dirichlet).ravel()

    def sym(X):
        return X if root else 0.5 * (X + X.transpose(0, 2, 1))

    def mv(x):
        X = sym(x.reshape(2, c, c))
        if deflate_vac:
            X = X.copy(); X[0, 0, 0] = 0.0
        if root:
            Y = apply_Hroot(model, ch, X)
        elif dirichlet:
            Y = apply_Hdir(model, ch, X)
        else:
            Y = apply_Hint(model, ch, X)
        Y = sym(Y)
        if deflate_vac:
            Y[0, 0, 0] = 0.0
        return Y.ravel()

    if v0 is None:
        v0 = np.zeros((2, c, c)); v0[0, 0, 1] = v0[0, 1, 0] = 1.0
        if root:
            v0[0, 0, 0] = 1.0
        v0 += 1e-3 * np.random.default_rng(1).standard_normal((2, c, c))
    if N <= 3000:
        M = np.stack([mv(e) for e in np.eye(N)], 1)
        w, V = np.linalg.eigh(0.5 * (M + M.T))
        if not root:
            keep = w > 1e-9
            w, V = w[keep], V[:, keep]
        return float(w[0]), V[:, 0].reshape(2, c, c), 0, 0.0
    v = sym(np.asarray(v0).reshape(2, c, c)).ravel().copy()
    if deflate_vac:
        v[0] = 0.0
    v /= np.linalg.norm(v)
    V = np.zeros((maxsub, N)); AV = np.zeros((maxsub, N))
    V[0] = v; AV[0] = mv(v)
    m = 1
    lam = None
    for it in range(maxit):
        Hs = V[:m] @ AV[:m].T
        w, U = np.linalg.eigh(0.5 * (Hs + Hs.T))
        lam, u = w[0], U[:, 0]
        y = u @ V[:m]
        Ay = u @ AV[:m]
        r = Ay - lam * y
        rn = np.linalg.norm(r)
        if verbose:
            print('  dav', it, lam, rn, flush=True)
        if rn < tol:
            break
        den = dg - lam
        den = np.where(np.abs(den) < 1e-3, 1e-3, den)
        t = -r / den
        if m == maxsub:
            y2 = U[:, 1] @ V[:m]; Ay2 = U[:, 1] @ AV[:m]
            V[0], AV[0] = y, Ay
            V[1], AV[1] = y2, Ay2
            m = 2
        for _ in range(2):
            t -= V[:m].T @ (V[:m] @ t)
        tn = np.linalg.norm(t)
        if tn < 1e-14:
            break
        t /= tn
        V[m] = t; AV[m] = mv(t)
        m += 1
    return float(lam), y.reshape(2, c, c), it, float(rn)


def apply_Hroot(model, ch, X):
    """Root problem: root site (twisted edge to child i, standard edge to child j); no symmetry."""
    return apply_Hint(model, ch, X, Ms=(model.Mtw, model.M))


def diag_Hroot(model, ch):
    def dg(O):
        return np.asarray(O.diagonal()).ravel() if sp.issparse(O) else np.diag(O).copy()
    hd, nd, sd = dg(ch['H']), dg(ch['n']), dg(ch['sp'])
    d = np.zeros((2, ch['c'], ch['c']))
    for a in range(2):
        d[a] += hd[:, None] + hd[None, :]
        for ax, M in ((0, model.Mtw), (1, model.M)):
            vec = M[0][0][a, a] * (1 - nd) + M[1][1][a, a] * nd + (M[1][0][a, a] + M[0][1][a, a]) * sd
            d[a] += vec[:, None] if ax == 0 else vec[None, :]
    return d


def correction_vector(model, ch, lam, Phi, v0=None, tol=1e-6, maxit=300, kind='canopy', verbose=False):
    """zeta = (H - lam)^{-1} (g - psi <psi|g>) on the same space as top_solve_dav (canopy: symmetric,
    vacuum-deflated, Dirichlet; root: plain).  Preconditioned CG.  Returns zeta (2,c,c) with the
    relative residual reached."""
    c = ch['c']
    root = (kind == 'root')
    gs = np.array([1.0, model.x])
    G = np.einsum('a,i,j->aij', gs, ch['g'], ch['g'])
    if not root:
        G = 0.5 * (G + G.transpose(0, 2, 1)); G[0, 0, 0] = 0.0
    psi = Phi / np.linalg.norm(Phi)
    b = G - psi * np.sum(psi * G)
    dg = (diag_Hroot(model, ch) if root else diag_Hdir(model, ch, True)) - lam
    dg = np.where(dg < 1e-2, 1e-2, dg)

    def A(X):
        Y = apply_Hroot(model, ch, X) if root else apply_Hdir(model, ch, X)
        if not root:
            Y = 0.5 * (Y + Y.transpose(0, 2, 1)); Y[0, 0, 0] = 0.0
        Y = Y - lam * X
        Y = Y - psi * np.sum(psi * Y)
        return Y

    x = np.zeros_like(b) if v0 is None else v0.copy()
    r = b - A(x)
    z = r / dg
    p = z.copy()
    rz = np.sum(r * z)
    bn = np.linalg.norm(b)
    for it in range(maxit):
        Ap = A(p)
        al = rz / np.sum(p * Ap)
        x += al * p
        r -= al * Ap
        rn = np.linalg.norm(r) / bn
        if verbose:
            print('  cg', it, rn, flush=True)
        if rn < tol:
            break
        z = r / dg
        rz2 = np.sum(r * z)
        p = z + (rz2 / rz) * p
        rz = rz2
    x = x - psi * np.sum(psi * x)
    return x, rn, it
