#!/usr/bin/env python3
"""
solve.py -- eigen-solve a cost-truncation prefix of an engine.Explorer and return the
variational value, its Epstein-Nesbet second-order (PT2) correction, the f(0) functional
and its first-order correction.

For the prefix T (first N finalised states) with symmetrised lumped matrix Ls and Ritz
pair (lam, y):
  lam            Rayleigh-Ritz value: rigorous upper bound on the bottom of the block.
  e2             = sum_{B outside} (Ls_BT y)^2 / (diag_B - lam)    (>= 0)
  lam - e2       EN-PT2 estimate.
  f0             = sum_T y_A sqrt(rho_A) x^|A|;  omega / w_R = f0^2.
  df0            = sum_{B outside} y1_B sqrt(rho_B) x^|B|,  y1 = -(Ls_BT y)/(diag_B - lam).
  resid          ||(H - lam) y|| on the infinite operator (inside part + boundary leakage).
"""
import math, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla


def prefix_matrix(ex, N):
    a = ex.arrays()
    rank, rho, diag = a['rank'], a['rho'], a['diag']
    rows, cols, vals = a['rows'], a['cols'], a['vals']
    rr = rank[rows]
    sel = (rr >= 0) & (rr < N)
    rows, cols, vals, rr = rows[sel], cols[sel], vals[sel], rr[sel]
    cr = rank[cols]
    sr = np.sqrt(rho)
    vs = vals * sr[rows] / sr[cols]
    ins = (cr >= 0) & (cr < N)
    order = a['order'][:N]
    Ls = sp.csr_matrix((vs[ins], (rr[ins], cr[ins])), shape=(N, N)) + sp.diags(diag[order])
    out = ~ins
    return Ls.tocsr(), (rr[out], cols[out], vs[out]), order, a


def davidson(A, d, v0, tol=1e-11, maxsub=24, maxit=2000):
    """Lowest eigenpair of symmetric sparse A by Davidson with diagonal preconditioner.
    Stops when the residual norm ||A y - lam y|| < tol."""
    n = A.shape[0]
    v = v0 / np.linalg.norm(v0)
    V = np.zeros((n, maxsub)); AV = np.zeros((n, maxsub))
    V[:, 0] = v; AV[:, 0] = A @ v
    m = 1
    lam, y, Ay = None, v, AV[:, 0]
    for it in range(maxit):
        Hs = V[:, :m].T @ AV[:, :m]
        w, U = np.linalg.eigh(0.5 * (Hs + Hs.T))
        lam, u = w[0], U[:, 0]
        y = V[:, :m] @ u
        Ay = AV[:, :m] @ u
        r = Ay - lam * y
        rn = np.linalg.norm(r)
        if rn < tol:
            break
        den = d - lam
        den = np.where(np.abs(den) < 1e-8, 1e-8, den)
        t = -r / den
        if m == maxsub:                       # thick restart with 2 vectors
            y2 = V[:, :m] @ U[:, 1]
            Ay2 = AV[:, :m] @ U[:, 1]
            V[:, 0], AV[:, 0] = y, Ay
            V[:, 1], AV[:, 1] = y2, Ay2
            m = 2
        for _ in range(2):
            t -= V[:, :m] @ (V[:, :m].T @ t)
        tn = np.linalg.norm(t)
        if tn < 1e-14:
            break
        t /= tn
        V[:, m] = t; AV[:, m] = A @ t
        m += 1
    return lam, y, it, rn


def solve(ex, N=None, v0=None, k=1, tol=1e-13):
    N = ex.n if N is None else min(N, ex.n)
    t0 = time.process_time()
    dav = None
    Ls, (br, bc, bv), order, a = prefix_matrix(ex, N)
    if N <= 3000:
        w, V = np.linalg.eigh(Ls.toarray())
        w, V = w[:k], V[:, :k]
    elif k == 1:
        if v0 is None:
            v0 = np.zeros(N); v0[0] = 1.0
        elif len(v0) < N:
            v0 = np.concatenate([v0, np.zeros(N - len(v0))])
        else:
            v0 = v0[:N]
        lam_, y_, it, rn = davidson(Ls, Ls.diagonal(), v0, tol=max(tol, 1e-12))
        w, V = np.array([lam_]), y_[:, None]
        dav = (it, rn)
    else:
        if v0 is not None and len(v0) < N:
            v0 = np.concatenate([v0, np.full(N - len(v0), 1e-9)])
        elif v0 is not None:
            v0 = v0[:N]
        w, V = sla.eigsh(Ls, k=k, which='SA', tol=tol, v0=v0, ncv=max(2 * k + 1, 24))
        o = np.argsort(w)
        w, V = w[o], V[:, o]
    lam, y = float(w[0]), V[:, 0]
    rho, npart = a['rho'], a['npart']
    g = np.sqrt(rho[order]) * ex.x ** npart[order]
    if y @ g < 0:
        y = -y
    y = y / np.linalg.norm(y)
    f0 = float(y @ g)
    # boundary: coupling of each outside state to y
    ub, inv = np.unique(bc, return_inverse=True)
    s = np.zeros(len(ub))
    np.add.at(s, inv, bv * y[br])
    dB = a['diag'][ub]
    e2 = float(np.sum(s * s / (dB - lam)))
    y1 = -s / (dB - lam)
    gB = np.sqrt(rho[ub]) * ex.x ** npart[ub]
    df0 = float(y1 @ gB)
    Ly = Ls @ y
    eta = float(y @ Ly)
    r2 = float(np.sum((Ly - eta * y) ** 2) + np.sum(s * s))
    res = dict(N=N, lam=lam, e2=e2, pt2=lam - e2, f0=f0, df0=df0, f0sq=f0 * f0,
               f0c=(f0 + df0), f0csq=(f0 + df0) ** 2, resid=math.sqrt(r2),
               nbnd=len(ub), lam2=float(w[1]) if k > 1 else None,
               dav_it=None if dav is None else int(dav[0]),
               dav_res=None if dav is None else float(dav[1]),
               t_solve=time.process_time() - t0)
    return res, y


def lev_breakdown(ex, N, y):
    """f0 contributions and L2 mass by level (root: max depth; canopy: LCA level)."""
    a = ex.arrays()
    order = a['order'][:N]
    lev = a['lev'][order]
    g = np.sqrt(a['rho'][order]) * ex.x ** a['npart'][order]
    out = {}
    for L in np.unique(lev):
        m = lev == L
        out[int(L)] = (float(y[m] @ g[m]), float(np.sum(y[m] ** 2)))
    return out
