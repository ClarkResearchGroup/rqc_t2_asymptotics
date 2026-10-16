#!/usr/bin/env python3
"""
ttnlev_ladder.py -- level ladder for the canopy (nu2, omega) and the root sector (mu, w_R).

Canopy: V_0..V_3 exact (hanging subtrees of height <= 3).  Step L solves the Dirichlet-L problem
(LCA <= L) on C^2 (x) Sym^2(child), child = candidate space of height L-1, reads off the reduced
density matrix of one child block, keeps its chi dominant states (vacuum always kept), and
builds the candidate space of height L from the kept states.  Root: same, with the root problem
(twisted edge, no symmetry, bottom potential 2(1-a2)) in place of the Dirichlet-L problem.
Usage: python ttnlev_ladder.py canopy|root q chi Lmax [rho_eps] [out.jsonl]
"""
import sys, os, time, json, math
import numpy as np, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ttnlev_lib as T


def sparsify(ch, tol=1e-13):
    out = dict(ch)
    for k in ('H', 'n', 'sp'):
        A = ch[k]
        if sp.issparse(A):
            continue
        A = np.where(np.abs(A) < tol, 0.0, A)
        if np.count_nonzero(A) < 0.3 * A.size:
            A = sp.csr_matrix(A)
        out[k] = A
    return out


def dense(ch):
    out = dict(ch)
    for k in ('H', 'n', 'sp'):
        if sp.issparse(ch[k]):
            out[k] = ch[k].toarray()
    return out


def select_svd(Ms, chi, eps, ghat=None, Gcols=None, eps_f=0.0, gmax=0.0):
    """Vacuum first, then left singular vectors (orthogonal to the vacuum) of the stacked
    matrices Ms (list of c x k) kept if the squared singular value (relative to the total) is
    > eps, or if their contribution t_s = (g.u_s)(u_s^T M G) to f0 exceeds eps_f."""
    c = Ms[0].shape[0]
    M = np.hstack(Ms).copy()
    tot = np.sum(M ** 2)
    M[0, :] = 0.0        # project out the vacuum component
    U, sv, _ = np.linalg.svd(M, full_matrices=False)
    w = sv ** 2 / tot
    keep = w > eps
    if eps_f > 0 and ghat is not None:
        Mg = Ms[0] @ Gcols
        t = (ghat @ U) * (U.T @ Mg)
        keep = keep | (np.abs(t) > eps_f)
    idx = np.nonzero(keep)[0]
    if len(idx) > chi - 1:
        idx = idx[:chi - 1]
    W = np.hstack([np.eye(c)[:, :1], U[:, idx]])
    if gmax > 0 and ghat is not None:
        gp = ghat - W @ (W.T @ ghat)
        ng = np.linalg.norm(gp)
        if 1e-12 < ng <= gmax:
            W = np.hstack([W, (gp / ng)[:, None]])
    return W, w


def lift_start(Ph, W, geo):
    """Start vector for the next level: previous eigenvector Ph[a,i,j] (child basis), projected on
    the kept states W, as coordinates of the new candidate block (symmetric product basis), then
    placed as (state (x) vacuum)."""
    Pk = np.einsum('aij,ik,jl->akl', Ph, W, W)
    k = W.shape[1]
    ii, jj = np.triu_indices(k)
    o = np.lexsort((jj, ii)); ii, jj = ii[o], jj[o]
    fac = np.where(ii == jj, 1.0, math.sqrt(2.0))
    M = np.concatenate([Pk[a, ii, jj] * fac for a in range(2)])
    nM = np.linalg.norm(M)
    M = M / nM if nM > 0 else M
    d = M.size
    v0 = np.zeros((2, d, d))
    v0[0, :, 0] = M / math.sqrt(2); v0[0, 0, :] += M / math.sqrt(2)
    if geo == 'root':
        v0 = np.zeros((2, d, d))
        v0[0, :, 0] = M; v0[0, 0, :] += M
        v0[0, 0, 0] = 1.0
    return v0


def select(rho, chi, eps):
    """Orthonormal W (c x k): vacuum first, then dominant eigenvectors of rho orthogonal to it."""
    c = rho.shape[0]
    v = np.zeros(c); v[0] = 1.0
    Q = np.eye(c) - np.outer(v, v)
    r = Q @ rho @ Q
    ev, U = np.linalg.eigh(0.5 * (r + r.T))
    ev, U = ev[::-1], U[:, ::-1]
    k = int(min(chi - 1, np.sum(ev > eps)))
    W = np.hstack([v[:, None], U[:, :k]])
    return W, ev


def exact_levels(m, upto=3):
    ch = T.leaf_block(m)
    chs = [ch]
    for L in range(1, upto + 1):
        ch = T.build_level(m, ch, T.sym_basis(ch['c']))
        chs.append(ch)
    return chs


def run(geo, q, chi, Lmax, eps=1e-18, out=None, chi_fn=None, cache=None, verbose=True, tag='', eps_f=0.0, gmax=0.0, alpha=0.0, zmaxL=7, taper=False):
    m = T.Model(q)
    if geo == 'root':
        m.bottom_pot = 2 * (1 - m.a2)
    t00 = time.time()
    chs = exact_levels(m, 3)
    # exact levels below the first look-ahead: solve the small problems exactly
    child_idx = 2 if geo == 'root' else 2
    res = [0.0]
    v0 = None
    for L in range(1, Lmax + 1):
        if L <= 3:
            child = chs[L - 1]
        t0 = time.time()
        cf = None if (cache is None or L != 4) else os.path.join(cache, f'phi4_{geo}_q{q:g}.npz')
        if cf and os.path.exists(cf):
            z = np.load(cf); lam, Ph, its = float(z['lam']), z['Ph'], int(z['its'])
        else:
            lam, Ph, its, rn = T.top_solve_dav(m, child, v0=v0, tol=1e-11, kind=geo)
            if cf:
                os.makedirs(cache, exist_ok=True)
                np.savez(cf, lam=lam, Ph=Ph, its=its)
        f0 = T.f0_of(m, child, Ph)
        if geo == 'canopy':
            val = f0 * f0 / 2 ** (L - 1)
        else:
            val = f0 * f0
        rec = dict(geo=geo, q=q, tag=tag, zmaxL=zmaxL, taper=int(taper), chi_max=chi, eps=eps, eps_f=eps_f, gmax=gmax, alpha=alpha, L=L, chi=child['c'], lam=lam, val=val, its=its, t=round(time.time() - t0, 1),
                   T=round(time.time() - t00, 1))
        if verbose:
            print(json.dumps(rec), flush=True)
        if out:
            with open(out, 'a') as f:
                f.write(json.dumps(rec) + '\n')
        if L == Lmax:
            break
        if L > 6 and (val > 1.5 * res[-1] or val < 0.5 * res[-1]):
            print(' stop: val jumped', flush=True)
            break
        res.append(val)
        # RDM of one child block
        rho = T.rdm_child(Ph) if geo == 'canopy' else 0.5 * (np.einsum('aij,akj->ik', Ph, Ph) + np.einsum('aij,aik->jk', Ph, Ph))
        if L <= 3:
            v0 = lift_start(Ph, np.eye(Ph.shape[1]), geo)
            child = sparsify(chs[L]) if L == 3 else chs[L]
            continue
        cc = dense(child)
        ch_ = ((chi if L <= 8 else min(chi, 16)) if not taper else (chi if L <= 6 else min(chi, 25) if L == 7 else min(chi, 20) if L == 8 else min(chi, 16))) if chi_fn is None else chi_fn(L)
        if geo == 'canopy':
            Ms = [Ph.transpose(1, 0, 2).reshape(Ph.shape[1], -1)]
        else:
            Ms = [Ph.transpose(1, 0, 2).reshape(Ph.shape[1], -1), Ph.transpose(2, 0, 1).reshape(Ph.shape[1], -1)]
        gs_ = np.array([1.0, m.x])
        if alpha > 0 and L <= zmaxL:
            tz = time.time()
            cz = None if (cache is None or L != 4) else os.path.join(cache, f'zeta4_{geo}_q{q:g}.npy')
            if cz and os.path.exists(cz):
                Z = np.load(cz)
            else:
                Z, rn_, it_ = T.correction_vector(m, child, lam, Ph, kind=geo, tol=1e-8)
                if cz:
                    np.save(cz, Z)
            Zn = Z / np.linalg.norm(Z)
            if geo == 'canopy':
                Mz = [Zn.transpose(1, 0, 2).reshape(Zn.shape[1], -1)]
            else:
                Mz = [Zn.transpose(1, 0, 2).reshape(Zn.shape[1], -1), Zn.transpose(2, 0, 1).reshape(Zn.shape[1], -1)]
            Ms = Ms + [alpha * a for a in Mz]
            if verbose:
                print(' zeta', round(time.time() - tz, 1), 's', flush=True)
        W, ev = select_svd(Ms, ch_, eps, child['g'], np.outer(gs_, child['g']).ravel(), eps_f, gmax)
        rec2 = dict(L=L, kept=W.shape[1], rho_ev=[float('%.3g' % e) for e in ev[:W.shape[1] + 3]])
        if verbose:
            print(' keep', W.shape[1], 'next rho ev', rec2['rho_ev'][-4:], flush=True)
        v0_next = lift_start(Ph, W, geo)
        cc = T.rotate(cc, W)
        nxt = T.build_level(m, cc, T.sym_basis(cc['c']))
        child = sparsify(nxt)
        v0 = v0_next
    return res


if __name__ == '__main__':
    geo, q, chi, Lmax = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    eps = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-18
    out = sys.argv[6] if len(sys.argv) > 6 else None
    eps_f = float(sys.argv[7]) if len(sys.argv) > 7 else 0.0
    gmax = float(sys.argv[8]) if len(sys.argv) > 8 else 0.0
    alpha = float(sys.argv[9]) if len(sys.argv) > 9 else 0.0
    zmaxL = int(sys.argv[10]) if len(sys.argv) > 10 else 6
    taper = bool(int(sys.argv[11])) if len(sys.argv) > 11 else False
    cache = os.path.join(HERE, 'results', 'ttnlev_cache')
    run(geo, q, chi, Lmax, eps, out, cache=cache, eps_f=eps_f, gmax=gmax, alpha=alpha, zmaxL=zmaxL, taper=taper)
