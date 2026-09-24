#!/usr/bin/env python3
"""
largeq.py -- exact rank-1 amplitude and its dual-QSD decomposition on complete
binary trees (h = 1, 2, 3; n = 3, 7, 15) at general q, for the large-q study
(largeq_tight.md).

Label chain (mixed sector): bit 1 = identity, bit 0 = non-identity; each edge
rings at rate 1 and, unless both ends are 1, resamples to (00, 01, 10) with
(w0, w1, w1).  pi(b) ~ (q^2-1)^{#zeros}, all-ones label excluded.
Generator symmetrised by sqrt(pi); the top nontrivial pair (root-swap
symmetric S, antisymmetric A) is separated by diagonalising the swap inside
the top eigenspace, so near-degeneracy at large q is harmless.

Outputs per (q, h): mu_S, mu_A (continuous time = (n-1)(1-lambda)),
ln A1(root) = ln |f_S(b_root)| E|f_S|, ln A1(leaf,S), ln A1(leaf,pair)
= ln E|f_S(b)f_S + f_A(b)f_A|, and the decomposition phi0 = 1/(q^n+1),
N = -phi0/f_S(0), m_n, theta = N E|f_S|/(2 phi0), Q(root not in S), p_n =
Q(S in L) (via Z(b) = phi0 + N f(b)), cross-checked by the identity
ln A1(root) = ln(2 theta) + ln(Q(root notin S) - phi0) + ln(2 phi0) - ln N^2
(equivalently the ttn_qgauge form).  f is fixed in sign by f_S(0) < 0.
"""
import sys
import json
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def tree(h):
    n = (1 << (h + 1)) - 1
    return n, [((i - 1) // 2, i) for i in range(1, n)]


def mirror_perm(n):
    """Label permutation induced by reflecting the heap-ordered tree
    (swaps left/right at every node; restricted to root swap it is the
    L<->R exchange composed with internal reflections, an automorphism)."""
    # reflect: node at depth d, index k within depth -> index (2^d-1-k)
    img = np.zeros(n, dtype=np.int64)
    for v in range(n):
        d = int(np.floor(np.log2(v + 1)))
        k = v - ((1 << d) - 1)
        img[v] = ((1 << d) - 1) + ((1 << d) - 1 - k)
    N = 1 << n
    b = np.arange(N, dtype=np.int64)
    out = np.zeros(N, dtype=np.int64)
    for v in range(n):
        out |= ((b >> v) & 1) << img[v]
    return out


def generator(n, edges, q):
    w1 = 1.0 / (q * q + 1.0); w0 = (q * q - 1.0) / (q * q + 1.0)
    N = 1 << n
    b = np.arange(N, dtype=np.int64)
    rows, cols, vals = [], [], []
    diag = np.zeros(N)
    for (i, j) in edges:
        bi = (b >> i) & 1; bj = (b >> j) & 1
        act = ~((bi == 1) & (bj == 1))
        base = b & ~np.int64((1 << i) | (1 << j))
        for (ci, cj, w) in ((0, 0, w0), (0, 1, w1), (1, 0, w1)):
            nb = base | (ci << i) | (cj << j)
            m = act & (nb != b)
            rows.append(b[m]); cols.append(nb[m]); vals.append(np.full(m.sum(), w))
            diag[b[m]] -= w
    G = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(N, N)).tocsr() + sp.diags(diag)
    return G


def analyse(q, h, k=6):
    n, edges = tree(h)
    N = 1 << n
    full = N - 1
    G = generator(n, edges, q)
    zeros = n - np.array([bin(x).count('1') for x in range(N)])
    lpi = zeros * np.log(q * q - 1.0)
    lpi[full] = -np.inf
    lpi -= np.log(np.sum(np.exp(lpi[:full])))       # log pi
    idx = np.arange(full)                             # drop all-ones
    sp_ = np.exp(0.5 * lpi[idx])
    Gs = G[idx][:, idx]
    S = sp.diags(sp_) @ Gs @ sp.diags(1.0 / sp_)
    S = 0.5 * (S + S.T)
    if full <= 4000:
        ev, U = np.linalg.eigh(S.toarray())
        o = np.argsort(-ev)[:k]; ev = ev[o]; U = U[:, o]
    else:
        ev, U = spla.eigsh(S.tocsc(), k=k, which='LA', tol=1e-14, maxiter=100000)
        o = np.argsort(-ev); ev = ev[o]; U = U[:, o]
    # drop stationary (ev ~ 0)
    keep = np.abs(ev) > 1e-9 * max(1.0, np.abs(ev).max())
    ev = ev[keep]; U = U[:, keep]
    lam = -ev
    # top eigenspace: the cluster within 1e-3 of the smallest rate
    cl = np.where(lam < lam[0] + 1e-3 * lam[0] + 1e-12)[0]
    perm = mirror_perm(n)[idx]
    pos = np.full(N, -1); pos[idx] = np.arange(full)
    P = pos[perm]
    Ucl = U[:, cl]
    # swap operator in the cluster (pi is swap invariant)
    Sw = Ucl.T @ Ucl[P, :]
    Sw = 0.5 * (Sw + Sw.T)
    se, sv = np.linalg.eigh(Sw)
    V = Ucl @ sv
    Hc = V.T @ (S @ V)
    res = {}
    fS = fA = None
    for c in range(V.shape[1]):
        vec = V[:, c]
        rate = -float(Hc[c, c])
        f = vec / sp_
        if se[c] > 0.5 and (fS is None or rate < res['mu_S']):
            fS = f; res['mu_S'] = rate
        elif se[c] < -0.5 and (fA is None or rate < res.get('mu_A', np.inf)):
            fA = f; res['mu_A'] = rate
    pi = np.exp(lpi[idx])
    if fS[0] > 0:
        fS = -fS
    nrm = np.sqrt(np.sum(pi * fS * fS)); fS /= nrm
    E_S = float(np.sum(pi * np.abs(fS)))
    b_root = full ^ 1
    leaf = n - 1
    b_leaf = full ^ (1 << leaf)
    res['lnA_root'] = float(np.log(abs(fS[pos[b_root]]) * E_S))
    res['lnA_leafS'] = float(np.log(abs(fS[pos[b_leaf]]) * E_S))
    if fA is not None:
        fA /= np.sqrt(np.sum(pi * fA * fA))
        comb = fS[pos[b_leaf]] * fS + fA[pos[b_leaf]] * fA
        res['lnA_leafPair'] = float(np.log(np.sum(pi * np.abs(comb))))
    phi0 = 1.0 / (float(q) ** n + 1.0)
    Nn = -phi0 / fS[pos[0]]
    Z = lambda b: phi0 + Nn * fS[pos[b]]
    Lmask = 0
    for v in range(n):
        vv = v
        while vv > 0 and vv not in (1, 2):
            vv = (vv - 1) // 2
        if vv == 1:
            Lmask |= 1 << v
    res.update(dict(q=q, h=h, n=n, phi0=phi0, N=float(Nn),
                    ln_mn=float(np.log(((Nn**2 + phi0**2) * (float(q)**(2 * n) - 1) + 1) / float(q)**n)),
                    theta=float(Nn * E_S / (2 * phi0)),
                    Q_root_out=float(Z(b_root)), p_n=float(Z(Lmask)),
                    f0_over_max=float(abs(fS[pos[0]]) / np.abs(fS).max()),
                    lam_next=float(lam[len(cl)]) if len(lam) > len(cl) else None,
                    cluster=len(cl)))
    th = res['theta']
    res['lnA_check'] = float(np.log(2 * phi0 * (res['Q_root_out'] - phi0) * th / Nn**2))
    return res


def leading(h, q, probe):
    """Derived leading order: root 2^h p^-(h-1); leaf 2^(h-1) p^-(2h-1)."""
    p = q / (q * q + 1.0)
    if probe == 'root':
        return (h - 1) * np.log(1 / p) + h * np.log(2)
    return (2 * h - 1) * np.log(1 / p) + (h - 1) * np.log(2)


def table(path='results/largeq/exact.jsonl'):
    """Print increments and residuals/p against the leading order.  Rows
    past the double-precision floor (h=2: q>256; h=3: q>64) are skipped."""
    D = {}
    for l in open(path):
        d = json.loads(l); D[(d['h'], d['q'])] = d
    good = lambda h, q: (h <= 2 and q <= 256) or (h == 3 and q <= 64)
    for q in sorted({k[1] for k in D}):
        p = q / (q * q + 1)
        row = []
        for h in (1, 2, 3):
            if not good(h, q) or (h, q) not in D:
                continue
            d = D[(h, q)]
            row.append('h%d root %.3f (%+.2fp) leaf %.3f (%+.2fp) theta %.4f' % (
                h, d['lnA_root'], (d['lnA_root'] - leading(h, q, 'root')) / p,
                d['lnA_leafS'], (d['lnA_leafS'] - leading(h, q, 'leaf')) / p, d['theta']))
        print('q=%g p=%.4f | ' % (q, p) + ' | '.join(row))


if __name__ == '__main__':
    if sys.argv[1] == 'table':
        table(); sys.exit()
    qs = [float(x) for x in sys.argv[1].split(',')]
    hs = [int(x) for x in sys.argv[2].split(',')]
    for h in hs:
        for q in qs:
            t0 = time.time()
            try:
                r = analyse(q, h)
            except Exception as e:
                r = dict(q=q, h=h, error=repr(e))
            r['secs'] = time.time() - t0
            print(json.dumps(r), flush=True)
