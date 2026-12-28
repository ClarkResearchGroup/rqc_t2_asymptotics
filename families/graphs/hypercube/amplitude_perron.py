#!/usr/bin/env python
# -*- coding: utf-8 -*-
""" amplitude_perron.py -- amplitudes at b=0 from the Perron structure of W_T.

Theory: families/graphs/hypercube/derivations.tex sec:hcperron,
theory/gap_lower_bound.tex sec:glamp.  Output: results/amplitude_perron.json.

Notation.  y = left Perron vector of W_T (K Z_A = sum_B W(A,B) Z_B, so an eigenfunction
of K is a LEFT vector of W), h = right Perron vector.  p = the law of y modulo A <-> A^c
(the quasi-stationary law of the killed voter process), on 1 <= |A| <= n/2.
    N = E_p[1 - m_A],  Q = E_p[|A| q^-|A|],  c_1(0)/n = N^2 / (3 Q^2 (1+E)),
    rho^2 = Corr^2(|a|, f_1) = 1/(1+E),   1 + E = <p, h/h_1> / (2 Q),
up to exponentially small terms (q = 2 here).

Stages
  walsh    identities on small graphs, q = 2, 3, against a dense K or a label-space
           Walsh transform (routes do not share a line: y comes from W_T, the
           comparison from shared.kernels or from lumped_aut)
  label    exact n = 8, 16, 32: the identities read from the Aut-lumped LABEL chain,
           shell masses Y_w, B_w by Krawtchouk transform, mean-boundary chain, f(1^n)
  trunc    W_T on Aut-orbits of sets of size <= W: p, Q, N, E [approximate: truncated]
  fv       Fleming-Viot sampling of p on Q_m, m <= 48 [approximate: Monte Carlo]
  formal   the 1/m coefficients [D, formal], arithmetic only
  jchain   the rigorous depth upper bound from the isoperimetric chain, K_n control
  ritz2    second Aut level, phi-Ritz upper bound on R_2, hence D at m <= 16
  kdd      K_{d,d}, exact occupancy chain: the limits away from the tree regime
  wilson   Lipschitz constant, variance bound, additive depth lower bound
  rl       the discarded modes at b=0: Delta(T)/a^2 at n = 8, 16, 32
  labels   exact n = 8, 16, every Aut orbit of labels, both classes: (RL_b) refuted,
           (ARG) and G_n, the bounded-weight comparison prop:glargweight
  argkn    the same comparison on K_n, exact weight chain, n <= 512 (control family)
  arg32    the weight-1 odd label against b = 0 at n = 8, 16, 32, stored exact curves
  resid    eq:truncexp, with and without its c_1^-D, against direct evaluation;
           same-n local exponents of the splitting

Usage:  python amplitude_perron.py --stage NAME [--m ...]
Cap every run with perl -e 'alarm 600; exec @ARGV'.
"""
import argparse
import datetime
import itertools
import json
import math
import os
import sys
import tempfile
import time

for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
          'VECLIB_MAXIMUM_THREADS', 'NUMBA_NUM_THREADS'):
    os.environ.setdefault(v, '4')

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spl

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
for p in (HERE, ROOT):
    if p not in sys.path:
        sys.path.insert(0, p)

import gap_lower as GL                                              # noqa: E402
import lumped_aut as LA                                             # noqa: E402

RES = os.path.join(HERE, 'results')
JSON = os.path.join(RES, 'amplitude_perron.json')


def merge(key, value):
    d = {}
    if os.path.exists(JSON):
        with open(JSON) as fh:
            d = json.load(fh)
    d.setdefault('meta', {}).update(dict(
        script='families/graphs/hypercube/amplitude_perron.py',
        theory=['families/graphs/hypercube/derivations.tex sec:hcperron',
                'theory/gap_lower_bound.tex sec:glamp'],
        conventions='p = Perron law modulo complement; c_1 = f(0)^2/E_pi f^2',
        updated=datetime.datetime.now().isoformat(timespec='seconds')))
    d[key] = value
    with open(JSON, 'w') as fh:
        json.dump(d, fh, indent=1, default=float)


def popcount(x):
    return np.bitwise_count(np.asarray(x).astype(np.uint64)).astype(np.int64)


def fwht(v):
    """ Walsh-Hadamard: out[a] = sum_A v[A] (-1)^{|A & a|}. """
    v = np.array(v, dtype=float)
    N = len(v)
    h = 1
    while h < N:
        idx = np.arange(N)
        lo = idx[(idx & h) == 0]
        hi = lo | h
        x, y = v[lo].copy(), v[hi].copy()
        v[lo], v[hi] = x + y, x - y
        h <<= 1
    return v


# ---------------------------------------------------------------------- graphs
def edges_of(name):
    if name.startswith('Q'):
        m = int(name[1:])
        n = 1 << m
        return n, [(u, u | (1 << s)) for u in range(n) for s in range(m) if not (u >> s) & 1]
    if name.startswith('K'):
        n = int(name[1:])
        return n, list(itertools.combinations(range(n), 2))
    if name == 'Petersen':
        out = [(i, (i + 1) % 5) for i in range(5)] + [(i, i + 5) for i in range(5)]
        out += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
        return 10, out
    raise ValueError(name)


def W_full(n, edges, q):
    """ W on all 2^n subsets from lem:glwalsh; independent of the label kernel. """
    eta = q / (q * q + 1.)
    N = 1 << n
    A = np.arange(N, dtype=np.int64)
    R, C, V = [], [], []
    for (i, j) in edges:
        ii, jj = (A >> i) & 1, (A >> j) & 1
        same = np.where(ii == jj)[0]
        R.append(same), C.append(same), V.append(np.ones(len(same)))
        diff = np.where(ii != jj)[0]
        u = np.where(ii[diff] == 1, i, j)
        v = np.where(ii[diff] == 1, j, i)
        R.extend([diff, diff])
        C.extend([diff & ~(1 << u), diff | (1 << v)])
        V.extend([eta * np.ones(len(diff))] * 2)
    return sp.csr_matrix((np.concatenate(V) / len(edges),
                          (np.concatenate(R), np.concatenate(C))), shape=(N, N))


def perron_pair(W, n):
    """ Left and right Perron vectors of W_T, on the full index range 0..2^n-1 with
    zeros at empty/full. """
    N = 1 << n
    keep = np.arange(1, N - 1)
    T = W[keep][:, keep].tocsc()
    if N <= 300:
        ev, vl, vr = sla.eig(T.toarray(), left=True, right=True)
        k = int(np.argmax(ev.real))
        lam, yy, hh = float(ev[k].real), np.abs(vl[:, k].real), np.abs(vr[:, k].real)
    else:
        lam, hh = spl.eigs(T, k=1, which='LR', tol=1e-13, ncv=60)
        lam2, yy = spl.eigs(T.T.tocsc(), k=1, which='LR', tol=1e-13, ncv=60)
        assert abs(lam[0] - lam2[0]) < 1e-11
        lam, yy, hh = float(lam[0].real), np.abs(yy[:, 0].real), np.abs(hh[:, 0].real)
    y = np.zeros(N)
    h = np.zeros(N)
    y[keep], h[keep] = yy, hh
    return lam, y, h


def stage_walsh():
    out = []
    cases = [('Q2', 2), ('Q3', 2), ('Q4', 2), ('K6', 2), ('K8', 2), ('Petersen', 2),
             ('Q2', 3), ('Q3', 3), ('Q4', 3), ('K6', 3), ('K8', 3), ('Petersen', 3)]
    for name, q in cases:
        t0 = time.time()
        n, edges = edges_of(name)
        d = 2 * len(edges) / n
        N = 1 << n
        rho, y, hr = perron_pair(W_full(n, edges, q), n)
        comp = (N - 1) ^ np.arange(N)
        y = (y + y[comp]) / 2
        hr = (hr + hr[comp]) / 2
        wt = popcount(np.arange(N))
        x = float(q) ** (-wt.astype(float))
        eps = float(q) ** (-n)
        c = -float(y @ x) / (1 + eps)
        yh = y.copy()
        yh[0], yh[N - 1] = c, c
        f = fwht(yh)
        par = wt % 2
        nu = ((q + 1.) / (2 * q)) ** (n - wt) * ((q - 1.) / (2 * q)) ** wt
        pi = nu * (par == 0)
        pi /= pi.sum()
        # h from the labels: E_nu[Z_A f], which must be the right Perron vector
        h = fwht(nu * f)
        ratio = hr[1:N - 1][y[1:N - 1] > 0] / h[1:N - 1][y[1:N - 1] > 0]
        scale = float(np.median(ratio))
        m_A = (x + eps / x) / (1 + eps)
        f0 = float(y @ (1 - m_A))
        rec = dict(graph=name, q=q, n=n, rho=rho,
                   n_support=int((y > 1e-12 * y.max()).sum()),
                   n_zero_on_T=int((y[1:N - 1] <= 1e-12 * y.max()).sum()),
                   odd_class_sup=float(np.abs(f[par == 1]).max() / np.abs(f).max()),
                   mean_pi=float(pi @ f), f0_formula=f0, f0_direct=float(f[0]),
                   argmax_signed_is_0=bool(int(np.argmax(f)) == 0),
                   argmax_abs_is_0=bool(int(np.argmax(np.abs(f))) == 0),
                   norm_identity=float(abs((pi @ f ** 2) * (1 + eps) / 2 / (y @ h) - 1)),
                   h_boundary=[float(h[0]), float(h[N - 1])],
                   right_vector_spread=float(ratio.max() / ratio.min() - 1))
        if n <= 10:
            P = GL.dense_K(n, edges, q)
            r1 = np.abs(P @ f - rho * f).max() / np.abs(f).max()
            r2 = np.abs(f @ P - rho * f).max() / np.abs(f).max()
            rec['eig_residual'] = float(min(r1, r2))
        # shell recursion  B_w - X Y_w = eta (B_{w+1} + B_{w-1})
        eta = q / (q * q + 1.)
        adj = np.zeros(N, dtype=float)
        for (i, j) in edges:
            A = np.arange(N, dtype=np.int64)
            adj += ((A >> i) & 1) != ((A >> j) & 1)
        Y = np.bincount(wt, weights=y, minlength=n + 1)
        B = np.bincount(wt, weights=y * adj, minlength=n + 1)
        X = len(edges) * (1 - rho)
        res = [B[w] - X * Y[w] - eta * (B[w + 1] + B[w - 1]) for w in range(1, n)]
        rec['shell_residual'] = float(np.max(np.abs(res)) / B.max())
        # the ANOVA form, q general; vertex-transitive graphs only
        s = (wt <= n // 2)
        pA = 2 * y * (wt < n / 2) + y * (wt == n / 2)
        pA /= pA.sum()
        one = (1 << np.arange(n))
        hA = h / float(h[one].mean())
        Qv = float(pA @ (wt * x))
        Nv = float(pA @ (1 - m_A))
        Ev = float(pA @ hA) / (q * Qv) - 1.
        # Corr^2 direct
        Ew = float(pi @ wt)
        Vw = float(pi @ (wt - Ew) ** 2)
        Vf = float(pi @ f ** 2)
        corr2 = float((pi @ ((wt - Ew) * f)) ** 2 / Vw / Vf)
        c1 = float(f[0] ** 2 / Vf)
        rec.update(c1=c1, c1_over_n=c1 / n, corr2=corr2, N=Nv, Q=Qv, E_from_pairing=Ev,
                   one_over_1pE=1 / (1 + Ev), E_abs_f=float(pi @ np.abs(f)) / math.sqrt(Vf),
                   A_L1=abs(f[0]) * float(pi @ np.abs(f)) / Vf,
                   wall_s=time.time() - t0)
        out.append(rec)
        print({k: (round(v, 8) if isinstance(v, float) else v) for k, v in rec.items()
               if k in ('graph', 'q', 'c1_over_n', 'corr2', 'one_over_1pE', 'norm_identity',
                        'right_vector_spread', 'eig_residual', 'argmax_abs_is_0',
                        'shell_residual', 'odd_class_sup', 'n_zero_on_T')}, flush=True)
    merge('walsh', out)


# ---------------------------------------------------------------------- label
def krawtchouk(n):
    C = [[math.comb(a, b) if 0 <= b <= a else 0 for b in range(n + 1)] for a in range(n + 1)]
    K = [[0] * (n + 1) for _ in range(n + 1)]
    for w in range(n + 1):
        for k in range(n + 1):
            K[w][k] = sum((-1) ** j * C[k][j] * C[n - k][w - j]
                          for j in range(0, min(k, w) + 1) if w - j <= n - k)
    return K


def shell_masses(n, F, X, d):
    """ Y_w = 2^-n sum_k F[k] K_w(k), F[k] = sum_{|a|=k} f(a); B from the tridiagonal
    solve; returns Y[1..n-1], B[1..n-1] (lists index w). """
    K = krawtchouk(n)
    Y = np.zeros(n + 1)
    err = np.zeros(n + 1)
    for w in range(n + 1):
        terms = [F[k] * float(K[w][k]) for k in range(n + 1)]
        Y[w] = math.fsum(terms) * 2.0 ** (-n)
        err[w] = math.fsum(abs(t) for t in terms) * 2.0 ** (-n) * 2e-13
    Yint = Y[1:n]
    T = np.eye(n - 1) - .4 * (np.eye(n - 1, k=1) + np.eye(n - 1, k=-1))
    B = np.linalg.solve(T, X * Yint)
    B = np.concatenate([[0], B, [0]])
    return Y, B, err


def split_J(bbar, n, nE, x0, dps=None):
    """ Even and odd tops of the tridiagonal chain with profile bbar[1..n-1], by
    shooting from w = 1 to the middle in mpmath.  Returns x_even, x_odd in units of
    the U operator (X = |E|(1-lambda)). """
    import mpmath as mp
    mp.mp.dps = dps or int(n * 0.6) + 60
    H = n // 2
    b = [None] + [mp.mpf(float(v)) for v in bbar[1:H + 1]]

    def shoot(x):
        t0, t1 = mp.mpf(0), mp.mpf(1)
        for w in range(1, H):
            t0, t1 = t1, (1 - x / b[w]) * t1 * mp.mpf(5) / 2 - t0
        # t1 = t(H), t0 = t(H-1)
        return t0, t1, (1 - x / b[H]) * t1 * mp.mpf(5) / 2 - 2 * t0

    xe = mp.findroot(lambda x: shoot(x)[2], (mp.mpf(x0) * (1 - mp.mpf(1) / 10 ** 6),
                                             mp.mpf(x0)), solver='secant', tol=1e-40,
                     verify=False)
    xo = mp.findroot(lambda x: shoot(x)[1], (xe, xe * (1 + mp.mpf(1) / 10 ** 8)),
                     solver='secant', tol=1e-40, verify=False)
    return float(xe), float(xo), float(xo - xe)


def stage_label(ns=(8, 16, 32)):
    import amplitude_theory as AT
    out = {}
    for n in ns:
        t0 = time.time()
        m = int(math.log2(n))
        d = m
        nE = n * m / 2
        reps, stab, ng, M, Pi, src = AT.load_aut_chain(n, 0)
        ev, F_, res, method = AT.sym_eig(M, Pi, k=(5 if len(reps) > AT.DENSE_MAX else None))
        wt = popcount(reps)
        f = F_[:, 0].copy()
        b = int(np.flatnonzero(reps == 0)[0])
        f *= np.sign(f[b])
        lam = float(ev[0])
        X = nE * (1 - lam)
        size = ng / stab.astype(float)
        hist = [math.fsum((size[wt == k] * f[wt == k]).tolist()) for k in range(n + 1)]
        Y, B, err = shell_masses(n, hist, X, d)
        Ewt = float(Pi @ wt)
        Vwt = float(Pi @ (wt - Ewt) ** 2)
        corr2 = float((Pi @ ((wt - Ewt) * f)) ** 2 / Vwt)
        c1 = float(f[b] ** 2)
        # p modulo complement
        P = np.zeros(n // 2 + 1)
        for w in range(1, n // 2 + 1):
            P[w] = Y[w] + Y[n - w] if w < n / 2 else Y[w]
        Yt = float(P.sum())
        c = float(Y[0])                 # the coefficient of Z_empty
        ww = np.arange(n // 2 + 1)
        x = 2.0 ** (-ww.astype(float))
        mA = (x + 2.0 ** (-n) / x) / (1 + 2.0 ** (-n))
        Nv = float((P @ (1 - mA)) / Yt)
        Qv = float(P @ (ww * x)) / Yt
        c1_formula_noE = n * Nv ** 2 / (3 * Qv ** 2)
        allones = np.flatnonzero(reps == (1 << n) - 1)
        rec = dict(
            n=n, m=m, lam=lam, route='exact lumped (Aut, even class); even top is the class '
            'top by thm:glperron', method=method, resid=float(res[0]),
            lam2=float(ev[1]), R1=n * (1 - lam), R2=n * (1 - float(ev[1])),
            D1=float(np.log(ev[0] / ev[1]) / np.log(1 / ev[0])),
            c1=c1, c1_over_n=c1 / n, corr2=corr2, E_from_corr=1 / corr2 - 1,
            N=Nv, Q=Qv, Y_total=Yt, y_empty_coeff=c,
            f0_over_Ytot_vs_N=float(f[b] / Yt) / Nv,
            identity_c1_vs_corr2=c1 / (c1_formula_noE * corr2),
            P_w=[float(v / Yt) for v in P], Y_err=[float(v) for v in err[:n // 2 + 1]],
            Bbar_w=[None] + [float(B[w] / Y[w]) for w in range(1, n)],
            B1_over_dY1=float(B[1] / (d * Y[1])))
        rec['ibar_w'] = [None] + [float((d * w - B[w] / Y[w]) / 2) for w in range(1, n // 2 + 1)]
        if allones.size:
            i1 = int(allones[0])
            rec['f_allones_over_f0'] = float(f[i1] / f[b])
        rec['argmax_abs_is_0'] = bool(int(np.argmax(np.abs(f))) == b)
        rec['min_f_over_f0'] = float(f.min() / f[b])
        rec['max_f_over_f0'] = float(f.max() / f[b])
        i_min = int(np.argmin(f))
        rec['argmin_rep'] = int(reps[i_min])
        rec['argmin_weight'] = int(wt[i_min])
        # mean-boundary chain
        bbar = rec['Bbar_w']
        x_e, x_o, dx = split_J(bbar, n, nE, X)
        rec['J_mean_boundary'] = dict(x_even=x_e, X=X, x_odd=x_o, dX=dx,
                                      delta_lambda=dx / nE,
                                      delta_2n=dx / nE * 2.0 ** n)
        rec['wall_s'] = time.time() - t0
        out[str(n)] = rec
        print(n, {k: rec[k] for k in ('c1_over_n', 'corr2', 'E_from_corr', 'N', 'Q',
                                      'identity_c1_vs_corr2', 'B1_over_dY1',
                                      'f_allones_over_f0', 'argmax_abs_is_0',
                                      'min_f_over_f0', 'D1', 'R2')}, flush=True)
        print('  P_w', np.round(rec['P_w'][:9], 5), ' ibar', np.round(rec['ibar_w'][1:8], 4))
        print('  J', rec['J_mean_boundary'], flush=True)
    merge('label', out)


# ---------------------------------------------------------------------- trunc
def stage_trunc(spec):
    out = []
    for (m, W) in spec:
        t0 = time.time()
        orb = GL.Orbits(m, W, verbose=False)
        n = 1 << m
        U = orb.U.tocsr()
        Xr, hr = orb.top(U)
        Xl, yl = orb.top(U.T.tocsr())
        assert abs(Xr - Xl) < 1e-8 * Xr, (Xr, Xl)
        w = orb.size.astype(float)
        p = yl / yl.sum()
        h = hr / hr[np.where(orb.size == 1)[0][0]]
        x = 2.0 ** (-w)
        Qv = float(p @ (w * x))
        Nv = float(p @ (1 - x))
        Ev = float(p @ h) / (2 * Qv) - 1
        c1n = Nv ** 2 / (3 * Qv ** 2 * (1 + Ev))
        P = np.bincount(orb.size, weights=p)
        ibar = np.bincount(orb.size, weights=p * orb.i) / np.maximum(P, 1e-300)
        rec = dict(m=m, n=n, W=W, orbits=int(orb.N), X_trunc=Xr, R_trunc=2 * Xr / m,
                   N=Nv, Q=Qv, E=Ev, corr2=1 / (1 + Ev), c1_over_n=c1n,
                   c1_over_n_noE=Nv ** 2 / (3 * Qv ** 2), P_w=P.tolist(),
                   ibar_w=ibar.tolist(), tail_mass_W=float(P[-1]),
                   status='approximate: W_T truncated at size W (Dirichlet), ~P_W of '
                          'the mass missing', wall_s=time.time() - t0)
        out.append(rec)
        print({k: rec[k] for k in ('m', 'W', 'orbits', 'R_trunc', 'N', 'Q', 'E', 'corr2',
                                   'c1_over_n', 'tail_mass_W', 'wall_s')}, flush=True)
        prev = {}
        if os.path.exists(JSON):
            prev = json.load(open(JSON)).get('trunc', {})
        prev['%d_%d' % (m, W)] = rec
        merge('trunc', prev)


# ---------------------------------------------------------------------- fv
def _fv_kernel():
    import numba

    @numba.njit(cache=False)
    def run(m, N, Lmax, burn, nsnap, dt, npairs, seed):
        np.random.seed(seed)
        S = np.zeros((N, Lmax), dtype=np.int64)
        w = np.ones(N, dtype=np.int64)
        tot = N
        wmax = 8
        hist = np.zeros(Lmax + 2)
        ibar = np.zeros(Lmax + 2)
        kills = 0
        time_on = 0.
        t = 0.
        tnext = burn
        snap = 0
        pair_sum = 0.
        pair_sq = 0.
        pair_n = 0
        overlap2 = 0.
        Q_sum = 0.
        N_sum = 0.
        I_half = 0.
        D2_half = 0.
        n_sys = 0
        xs = np.zeros(Lmax * Lmax, dtype=np.int64)
        perm = np.arange(m)
        Bp = np.zeros(Lmax, dtype=np.int64)
        ETA = .4
        while snap < nsnap:
            # draw a system proportional to its size
            s = np.random.randint(N)
            if np.random.random() * wmax >= w[s]:
                continue
            dtt = 1. / (m * tot)
            t += dtt
            if t >= burn:
                time_on += dtt
            ws = w[s]
            i = np.random.randint(ws)
            l = np.random.randint(m)
            xi = S[s, i]
            j = xi ^ (1 << l)
            inside = False
            for k in range(ws):
                if S[s, k] == j:
                    inside = True
                    break
            if not inside:
                r = np.random.random()
                if r < ETA:
                    if ws == 1:
                        # A \ i = empty: leaves T
                        kill = True
                    else:
                        S[s, i] = S[s, ws - 1]
                        w[s] = ws - 1
                        tot -= 1
                        kill = False
                elif r < 2 * ETA:
                    if ws + 1 >= Lmax or (m < 7 and ws + 1 > (1 << (m - 1))):
                        # Dirichlet at n/2: stay in this well (the mirror is A^c)
                        kill = True
                    else:
                        S[s, ws] = j
                        w[s] = ws + 1
                        tot += 1
                        if ws + 1 > wmax:
                            wmax = ws + 1
                        kill = False
                else:
                    kill = True
                if kill:
                    if t >= burn:
                        kills += 1
                    o = np.random.randint(N)
                    while o == s:
                        o = np.random.randint(N)
                    tot += w[o] - w[s]
                    w[s] = w[o]
                    for k in range(w[o]):
                        S[s, k] = S[o, k]
            if t >= tnext:
                tnext += dt
                snap += 1
                wmax = int(w.max())
                for s2 in range(N):
                    ws = w[s2]
                    hist[ws] += 1
                    ii = 0
                    d2 = 0
                    for a in range(ws):
                        for b in range(a + 1, ws):
                            x = S[s2, a] ^ S[s2, b]
                            pc = 0
                            while x:
                                x &= x - 1
                                pc += 1
                            if pc == 1:
                                ii += 1
                            elif pc == 2:
                                d2 += 1
                    ibar[ws] += ii
                    wgt = 2.0 ** (-ws)
                    Q_sum += ws * wgt
                    N_sum += 1 - wgt
                    I_half += ii * wgt
                    D2_half += d2 * wgt
                    n_sys += 1
                for _ in range(npairs):
                    a = np.random.randint(N)
                    b = np.random.randint(N)
                    if a == b:
                        continue
                    wa, wb = w[a], w[b]
                    np.random.shuffle(perm)
                    for k in range(wb):
                        x = S[b, k]
                        y = 0
                        for c in range(m):
                            y |= ((x >> c) & 1) << perm[c]
                        Bp[k] = y
                    L = 0
                    for k in range(wa):
                        for k2 in range(wb):
                            xs[L] = S[a, k] ^ Bp[k2]
                            L += 1
                    v = np.sort(xs[:L])
                    val = 0.
                    i2 = 0
                    while i2 < L:
                        i3 = i2
                        while i3 < L and v[i3] == v[i2]:
                            i3 += 1
                        c = i3 - i2
                        if c >= 2:
                            val += 4.0 ** c - 1 - 3 * c
                            if c == 2:
                                overlap2 += 2.0 ** (-wa - wb) * 9.
                        i2 = i3
                    val *= 2.0 ** (-wa - wb)
                    pair_sum += val
                    pair_sq += val * val
                    pair_n += 1
        return (hist, ibar, kills, time_on, n_sys, Q_sum, N_sum, I_half, D2_half,
                pair_sum, pair_sq, pair_n, overlap2)
    return run


def stage_fv(ms, N=20000, nsnap=300, npairs=20000, seed=1, Lmax=64):
    run = _fv_kernel()
    res = {}
    for m in ms:
        t0 = time.time()
        out = run(m, N, Lmax, 20. / m, nsnap, 2. / m, npairs, seed + m)
        hist, ibar, kills, ton, ns, Qs, Ns, Ih, D2h, ps, pq, pn, ov2 = out
        Pw = hist / hist.sum()
        Qv, Nv = Qs / ns, Ns / ns
        pm = ps / pn
        se = math.sqrt(max(pq / pn - pm * pm, 0) / pn)
        Ev = pm / (3 * Qv * Qv)
        X = kills / ton / N
        rec = dict(m=m, N_sys=N, nsnap=nsnap, n_pairs=int(pn), R_fv=2 * X / m, X=X,
                   Q=Qv, N=Nv, E=Ev, E_se=se / (3 * Qv * Qv), corr2=1 / (1 + Ev),
                   c1_over_n=Nv ** 2 / (3 * Qv ** 2 * (1 + Ev)),
                   mE=m * Ev, P_w=Pw[:13].tolist(),
                   ibar_w=[float(ibar[w] / max(hist[w], 1)) for w in range(13)],
                   I_half=Ih / ns, D2_half=D2h / ns, E_k2=ov2 / pn / (3 * Qv * Qv),
                   status='approximate: Fleming-Viot, exp. small parity terms dropped',
                   wall_s=time.time() - t0)
        res[str(m)] = rec
        print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in rec.items()
               if k in ('m', 'R_fv', 'Q', 'N', 'E', 'E_se', 'mE', 'c1_over_n', 'I_half',
                        'wall_s')}, flush=True)
        prev = {}
        if os.path.exists(JSON):
            prev = json.load(open(JSON)).get('fv', {})
        prev[str(m)] = rec
        merge('fv', prev)


# ---------------------------------------------------------------------- formal
def stage_formal():
    l2, l3 = math.log(2), math.log(3)
    lh = math.log(1.5)
    P1 = lambda s: 4. / (5 * (2 - s)) * ((s - 1) * l2 - (2 * s - 1) * math.log(2 - s))
    # Q: s d/ds P at 1/2, central difference
    hh = 1e-6
    sP1 = .5 * (P1(.5 + hh) - P1(.5 - hh)) / (2 * hh)
    Ncoef = -P1(.5)
    Qcoef = sP1
    a = 2 * Ncoef / (2. / 3) - 2 * Qcoef / (4. / 9) - 6. / 25
    rec = dict(
        P1_at_half=P1(.5), P1_at_half_closed=-(4. / 15) * l2,
        Q1=Qcoef, Q1_closed=(8. / 45) * l2 - (8. / 15) * lh,
        Y1_coef=-(1 + 2 * l2) / 5,
        c1_coefficient=a, c1_coefficient_closed=(12. / 5) * lh - 6. / 25,
        E_coefficient=6. / 25, allones_margin=(6. / 5) * l3,
        A_L1_coefficient=a / 2,
        check_recursion=None,
        status='[D, formal]: order 1/m, Q_m and any d-regular family with codegree '
               't = o(d) at this order; ignores O(1/m^2)')
    # the same coefficients from the recursion, no generating function: solve the
    # order-1/d shell equations on w = 1..W by a tridiagonal solve (W large).
    W = 200
    w = np.arange(1, W + 1, dtype=float)
    Y0 = 2.0 ** (-w)
    I0 = .8 * (w - 1) * 2.0 ** (-w)
    Ip = np.append(I0[1:], 0.)
    Im = np.insert(I0[:-1], 0, 0.)
    rhs = -(6. / 25) * Y0 + 2 * I0 - .8 * (Ip + Im)
    # (w - 3/5) Y1_w - (2/5)(w+1) Y1_{w+1} - (2/5)(w-1) Y1_{w-1} = rhs, and sum Y1 = 0
    A = np.zeros((W, W))
    for k in range(W):
        A[k, k] = w[k] - .6
        if k + 1 < W:
            A[k, k + 1] = -.4 * (w[k] + 1)
        if k >= 1:
            A[k, k - 1] = -.4 * (w[k] - 1)
    # the operator has the null direction of the eigenvalue problem; fix by least squares
    A2 = np.vstack([A, np.ones(W)])
    b2 = np.append(rhs, 0.)
    sol, *_ = np.linalg.lstsq(A2, b2, rcond=None)
    rec['check_recursion'] = dict(Y1_1=float(sol[0]), residual=float(np.abs(A @ sol - rhs).max()),
                                  Ncoef=float(-(sol @ 2.0 ** (-w))),
                                  Qcoef=float(sol @ (w * 2.0 ** (-w))))
    print(rec)
    merge('formal', rec)


# ---------------------------------------------------------------------- jchain
def _j_kernel():
    import numba

    @numba.njit(cache=False)
    def iterate(beta, logw, rm, rp, u0, tmax, targets, chk):
        """ t(w) = tau(w) u(w), tau = q^-min(w, n-w): the bulk of t lies far below the
        double-precision range from n ~ 4096. """
        n = len(beta) - 1
        u = u0.copy()
        new = u.copy()
        out = np.full(len(targets), -1.0)
        log_scale = 0.
        k = 0
        T = 0
        while T < tmax:
            if T % chk == 0:
                vmax = -1e300
                for w in range(1, n):
                    if u[w] > 0:
                        v = logw[w] + np.log(u[w])
                        if v > vmax:
                            vmax = v
                s = 0.
                for w in range(1, n):
                    if u[w] > 0:
                        s += np.exp(logw[w] + np.log(u[w]) - vmax)
                ld = vmax + np.log(s) + log_scale
                while k < len(targets) and ld <= np.log(targets[k]):
                    out[k] = T
                    k += 1
                if k == len(targets):
                    break
                mx = u.max()
                if mx < 1e-100:
                    u /= mx
                    log_scale += np.log(mx)
            for w in range(1, n):
                new[w] = u[w] - beta[w] * (u[w] - .4 * (rm[w] * u[w - 1] + rp[w] * u[w + 1]))
            u, new = new, u
            T += 1
        return out, T
    return iterate


def diag_upper(n, b, nE, targets, tmax, chk=1):
    """ alpha sum_w C(n,w) (J^T w_hat)(w), with J from the profile b, q = 2.  An upper
    bound on diag_0(T) on any graph (prop:glsuper), an equality on K_n. """
    from scipy.special import gammaln
    beta = np.zeros(n + 1)
    beta[1:n] = np.asarray(b, float) / nE
    ww = np.arange(n + 1, dtype=float)
    mw = np.minimum(ww, n - ww)
    eps = 2.0 ** (-min(n, 1000))
    alpha = n * math.log(2. / 3) + math.log((1 + eps) / 2)
    logw = alpha + gammaln(n + 1) - gammaln(ww + 1) - gammaln(n - ww + 1) - mw * math.log(2)
    x = 2.0 ** (-np.minimum(ww, 1000)) + 2.0 ** (-np.minimum(n - ww, 1000))
    t = np.zeros(n + 1)
    t[1:n] = 1 - x[1:n] / (1 + eps)
    u = t * 2.0 ** np.minimum(mw, 1000)
    u = np.where(mw > 1000, 1.0, u)
    rm, rp = np.zeros(n + 1), np.zeros(n + 1)
    rm[1:n] = 2.0 ** (mw[1:n] - mw[0:n - 1])
    rp[1:n] = 2.0 ** (mw[1:n] - mw[2:n + 1])
    iterate = _j_kernel()
    out, Tend = iterate(beta, logw, rm, rp, u, tmax, np.array(targets, float), chk)
    return out, Tend


def stage_jchain(ms=(2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13)):
    from scipy.special import gammaln
    res = {}
    # K_n control: the bound is an equality there
    ctrl = []
    for n in (8, 16, 32):
        nE = n * (n - 1) / 2
        b = np.array([w * (n - w) for w in range(1, n)], float)
        r, Tend = diag_upper(n, b, nE, [1e-3, 1e-6], 200 * n * n)
        # independent: weight chain of K_n, even class
        import amplitude_theory as AT
        ks, Mk, Pk = AT.kn_same_weight_chain(n, 0)
        Mk = Mk.toarray() if sp.issparse(Mk) else np.asarray(Mk)
        i0 = list(ks).index(0)
        v = np.zeros(len(ks))
        v[i0] = 1.
        Ts = {}
        T = 0
        while len(Ts) < 2:
            val = v[i0] / Pk[i0] - 1
            for t in (1e-3, 1e-6):
                if val <= t and t not in Ts:
                    Ts[t] = T
            v = v @ Mk
            T += 1
        ctrl.append(dict(n=n, T_J=[float(x) for x in r], T_exact=[Ts[1e-3], Ts[1e-6]]))
        print('control K_n', ctrl[-1], flush=True)
    res['control_Kn'] = ctrl
    rows = []
    for m in ms:
        t0 = time.time()
        n = 1 << m
        nE = n * m / 2
        b = GL.cube_profile(m)
        r, Tend = diag_upper(n, b, nE, [1e-3], int(40 * n * m * m + 2000),
                            chk=max(1, n // 256))
        rec = dict(m=m, n=n, T_J_1e3=float(r[0]), per_site=float(r[0]) / n,
                   per_site_over_lnn=float(r[0]) / n / math.log(n),
                   per_site_over_ln2n=float(r[0]) / n / math.log(n) ** 2,
                   lower_rank1_56=5. / 6 * math.log(.75 * n / 1e-3), wall_s=time.time() - t0)
        rows.append(rec)
        print(rec, flush=True)
    res['cube'] = rows
    res['status'] = 'rigorous upper bound on diag_0(T), hence on T_diag(eps): prop:glsuper'
    merge('jchain', res)


# ---------------------------------------------------------------------- ritz2
def ritz_levels(start, canon, boundary, internal, kmax, depth=None, nlev=6):
    """ gap_lower.phi_ritz, returning the lowest nlev eigenvalues. """
    SQ = GL.SQ3_5
    index = {start: 0}
    order = [start]
    level = [0]
    entries = {}
    ii = 0
    while ii < len(order):
        S = order[ii]
        j = ii
        ii += 1
        out = {}

        def add(T, c):
            out[T] = out.get(T, 0.) + c
        for (u, v, mu) in boundary(S):
            add(S, .8 * mu)
            add(canon(S, u, v), -.2 * mu)
            if len(S) < kmax:
                add(canon(S, None, v), -SQ * mu)
        for (u, v) in internal(S):
            add(S, .4)
            add(canon(S, u, None), -SQ)
            add(canon(S, v, None), -SQ)
        for T, c in out.items():
            if T not in index:
                if depth is not None and level[j] >= depth:
                    continue
                index[T] = len(order)
                order.append(T)
                level.append(level[j] + 1)
            entries[(index[T], j)] = entries.get((index[T], j), 0.) + c
    N = len(order)
    C = np.zeros((N, N))
    for (a, b), c in entries.items():
        C[a, b] = c
    logw = np.full(N, np.nan)
    logw[0] = 0.
    frontier = [0]
    while frontier:
        nxt = []
        for b in frontier:
            for a in np.nonzero(C[:, b])[0]:
                if np.isnan(logw[a]) and C[b, a] != 0:
                    logw[a] = logw[b] + np.log(C[a, b] / C[b, a])
                    nxt.append(int(a))
        frontier = nxt
    D = np.exp(.5 * (logw[:, None] - logw[None, :]))
    Ms = C / D
    ev = np.linalg.eigvalsh((Ms + Ms.T) / 2)
    return ev[:nlev], N


def stage_ritz2(ms=(4, 5, 6, 7, 8, 10, 12, 16, 20), k=3, depth=None):
    """ All Aut orbits of phi_S with |S| <= k: the uniform pair state needs the pairs at
    every distance, so a BFS depth cut (as in the R_1 column) would miss R_2. """
    rows = []
    prev = {}
    if os.path.exists(JSON):
        p = json.load(open(JSON)).get('ritz2', {})
        prev = p if isinstance(p, dict) else {}
    for m in ms:
        t0 = time.time()
        ev, N = ritz_levels((0,), GL.canon_cube, *GL.cube_moves(m), k, depth)
        R = 2 * ev / m
        rec = dict(m=m, k=k, orbits=N, R=[float(x) for x in R],
                   D=float((R[1] - R[0]) / R[0]),
                   R2_minus_2R1=float(R[1] - 2 * R[0]),
                   m_times=float(m * (R[1] - 2 * R[0])),
                   status='Ritz: R[j] upper bounds on the j-th Aut even level up to '
                          'exp. small class terms [approximate as estimates]',
                   wall_s=time.time() - t0)
        prev['%d_k%d' % (m, k)] = rec
        print({a: rec[a] for a in ('m', 'k', 'orbits', 'D', 'R2_minus_2R1', 'm_times', 'wall_s')},
              [round(x, 5) for x in rec['R'][:3]], flush=True)
        merge('ritz2', prev)


# ---------------------------------------------------------------------- kdd
def stage_kdd(ds=(64, 256, 1024, 4096), W=40):
    """ K_{d,d}: W_T on occupancy pairs (w1, w2), w1 + w2 <= W [exact lumping, cut at W].
    Vertex-transitive with codegree d: tests thm:glamp away from the tree regime. """
    rows = []
    for d in ds:
        idx = {}
        for a in range(W + 1):
            for b in range(W + 1 - a):
                if a + b:
                    idx[(a, b)] = len(idx)
        Rr, Cc, Vv = [], [], []
        for (a, b), k in idx.items():
            bd = a * (d - b) + b * (d - a)
            Rr.append(k), Cc.append(k), Vv.append(float(bd))
            for (na, nb, r) in ((a - 1, b, a * (d - b)), (a, b + 1, a * (d - b)),
                                (a, b - 1, b * (d - a)), (a + 1, b, b * (d - a))):
                if (na, nb) in idx and r:
                    Rr.append(k), Cc.append(idx[(na, nb)]), Vv.append(-.4 * r)
        U = sp.csr_matrix((Vv, (Rr, Cc)), shape=(len(idx), len(idx))).toarray()
        ev, vl, vr = sla.eig(U, left=True, right=True)
        ev = ev.real
        k = int(np.argmin(ev))
        y, h = np.abs(vl[:, k].real), np.abs(vr[:, k].real)
        ww = np.array([a + b for (a, b) in idx], float)
        p = y / y.sum()
        h = h / h[idx[(1, 0)]]
        x = 2.0 ** (-ww)
        Qv, Nv = float(p @ (ww * x)), float(p @ (1 - x))
        Ev = float(p @ h) / (2 * Qv) - 1
        rows.append(dict(d=d, n=2 * d, R=2 * float(ev[k]) / d, N=Nv, Q=Qv, E=Ev,
                         dE=d * Ev, c1_over_n=Nv ** 2 / (3 * Qv ** 2 * (1 + Ev)),
                         route='exact occupancy chain, cut at w1+w2 <= %d [approximate at '
                               'the cut]' % W))
        print({k2: (round(v, 6) if isinstance(v, float) else v) for k2, v in rows[-1].items()
               if k2 != 'route'}, flush=True)
    merge('kdd', rows)


# ---------------------------------------------------------------------- wilson
def stage_wilson():
    import amplitude_theory as AT
    data = json.load(open(JSON)).get('label', {})
    reach = json.load(open(os.path.join(RES, 'amplitude_theory.json')))['reach']['same_b0']
    rows = []
    for n in (8, 16, 32):
        rec = data[str(n)]
        m = rec['m']
        lam = rec['lam']
        Pw = np.array(rec['P_w'])
        ww = np.arange(len(Pw))
        wbar = float(Pw @ ww)
        sigma = wbar / n
        # f normalised E_pi f^2 = 1; Y' = f(0)/N
        Y = math.sqrt(rec['c1']) / rec['N']
        Delta = 4 * Y * sigma
        v = Delta ** 2
        C = v / (1 - lam ** 2)
        f0 = math.sqrt(rec['c1'])
        def T_W(eps):
            a = math.sqrt(eps * (C + 1) / (1 - eps))
            return math.log(f0 / a) / math.log(1 / lam)
        chk = dict(n=n, wbar=wbar, Delta=Delta, v=v, Var_bound=C, f0=f0,
                   T_W_1e3=T_W(1e-3), T_W_1e6=T_W(1e-6))
        if n <= 16:
            # the inequalities at every T, on the exact chain
            reps, stab, ng, M, Pi, _ = AT.load_aut_chain(n, 0)
            ev, F, _, _ = AT.sym_eig(M, Pi, k=None)
            f = F[:, 0].copy()
            i0 = int(np.flatnonzero(reps == 0)[0])
            f *= np.sign(f[i0])
            pT = np.zeros(len(reps))
            pT[i0] = 1.
            worst, vmax = 1e300, 0.
            for T in range(0, 40 * n):
                a_ = float(pT @ f)
                vr = float(pT @ f ** 2) - a_ ** 2
                vmax = max(vmax, vr)
                L1 = float(np.abs(pT - Pi).sum())
                worst = min(worst, L1 / (a_ ** 2 / (C + 1 + a_ ** 2)) if a_ else 1e300)
                pT = pT @ M
            chk.update(max_var_over_T=vmax, min_L1_over_bound=worst)
        rows.append(chk)
        print(rows[-1], flush=True)
    merge('wilson', rows)


# ---------------------------------------------------------------------- rl
def stage_rl():
    import amplitude_theory as AT
    out = []
    amp = json.load(open(os.path.join(RES, 'amplitude_theory.json')))
    for n in (8, 16):
        reps, stab, ng, M, Pi, src = AT.load_aut_chain(n, 0)
        ev, F, res, method = AT.sym_eig(M, Pi)
        b = int(np.flatnonzero(reps == 0)[0])
        c = F[b, :] ** 2
        ev = np.asarray(ev)
        rows = []
        for a in (.3, .1, .03, .01):
            T = math.log(c[0] / a) / math.log(1 / ev[0])
            Dl = float((c[1:] * np.abs(ev[1:]) ** T).sum())
            rows.append(dict(a=a, T=T, Delta=Dl, Delta_over_a2=Dl / a ** 2))
        out.append(dict(n=n, route='exact, all Aut even modes', c=[float(x) for x in c[:6]],
                        lam=[float(x) for x in ev[:6]], rows=rows,
                        c2_over_c1sq=float(c[1] / c[0] ** 2)))
        print(out[-1], flush=True)
    r = amp['same']['32']['even']
    c1 = r['b0']['c1']
    cn = r['b0']['c_next_visible']
    lam = r['lam']
    rows = []
    for a in (.3, .1, .03, .01):
        T = math.log(c1 / a) / math.log(1 / lam[0])
        Dl = sum(cn[j] * lam[j + 1] ** T for j in range(len(cn)))
        rows.append(dict(a=a, T=T, Delta=Dl, Delta_over_a2=Dl / a ** 2))
    out.append(dict(n=32, route='exact lumped, the 5 next Aut even modes only (a lower '
                    'bound on Delta)', c=[c1] + cn, lam=lam, rows=rows,
                    c2_over_c1sq=cn[0] / c1 ** 2))
    print(out[-1], flush=True)
    merge('rl', out)


# ---------------------------------------------------------------------- labels
def _label_kernel():
    import numba

    @numba.njit(parallel=True, cache=False)
    def step(G, H, mi, mj, p_00, p_11, p_up, p_dn, p_sw):
        """ H = K G, K acting on functions, rows of G are labels' density ratios.
        (K_e g)(00) = p_00 g(00) + p_up g(11), (K_e g)(11) = p_dn g(00) + p_11 g(11),
        (K_e g)(01) = (1 - p_sw) g(01) + p_sw g(10). """
        B, N = G.shape
        E = len(mi)
        for c in numba.prange(B):
            g = G[c]
            h = H[c]
            for a in range(N):
                s = 0.
                for e in range(E):
                    x = (a >> mi[e]) & 1
                    y = (a >> mj[e]) & 1
                    mask = (1 << mi[e]) | (1 << mj[e])
                    if x == y:
                        a0 = a & ~mask
                        a1 = a | mask
                        if x == 0:
                            s += p_00 * g[a0] + p_up * g[a1]
                        else:
                            s += p_dn * g[a0] + p_11 * g[a1]
                    else:
                        s += (1 - p_sw) * g[a] + p_sw * g[a ^ mask]
                h[a] = s / E
    return step


def stage_labels(ns=(8, 16), eps0=.1):
    """ Every label orbit, both classes, exact.  diag_b(T) by batch propagation of the
    density ratio g_T = K^T delta_b / pi(b), read two ways: g_T(b) - 1 directly, and
    <g_s, g_t>_pi - 1 at s + t = T.  The two agree to round-off (recorded). """
    from shared import kernels as SK
    import amplitude_theory as AT
    ke = np.asarray(SK.edge_kernel(2, 'same'), float)
    p_up, p_dn, p_sw = float(ke[0, 3]), float(ke[3, 0]), float(ke[1, 2])
    p_00, p_11 = float(ke[0, 0]), float(ke[3, 3])
    assert abs(p_00 + p_up - 1) < 1e-14 and abs(p_11 + p_dn - 1) < 1e-14
    assert abs(ke[1, 1] + p_sw - 1) < 1e-14
    step = _label_kernel()
    out = {}
    for n in ns:
        t0 = time.time()
        m = int(math.log2(n))
        E = np.array([(u, u ^ (1 << k)) for u in range(n) for k in range(m)
                      if u < u ^ (1 << k)], dtype=np.int64)
        mi, mj = E[:, 0], E[:, 1]
        N = 1 << n
        pc = popcount(np.arange(N, dtype=np.uint64)).astype(np.int64)
        lognu = pc * math.log(.25) + (n - pc) * math.log(.75)
        nu = np.exp(lognu)
        reps_all, cls, pi_mass, f_val = [], [], [], []
        lam = {}
        for parity in (0, 1):
            reps, stab, ng, M, Pi, src = AT.load_aut_chain(n, parity)
            ev, F_, res, method = AT.sym_eig(M, Pi, k=(5 if len(reps) > AT.DENSE_MAX else None))
            f = F_[:, 0].copy()
            lam[parity] = float(ev[0])
            reps_all.append(np.asarray(reps, np.int64))
            cls.append(np.full(len(reps), parity))
            pi_mass.append(np.asarray(Pi, float))
            f_val.append(f)
            if parity == 0:
                b0 = int(np.flatnonzero(reps == 0)[0])
                lam1 = float(ev[0])
                c10 = float(f[b0] ** 2)
        reps = np.concatenate(reps_all)
        cl = np.concatenate(cls)
        Pm = np.concatenate(pi_mass)
        fv = np.concatenate(f_val)
        B = len(reps)
        w = popcount(reps.astype(np.uint64)).astype(np.int64)
        i0 = int(np.flatnonzero((reps == 0) & (cl == 0))[0])
        # depths: c_1(0) lam_1^T = a
        azz = (.3, .1, .03, .01)
        Tz = [int(math.ceil(math.log(c10 / a) / math.log(1 / lam1))) for a in azz]
        Tmax = max(Tz) + 1
        Thalf = (Tmax + 2) // 2
        pi_x = np.where(pc % 2 == 0, nu / nu[pc % 2 == 0].sum(), nu / nu[pc % 2 == 1].sum())
        G = np.zeros((B, N))
        for c in range(B):
            G[c, reps[c]] = 1. / pi_x[reps[c]]
        H = np.zeros((B, N))
        direct = np.full((B, Thalf + 2), np.nan)
        gram = np.full((B, 2 * Thalf + 3), np.nan)
        for t in range(Thalf + 1):
            direct[:, t] = G[np.arange(B), reps] - 1
            step(G, H, mi, mj, p_00, p_11, p_up, p_dn, p_sw)
            gram[:, 2 * t] = (G * G) @ pi_x - 1
            gram[:, 2 * t + 1] = (G * H) @ pi_x - 1
            G, H = H, G
        direct[:, Thalf + 1] = G[np.arange(B), reps] - 1
        del G, H
        common = np.arange(1, Thalf + 2)
        mask = np.isfinite(gram[:, common]) & np.isfinite(direct[:, common])
        rel = np.abs(gram[:, common] - direct[:, common]) / np.maximum(direct[:, common], 1e-3)
        control = float(rel[mask].max())
        d = gram

        # (a) (RL_b) on all labels, even class, against the even top
        ev = np.flatnonzero(cl == 0)
        c1b = fv[ev] ** 2
        order = np.argsort(c1b)
        cum = np.cumsum(Pm[ev][order])
        mass_small = float(Pm[ev][c1b <= eps0].sum())

        def rl_row(idx):
            c = ev[idx]
            cb = float(c1b[idx])
            Tstar = 0 if cb <= eps0 else int(math.ceil(math.log(cb / eps0) / math.log(1 / lam1)))
            if Tstar > 2 * Thalf:
                return None
            lead = cb * lam1 ** Tstar
            return dict(label=int(reps[c]), weight=int(w[c]), c1=cb, Tstar=Tstar,
                        diag=float(d[c, Tstar]), lead=lead, ratio=float(d[c, Tstar]) / lead,
                        pi_orbit=float(Pm[c]))
        positive = order[c1b[order] > 0]
        rl_rows = dict(smallest_c1=rl_row(int(positive[0])),
                       q10=rl_row(int(order[np.searchsorted(cum, .1)])),
                       median=rl_row(int(order[np.searchsorted(cum, .5)])),
                       b0=rl_row(int(np.flatnonzero(reps[ev] == 0)[0])))
        # (b) (ARG) and G_n
        arg_rows = []
        for a, T in zip(azz, Tz):
            lead = c10 * lam1 ** T
            dT = d[:, T]
            j = int(np.argmax(dT))
            j_ev = ev[int(np.argmax(dT[ev]))]
            odd = np.flatnonzero(cl == 1)
            j_od = odd[int(np.argmax(dT[odd]))]
            arg_rows.append(dict(
                a=a, T=T, lead=lead, diag_0=float(dT[i0]), S=float(dT[i0] / lead),
                G=float(dT[j] / lead), C_arg=float(dT[j] / dT[i0]),
                argmax=int(reps[j]), argmax_weight=int(w[j]), argmax_class=int(cl[j]),
                even=dict(label=int(reps[j_ev]), weight=int(w[j_ev]),
                          ratio=float(dT[j_ev] / dT[i0])),
                odd=dict(label=int(reps[j_od]), weight=int(w[j_od]),
                         ratio=float(dT[j_od] / dT[i0]))))
        # (c) prop:glargweight: diag_b(T) <= (1+|m|)/(1-m) 3^|b| diag_0(T), every T
        Tgrid = np.arange(0, 2 * Thalf + 1)
        ratio = d[:, Tgrid] / d[i0, Tgrid]
        bound = 3.0 ** (w + 1)
        slack = ratio / bound[:, None]
        worst = np.unravel_index(int(np.nanargmax(slack)), slack.shape)
        by_w = {}
        for k in sorted(set(w.tolist()))[:6]:
            sel = w == k
            at = [float(ratio[sel, T].max()) for T in Tz]
            by_w[str(k)] = dict(bound=3. ** (k + 1), ratio_at_a=at, a=list(azz))
        rec = dict(n=n, route='exact, batch propagation on 2^n states, every Aut orbit',
                   orbits=B, orbits_even=int((cl == 0).sum()), lam1=lam1, lam_odd=lam[1],
                   c1_0=c10, gram_vs_direct_rel=control, mass_c1_le_eps0=mass_small,
                   eps0=eps0, rl=rl_rows, arg=arg_rows,
                   weight_bound_worst=float(slack[worst]),
                   weight_bound_worst_at=dict(label=int(reps[worst[0]]), T=int(Tgrid[worst[1]])),
                   weight_bound_by_w=by_w, wall_s=time.time() - t0)
        out[str(n)] = rec
        print(json.dumps(rec, indent=0, default=float)[:3000], flush=True)
    merge('labels', out)


def _kn_row_kernel():
    import numba

    @numba.njit(cache=False)
    def run(dg, up, dn, start, lpi_row, Ts):
        """ Symmetrised tridiagonal chain S, ||S^t e_w||^2 / pi(w) - 1 = diag_w(2t), and
        <S^t e_w, S^{t+1} e_w> / pi(w) - 1 = diag_w(2t+1), with a global rescaling. """
        N = len(dg)
        out = np.full(len(Ts), np.nan)
        v = np.zeros(N)
        v[start] = 1.
        nv = v.copy()
        logs = 0.
        t = 0
        tmax = int(Ts.max()) // 2 + 1
        while t <= tmax:
            for i in range(N):
                s = dg[i] * v[i]
                if i > 0:
                    s += dn[i] * v[i - 1]
                if i < N - 1:
                    s += up[i] * v[i + 1]
                nv[i] = s
            a = 0.
            b = 0.
            for i in range(N):
                a += v[i] * v[i]
                b += v[i] * nv[i]
            for k in range(len(Ts)):
                if Ts[k] == 2 * t:
                    out[k] = np.exp(2 * logs - lpi_row + np.log(a)) - 1
                if Ts[k] == 2 * t + 1:
                    out[k] = np.exp(2 * logs - lpi_row + np.log(b)) - 1
            mx = 0.
            for i in range(N):
                v[i] = nv[i]
                if abs(v[i]) > mx:
                    mx = abs(v[i])
            if mx < 1e-50:
                for i in range(N):
                    v[i] /= mx
                logs += np.log(mx)
            t += 1
        return out
    return run


def kn_chain(n, parity):
    """ K_n weight chain in the symmetrised gauge, log pi kept to avoid underflow. """
    from scipy.special import gammaln
    ks = np.arange(parity, n + 1, 2, dtype=np.float64)
    if ks[0] == 0 and parity == 1:
        ks = ks[1:]
    E2 = n * (n - 1) / 2
    up = .1 * (n - ks) * (n - ks - 1) / 2 / E2
    dn = .9 * ks * (ks - 1) / 2 / E2
    up[-1] = 0.
    dn[0] = 0.
    dg = 1 - up - dn
    lw = gammaln(n + 1) - gammaln(ks + 1) - gammaln(n - ks + 1) + (n - ks) * np.log(3.)
    lpi = lw - np.logaddexp.reduce(lw)
    off = np.sqrt(up[:-1] * dn[1:])
    return ks, dg, off, lpi, up, dn


def stage_argkn(ns=(8, 16, 32, 64, 128, 256, 512)):
    run = _kn_row_kernel()
    out = []
    azz = (.3, .1, .03, .01)
    for n in ns:
        t0 = time.time()
        ks, dg, off, lpi, up, dn = kn_chain(n, 0)
        N = len(ks)
        ev = sla.eigvalsh_tridiagonal(dg, off, select='i', select_range=(N - 2, N - 1))
        lam = float(ev[0])
        # f_1 by inverse iteration in function gauge: no tiny entries there
        ab = np.zeros((3, N))
        ab[0, 1:] = up[:-1]
        ab[1] = dg - (lam + 1e-11)
        ab[2, :-1] = dn[1:]
        f = (ks - ks @ np.exp(lpi)).copy()
        for _ in range(6):
            f = sla.solve_banded((1, 1), ab, f)
            f /= np.sqrt(np.exp(lpi) @ f ** 2)
        rq = float(np.exp(lpi) @ (f * (dg * f + np.r_[0, dn[1:] * f[:-1]] + np.r_[up[:-1] * f[1:], 0])))
        c10 = float(f[0] ** 2)
        Tz = np.array([int(math.ceil(math.log(c10 / a) / math.log(1 / lam))) for a in azz],
                      dtype=np.int64)
        rows = {}
        for parity in (0, 1):
            ks_p, dg_p, off_p, lpi_p, _, _ = kn_chain(n, parity)
            Np = len(ks_p)
            sup = np.r_[off_p, 0.]
            sdn = np.r_[0., off_p]
            vals = np.full((Np, len(azz)), np.nan)
            for w in range(Np):
                vals[w] = run(dg_p, sup, sdn, w, float(lpi_p[w]), Tz)
            rows[parity] = (ks_p, vals)
        res = []
        d0 = rows[0][1][0]
        for k, a in enumerate(azz):
            lead = c10 * lam ** Tz[k]
            best = (-1., None, None)
            for parity in (0, 1):
                ks_p, vals = rows[parity]
                v = vals[:, k]
                j = int(np.nanargmax(v))
                if v[j] > best[0]:
                    best = (float(v[j]), int(ks_p[j]), parity)
            even = rows[0]
            res.append(dict(a=a, T=int(Tz[k]), lead=lead, diag_0=float(d0[k]),
                            S=float(d0[k] / lead), G=best[0] / lead,
                            C_arg=best[0] / float(d0[k]), argmax_weight=best[1],
                            argmax_class=best[2],
                            all_ones_ratio=float(even[1][-1, k] / d0[k])
                            if np.isfinite(even[1][-1, k]) else None))
        rec = dict(n=n, lam=lam, rq_check=rq - lam, c1_0=c10, c1_over_n=c10 / n, rows=res,
                   route='exact K_n weight chain, both classes, every weight',
                   wall_s=time.time() - t0)
        out.append(rec)
        print(n, round(c10 / n, 5), [(r['a'], r['T'], round(r['S'], 4), round(r['G'], 4),
                                      r['argmax_weight'], r['argmax_class'])
                                     for r in res], round(time.time() - t0, 1), flush=True)
    merge('argkn', out)


def stage_resid():
    """ eq:truncexp, (c_next/c_1)(eps/c_1)^D, and its form before the c_1^-D was restored,
    (c_next/c_1) eps^D, against direct evaluation. b = 0, r = 1, even Aut sector. """
    rl = json.load(open(JSON))['rl']
    rows = []
    for r in rl:
        c, lam = r['c'], r['lam']
        c1, c2, l1, l2 = c[0], c[1], lam[0], lam[1]
        Dv = math.log(l1 / l2) / math.log(1 / l1)
        for eps in (1e-3, 1e-6):
            T = math.log(c1 / eps) / math.log(1 / l1)
            direct = c2 * l2 ** T / (c1 * l1 ** T)
            rows.append(dict(n=r['n'], eps=eps, D=Dv, c2_over_c1=c2 / c1, T=T, direct=direct,
                             corrected=(c2 / c1) * (eps / c1) ** Dv,
                             printed=(c2 / c1) * eps ** Dv,
                             printed_over_direct=eps ** Dv / (eps / c1) ** Dv,
                             c1_pow_D=c1 ** Dv))
    # same-n local exponents of delta 2^n: notes' table, sec:hcamp (c = conditional at 32)
    dq = {8: 3.9345e-2, 16: 1.1991e-3, 32: 7.5711e-8}
    dk = {8: 3.6362e-2, 16: 7.1993e-4, 32: 3.1145e-8}
    ex = []
    for a, b_ in ((8, 16), (16, 32)):
        eq = math.log2(dq[b_] * 2. ** b_ / (dq[a] * 2. ** a))
        ek = math.log2(dk[b_] * 2. ** b_ / (dk[a] * 2. ** a))
        ex.append(dict(n=[a, b_], Q=eq, K=ek, difference=eq - ek))
    res = dict(rows=rows, splitting_local_exponents=ex,
               delta_ratio={str(k): dq[k] / dk[k] for k in dq},
               status='n=32 Q value conditional on class tops = Aut-invariant tops')
    print(json.dumps(res, indent=0))
    merge('resid', res)


def stage_arg32():
    """ (ARG) at the one nontrivial label with a stored exact curve at n = 32: the weight-1
    odd label (Stab chain) against b = 0 (dense row). Same reading at n = 16 as a control
    of stage labels. """
    lab = json.load(open(JSON))['label']
    out = []
    for n in (8, 16, 32):
        o = json.load(open(os.path.join(RES, 'lumped_stab_n%d_same_odd.json' % n)))['curve']['curve']
        z = json.load(open(os.path.join(RES, 'exact_dense', 'hypercube_zero_same_n%d.json' % n)))['curve']
        do = dict(zip(o['T'], o['diag']))
        dz = dict(zip(z['T'], z['diag']))
        lam, c1 = lab[str(n)]['lam'], lab[str(n)]['c1']
        rows = []
        for a in (.3, .1, .03, .01):
            T = int(math.ceil(math.log(c1 / a) / math.log(1 / lam)))
            if T in do and T in dz:
                rows.append(dict(a=a, T=T, S=dz[T] / (c1 * lam ** T), ratio_odd_to_0=do[T] / dz[T]))
        out.append(dict(n=n, rows=rows, route='exact: Stab chain (odd) over dense row (b=0)'))
        print(out[-1], flush=True)
    merge('arg32', out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', required=True)
    ap.add_argument('--m', default=None)
    ap.add_argument('--spec', default=None)
    ap.add_argument('--N', type=int, default=20000)
    ap.add_argument('--nsnap', type=int, default=300)
    ap.add_argument('--npairs', type=int, default=20000)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--k', type=int, default=3)
    a = ap.parse_args()
    if a.stage == 'walsh':
        stage_walsh()
    elif a.stage == 'label':
        stage_label(tuple(int(x) for x in a.m.split(',')) if a.m else (8, 16, 32))
    elif a.stage == 'trunc':
        stage_trunc([tuple(int(y) for y in x.split(':')) for x in a.spec.split(',')])
    elif a.stage == 'fv':
        stage_fv([int(x) for x in a.m.split(',')], N=a.N, nsnap=a.nsnap, npairs=a.npairs,
                 seed=a.seed)
    elif a.stage == 'formal':
        stage_formal()
    elif a.stage == 'jchain':
        stage_jchain(tuple(int(x) for x in a.m.split(',')) if a.m else
                     (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13))
    elif a.stage == 'ritz2':
        stage_ritz2(tuple(int(x) for x in a.m.split(',')) if a.m else
                    (4, 5, 6, 7, 8, 10, 12, 16, 20), k=a.k)
    elif a.stage == 'wilson':
        stage_wilson()
    elif a.stage == 'kdd':
        stage_kdd()
    elif a.stage == 'rl':
        stage_rl()
    elif a.stage == 'labels':
        stage_labels(tuple(int(x) for x in a.m.split(',')) if a.m else (8, 16))
    elif a.stage == 'argkn':
        stage_argkn(tuple(int(x) for x in a.m.split(',')) if a.m else
                    (8, 16, 32, 64, 128, 256, 512))
    elif a.stage == 'resid':
        stage_resid()
    elif a.stage == 'arg32':
        stage_arg32()
    else:
        raise SystemExit('unknown stage ' + a.stage)


if __name__ == '__main__':
    main()
