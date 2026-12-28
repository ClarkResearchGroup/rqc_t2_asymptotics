#!/usr/bin/env python
# -*- coding: utf-8 -*-
""" tunnelling.py -- the shell-0 even/odd pair on Q_m and the strong-additive shape.

Theory: families/graphs/hypercube/derivations.tex sec:hctunnel,
theory/gap_lower_bound.tex sec:glsweep.  Output: results/tunnelling.json.

The picture.  W_T restricted to sets is a voter process with killing.  The killing is
graph-independent per boundary event, so the path measure of the jump chain is the
biased voter Q (gain with prob q^2/(q^2+1), lose with 1/(q^2+1)) times q^-(net growth).
The only graph dependence left is the holding-time weight phi(A) = 1/(1 - X/b(A)),
X = |E|(1-lambda).  The pair splitting delta is then one functional of one object,

    S = E_Q[ prod_{i<k} phi(A_i) ; hit layer n-1 before layer 1 | start: a random edge ]

    delta q^n = (4 eta q^2 / n) * P_1 / (Q (1+E)) * S                  (two-level)

P_1, Q, E as in sec:glamp.  On K_n, S -> (3/4) n^2 at q = 2.

Stages
  dual     Pauli-support chain against the biased voter: the duality, every subset
  kn       exact K_n (mpmath shooting): delta, (27/5)(n - 22/3), S/n^2, the sweep identity
  knshape  exact K_n L1 curve against the walker form E_W[erf(g/(sqrt2 W))]
  exact    exact n = 8, 16, 32: Y^+-, B^+- by Krawtchouk, Wronskian identity, L/R split
  sweep    S by level-splitting Monte Carlo on Q_m, m = 5..24 [approximate: statistics]
  mf       mean-field shell ODE on Q_m, m <= 1280, first-moment closed forms [formal]
  profile  biased voter radial occupancy against the mean field, m = 16, 20
  slope    b(n), A_mem, p_b, T_0: assembles the table from the stages above
  hole     mean distance of the last hole from the seed
  qscan    first-moment nu_2 and K_0 at q = 2..5
  o1       the O(1) of the K_n depth law against the values in complete/README.md
  allsub   all 2^n subsets, n = 8, 16: both tops, X_I, S and V_2 at X_+, X_0, X_mid by linear
           solve (no Monte Carlo), F', first-order delta; K_n tail indices
  xi32     X_I at n = 32 from the Aut-lumped even block
  mctail   replicate spread of S at n = 32 against the exact value, by particle number
  curve    b(T), T_0(T) from the exact shell-0 curves, against the transported form
  account  the exponent accounting: ln S, the prefactor share, D(m), ln g_0
  richard  q = infinity: mean time to one hole on Q_m, own thinning kernel
  bounds   prop:glsweeplower: first-moment bound exact at n = 8, 16; sandwich for ln S;
           the row-L1 and mean-deficit consequences
  knvar    Var|S_T| on K_n at fixed L1, exact chain on the weight

Usage:  python tunnelling.py --stage NAME [--m 8,10] [--N ...]
Cap every run with perl -e 'alarm 600; exec @ARGV'.  Peak RSS <= 4 GB.
"""
import argparse
import datetime
import fcntl
import json
import math
import os
import sys
import time

for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
          'VECLIB_MAXIMUM_THREADS', 'NUMBA_NUM_THREADS'):
    os.environ.setdefault(v, '4')

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
for p in (HERE, ROOT):
    if p not in sys.path:
        sys.path.insert(0, p)

RES = os.path.join(HERE, 'results')
JSON = os.path.join(RES, 'tunnelling.json')
CACHE = os.path.join(RES, 'tunnelling_cache')
ETA = 0.4
ALPHA, BETA = 0.8, 0.2              # gain and lose probabilities of Q at q = 2
S0 = ALPHA - BETA


def merge(key, value):
    os.makedirs(RES, exist_ok=True)
    with open(JSON + '.lock', 'w') as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        d = {}
        if os.path.exists(JSON):
            with open(JSON) as fh:
                d = json.load(fh)
        d.setdefault('meta', {}).update(dict(
            script='families/graphs/hypercube/tunnelling.py',
            theory=['families/graphs/hypercube/derivations.tex sec:hctunnel',
                    'theory/gap_lower_bound.tex sec:glsweep'],
            updated=datetime.datetime.now().isoformat(timespec='seconds')))
        if isinstance(value, dict) and isinstance(d.get(key), dict):
            d[key].update(value)
        else:
            d[key] = value
        with open(JSON, 'w') as fh:
            json.dump(d, fh, indent=1, default=float)


def load():
    with open(JSON) as fh:
        return json.load(fh)


# ------------------------------------------------------------------- exact K_n chain
def kn_split(n, q=2):
    """ even and odd tops of the K_n chain by shooting (B_{w+1} + B_{w-1} =
    (1 - x/b_w) B_w / eta from B_0 = 0). """
    import mpmath as mp
    mp.mp.dps = int(n * 0.31 * math.log2(q) * 2) + 80
    eta = mp.mpf(q) / (q * q + 1)
    H = n // 2
    b = [None] + [mp.mpf(w * (n - w)) for w in range(1, H + 1)]

    def shoot(x):
        t0, t1 = mp.mpf(0), mp.mpf(1)
        for w in range(1, H):
            t0, t1 = t1, (1 - x / b[w]) * t1 / eta - t0
        return t0, t1, (1 - x / b[H]) * t1 / eta - 2 * t0
    s0 = mp.mpf(q * q - 1) / (q * q + 1)
    x0 = s0 * n * (1 - mp.mpf(1) / n)
    tol = mp.mpf(10) ** (-mp.mp.dps + 25)
    xe = mp.findroot(lambda x: shoot(x)[2], (x0 * 0.97, x0), solver='secant', tol=tol,
                     verify=False, maxsteps=200)
    xo = mp.findroot(lambda x: shoot(x)[1], (xe, xe * (1 + mp.mpf(10) ** (-6))),
                     solver='secant', tol=tol, verify=False, maxsteps=200)
    return xe, xo


def kn_sweep(n, X, q=2):
    """ S = g_2 on the K_n chain, g_w = phi_w (a g_{w+1} + c g_{w-1}), g_1 = 0, g_{n-1} = 1,
    and the left/right vectors at X. """
    import mpmath as mp
    eta = mp.mpf(q) / (q * q + 1)
    pu, pd = eta * q, eta / q
    b = lambda w: mp.mpf(w * (n - w))
    a = [mp.mpf(0)] * n
    c = [mp.mpf(0)] * n
    d = [mp.mpf(1)] * n
    r = [mp.mpf(0)] * n
    for w in range(2, n - 1):
        phi = 1 / (1 - X / b(w))
        a[w] = -phi * pd
        c[w] = -phi * pu
    r[n - 2] = -c[n - 2]
    c[n - 2] = mp.mpf(0)
    for w in range(3, n - 1):
        f = a[w] / d[w - 1]
        d[w] -= f * c[w - 1]
        r[w] -= f * r[w - 1]
    g = [mp.mpf(0)] * n
    g[n - 2] = r[n - 2] / d[n - 2]
    for w in range(n - 3, 1, -1):
        g[w] = (r[w] - c[w] * g[w + 1]) / d[w]
    return g[2]


def kn_secular(n, X, sign, q=2):
    """ Residual of 1 - X/d = eta^2 V_2(X) + sign eta q^(3-n) S(X), relative to the second
    term, on the exact K_n chain (Dirichlet at layers 1, n-1). """
    import mpmath as mp
    eta = mp.mpf(q) / (q * q + 1)
    al, be = eta * q, eta / q
    b = lambda w: mp.mpf(w * (n - w))
    phi = lambda w: 1 / (1 - X / b(w))
    # row vector x (I - Phi P) = e_2 on layers 2..n-2; V_w = x_w phi_w
    ws = list(range(2, n - 1))
    N = len(ws)
    # (I - Phi P)^T x = e_2: tridiagonal in x
    lo = [mp.mpf(0)] * N
    di = [mp.mpf(1)] * N
    up = [mp.mpf(0)] * N
    rh = [mp.mpf(0)] * N
    rh[0] = mp.mpf(1)
    for i, w in enumerate(ws):
        if i > 0:
            lo[i] = -phi(w - 1) * al          # from w-1 up to w
        if i < N - 1:
            up[i] = -phi(w + 1) * be          # from w+1 down to w
    for i in range(1, N):
        f = lo[i] / di[i - 1]
        di[i] -= f * up[i - 1]
        rh[i] -= f * rh[i - 1]
    x = [mp.mpf(0)] * N
    x[-1] = rh[-1] / di[-1]
    for i in range(N - 2, -1, -1):
        x[i] = (rh[i] - up[i] * x[i + 1]) / di[i]
    V2 = x[0] * phi(2)
    Vtop = x[-1] * phi(n - 2)
    S = al * Vtop
    d = n - 1
    T = eta * mp.mpf(q) ** (3 - n) * S
    res = 1 - X / d - eta ** 2 * V2 - sign * T
    return float(res / T), S


def stage_kn():
    import mpmath as mp
    t0 = time.time()
    rows = []
    for n in (8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096):
        xe, xo = kn_split(n)
        E = mp.mpf(n * (n - 1)) / 2
        dl = (xo - xe) / E
        v = dl * mp.mpf(2) ** n
        rec = dict(n=n, R_even=float(xe / E * n), delta_2n=float(v),
                   shift=float(n - v / (mp.mpf(27) / 5)),
                   ratio_to_form=float(v / (mp.mpf(27) / 5 * (n - mp.mpf(22) / 3))))
        if n <= 1024:
            X = (xe + xo) / 2
            S = kn_sweep(n, X)
            eta = mp.mpf(2) / 5
            B = [mp.mpf(0), mp.mpf(1)]
            bw = lambda w: mp.mpf(w * (n - w))
            for w in range(1, n // 2 + 1):
                B.append((1 - xe / bw(w)) * B[-1] / eta - B[-2])
            H = n // 2
            s = sum(B[w] ** 2 / bw(w) / (2 if w == H else 1) for w in range(1, H + 1))
            Gamma = B[1] ** 2 / s
            pred = 2 * eta / E * 8 * Gamma * S
            rec.update(S_over_n2=float(S / n ** 2), sweep_identity_ratio=float(pred / v))
            if n >= 8:
                rec['secular_residual_even'] = kn_secular(n, xe, +1)[0]
                rec['secular_residual_odd'] = kn_secular(n, xo, -1)[0]
        rows.append(rec)
        print(rec, flush=True)
    # q = 3 coefficient
    gq = []
    for q in (2, 3, 4):
        for n in (64, 128, 256, 512):
            xe, xo = kn_split(n, q)
            E = mp.mpf(n * (n - 1)) / 2
            v = (xo - xe) / E * mp.mpf(q) ** n / n
            form = mp.mpf(4 * (q * q - 1) ** 3) / (q * q * (q * q + 1))
            gq.append(dict(q=q, n=n, delta_qn_over_n=float(v), form=float(form),
                           ratio=float(v / form), n_times_defect=float(n * (1 - v / form))))
    print(gq[-4:])
    merge('kn', dict(rows=rows, general_q=gq, wall_s=time.time() - t0,
                     status='exact chain, mpmath; (27/5)(n-22/3) is D formal, sec:hctunnel'))


# ----------------------------------------------------------------- walker form on K_n
def walker_L1(g):
    """ E_{W~Exp(1)} [ erf(g/(sqrt2 W)) ]: the L1 of the mixture of Gaussian shifts g/W.
    The shifts have one sign, so the deviations add before the absolute value; the
    mixture of L1's, E_W[2 erf(g/(2 sqrt2 W))], is only an upper bound (its tail constant
    is 1.1739 instead of 0.4807).  Small g: sqrt(2/pi) g [ln(1/g) + 1 - 3 gamma/2 + ln(2)/2]. """
    from scipy.integrate import quad
    from scipy.special import erf
    f = lambda t: math.exp(t - math.exp(t)) * erf(g / math.sqrt(2) * math.exp(-t))
    v, _ = quad(f, -40, 8, limit=400)
    return v


def walker_g_of_eps(eps):
    from scipy.optimize import brentq
    return math.exp(brentq(lambda lg: walker_L1(math.exp(lg)) - eps, -60, 6))


def stage_knshape(ns=(64, 128, 256, 512, 1024, 2048, 4096)):
    from families.graphs.complete import additive as AD
    from families.graphs.complete import spectral as SP
    import mpmath as mp
    t0 = time.time()
    rows = []
    c = math.sqrt(2 / math.pi)
    gs = {e: walker_g_of_eps(e) for e in (1e-1, 1e-2, 1e-3, 1e-6)}
    C_tail = 1 - 1.5 * 0.5772156649 + 0.5 * math.log(2)
    for n in ns:
        t1 = time.time()
        lam = float(SP.weight_chain_gap(n, 2, 0))
        Ts, ea = AD.mixed_curve(n, 2, tmax=int(30 * n * max(1, math.log(n) / 3)))
        rg = -math.log(lam)
        xe, xo = kn_split(n) if n <= 2048 else (None, None)
        S = float(kn_sweep(n, (xe + xo) / 2)) if n <= 1024 else 0.75 * n ** 2
        rec = dict(n=n, lam=lam, S=S)
        for e, ge in gs.items():
            i = int(np.argmax(ea < e))
            Texact = float(Ts[i - 1] + (math.log(ea[i - 1]) - math.log(e)) /
                           (math.log(ea[i - 1]) - math.log(ea[i])))
            gamp = math.sqrt(3 / n) * S
            Tpred = math.log(gamp / ge) / rg
            bloc = float((ea[i + 3] / lam ** Ts[i + 3] - ea[i - 3] / lam ** Ts[i - 3]) / 6)
            T0 = float(Ts[i] - ea[i] / lam ** Ts[i] / bloc)
            rec[str(e)] = dict(T_exact=Texact, T_walker=Tpred, diff=Tpred - Texact,
                               diff_over_n=(Tpred - Texact) / n, b_local=bloc,
                               T0_local=T0, T0_form=math.log(gamp / 1.0) / rg - C_tail / rg)
        rows.append(rec)
        print(n, {k: (round(v['T_exact'], 2), round(v['T_walker'], 2), round(v['T0_local'], 1),
                      round(v['T0_form'], 1)) for k, v in rec.items() if k[0] == '0' or k[0] == '1'},
              round(time.time() - t1, 1), flush=True)
    merge('knshape', dict(rows=rows, g_of_eps=gs, c=c, C_tail=C_tail, wall_s=time.time() - t0,
                          status='T_exact exact chain; T_walker formal, no fitted constant'))


# --------------------------------------------------------------------- exact, n <= 32
def exact_pair(n):
    import amplitude_theory as AT
    os.makedirs(CACHE, exist_ok=True)
    out = {}
    for par in (0, 1):
        path = os.path.join(CACHE, 'n%d_p%d.npz' % (n, par))
        if os.path.exists(path):
            z = np.load(path)
            out[par] = {k: z[k] for k in z.files}
            continue
        reps, stab, ng, M, Pi, src = AT.load_aut_chain(n, par)
        ev, F_, res, method = AT.sym_eig(M, Pi, k=(4 if len(reps) > AT.DENSE_MAX else None))
        f = F_[:, 0].copy()
        wt = np.bitwise_count(reps.astype(np.uint64)).astype(np.int64)
        size = ng / stab.astype(float)
        H = [math.fsum((size[wt == k] * f[wt == k]).tolist()) for k in range(n + 1)]
        Ew = float(Pi @ wt)
        cov = float(Pi @ ((wt - Ew) * f))
        rec = dict(lam=float(ev[0]), lam2=float(ev[1]), res=float(res[0]), hist=np.array(H),
                   cov=cov)
        np.savez(path, **rec)
        out[par] = rec
        print(n, par, 'lam', ev[:2], 'res', res[0], flush=True)
    return out


def stage_exact(ns=(8, 16, 32)):
    import amplitude_perron as AP
    import mpmath as mp
    t0 = time.time()
    res = {}
    for n in ns:
        m = int(round(math.log2(n)))
        nE = n * m / 2
        H = n // 2
        P = exact_pair(n)
        Xp, Xm = nE * (1 - float(P[0]['lam'])), nE * (1 - float(P[1]['lam']))
        Yp, Bp, _ = AP.shell_masses(n, list(P[0]['hist']), Xp, m)
        Ym, Bm, _ = AP.shell_masses(n, list(P[1]['hist']), Xm, m)
        if Yp[1] < 0:
            Yp, Bp = -Yp, -Bp
        if Ym[1] < 0:
            Ym, Bm = -Ym, -Bm
        # identity: sum_{w<H} [X- B+ Y- - X+ B- Y+] = eta B-_{H-1} B+_H
        ws = np.arange(1, H)
        lhs = math.fsum((Xm * Bp[ws] * Ym[ws] - Xp * Bm[ws] * Yp[ws]).tolist())
        rhs = ETA * Bm[H - 1] * Bp[H]
        norm = math.fsum((Yp[ws] * Bm[ws]).tolist())
        direct = Xm - Xp
        mism = math.fsum((Yp[ws] * Ym[ws] * (Bp[ws] / Yp[ws] - Bm[ws] / Ym[ws])).tolist()) * Xp
        rec = dict(n=n, lam_even=float(P[0]['lam']), lam_odd=float(P[1]['lam']),
                   res=[float(P[0]['res']), float(P[1]['res'])], X_even=Xp, X_odd=Xm,
                   delta=float(P[0]['lam']) - float(P[1]['lam']),
                   Ymid_odd_over_Ymid_even=float(Ym[H] / Yp[H]),
                   wronskian_ratio=lhs / rhs, dX_direct=direct,
                   dX_main=rhs / norm, mismatch_over_main=mism / rhs,
                   dX_identity=(rhs - mism) / norm)
        rec['bbar_even'] = [None] + [float(Bp[w] / Yp[w]) for w in range(1, H + 1)]
        rec['bbar_odd'] = [None] + [float(Bm[w] / Ym[w]) for w in range(1, H)]
        rec['bbar_ratio_to_random'] = [None] + [float(Bp[w] / Yp[w] / (m * w * (n - w) / (n - 1)))
                                                for w in range(1, H + 1)]
        # left quasi-mode, normalised so that Y^L_1 = Y+_1
        kap = Yp[1] / Ym[1]
        YL = (Yp + kap * Ym) / 2
        BL = (Bp + kap * Bm) / 2
        rec['BL_over_B1_times_2w'] = [None] + [float(BL[w] / BL[1] * 2.0 ** w)
                                               for w in range(1, n)]
        rec['bbar_L'] = [None] + [float(BL[w] / YL[w]) for w in range(1, n)]
        # sweep formula: Gamma = m Y_1 (4/n) |Cov(|a|, f)|, delta = 2 eta/|E| 2^(3-n) Gamma S
        Gamma = m * Yp[1] * 4 / n * abs(float(P[0]['cov']))
        S_implied = rec['delta'] / (2 * ETA / nE * 2.0 ** (3 - n) * Gamma)
        rec.update(Gamma=float(Gamma), S_implied=float(S_implied),
                   X_mid=(Xp + Xm) / 2, Y1=float(Yp[1]), cov=float(P[0]['cov']),
                   status='exact (Aut-lumped eigenpairs); odd member conditional on class top = Aut-invariant top')
        res[str(n)] = rec
        print({k: v for k, v in rec.items() if not isinstance(v, list)}, flush=True)
    merge('exact', res)


# ---------------------------------------------------------------- Monte Carlo kernels
def _kernels():
    from numba import njit

    @njit(cache=False)
    def levels(S, m, n, X, p_gain, Lstart, Lend, dirn, Lkill, seed, rec):
        """ Level splitting.  S[ip, :Lstart] are the particles' sets.  Each particle runs
        under Q until size Lstart + dirn, or dies at Lkill; weight = prod phi over the
        states left.  Returns log of the mean weight per level, the final population, and
        the visit sums V0[w] = E_Q sum_{visits to w} prod_{i<=k} phi, V1 the same over b.
        m = 0 means K_n. """
        np.random.seed(seed)
        N, Lmax = S.shape
        T = S.copy()
        ws = np.empty(N)
        nlev = abs(Lend - Lstart)
        logf = np.zeros(nlev)
        V0 = np.zeros(Lmax + 1)
        V1 = np.zeros(Lmax + 1)
        cum = 0.
        L = Lstart
        isK = (m == 0)
        for lev in range(nlev):
            target = L + dirn
            for ip in range(N):
                w = L
                lam = 0.
                if isK:
                    b = w * (n - w)
                else:
                    e = 0
                    for a in range(w):
                        xa = S[ip, a]
                        for c in range(a + 1, w):
                            d = xa ^ S[ip, c]
                            if d & (d - 1) == 0:
                                e += 1
                    b = m * w - 2 * e
                alive = True
                while True:
                    lam -= math.log(1. - X / b)
                    if rec:
                        wgt = math.exp(cum + lam)
                        V0[w] += wgt
                        V1[w] += wgt / b
                    while True:
                        i = np.random.randint(w)
                        x = S[ip, i]
                        if isK:
                            y = np.random.randint(n)
                        else:
                            y = x ^ (1 << np.random.randint(m))
                        ok = True
                        for k in range(w):
                            if S[ip, k] == y:
                                ok = False
                                break
                        if ok:
                            break
                    if np.random.random() < p_gain:
                        deg = 0
                        if not isK:
                            for k in range(w):
                                d = y ^ S[ip, k]
                                if d & (d - 1) == 0:
                                    deg += 1
                        S[ip, w] = y
                        w += 1
                        b = w * (n - w) if isK else b + m - 2 * deg
                    else:
                        S[ip, i] = S[ip, w - 1]
                        w -= 1
                        deg = 0
                        if not isK:
                            for k in range(w):
                                d = x ^ S[ip, k]
                                if d & (d - 1) == 0:
                                    deg += 1
                        b = w * (n - w) if isK else b - m + 2 * deg
                    if w == Lkill:
                        alive = False
                        break
                    if w == target:
                        break
                    if w >= Lmax - 1:
                        alive = False
                        break
                ws[ip] = math.exp(lam) if alive else 0.
            mean = ws.mean()
            logf[lev] = math.log(mean) if mean > 0 else -np.inf
            cum += logf[lev]
            cw = np.cumsum(ws) / ws.sum()
            u = np.random.random() / N
            j = 0
            nt = abs(target)
            for ip in range(N):
                uu = u + ip / N
                while cw[j] < uu and j < N - 1:
                    j += 1
                for k in range(nt):
                    T[ip, k] = S[j, k]
            S, T = T, S
            L = target
        return logf, S, V0 / N, V1 / N

    @njit(cache=False)
    def bulk_run(m, n, X, init, stop_holes, ck, seed, shell_ck):
        """ One biased-voter run on Q_m from the set init until stop_holes sites remain.
        Boundary edges are drawn by rejection from the smaller side.  Returns Lambda =
        sum -ln(1 - X/b), the edge-time t = sum 1/b, checkpoints, the holes, shells. """
        np.random.seed(seed)
        lst = np.arange(n, dtype=np.int32)
        pos = np.arange(n, dtype=np.int32)
        w = 0
        for x0 in init:
            y0 = lst[w]
            px = pos[x0]
            lst[w] = x0
            lst[px] = y0
            pos[x0] = w
            pos[y0] = px
            w += 1
        e = 0
        for a in range(w):
            x0 = lst[a]
            for l in range(m):
                if pos[x0 ^ (1 << l)] < w:
                    e += 1
        b = m * w - e
        lam = 0.
        t = 0.
        nck = len(ck)
        Lam = np.zeros(nck)
        Tt = np.zeros(nck)
        Bb = np.zeros(nck)
        shells = np.zeros((len(shell_ck), m + 1))
        ic = 0
        seed0 = int(init[0])
        while n - w > stop_holes:
            while ic < nck and w >= ck[ic]:
                Lam[ic] = lam
                Tt[ic] = t
                Bb[ic] = b
                for js in range(len(shell_ck)):
                    if shell_ck[js] == ck[ic]:
                        for a in range(w):
                            z = int(lst[a]) ^ seed0
                            pc = 0
                            while z:
                                z &= z - 1
                                pc += 1
                            shells[js, pc] += 1
                ic += 1
            lam -= math.log(1. - X / b)
            t += 1. / b
            if 2 * w <= n:
                while True:
                    x = lst[np.random.randint(w)]
                    y = x ^ (1 << np.random.randint(m))
                    if pos[y] >= w:
                        break
            else:
                while True:
                    y = lst[w + np.random.randint(n - w)]
                    x = y ^ (1 << np.random.randint(m))
                    if pos[x] < w:
                        break
            if np.random.random() < 0.8:
                deg = 0
                for l in range(m):
                    if pos[y ^ (1 << l)] < w:
                        deg += 1
                b += m - 2 * deg
                p = pos[y]
                z2 = lst[w]
                lst[w] = y
                lst[p] = z2
                pos[y] = w
                pos[z2] = p
                w += 1
            else:
                deg = 0
                for l in range(m):
                    if pos[x ^ (1 << l)] < w:
                        deg += 1
                b += -m + 2 * deg
                p = pos[x]
                z2 = lst[w - 1]
                lst[w - 1] = x
                lst[p] = z2
                pos[x] = w - 1
                pos[z2] = p
                w -= 1
        return lam, t, Lam, Tt, Bb, lst[w:n].copy(), shells
    return levels, bulk_run


_K = {}


def kernels():
    if not _K:
        _K['l'], _K['b'] = _kernels()
    return _K['l'], _K['b']


def sweep_full(m, n, X, N, seed, rec=False):
    """ All levels 2..n-1 in the small-set kernel (n <= 128).  m = 0: K_n. """
    levels, _ = kernels()
    S = np.zeros((N, n + 1), dtype=np.int64)
    S[:, 1] = 1
    lf, _, V0, V1 = levels(S, m, n, X, ALPHA, 2, n - 1, 1, 1, seed, rec)
    return float(lf.sum()), V0, V1


def sweep_three(m, X, N, K, ls, seed, ck=None, shell_ck=None):
    """ Levels 2..ls in the small kernel, K bulk runs to ls holes, levels ls..1 on holes. """
    levels, bulk = kernels()
    n = 1 << m
    Lmax = 4 * ls
    S = np.zeros((N, Lmax), dtype=np.int64)
    S[:, 1] = 1
    lfA, SA, _, _ = levels(S, m, n, X, ALPHA, 2, ls, 1, 1, seed, False)
    if ck is None:
        ck = np.unique(np.round(2.0 ** np.arange(np.log2(ls), m, 0.25)).astype(np.int64))
    if shell_ck is None:
        shell_ck = np.array([], dtype=np.int64)
    rng = np.random.default_rng(seed)
    lam = np.zeros(K)
    tt = np.zeros(K)
    holes = np.zeros((K, ls), dtype=np.int64)
    Ls, Ts, Bs, Sh = [], [], [], []
    for k in range(K):
        init = SA[rng.integers(N)][:ls].astype(np.int32)
        l_, t_, L_, T_, B_, h_, sh_ = bulk(m, n, X, init, ls, ck, seed * 1000 + k, shell_ck)
        lam[k], tt[k] = l_, t_
        holes[k] = h_
        Ls.append(L_)
        Ts.append(T_)
        Bs.append(B_)
        Sh.append(sh_)
    mx = lam.max()
    lnfB = mx + math.log(np.mean(np.exp(lam - mx)))
    pr = np.exp(lam - mx)
    pr /= pr.sum()
    idx = rng.choice(K, N, p=pr)
    SC = np.zeros((N, Lmax), dtype=np.int64)
    SC[:, :ls] = holes[idx]
    lfC, SF, _, _ = levels(SC, m, n, X, BETA, ls, 1, -1, -1, seed + 7, False)
    last = np.bitwise_count(SF[:, 0].astype(np.uint64)).astype(float)
    return dict(xi_last=float(last.mean() / m), lnS=float(lfA.sum() + lnfB + lfC.sum()), lnA=float(lfA.sum()), lnB=float(lnfB),
                lnC=float(lfC.sum()), mean_Lam=float(lam.mean()), sd_Lam=float(lam.std()),
                t_bulk=float(tt.mean()), ck=ck, L=np.mean(Ls, 0), T=np.mean(Ts, 0),
                B=np.mean(Bs, 0), Sh=np.mean(Sh, 0))


def fv_table():
    with open(os.path.join(RES, 'amplitude_perron.json')) as fh:
        d = json.load(fh)
    out = {}
    for k, v in d['fv'].items():
        out[int(k)] = dict(R=v['R_fv'], P1=v['P_w'][1], Q=v['Q'], E=v['E'], route='FV')
    for k, v in d['label'].items():
        m = int(round(math.log2(int(k))))
        P = v['P_w'][1]
        out[m] = dict(R=v['R1'], P1=P, Q=v['Q'], E=v['E_from_corr'], route='exact')
    return out


def kn_delta_2n_over_n(n):
    return 5.4 * (1 - 22 / (3 * n)) if n > 4096 else None


def stage_sweep(ms, N=50000, reps=8, K=None, ls=32):
    res = {}
    tab = fv_table()
    ex = load().get('exact', {}) if os.path.exists(JSON) else {}
    for m in ms:
        t0 = time.time()
        n = 1 << m
        if str(n) in ex:
            X = ex[str(n)]['X_mid']
        else:
            X = m * tab[m]['R'] / 2
        rows = []
        Vs = []
        if m <= 7:
            for r in range(reps):
                v, V0, V1 = sweep_full(m, n, X, N, 10 * m + r, rec=(m <= 5))
                rows.append(dict(lnS=v))
                Vs.append(V0)
        else:
            k = K or {8: 512, 10: 512, 12: 256, 14: 128, 16: 64, 18: 32, 20: 16, 22: 8, 24: 6}.get(m, 8)
            for r in range(reps):
                rows.append(sweep_three(m, X, N, k, ls, 100 * m + r))
        ln = np.array([a['lnS'] for a in rows])
        Sm = float(np.mean(np.exp(ln - ln.mean()))) * math.exp(ln.mean())
        lnS, se = math.log(Sm), float(ln.std(ddof=1) / math.sqrt(len(ln)))
        t = tab[m]
        pref = 6.4 * t['P1'] / (t['Q'] * (1 + t['E'])) / n
        rec = dict(m=m, n=n, X=X, route_X='exact' if str(n) in ex else 'FV R',
                   route_PQE=t['route'], N=N, reps=reps, lnS=lnS, lnS_se=se, S_over_n2=Sm / n ** 2,
                   prefactor=pref, delta_2n=pref * Sm, delta_2n_over_n=pref * Sm / n,
                   status='approximate: Monte Carlo statistics; identity two-level')
        if m > 7:
            rec.update(K=k, ls=ls, lnA=float(np.mean([a['lnA'] for a in rows])),
                       lnB=float(np.mean([a['lnB'] for a in rows])),
                       lnC=float(np.mean([a['lnC'] for a in rows])),
                       sd_Lam=float(np.mean([a['sd_Lam'] for a in rows])),
                       t_bulk_m=float(np.mean([a['t_bulk'] for a in rows])) * m,
                       ck=[int(x) for x in rows[0]['ck']],
                       bbar_at_ck=np.mean([a['B'] for a in rows], 0).tolist(),
                       t_at_ck=np.mean([a['T'] for a in rows], 0).tolist())
        if Vs:
            rec['V0'] = np.mean(Vs, 0).tolist()
        rec['wall_s'] = time.time() - t0
        print({k_: v for k_, v in rec.items() if not isinstance(v, list)}, flush=True)
        merge('sweep', {str(m): rec})


# ------------------------------------------------------------------------ mean field
def _mf_kernel():
    from numba import njit

    @njit(cache=False)
    def rhs(th, m, alpha, beta, out):
        M = m + 1
        l1 = np.empty(M)
        l2 = np.empty(M)
        for r in range(M):
            a = th[r]
            if a > 0:
                l1[r] = math.log1p(math.exp(-a))
                l2[r] = a + l1[r]
            else:
                l2[r] = math.log1p(math.exp(a))
                l1[r] = -a + l2[r]
        for r in range(M):
            s = 0.
            if r > 0:
                s += r * (alpha * math.exp(min(l1[r] - l1[r - 1], 300.)) -
                          beta * math.exp(min(l2[r] - l2[r - 1], 300.)))
            if r < m:
                s += (m - r) * (alpha * math.exp(min(l1[r] - l1[r + 1], 300.)) -
                                beta * math.exp(min(l2[r] - l2[r + 1], 300.)))
            out[r] = s

    @njit(cache=False)
    def integrate(th, m, alpha, beta, t0, tmax, c, lnC, every, lnw_snap):
        M = m + 1
        k1 = np.empty(M)
        k2 = np.empty(M)
        k3 = np.empty(M)
        k4 = np.empty(M)
        y = np.empty(M)
        cap = int(60 * m / c) + 1000
        rec = np.empty((cap, 5))
        snaps = np.zeros((len(lnw_snap), M))
        isnap = 0
        t = t0
        ir = 0
        s = 0
        while t < tmax:
            if s % every == 0:
                a = -1e300
                bb_ = -1e300
                c2 = -1e300
                e_ = -1e300
                for r in range(M):
                    t1 = th[r]
                    lu = -(math.log1p(math.exp(-t1)) if t1 > 0 else (-t1 + math.log1p(math.exp(t1))))
                    lv = -(math.log1p(math.exp(t1)) if t1 < 0 else (t1 + math.log1p(math.exp(-t1))))
                    aa = lnC[r] + lu
                    bb = lnC[r] + lv
                    cc = lnC[r] + 2 * lv
                    a = max(a, aa) + math.log1p(math.exp(-abs(a - aa)))
                    bb_ = max(bb_, bb) + math.log1p(math.exp(-abs(bb_ - bb)))
                    c2 = max(c2, cc) + math.log1p(math.exp(-abs(c2 - cc)))
                rec[ir, 0] = t
                rec[ir, 1] = a
                rec[ir, 2] = bb_
                rec[ir, 3] = c2
                ir += 1
                while isnap < len(lnw_snap) and a >= lnw_snap[isnap]:
                    snaps[isnap, :] = th
                    isnap += 1
            p = (1 - math.exp(-2 * alpha * t)) / 2
            dt = c * min(1., 2 * p) / m
            rhs(th, m, alpha, beta, k1)
            y[:] = th + 0.5 * dt * k1
            rhs(y, m, alpha, beta, k2)
            y[:] = th + 0.5 * dt * k2
            rhs(y, m, alpha, beta, k3)
            y[:] = th + dt * k3
            rhs(y, m, alpha, beta, k4)
            for r in range(M):
                th[r] += dt / 6 * (k1[r] + 2 * k2[r] + 2 * k3[r] + k4[r])
            t += dt
            s += 1
        return rec[:ir], snaps
    return integrate


def mf_run(m, alpha=ALPHA, beta=BETA, tmax=3.2, c=0.05, t0=None, snap=()):
    from scipy.special import gammaln
    integrate = _K.setdefault('mf', _mf_kernel())
    r = np.arange(m + 1.)
    lnC = gammaln(m + 1) - gammaln(r + 1) - gammaln(m - r + 1)
    if t0 is None:
        t0 = 0.3 if m >= 200 else 0.05 if m >= 20 else .02
    p = (1 - np.exp(-2 * alpha * t0)) / 2
    lnu = (alpha - beta) * m * t0 + r * np.log(p) + (m - r) * np.log1p(-p)
    lnu = np.minimum(lnu, -1e-9)
    th = lnu - np.log(-np.expm1(lnu))
    rec, snaps = integrate(th.copy(), m, alpha, beta, t0, tmax, c if not snap else c / 4, lnC,
                           1 if snap else 4, np.array(sorted(snap), dtype=float))
    return rec, snaps


def _cross(t, y, level):
    i0 = int(np.argmax(y))
    idx = np.nonzero(y[i0:] < level)[0]
    if len(idx) == 0:
        return float('nan')
    i = i0 + int(idx[0])
    return float(t[i - 1] + (t[i] - t[i - 1]) * (y[i - 1] - level) / (y[i - 1] - y[i]))


def first_moment(alpha=ALPHA, beta=BETA):
    """ Front t_f(x) = first-moment time: (a-b) t = -x ln p(t) - (1-x) ln(1-p(t)),
    p(t) = (1 - exp(-2 a t))/2.  Fill: max_x [t_f(x) + h(x)/(a-b)]. """
    from scipy.optimize import brentq
    s0 = alpha - beta
    pf = lambda t: (1 - math.exp(-2 * alpha * t)) / 2

    def tf(x):
        return brentq(lambda t: s0 * t + x * math.log(pf(t)) + (1 - x) * math.log(1 - pf(t)),
                      1e-9, 40)
    h = lambda x: -x * math.log(x) - (1 - x) * math.log(1 - x)
    xs = np.linspace(.001, .999, 9981)
    F = np.array([tf(x) + h(x) / s0 for x in xs])
    i = int(np.argmax(F))
    return dict(t_half=tf(.5), t_antipode=tf(1 - 1e-9), t_fill=float(F[i]), xi_fill=float(xs[i]))


def stage_mf(ms=(5, 6, 8, 10, 12, 16, 20, 24, 40, 80, 160, 320, 640, 1280)):
    t0 = time.time()
    rows = []
    for m in ms:
        L2 = m * math.log(2)
        rec, _ = mf_run(m)
        t, lnw, lnv, lnv2 = rec[:, 0], rec[:, 1], rec[:, 2], rec[:, 3]
        th = float(np.interp(L2 - math.log(2), lnw, t))
        tf = _cross(t, lnv, 0.)
        ts = _cross(t, 2 * lnv + math.log(3) - L2, 0.)
        tc = _cross(t, lnv2 + math.log(3), 0.)
        row = dict(m=m, t_half=th, nu_half=S0 * th / math.log(2), t_fill=tf,
                   nu2=S0 * tf / math.log(2), t_shell0=ts, K0=ts / (2 * math.log(2)), t_chi=tc,
                   K_chi=tc / (2 * math.log(2)), q=1.2 * (tc - ts) / (2 * math.log(2)))
        rows.append(row)
        print({k: round(v, 5) for k, v in row.items()}, flush=True)
    # Richardson on the last two (remainder O(1/m), checked by the ratio of differences)
    def rich(key):
        a, b = rows[-2][key], rows[-1][key]
        return 2 * b - a
    lim = {k: rich(k) for k in ('t_half', 't_fill', 'nu2', 't_shell0', 'K0', 't_chi', 'K_chi', 'q')}
    fm = first_moment()
    fm['nu2'] = S0 * fm['t_fill'] / math.log(2)
    fm['p_b'] = fm['nu2'] - 1.5
    fm['K0'] = (fm['nu2'] - .5) / 1.2
    rich_check = first_moment(1.0, 1e-9)['t_antipode']
    print(lim)
    print(fm, 'Richardson-model antipode time', rich_check, math.log(1 + math.sqrt(2)))
    merge('mf', dict(rows=rows, limit_richardson=lim, first_moment=fm,
                     richardson_antipode=rich_check, wall_s=time.time() - t0,
                     status='formal: mean-field closure, m->infinity; no fit'))


def stage_dual():
    """ Lemma gldual: P D = D Q^T, P the mixed chain built from shared.kernels (independent of
    the hand rule), D(S,B) = 1[S and B disjoint], Q the biased voter.  Every subset, q = 2, 3. """
    from shared.kernels import edge_kernel
    graphs = {
        'Q2': (4, [(0, 1), (2, 3), (0, 2), (1, 3)]),
        'Q3': (8, [(a, a ^ (1 << l)) for a in range(8) for l in range(3) if a < a ^ (1 << l)]),
        'K5': (5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
        'P5': (5, [(i, i + 1) for i in range(4)]),
        'star5': (5, [(0, i) for i in range(1, 5)]),
    }
    rows = []
    for q in (2, 3):
        k = np.asarray(edge_kernel(q, 'mixed'))
        al, be = q * q / (q * q + 1.), 1 / (q * q + 1.)
        for name, (n, E) in graphs.items():
            N = 1 << n
            P = np.zeros((N, N))
            Qm = np.zeros((N, N))
            for (i, j) in E:
                for a in range(N):
                    ai, aj = (a >> i) & 1, (a >> j) & 1
                    base = a & ~(1 << i) & ~(1 << j)
                    for x in (0, 1):
                        for y in (0, 1):
                            P[a, base | (x << i) | (y << j)] += k[2 * ai + aj, 2 * x + y]
                    # voter on the set a: boundary edge moves
                    if ai != aj:
                        ins, out = (i, j) if ai else (j, i)
                        Qm[a, a | (1 << out)] += al
                        Qm[a, a & ~(1 << ins)] += be
                    else:
                        Qm[a, a] += 1
            P /= len(E)
            Qm /= len(E)
            full = N - 1
            # label a: S = zero set of a, so S and B disjoint iff B is inside the one-set of a
            D = np.array([[1. if (b & ~a) == 0 else 0. for b in range(N)] for a in range(N)])
            res = float(np.abs(P @ D - D @ Qm.T).max())
            rec = dict(q=q, graph=name, duality_residual=res)
            if name in ('Q2', 'Q3', 'K5'):
                wtS = np.array([n - bin(a).count('1') for a in range(N)], float)
                wtB = np.array([bin(a).count('1') for a in range(N)], float)
                a0, b0 = full ^ 1, 1
                pa = np.eye(N)[a0]
                pb = np.eye(N)[b0]
                dif = 0.
                for T in range(40):
                    pa = pa @ P
                    pb = pb @ Qm
                    dif = max(dif, abs(pa @ wtS - pb @ wtB))
                rec['mean_identity_max_diff'] = dif
            rows.append(rec)
            print(rec, flush=True)
    merge('dual', rows)


def stage_hole(ms=(8, 10, 12, 16), reps=4):
    """ Mean Hamming distance, in units of m, of the last hole from the seed vertex. """
    tab = fv_table()
    out = {}
    for m in ms:
        X = m * tab[m]['R'] / 2
        v = [sweep_three(m, X, 10000, 16, 32, 900 + r)['xi_last'] for r in range(reps)]
        out[str(m)] = dict(xi_last=float(np.mean(v)), se=float(np.std(v, ddof=1) / math.sqrt(reps)))
        print(m, out[str(m)], flush=True)
    merge('hole', out)


def stage_o1(eps=1e-2):
    """ The O(1) of the K_n depth law from prop:glwalker, against the complete/README.md values. """
    ge = walker_g_of_eps(eps)
    rows = []
    for q, meas in ((2, 1.64), (3, 1.64), (4, 1.70), (5, 1.76)):
        th = 2 * (q * q - 1) / (q * q + 1.)
        o1 = (math.log((q * q - 1) ** 1.5 / q ** 2) + math.log(eps / ge)) / th
        rows.append(dict(q=q, O1_form=o1, O1_item6_n4096=meas))
    print(rows)
    merge('knshape_O1', dict(eps=eps, g_eps=ge, rows=rows))


def stage_qscan(qs=(2, 3, 4, 5)):
    """ First-moment exponents at general q: nu_2(q), K_0(q) = (nu_2 - 1/2)/theta_1(q). """
    rows = []
    for q in qs:
        a, b = q * q / (q * q + 1.), 1 / (q * q + 1.)
        fm = first_moment(a, b)
        s0 = a - b
        nu2 = s0 * fm['t_fill'] / math.log(2)
        rows.append(dict(q=q, nu_half=s0 * fm['t_half'] / math.log(2), nu2=nu2, p_b=nu2 - 1.5,
                         theta1=2 * s0, K_kn=1.5 / (2 * s0), K0=(nu2 - .5) / (2 * s0),
                         xi_fill=fm['xi_fill']))
        print(rows[-1], flush=True)
    merge('qscan', rows)


# ---------------------------------------------------------------------------- profile
def stage_profile(ms=(16, 20), N=20000):
    from scipy.special import gammaln
    tab = fv_table()
    out = {}
    for m in ms:
        t0 = time.time()
        n = 1 << m
        X = m * tab[m]['R'] / 2
        targets = [n // 64, n // 8, n // 2, n - n // 8]
        ck = np.array(sorted(targets), dtype=np.int64)
        K = 8 if m >= 20 else 16
        d = sweep_three(m, X, N, K, 32, 7 * m, ck=ck, shell_ck=ck)
        rec, snaps = mf_run(m, snap=[math.log(x) for x in targets])
        r = np.arange(m + 1.)
        C = np.exp(gammaln(m + 1) - gammaln(r + 1) - gammaln(m - r + 1))
        rows = []
        for i, tg in enumerate(targets):
            Um = 1 / (1 + np.exp(-snaps[i]))
            Us = d['Sh'][i] / C
            b_mean = float(d['B'][i])
            bmf = float((C[:-1] * (m - r[:-1]) * (Um[:-1] * (1 - Um[1:]) + Um[1:] * (1 - Um[:-1]))).sum())
            rows.append(dict(w=tg, U_mf=Um.tolist(), U_sim=Us.tolist(), b_sim=b_mean,
                             b_mf_over_mw1=bmf / (m * tg * (1 - tg / n)),
                             b_over_mw1=b_mean / (m * tg * (1 - tg / n)),
                             mean_r_sim=float((d['Sh'][i] * r).sum() / d['Sh'][i].sum()),
                             mean_r_mf=float((Um * C * r).sum() / (Um * C).sum()),
                             t_sim=float(d['T'][i]) * m))
            print(m, tg, {k: round(v, 4) for k, v in rows[-1].items() if not isinstance(v, list)}, flush=True)
        out[str(m)] = dict(rows=rows, wall_s=time.time() - t0)
    merge('profile', out)


# ------------------------------------------------------------------------------- slope
def stage_slope():
    d = load()
    with open(os.path.join(RES, 'amplitude_theory.json')) as fh:
        at = json.load(fh)
    sw = d['sweep']
    kn = {r['n']: r for r in d['kn']['rows']}
    t = at['tunnel']
    AK = 1 / math.sqrt(6 * math.pi)
    rows = []
    prev = None
    for m in sorted(int(k) for k in sw):
        n = 1 << m
        s = sw[str(m)]
        dQ = s['delta_2n']
        se = s['lnS_se']
        route = 'sweep Monte Carlo'
        if str(n) in d['exact']:
            dQ = d['exact'][str(n)]['delta'] * 2.0 ** n
            se = 0.
            route = 'exact pair'
        dK = kn[n]['delta_2n'] if n in kn else 5.4 * (n - 22 / 3)
        rec = dict(m=m, n=n, delta_2n=dQ, se=se, route=route, delta_2n_over_n=dQ / n,
                   ratio_Q_K=dQ / dK, ln_ratio=math.log(dQ / dK), sweep_mc=s['delta_2n'],
                   S_over_n2=s['S_over_n2'])
        if prev:
            dm = m - prev['m']
            rec['local_exp_delta'] = (math.log(dQ) - math.log(prev['delta_2n'])) / (dm * math.log(2))
            rec['local_exp_ratio'] = (rec['ln_ratio'] - prev['ln_ratio']) / (dm * math.log(2))
            rec['local_exp_se'] = math.hypot(rec['se'], prev['se']) / (dm * math.log(2))
        rows.append(rec)
        prev = rec
    for r in rows:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    # exact members
    Amem = {}
    for ns in ('8', '16'):
        a = t['q'][ns]['A_member_L1']
        n = int(ns)
        Amem[ns] = dict(Q=[x * math.sqrt(n) / 2.0 ** n for x in a],
                        K=[x * math.sqrt(n) / 2.0 ** n for x in t['kn'][ns]['A_member_L1']])
    lp = at['landing_n32']['transport_diagnostics']
    n = 32
    bQ = lp['b_Q_1em3']['b']
    Amem['32'] = dict(Q=[bQ * 0.9669178 / t['q']['32']['splitting'] * math.sqrt(n) / 2.0 ** n],
                      K=[x * math.sqrt(n) / 2.0 ** n for x in t['kn']['32']['A_member_L1']])
    print(Amem, 'limit', AK)
    # depth from the walker form, input b only
    c = math.sqrt(2 / math.pi)
    ge = {e: walker_g_of_eps(e) for e in (1e-3, 1e-6)}
    checks = {}
    sh0 = {16: {1e-3: 205.030, 1e-6: 322.491}, 32: {1e-3: 445.212, 1e-6: 668.930}}
    cv = d['curve']     # shell-0 slope, same curve as the depths (stage curve)
    bs = {n_: {e: cv[str(n_)]['crossing'][str(e)]['b_shell0'] for e in (1e-3, 1e-6)}
          for n_ in (16, 32)}
    lam = {16: d['exact']['16']['lam_even'], 32: d['exact']['32']['lam_even']}
    for n_ in (16, 32):
        rg = -math.log(lam[n_])
        checks[str(n_)] = {}
        for e, g in ge.items():
            g0 = bs[n_][e] / (c * rg)
            Tw = math.log(g0 / g) / rg
            checks[str(n_)][str(e)] = dict(T_walker=Tw, T_shell0_exact=sh0[n_][e],
                                           diff=Tw - sh0[n_][e],
                                           T0_form=(math.log(g0) - 0.480755) / rg)
    print(checks)
    tab = fv_table()
    pred = []
    for r in rows:
        m_, n_ = r['m'], r['n']
        if m_ < 6:
            continue
        rho = 1 / math.sqrt(1 + tab[m_]['E'])
        lam_ = 1 - tab[m_]['R'] / n_
        rg = -math.log(lam_)
        rec = dict(m=m_, n=n_, R=tab[m_]['R'])
        for Z, nm in ((0.94, 'lo'), (1.0, 'hi')):
            A = AK * rho * Z / math.sqrt(n_)            # A_mem 2^-n
            b_ = r['delta_2n'] * A / lam_
            g0 = b_ / (c * rg)
            rec['b_' + nm] = b_
            rec['b_over_sqrtn_' + nm] = b_ / math.sqrt(n_)
            for e, g in ge.items():
                rec['T_%s_%s' % (e, nm)] = math.log(g0 / g) / rg
        pred.append(rec)
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in rec.items()})
    merge('slope', dict(rows=rows, A_mem_scaled=Amem, A_limit_Kn=AK, walker_checks=checks,
                        predictions=pred, g_of_eps={str(k): v for k, v in ge.items()},
                        status='delta from stage sweep; K_n exact; b at m>=6 conditional on '
                               'A_mem = 2^n rho Z/sqrt(6 pi n), Z in [0.94, 1]'))



# ------------------------------------------------------ all subsets, no Monte Carlo
def allsub_build(m):
    """ All subsets of Q_m.  Returns n, nE, b, and the boundary arcs (src, dst, gain). """
    n = 1 << m
    N = 1 << n
    A = np.arange(N, dtype=np.int64)
    edges = [(x, x ^ (1 << l)) for x in range(n) for l in range(m) if x < x ^ (1 << l)]
    b = np.zeros(N, dtype=np.int64)
    src, dst, gain = [], [], []
    for i, j in edges:
        bit = ((A >> i) ^ (A >> j)) & 1
        s = A[bit == 1]
        b[s] += 1
        mask = (1 << i) | (1 << j)
        src += [s, s]
        dst += [s | mask, s & ~mask]
        gain += [np.ones(len(s), bool), np.zeros(len(s), bool)]
    return n, len(edges), b, np.concatenate(src), np.concatenate(dst), np.concatenate(gain)


def allsub_tops(m, n, nE, b, src, dst):
    """ Tops of W_T on the even and odd complement classes, and of W_I, from the Walsh form. """
    import scipy.sparse as sp
    import scipy.sparse.linalg as sla
    N = 1 << n
    wt = np.bitwise_count(np.arange(N, dtype=np.uint64)).astype(np.int64)
    full = N - 1
    keep = (src != 0) & (dst != 0) & (src != full) & (dst != full)
    W = sp.coo_matrix((np.full(keep.sum(), ETA / nE), (src[keep], dst[keep])), shape=(N, N)).tocsr()
    W = W + sp.diags(1.0 - b / nE)
    half = np.nonzero((np.arange(N) & 1 == 0) & (np.arange(N) != 0))[0]       # sets avoiding site 0
    tops = {}
    for sigma, name in ((1, 'even'), (-1, 'odd')):
        S = W[half][:, half] + sigma * W[half][:, full ^ half]
        v0 = np.exp(-0.5 * wt[half]) * (1 if sigma == 1 else wt[half] - n / 2 + 0.1)
        ev = sla.eigs(S, k=1, which='LR', v0=v0, tol=1e-13, ncv=40, return_eigenvectors=False)
        tops[name] = float(ev[0].real)
    inner = np.nonzero((wt >= 2) & (wt <= n - 2))[0]
    WI = W[inner][:, inner]
    ev = sla.eigs(WI, k=1, which='LR', v0=np.exp(-0.5 * np.minimum(wt[inner], n - wt[inner])),
                  tol=1e-13, ncv=40, return_eigenvectors=False)
    tops['I'] = float(ev[0].real)
    return tops, wt, inner


class SweepSolve:
    """ V_2(X), S(X) by a linear solve of (I - Phi Q_I^T) nu = Phi mu_0: the resolvent, so it
    also returns the analytic continuation past X_I, where the series diverges. """

    def __init__(self, m):
        import scipy.sparse as sp
        self.m = m
        self.n, self.nE, self.b, src, dst, gain = allsub_build(m)
        self.src, self.dst = src, dst
        self.tops, self.wt, self.inner = allsub_tops(m, self.n, self.nE, self.b, src, dst)
        N = 1 << self.n
        pos = -np.ones(N, dtype=np.int64)
        pos[self.inner] = np.arange(len(self.inner))
        k = (pos[src] >= 0) & (pos[dst] >= 0)
        val = np.where(gain[k], ALPHA, BETA) / self.b[src[k]]
        self.Qi = sp.coo_matrix((val, (pos[src[k]], pos[dst[k]])),
                                shape=(len(self.inner),) * 2).tocsr()
        self.bi = self.b[self.inner].astype(float)
        self.wti = self.wt[self.inner]
        # uniform edge: |A| = 2 with the two sites adjacent
        mu = np.zeros(len(self.inner))
        for s, w in enumerate(self.wti):
            if w == 2:
                a = int(self.inner[s])
                x = [i for i in range(self.n) if (a >> i) & 1]
                if bin(x[0] ^ x[1]).count('1') == 1:
                    mu[s] = 1
        self.mu = mu / mu.sum()

    def nu(self, X):
        import scipy.sparse as sp
        import scipy.sparse.linalg as sla
        phi = 1 / (1 - X / self.bi)
        A = sp.identity(len(self.inner), format='csr') - sp.diags(phi) @ self.Qi.T
        rhs = phi * self.mu
        if len(self.inner) < 2000:
            return sla.spsolve(A.tocsc(), rhs)
        x, info = sla.gmres(A, rhs, tol=1e-12, atol=0, restart=200, maxiter=20000) \
            if False else sla.gmres(A, rhs, rtol=1e-12, atol=0, restart=200, maxiter=2000)
        res = np.linalg.norm(A @ x - rhs) / np.linalg.norm(rhs)
        if res > 1e-9:
            raise RuntimeError('solve residual %g' % res)
        return x

    def VS(self, X):
        v = self.nu(X)
        return float(v[self.wti == 2].sum()), float(ALPHA * v[self.wti == self.n - 2].sum())

    def F(self, X):
        return 1 - X / self.m - ETA ** 2 * self.VS(X)[0]


def stage_allsub(ms=(3, 4)):
    res = {}
    for m in ms:
        t0 = time.time()
        s = SweepSolve(m)
        n, nE = s.n, s.nE
        lp, lm, lI = s.tops['even'], s.tops['odd'], s.tops['I']
        Xp, Xm, XI = nE * (1 - lp), nE * (1 - lm), nE * (1 - lI)
        tw = ETA * 2.0 ** (3 - n)
        Vp, Sp = s.VS(Xp)
        Vm, Sm = s.VS(Xm)
        resid_p = 1 - Xp / m - ETA ** 2 * Vp - tw * Sp
        resid_m = 1 - Xm / m - ETA ** 2 * Vm + tw * Sm
        # X_0: F = 0, by secant from the two tops (only the even side is below X_I at n = 8)
        a, b_ = Xp, (Xp + min(Xm, XI)) / 2
        fa, fb = s.F(a), s.F(b_)
        for _ in range(30):
            c = b_ - fb * (b_ - a) / (fb - fa)
            a, fa = b_, fb
            b_, fb = c, s.F(c)
            if abs(fb) < 1e-12:
                break
        X0 = b_
        h = 1e-4
        Fp = (s.F(X0 + h) - s.F(X0 - h)) / (2 * h)
        Xmid = (Xp + Xm) / 2
        S0 = s.VS(X0)[1]
        Smid = s.VS(Xmid)[1]
        Sd = (s.VS(Xp + h)[1] - s.VS(Xp - h)[1]) / (2 * h)
        Fpp = (s.F(Xp + h) - s.F(Xp - h)) / (2 * h) - tw * Sd    # F_+ = F - T, even member
        first = 2 * tw * S0 / abs(Fp) / nE
        delta = lp - lm
        rec = dict(m=m, n=n, lam_even=lp, lam_odd=lm, lam_I=lI, X_plus=Xp, X_0=X0, X_mid=Xmid,
                   X_minus=Xm, X_I=XI, tail_index_X0=XI / X0, tail_index_Xmid=XI / Xmid,
                   hypothesis_holds_at_X_minus=bool(Xm < XI), S_Xplus=Sp, S_X0=S0, S_Xmid=Smid,
                   S_Xminus_continued=Sm, V2_Xplus=Vp, resid_even=resid_p, resid_odd=resid_m,
                   one_over_Fprime_X0=1 / abs(Fp), one_over_Fplus_prime_Xplus=1 / abs(Fpp),
                   delta=delta, first_order_delta=first, first_order_over_delta=first / delta,
                   S_implied_F=delta * abs(Fp) * nE / (2 * tw),
                   S_implied_Fplus=delta * abs(Fpp) * nE / (2 * tw),
                   wall_s=time.time() - t0,
                   status='exact: all subsets, float64 linear solves; no Monte Carlo')
        print(rec, flush=True)
        res[str(n)] = rec
    # K_n: X_- against X_I, tail index
    from scipy.linalg import eigh_tridiagonal
    kn = []
    for n in (8, 16, 32, 64, 128, 256, 512):
        nE = n * (n - 1) / 2
        xe, xo = kn_split(n)
        w = np.arange(2, n - 1, dtype=float)
        bw = w * (n - w)
        d = 1 - bw / nE
        e = ETA * np.sqrt(bw[:-1] * bw[1:]) / nE
        top = eigh_tridiagonal(d, e, select='i', select_range=(len(d) - 1, len(d) - 1))[0][0]
        XI = nE * (1 - top)
        kn.append(dict(n=n, X_plus=float(xe), X_minus=float(xo), X_I=float(XI),
                       tail_index=float(XI / ((xe + xo) / 2)), holds=bool(xo < XI)))
    print(kn)
    merge('allsub', dict(res, kn=kn))


def stage_xi32():
    """ X_I at n = 32: top of Pi K Pi on the Aut even block, Pi removing the Walsh layers
    0, 1, n-1, n; in the even class those are the constant and the weight mode. """
    import scipy.sparse.linalg as sla
    import amplitude_theory as AT
    out = {}
    for n in (16, 32):
        t0 = time.time()
        reps, stab, ng, M, Pi, _ = AT.load_aut_chain(n, 0)
        m = int(round(math.log2(n)))
        wt = np.bitwise_count(reps.astype(np.uint64)).astype(float)
        E_ = n - 2 * wt
        # Walsh coordinates are orthogonal for the uniform measure on labels, not for pi:
        # W_I is the coordinate projection in the Walsh basis
        u = ng / stab.astype(float)
        u = u / u.sum()
        cm = float(u @ E_)

        def proj(f):
            f = f - (u @ f)
            g = E_ - cm
            return f - g * (u @ (f * g)) / (u @ (g * g))

        def mv(x):
            return proj(M @ proj(x))
        N = len(reps)
        A = sla.LinearOperator((N, N), matvec=mv, dtype=float)
        rng = np.random.default_rng(3)
        v0 = (wt - wt.mean()) ** 2 + rng.normal(size=N) * 0.01
        vals = sla.eigs(A, k=2, which='LR', v0=v0, ncv=24, tol=1e-8, maxiter=100,
                        return_eigenvectors=False)
        top = float(np.max(vals.real))
        nE = n * m / 2
        out[str(n)] = dict(n=n, lam_I=top, X_I=nE * (1 - top), wall_s=time.time() - t0,
                           status='exact, Aut even block')
        print(out[str(n)], flush=True)
    merge('xi32', out)


def _mc_rep(arg):
    m, n, X, N, seed = arg
    return sweep_full(m, n, X, N, seed)[0]


def stage_mctail(N_list=(40000, 400000, 1000000), reps_list=(400, 120, 32), m=5, seed0=7000):
    import multiprocessing as mpr
    d = load()
    n = 1 << m
    X = d['exact'][str(n)]['X_mid']
    Sx = d['exact'][str(n)]['S_implied']
    out = d.get('mctail', {}).get(str(m), {})
    for N, reps in zip(N_list, reps_list):
        if str(N) in out:
            continue
        t0 = time.time()
        args = [(m, n, X, N, seed0 + N // 1000 + r) for r in range(reps)]
        with mpr.get_context('fork').Pool(4) as p:
            ln = np.array(p.map(_mc_rep, args, chunksize=1))
        S = np.exp(ln)
        out[str(N)] = dict(N=N, reps=reps, mean=float(S.mean()),
                           se=float(S.std(ddof=1) / math.sqrt(reps)),
                           q10=float(np.quantile(S, .1)), q90=float(np.quantile(S, .9)),
                           exact=Sx, deficit=float(1 - S.mean() / Sx),
                           wall_s=time.time() - t0)
        print(out[str(N)], flush=True)
        merge('mctail', {str(m): out})


def stage_curve():
    """ Late slope and offset from the exact shell-0 curves.  L[i] is depth i + 1. """
    d = load()
    c = math.sqrt(2 / math.pi)
    Cw = 1 - 1.5 * 0.5772156649015329 + 0.5 * math.log(2)
    ge = {e: walker_g_of_eps(e) for e in (1e-3, 1e-6)}
    out = {}
    for n, deps in ((16, (205, 322, 400, 450)), (32, (445, 669, 1000, 1600))):
        z = np.load(os.path.join(RES, 'ladder_aut', 'n%d_mixed_curve_ckpt.npz' % n))
        L = z['L1']
        lam = d['exact'][str(n)]['lam_even']
        r = -math.log(lam)
        T = np.arange(1.0, len(L) + 1)
        g = L / lam ** T
        rows = []
        for t in deps:
            k = t - 1
            b = float((g[k + 3] - g[k - 3]) / 6)
            T0 = float(t - g[k] / b)
            g0 = b / (c * r)
            rows.append(dict(T=t, L1=float(L[k]), b=b, T0=T0,
                             T0_form=(math.log(g0) - Cw) / r, C_implied=math.log(g0) - r * T0))
        Tc = {}
        for e, g_e in ge.items():
            i = int(np.argmax(L < e))
            t_ = float(T[i - 1] + (math.log(L[i - 1]) - math.log(e)) /
                       (math.log(L[i - 1]) - math.log(L[i])))
            k = int(round(t_)) - 1
            b = float((g[k + 3] - g[k - 3]) / 6)
            g0 = b / (c * r)
            Tc[str(e)] = dict(T_exact=t_, b_shell0=b, T_form=math.log(g0 / g_e) / r,
                              err_pct=100 * (math.log(g0 / g_e) / r - t_) / t_,
                              T0_form=(math.log(g0) - Cw) / r)
        out[str(n)] = dict(rows=rows, crossing=Tc)
        print(n, rows, Tc, flush=True)
    b = out['32']['rows'][-1]['b']
    lam = d['exact']['32']['lam_even']
    dl = d['exact']['32']['delta']
    A = b * lam / dl
    E_ = fv_table()[5]['E']
    A_form = 2.0 ** 32 / math.sqrt(1 + E_) / math.sqrt(6 * math.pi * 32)
    out['Z32'] = dict(b_inf=b, A_mem=A, Z=A / A_form,
                      note='late b = delta A_mem / lambda defines A_mem from the curve')
    print(out['Z32'])
    merge('curve', out)


def exact_lnS(d, n):
    """ ln S at X_mid: linear solve at n <= 16, delta and F' at n = 32. """
    if str(n) in d.get('allsub', {}):
        return math.log(d['allsub'][str(n)]['S_Xmid'])
    return math.log(d['exact'][str(n)]['S_implied'])


def stage_account():
    d = load()
    sw, mf = d['sweep'], {r['m']: r for r in d['mf']['rows']}
    kn = {r['n']: r for r in d['kn']['rows']}
    tab = fv_table()
    ms = sorted(int(k) for k in sw)
    rows = []
    prevm = None
    AK = 1 / math.sqrt(6 * math.pi)
    c = math.sqrt(2 / math.pi)
    for m in ms:
        n = 1 << m
        s = sw[str(m)]
        t = tab[m]
        if m <= 5:
            lnS = exact_lnS(d, n)
            se = 0.0
        else:
            lnS, se = s['lnS'], s['lnS_se']
        pQ = t['P1'] / (t['Q'] * (1 + t['E']))
        # K_n: delta 2^n = 6.4/n * pK * S_K
        if n <= 1024:
            xe, xo = kn_split(n)
            dK = kn[n]['delta_2n'] if n in kn else 5.4 * (n - 22 / 3)
            SK = float(kn_sweep(n, (xe + xo) / 2))
            pK = dK * n / 6.4 / SK
        else:
            dK, SK, pK = 5.4 * (n - 22 / 3), None, 1.125
        X = s['X']
        tf = mf[m]['t_fill'] if m in mf else None
        r_ = dict(m=m, n=n, lnS=lnS, se=se, pQ=pQ, pK=pK, X=X, t_fill=tf,
                  D=lnS - X * tf if tf else None)
        if m >= 6:
            lam = 1 - t['R'] / n
            rg = -math.log(lam)
            rho = 1 / math.sqrt(1 + t['E'])
            dd = 6.4 * pQ * math.exp(lnS) / n
            lo = [math.log(dd * AK * rho * Z / math.sqrt(n) / lam / (c * rg)) - 1.5307 * math.log(n)
                  for Z in (0.94, 1.0)]
            r_['lng0_minus_power'] = lo
        if prevm is not None:
            dln = (m - prevm['m']) * math.log(2)
            r_['exp_lnS'] = (lnS - prevm['lnS']) / dln
            r_['exp_lnS_se'] = math.hypot(se, prevm['se']) / dln
            r_['exp_pref_ratio'] = (math.log(pQ / pK) - math.log(prevm['pQ'] / prevm['pK'])) / dln
            r_['exp_pref_Q'] = (math.log(pQ) - math.log(prevm['pQ'])) / dln
            if tf and prevm['t_fill']:
                r_['mf_exp_tfill'] = (0.6 * m * tf - 0.6 * prevm['m'] * prevm['t_fill']) / dln
                r_['mf_exp_X'] = (X * tf - prevm['X'] * prevm['t_fill']) / dln
        rows.append(r_)
        prevm = r_
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r_.items()}, flush=True)
    merge('account', dict(rows=rows, status='approximate above m=5; exact S at m<=5'))


def _richardson_kernel():
    from numba import njit

    @njit(cache=False)
    def run(m, seed, L, alpha):
        """ Biased voter from one seed, edges at rate 1, given no extinction.  Boundary edges by
        thinning: proposals from the smaller side.  Returns (t to L sites, t to L holes, t to 1
        hole).  alpha = 1 is Richardson. """
        np.random.seed(seed)
        n = 1 << m
        lst = np.zeros(n, dtype=np.int32)
        pos = np.zeros(n, dtype=np.int32)
        while True:
            for i in range(n):
                lst[i] = i
                pos[i] = i
            w = 1
            t = 0.0
            ta = -1.0
            tb = -1.0
            ok = True
            while n - w > 1:
                if 2 * w <= n:
                    t += np.random.exponential(1.0) / (w * m)
                    x = lst[np.random.randint(w)]
                    y = x ^ (1 << np.random.randint(m))
                    if pos[y] < w:
                        continue
                else:
                    t += np.random.exponential(1.0) / ((n - w) * m)
                    y = lst[w + np.random.randint(n - w)]
                    x = y ^ (1 << np.random.randint(m))
                    if pos[x] >= w:
                        continue
                if np.random.random() < alpha:
                    p = pos[y]
                    z = lst[w]
                    lst[w] = y
                    lst[p] = z
                    pos[y] = w
                    pos[z] = p
                    w += 1
                else:
                    p = pos[x]
                    z = lst[w - 1]
                    lst[w - 1] = x
                    lst[p] = z
                    pos[x] = w - 1
                    pos[z] = p
                    w -= 1
                    if w == 0:
                        ok = False
                        break
                if ta < 0 and w == L:
                    ta = t
                if tb < 0 and n - w == L:
                    tb = t
            if ok:
                return ta, tb, t
    return run


_RUN = {}


def _rich_one(arg):
    m, seed, L, al = arg
    if 'f' not in _RUN:
        _RUN['f'] = _richardson_kernel()
    return _RUN['f'](m, seed, L, al)


def stage_richard(q='inf', ms=(14, 16, 18, 20, 22, 24, 26), runs=(4000, 1000, 300, 100, 40, 16, 8),
                  L=64, seed0=0):
    """ Mean sweep time, no tilt, no prefactor: bulk (L sites to L holes) against the
    first-moment t_fill.  Plain mean, statistics only.  Runs accumulate in the cache. """
    import multiprocessing as mpr
    if q == 'inf':
        al, be = 1.0, 0.0
    else:
        qq = float(q)
        al, be = qq * qq / (qq * qq + 1), 1 / (qq * qq + 1)
    s0 = al - be
    os.makedirs(CACHE, exist_ok=True)
    fm = first_moment(al, be)
    with mpr.get_context('fork').Pool(4) as pool:
        for m, K in zip(ms, runs):
            t0 = time.time()
            r_ = np.array(pool.map(_rich_one, [(m, 31 * m + seed0 + k, L, al) for k in range(K)],
                                   chunksize=1))
            path = os.path.join(CACHE, 'sweep_q%s_m%d_L%d.npy' % (q, m, L))
            if os.path.exists(path):
                r_ = np.vstack([np.load(path), r_])
            np.save(path, r_)
            print(m, K, 'total', len(r_), 'wall', time.time() - t0, flush=True)
    rows = []
    prev = None
    for m in sorted(set(ms) | set(range(14, 27, 2))):
        path = os.path.join(CACHE, 'sweep_q%s_m%d_L%d.npy' % (q, m, L))
        if not os.path.exists(path):
            continue
        r_ = np.load(path)
        K = len(r_)
        bulk = s0 * m * (r_[:, 1] - r_[:, 0])
        full = s0 * m * r_[:, 2]
        ends = full - bulk
        mt, se = float(bulk.mean()), float(bulk.std(ddof=1) / math.sqrt(K))
        rec = dict(m=m, runs=K, bulk=mt, se=se, full=float(full.mean()),
                   full_se=float(full.std(ddof=1) / math.sqrt(K)), ends=float(ends.mean()),
                   ends_se=float(ends.std(ddof=1) / math.sqrt(K)),
                   excess=mt - s0 * m * fm['t_fill'])
        if prev:
            d_ = (m - prev['m']) * math.log(2)
            rec['loc_exp'] = (mt - prev['bulk']) / d_
            rec['loc_exp_se'] = math.hypot(se, prev['se']) / d_
        rows.append(rec)
        prev = rec
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in rec.items()}, flush=True)
    a, b = rows[2], rows[-1]
    d_ = (b['m'] - a['m']) * math.log(2)
    merge('richard_q%s' % q, dict(rows=rows, L=L, t_fill=fm['t_fill'],
                                  nu2=s0 * fm['t_fill'] / math.log(2),
                                  exp_first_last=(b['bulk'] - a['bulk']) / d_,
                                  exp_first_last_se=math.hypot(a['se'], b['se']) / d_,
                                  span=[a['m'], b['m']],
                                  status='approximate: statistics; quantities are s0 m t; bulk is L '
                                         'sites to L holes'))


# ------------------------------------------------------------ rigorous bounds, Q_m
def _Uk(t, k, m, alpha=ALPHA, beta=BETA):
    """ log of the first moment at distance k, one seed. """
    p = 0.5 * (1 - math.exp(-2 * alpha * t))
    return (alpha - beta) * m * t + k * math.log(p) + (m - k) * math.log(1 - p), p


def Gamma_levels(H, q=2.0):
    """ Sum_{l=2}^H (1 - q^{-2(l-1)})/l. """
    if H > 100000:
        hh = math.log(H) + 0.5772156649015329 + 1 / (2.0 * H) - 1
    else:
        hh = sum(1 / l for l in range(2, H + 1))
    tail = sum(q ** (-2.0 * (l - 1)) / l for l in range(2, min(H, 60) + 1))
    return hh - tail


def sweep_lower(m, X, theta=1 / 16., alpha=ALPHA, beta=BETA):
    """ Lower bound of prop:glsweeplower on ln S(X): best shell k. """
    q2 = alpha / beta
    q = math.sqrt(q2)
    s0 = alpha - beta
    n = 1 << m
    Ps = (1 - 1 / q2) / (1 - q2 ** (-(n - 2.0)))
    best = (-1e300, None)
    for k in range(m // 2 + 1, m + 1):
        # t_1: U_k(t_1)/p(t_1) = theta
        lo, hi = 1e-6, 3.0
        for _ in range(80):
            t = 0.5 * (lo + hi)
            lu, p = _Uk(t, k, m, alpha, beta)
            if lu - math.log(p) > math.log(theta):
                hi = t
            else:
                lo = t
        t1 = lo
        Cs = sum(math.comb(m, j) for j in range(k, m + 1))
        H1 = (Cs + 1) // 2
        if H1 < 2:
            continue
        PG = Ps - 2 * theta - q2 ** (-(H1 - 1.0))
        if PG <= 0:
            continue
        v = math.log(PG) + X * t1 + X / (s0 * m) * Gamma_levels(H1, q)
        if v > best[0]:
            best = (v, dict(k=k, t1=t1, H1=H1, PG=PG))
    return best


def harper_profile(m):
    """ b_min(w) on Q_m, w = 0..n: exact edge-isoperimetric profile (Harper; Bernstein, Hart):
    a w-set spans at most f(w) = sum_{i<w} popcount(i) edges. """
    n = 1 << m
    H = n // 2
    pc = np.bitwise_count(np.arange(H + 1, dtype=np.uint64)).astype(np.int64)
    f = np.concatenate(([0], np.cumsum(pc[:-1])))
    bm = (m * np.arange(H + 1) - 2 * f).astype(np.float64)
    return np.concatenate((bm, bm[-2::-1]))


def _layer_kernel():
    from numba import njit

    @njit(cache=False)
    def layer(b, X, alpha, beta):
        """ Left occupation nu of the layer walk with weights phi_w = 1/(1 - X/b_w) on
        w = 2..n-2 from w = 2: nu_w = phi_w (delta_{w,2} + alpha nu_{w-1} + beta nu_{w+1}).
        Returns (nu_2, nu_{n-2}, min pivot); min pivot <= 0 past the pole. """
        n = len(b) - 1
        N = n - 3
        cp = np.zeros(N)
        dp = np.zeros(N)
        phi = 1 / (1 - X / b[2])
        den = 1.0
        mn = 1.0
        cp[0] = -phi * beta
        dp[0] = phi
        for i in range(1, N):
            w = i + 2
            if X >= b[w]:
                return 0.0, 0.0, -1.0
            phi = 1 / (1 - X / b[w])
            den = 1.0 + phi * alpha * cp[i - 1]
            if den < mn:
                mn = den
            if den <= 0:
                return 0.0, 0.0, -1.0
            cp[i] = -phi * beta / den
            dp[i] = phi * alpha * dp[i - 1] / den
        nu = dp[N - 1]
        last = nu
        for i in range(N - 2, -1, -1):
            nu = dp[i] - cp[i] * nu
        return nu, last, mn
    return layer


_LK = {}


def layer_solve(b, X, q=2.0):
    if 'f' not in _LK:
        _LK['f'] = _layer_kernel()
    a_, b_ = q * q / (q * q + 1), 1 / (q * q + 1)
    v2, last, mn = _LK['f'](b, X, a_, b_)
    return v2, a_ * last, mn


def layer_pole(b, lo=0.0, hi=None):
    """ X_I^{1D}: first X at which the layer resolvent is singular. """
    hi = hi or float(np.min(b[2:-2]))
    for _ in range(60):
        x = 0.5 * (lo + hi)
        if layer_solve(b, x)[2] > 0:
            lo = x
        else:
            hi = x
    return lo


def sweep_upper(m, X):
    """ S(X) <= S^{1D}(X): the same walk with b(A) -> b_min(|A|), Harper. """
    b = harper_profile(m)
    v2, S, mn = layer_solve(b, X)
    return (math.log(S) if mn > 0 else None), v2


def cw_kappa(m, a, y):
    """ Collatz-Wielandt: max_w phi_w eta (y_{w+1} + y_{w-1})/y_w on layers 2..n-2, radial y with
    y_1 = 0, y_w = y[w] for w <= 4, then 1, and the mirror on the right; X = a m. """
    b = harper_profile(m)
    n = 1 << m
    Y = np.ones(n + 1)
    Y[[0, 1, n - 1, n]] = 0
    for w, v in y.items():
        Y[w] = v
        Y[n - w] = v
    w = np.arange(2, n - 1)
    phi = 1 / (1 - a * m / b[w])
    return float(np.max(phi * ETA * (Y[w + 1] + Y[w - 1]) / Y[w]))


def stage_bounds():
    d = load()
    out = {}
    # (1) exact first-moment and deficit bound, n = 8, 16
    import scipy.sparse as sp
    ex = {}
    for m in (3, 4):
        n, nE, b, src, dst, gain = allsub_build(m)
        N = 1 << n
        wt = np.bitwise_count(np.arange(N, dtype=np.uint64)).astype(float)
        val = np.where(gain, ALPHA, BETA) / nE
        Q = sp.coo_matrix((val, (src, dst)), shape=(N, N)).tocsr() + sp.diags(1 - b / nE)
        ed = [(x, x ^ (1 << l)) for x in range(n) for l in range(m)]
        Adj = sp.coo_matrix((np.ones(len(ed)), ([e[0] for e in ed], [e[1] for e in ed])),
                            shape=(n, n)).tocsr()
        L = sp.identity(n) + (ALPHA * Adj - BETA * m * sp.identity(n)) / nE
        p = np.zeros(N)
        p[1] = 1.0
        U = np.zeros(n)
        U[0] = 1.0
        Pf = 0.75 / (1 - 0.25 ** n)
        rate = S0 * m / nE
        occ = np.array([(np.arange(N) >> v) & 1 for v in range(n)], dtype=float)
        worst_u = -1e9
        best = 0.0
        min_ratio = 1e9
        Dseq = []
        TT = 700 if m == 4 else 200
        for T in range(TT):
            D = n * Pf - float(p @ wt)
            e = float(p @ (wt * 0.25 ** wt))
            base = float(np.maximum(Pf - U, 0).sum()) - 0.25
            best = max(best * (1 - rate), base)
            lb = best - 0.5
            if lb > 0:
                min_ratio = min(min_ratio, D / lb)
            u = occ @ p
            worst_u = max(worst_u, float(np.max(u - U)))
            Dseq.append(D)
            p = Q.T.dot(p)
            U = L.dot(U)
        ex[str(n)] = dict(max_u_minus_U=worst_u, min_D_over_lb=min_ratio, T_max=TT,
                          e_max=0.25, status='exact, gate time, all subsets')
        print(n, ex[str(n)], flush=True)
    out['exact'] = ex
    # (2) sandwich for ln S, Harper control of the hypothesis and of F'
    fm = first_moment()
    rows = []
    for m in (4, 5, 6, 8, 10, 12, 16, 20, 24):
        n = 1 << m
        X = d['sweep'][str(m)]['X']
        lb, info = sweep_lower(m, X)
        ub, _ = sweep_upper(m, X)
        ub_rig, _ = sweep_upper(m, 0.6 * m)
        ln = exact_lnS(d, n) if str(n) in d['exact'] else d['sweep'][str(m)]['lnS']
        b = harper_profile(m)
        pole = layer_pole(b)
        h = 1e-5
        rec = dict(m=m, X=X, lower=lb, value=ln, upper=ub, upper_at_0p6m=ub_rig, info=info,
                   X_I_1D=pole, X_I_1D_over_0p6m=pole / (0.6 * m),
                   X_tfill=X * fm['t_fill'], value_minus_X_tfill=ln - X * fm['t_fill'],
                   lower_minus_X_tfill=lb - X * fm['t_fill'])
        if pole > 0.6 * m + 2 * h:
            dV = (layer_solve(b, 0.6 * m + h)[0] - layer_solve(b, 0.6 * m - h)[0]) / (2 * h)
            rec['m_Fprime_1D_at_0p6m'] = m * (1 / m + ETA ** 2 * dV)
            rec['ln_S1D_over_lnn_lnm'] = (ub_rig or 0) / (m * math.log(2) * math.log(m))
        rows.append(rec)
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in rec.items()}, flush=True)
    out['sandwich'] = rows
    y9 = {2: 0.583, 3: 0.9166, 4: 1.0}
    y65 = {2: 0.60, 3: 0.95, 4: 1.0}
    out['cw'] = [dict(m=m, kappa_0p6=cw_kappa(m, 0.6, y9),
                      kappa_0p65=cw_kappa(m, 0.65, y65) if m >= 11 else None)
                 for m in (9, 10, 11, 12, 14, 16, 20, 24)]
    print(out['cw'], flush=True)
    # (2b) prop:glsandwich(a) on the exact Q_4 pair and on K_n, n <= 32 (float64 cannot resolve
    # X_- - X_+ above that)
    s4 = SweepSolve(4)
    Xp, Xm = s4.nE * (1 - s4.tops['even']), s4.nE * (1 - s4.tops['odd'])
    h = 1e-5
    tw = ETA * 2.0 ** (3 - 16)
    Fpr = lambda x: abs((s4.F(x + h) - s4.F(x - h)) / (2 * h))
    Tp, Tm = tw * s4.VS(Xp)[1], tw * s4.VS(Xm)[1]
    chk = [dict(graph='Q4', lower_over_gap=2 * Tp / Fpr(Xm) / (Xm - Xp),
                upper_over_gap=2 * Tm / Fpr(Xp) / (Xm - Xp))]
    for n in (16, 24, 32):
        b = np.array([0.0] + [w * (n - w) for w in range(1, n)] + [0.0])
        xe, xo = kn_split(n)
        xe, xo = float(xe), float(xo)
        d_ = n - 1
        tw = ETA * 2.0 ** (3 - n)

        def FK(x):
            return 1 - x / d_ - ETA ** 2 * layer_solve(b, x)[0]
        hk = 1e-4
        Fpk = lambda x: abs((FK(x + hk) - FK(x - hk)) / (2 * hk))
        Tp, Tm = tw * layer_solve(b, xe)[1], tw * layer_solve(b, xo)[1]
        chk.append(dict(graph='K%d' % n, lower_over_gap=2 * Tp / Fpk(xo) / (xo - xe),
                        upper_over_gap=2 * Tm / Fpk(xe) / (xo - xe)))
    print(chk, flush=True)
    out['sandwich_check'] = chk
    # (3) first-moment constants for the row and the deficit
    q_rows = []
    for q in (2, 3, 4, 5):
        a_, b_ = q * q / (q * q + 1.), 1 / (q * q + 1.)
        f = first_moment(a_, b_)
        q_rows.append(dict(q=q, t_half=f['t_half'], t_antipode=f['t_antipode'], t_fill=f['t_fill'],
                           K_row=f['t_antipode'] / (2 * math.log(2)),
                           K_half=f['t_half'] / (2 * math.log(2))))
        print(q_rows[-1], flush=True)
    out['first_moment'] = q_rows
    merge('bounds', out)


def stage_knvar(ns=(64, 256, 1024, 4096), eps=(0.5, 0.1, 0.01)):
    """ Mixed chain on the weight of K_n, exact: is Var|S_T| = O(n) at fixed L1? """
    from numba import njit

    @njit(cache=False)
    def evolve(n, targets, Tmax):
        nE = n * (n - 1) / 2.0
        up = np.zeros(n + 2)
        dn = np.zeros(n + 2)
        for w in range(1, n + 1):
            up[w] = 0.6 * w * (n - w) / nE
            dn[w] = 0.4 * (w * (w - 1) / 2.0) / nE
        lg = np.zeros(n + 2)
        for w in range(1, n + 1):
            lg[w] = (np.log(n - w + 1.0) - np.log(w)) + np.log(3.0) + lg[w - 1]
        lg -= lg[1]
        pi = np.zeros(n + 2)
        pi[1:n + 1] = np.exp(lg[1:n + 1] - lg[1:n + 1].max())
        pi /= pi.sum()
        p = np.zeros(n + 2)
        p[1] = 1.0
        q = np.zeros(n + 2)
        out = np.zeros((len(targets), 5))
        j = 0
        for T in range(1, Tmax):
            for w in range(1, n + 1):
                q[w] = p[w] * (1 - up[w] - dn[w]) + p[w - 1] * up[w - 1] + p[w + 1] * dn[w + 1]
            p, q = q, p
            p[0] = 0
            p[n + 1] = 0
            if T % 8 == 0 or j > 0:
                L = 0.0
                for w in range(1, n + 1):
                    L += abs(p[w] - pi[w])
                while j < len(targets) and L < targets[j]:
                    mean = 0.0
                    m2 = 0.0
                    for w in range(1, n + 1):
                        mean += w * p[w]
                        m2 += w * w * p[w]
                    mp_ = 0.0
                    for w in range(1, n + 1):
                        mp_ += w * pi[w]
                    # conditional law: drop the far tail that carries mass eps/10
                    c = 0.0
                    med = n
                    for w in range(n, 0, -1):
                        c += p[w]
                        if c >= 0.5:
                            med = w
                            break
                    out[j, 0] = T
                    out[j, 1] = L
                    out[j, 2] = mp_ - mean
                    out[j, 3] = m2 - mean * mean
                    out[j, 4] = mp_ - med
                    j += 1
                if j == len(targets):
                    break
        return out
    rows = []
    for n in ns:
        t0 = time.time()
        o = evolve(n, np.array(eps), int(40 * n * math.log(n)))
        for e, r in zip(eps, o):
            rows.append(dict(n=n, eps=e, T=float(r[0]), mean_deficit=float(r[2]), var=float(r[3]),
                             var_over_n=float(r[3] / n), var_over_n32=float(r[3] / n ** 1.5),
                             median_deficit=float(r[4])))
            print(rows[-1], flush=True)
        print('wall', time.time() - t0)
    merge('knvar', dict(rows=rows, status='exact chain on the weight, K_n'))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', required=True)
    ap.add_argument('--m', default=None)
    ap.add_argument('--N', type=int, default=50000)
    ap.add_argument('--reps', type=int, default=8)
    ap.add_argument('--K', type=int, default=None)
    ap.add_argument('--ls', type=int, default=32)
    ap.add_argument('--n', default=None)
    ap.add_argument('--seed0', type=int, default=0)
    ap.add_argument('--runs', type=lambda x: [int(y) for y in x.split(',')], default=None)
    a = ap.parse_args()
    ms = [int(x) for x in a.m.split(',')] if a.m else None
    if a.stage == 'kn':
        stage_kn()
    elif a.stage == 'knshape':
        stage_knshape(*( [tuple(int(x) for x in a.n.split(','))] if a.n else []))
    elif a.stage == 'exact':
        stage_exact(*( [tuple(int(x) for x in a.n.split(','))] if a.n else []))
    elif a.stage == 'sweep':
        stage_sweep(ms, N=a.N, reps=a.reps, K=a.K, ls=a.ls)
    elif a.stage == 'mf':
        stage_mf(*([ms] if ms else []))
    elif a.stage == 'dual':
        stage_dual()
    elif a.stage == 'hole':
        stage_hole(*([ms] if ms else []))
    elif a.stage == 'o1':
        stage_o1()
    elif a.stage == 'qscan':
        stage_qscan()
    elif a.stage == 'profile':
        stage_profile(*([ms] if ms else []))
    elif a.stage == 'slope':
        stage_slope()
    elif a.stage == 'allsub':
        stage_allsub(*([tuple(ms)] if ms else []))
    elif a.stage == 'xi32':
        stage_xi32()
    elif a.stage == 'mctail':
        stage_mctail()
    elif a.stage == 'curve':
        stage_curve()
    elif a.stage == 'account':
        stage_account()
    elif a.stage == 'richard':
        stage_richard(q=(a.n or 'inf'), ms=tuple(ms or (14, 16, 18, 20, 22, 24, 26)),
                      runs=tuple(a.runs or (4000, 1000, 300, 100, 40, 16, 8)), seed0=a.seed0)
    elif a.stage == 'bounds':
        stage_bounds()
    elif a.stage == 'knvar':
        stage_knvar()
    else:
        raise SystemExit('unknown stage')


if __name__ == '__main__':
    main()
