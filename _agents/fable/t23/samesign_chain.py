#!/usr/bin/env python3
"""The same-sign weight chain, built directly, and the shape of u_1.

Chain rule (read off shared.kernels.edge_kernel(q,'same')): rows 00 and 11 are
identical -- a touched equal pair resamples to 11 w.p. r and 00 w.p. p = 1-r,
regardless of its state; an unequal pair stays unequal.  Hence, given weight w
and a uniform matching with m unequal (cross) pairs,

    w' = m + 2*Binom(n/2 - m, r),

with m ~ cross_pair_law(n, w) (same combinatorial object as the mixed chain).
|w| mod 2 is conserved; we work on the even block, reference = the Haar row of
label 0 lumped by weight (gated at n=8 against the recorded additive_weak).

Measured per (n, q), from the DEEP deviation profile d_T(w) ~ u1(0)u1(w)pi(w)lam1^T:
    lam1        (tail ratio)
    u1(0)^2     = anticoncentration amplitude  (compare gamma(q)*n)
    E_pi|u1|    (compare sqrt(2/pi) Gaussian mean-shift vs 1/sqrt(2pi))
    corr(u1, linear statistic) in L2(pi)
"""
import sys, json
from math import comb, sqrt, pi, log, exp
from pathlib import Path

import numpy as np

REPO = Path('/Users/danielbelkin/vibecoding/rqc_t2_asymptotics')
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO/'_agents'/'theorist'/'t20'))

from families.perfect_matching import mixed_chain as MC
from shared import kernels as K_
import koenigs


def r_equal(q):
    k = np.asarray(K_.edge_kernel(q, 'same'), float)
    assert np.abs(k[0] - k[3]).max() < 1e-15, 'rows 00 and 11 differ'
    assert k[1, 0] == 0.0 and k[1, 3] == 0.0, 'unequal pair changes parity'
    return float(k[0, 3])


def binom_law(t, r):
    """Binom(t, r) as a length-(t+1) vector, log-ratio recursion."""
    if t == 0:
        return np.ones(1)
    j = np.arange(t + 1)
    lr = np.zeros(t + 1)
    ratio = log(r) - log(1.0 - r)
    for i in range(1, t + 1):
        lr[i] = lr[i - 1] + log((t - i + 1.0)/i) + ratio
    w = np.exp(lr - lr.max())
    return w/w.sum()


def weight_chain_same(n, q):
    """W[w, w'] on w = 0..n (row-stochastic).  Even block is closed."""
    assert n % 2 == 0
    r = r_equal(q)
    W = np.zeros((n + 1, n + 1))
    cache = {}
    for w in range(0, n + 1):
        pm = MC.cross_pair_law(n, w)
        for m in np.nonzero(pm)[0]:
            m = int(m)
            t = n//2 - (w + m)//2 + (w - m)//2   # = n/2 - m equal pairs... see below
            t = n//2 - m
            b = cache.get(t)
            if b is None:
                b = cache[t] = binom_law(t, r)
            W[w, m:m + 2*t + 1:2] += pm[m]*b
    return W


def reference_same(n, q):
    """Even-block stationary law of the weight statistic, from the Haar row of
    label 0: pi(w) proportional to C(n,w)(q^2-1)^{n-w}?? -- computed, not
    guessed: stationary of W on the even block, gated at n=8 vs haar_row."""
    W = weight_chain_same(n, q)
    ev = np.arange(n + 1) % 2 == 0
    Wb = W[np.ix_(ev, ev)]
    # stationary by power iteration in float, refined by one solve
    A = Wb.T - np.eye(Wb.shape[0])
    A[-1, :] = 1.0
    b = np.zeros(Wb.shape[0]); b[-1] = 1.0
    piw = np.linalg.solve(A, b)
    return Wb, piw


def deep_mode(n, q, extra=60):
    """Propagate the row-0 deviation on the even block deep; return lam1 and
    the pi-orthonormal u1 read off the profile."""
    Wb, piw = reference_same(n, q)
    d = -piw.copy(); d[0] += 1.0
    # depth: past transients; even-block spectral gap is O(1), ~15 e-foldings
    prev = None
    lam = None
    for T in range(1, 400):
        d = d @ Wb
        d -= d.sum()*piw
        nrm = float(np.abs(d).sum())
        if prev is not None:
            lam = nrm/prev
        prev = nrm
        if nrm < 1e-250:
            d *= 1e200; prev *= 1e200
        if T > 40 and lam is not None:
            # check second ratio stability
            pass
    # refine: use last ratio as lam1; profile shape
    A = d/prev*1.0                      # normalized |.|_1 = 1 profile, sign kept
    # A(w) = c * u1(w) pi(w); recover u1 up to scale, fix scale by E[u1^2]=1.
    # Restrict to the pi-bulk: outside it piw underflows and u is garbage/0,
    # but the pi-weighted integrals cannot see the difference.
    ok = piw > 1e-250
    u = np.zeros_like(A)
    u[ok] = A[ok]/piw[ok]
    scale = sqrt(float(piw[ok] @ u[ok]**2))
    u = u/scale
    if u[0] < 0 and piw[0] > 1e-250:
        u = -u
    elif float(piw @ u) < 0:
        pass
    return dict(Wb=Wb, piw=piw, lam1=lam, u1=u, ok=ok)


def analyse(n, q, gamma):
    out = deep_mode(n, q)
    piw, u1 = out['piw'], out['u1']
    ws = np.arange(0, n + 1, 2).astype(float)
    mu = float(piw @ ws)
    sig = sqrt(float(piw @ (ws - mu)**2))
    lin = (ws - mu)/sig
    corr = float(piw @ (u1*lin))
    E_abs = float(piw @ np.abs(u1))
    u10 = u1[0]
    return dict(n=n, lam1=out['lam1'], u10sq_over_n=u10*u10/n,
                gamma=gamma, E_abs=E_abs, s2pi=E_abs*sqrt(2*pi), corr=corr,
                amp_over_sqrtn=u10*E_abs/sqrt(n),
                closure_no2=sqrt(gamma/(2*pi)), closure_with2=2*sqrt(gamma/(2*pi)),
                mu_frac=mu/n, u1=u1, piw=piw, ws=ws)


def gate_n8(q):
    from families.perfect_matching import dense as DD, ensemble as EE
    n = 8
    K = DD.layer_matrix(n, q, 'same', EE.layers(n))
    wlab = np.bitwise_count(np.arange(1 << n, dtype=np.int64)).astype(int)
    W = weight_chain_same(n, q)
    cls = np.stack([(wlab == k).astype(float) for k in range(n + 1)])
    rs = K @ cls.T
    spread = max(float(np.abs(rs[wlab == k] - rs[wlab == k][0]).max())
                 for k in range(n + 1))
    dW = float(np.abs(np.stack([rs[wlab == k][0] for k in range(n + 1)]) - W).max())
    # additive_weak curve vs record
    ev = np.arange(n + 1) % 2 == 0
    Wb = W[np.ix_(ev, ev)]
    H0 = np.asarray(K_.haar_row(n, q, 'same', 0), float)
    piw = np.array([float(H0[wlab == k].sum()) for k in range(0, n + 1, 2)])
    P = np.zeros(len(piw)); P[0] = 1.0
    got = {}
    for T in range(1, 13):
        P = P @ Wb
        got[T] = float(np.abs(P - piw).sum())
    worst = 0.0
    if q == 2:
        blob = json.loads((REPO/'families'/'perfect_matching'/'reference'/
                           'all_notions.json').read_text())
        rec = {r['T']: r['value'] for s in ('sweep', 'sweep_fast')
               for r in blob[s]
               if r['q'] == q and r['n'] == 8 and r['notion'] == 'additive_weak'}
        worst = max(abs(got[T] - rec[T]) for T in rec if T in got)
    # also: haar row of 0 lumped == chain stationary?
    _, pist = reference_same(n, q)
    dpi = float(np.abs(pist - piw).max())
    print(f'  gate n=8 q={q}: lump spread {spread:.1e}, |W-Wfull| {dW:.1e}, '
          f'|pi_chain - haar_row0| {dpi:.1e}, additive_weak vs record {worst:.1e}')
    return worst < 1e-12 or q != 2


if __name__ == '__main__':
    for q in (2, 3):
        gate_n8(q)
    print()
    # gamma(q) = Lambda(q)^2/(q^2-1), from the linearizer (T22's number 2.159340 at q=2)
    from math import exp as mexp
    def Lam_interior(x, q):
        # Lambda(x) = (x-1) prod (1+v_k)/2  -- interior, converges fast
        p, v = 1.0, x
        for _ in range(200):
            p *= 0.5*(1.0 + v)
            v = (v*v + q*q)/(q*q + 1.0)
            if abs(v - 1.0) < 1e-17:
                break
        return (x - 1.0)*p
    print(f'{"q":>2} {"n":>5} {"lam1":>9} {"u1(0)^2/n":>10} {"gamma":>9} '
          f'{"E|u1|*sqrt(2pi)":>15} {"corr(u1,lin)":>12} {"amp/sqrt(n)":>11} '
          f'{"no2":>7} {"with2":>7} {"mu/n":>6}')
    for q in (2, 3):
        gamma = Lam_interior(q, q)**2/(q*q - 1.0)
        for n in (16, 32, 64, 128, 256, 512, 1024):
            r = analyse(n, q, gamma)
            print(f'{q:2d} {n:5d} {r["lam1"]:9.5f} {r["u10sq_over_n"]:10.4f} '
                  f'{gamma:9.4f} {r["s2pi"]:15.4f} {r["corr"]:12.6f} '
                  f'{r["amp_over_sqrtn"]:11.4f} {r["closure_no2"]:7.4f} '
                  f'{r["closure_with2"]:7.4f} {r["mu_frac"]:6.3f}')
    # profile at one size
    r = analyse(256, 2, 2.159340)
    print('\n  u1 profile at n=256, q=2 (every 8th even w near the bulk):')
    piw, u1, ws = r['piw'], r['u1'], r['ws']
    mu = float(piw @ ws); sig = sqrt(float(piw @ (ws - mu)**2))
    for i in range(0, len(ws), 8):
        w = ws[i]
        lin = (w - mu)/sig
        if abs(lin) < 4.5:
            print(f'    w={int(w):4d}  (w-mu)/sig={lin:+6.2f}  pi={piw[i]:9.2e}  '
                  f'u1={u1[i]:+9.4f}  u1/lin={u1[i]/lin if abs(lin)>0.05 else float("nan"):+8.3f}')
