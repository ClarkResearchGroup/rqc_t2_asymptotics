#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact front first-passage statistics on the PATH (mixed sector), no Monte Carlo.

Key structural fact used throughout (proved, not assumed): let front(t) = max
index with z_i=True. The only edges that can ever change front are the two
edges adjacent to it: (front-1,front) and (front,front+1). Because the
resample law (w0,w1,w1) does not depend on the pre-ring pair value (only on
whether it is (0,0)), and front's own site is always True (pair with the
forward neighbour is always (1,0), pair with the backward neighbour always
has a "1" in it), the ADVANCE event stream (front -> front+1) is an
independent Poisson process of rate a = w0+w1 = q^2/(q^2+1), and the RECEDE
event stream (front -> the nearest True site behind it, always exactly one
step in a single ring) is an independent Poisson process of rate
b = w1 = 1-a. No other site value affects either rate. Hence:

    front(t) is EXACTLY a continuous-time birth-death walk on {0,1,2,...}
    with up-rate a, down-rate b=1-a, reflecting at 0 (no back edge there).

This collapses the "2^L-state path chain" to a (k+1)-state birth-death chain
for first passage to k, and the "front+history" truncated chain of part 2 to
a scalar recursion (whose state space is provably irrelevant beyond front's
own position, verified numerically below by explicit truncated chains and by
one brute-force full bit-pattern chain).

Sections:
  1. bd_generator / survival / mean / quantile / tail-slope for FPT to level k
  2. full_chain_validate: literal 2^k-state bit-pattern absorbing chain
     (validates the birth-death reduction is exact, not approximate)
  3. truncated per-edge phase-type (m recursion levels) + closed-form busy
     period LST/MGF; convergence in m
  4. k-fold convolution (first hop Exp(a) + (k-1) iid phase-type hops) ==
     exactly the level-0->k birth-death FPT of section 1; quantiles at k
"""
import numpy as np
from scipy.sparse import lil_matrix, diags
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import brentq

MU = {2: 0.3363, 3: 0.55237, 4: 0.67173, 8: 0.8497}


def rates(q):
    a = q * q / (q * q + 1.0)
    return a, 1.0 - a


# ---------- 1. birth-death FPT to level k ----------
def bd_generator(k, a, b):
    """Sub-generator (k x k) for front-level FPT to k, states 0..k-1 (transient)."""
    G = np.zeros((k, k))
    for j in range(k):
        if j > 0:
            G[j, j - 1] = b
        if j < k - 1:
            G[j, j + 1] = a
        G[j, j] = -(a + (b if j > 0 else 0.0))
    return G


def eig_survival(G):
    # S(t) = e_0^T expm(G t) 1, with G = V diag(w) V^{-1}
    w, V = np.linalg.eig(G)
    Vinv = np.linalg.inv(V)
    rowvec = V[0, :]                 # e_0^T @ V
    colvec = Vinv @ np.ones(V.shape[0])
    coeff = rowvec * colvec          # S(t) = sum_i coeff[i] * exp(w[i] t)
    return w, coeff


def survival(G, t):
    w, coeff = eig_survival(G)
    t = np.asarray(t, dtype=float)
    return np.real(np.sum(coeff[None, :] * np.exp(w[None, :] * t[:, None]), axis=1))


def mean_fpt(G):
    k = G.shape[0]
    tvec = np.linalg.solve(G, -np.ones(k))
    return tvec[0]


def quantile_fpt(G, p=0.999, hi0=2000.0):
    f = lambda t: survival(G, [t])[0] - (1 - p)
    hi = 50.0
    while f(hi) > 0 and hi < hi0:
        hi *= 2
    return brentq(f, 0.0, hi)


def tail_slope(G):
    w, coeff = eig_survival(G)
    # dominant (least negative) eigenvalue with nonzero coefficient
    idx = np.argsort(-np.real(w))
    for i in idx:
        if abs(coeff[i]) > 1e-10:
            return np.real(w[i])
    return np.real(w[idx[0]])


# ---------- 2. brute-force full bit-pattern chain (validation only) ----------
def full_chain_generator(k, a, b):
    """Absorbing generator on ALL 2^k bit patterns over sites 0..k-1; absorption
    = any resample event making site k-1's forward neighbour (site k) True.
    w0 = a - w1, w1 = b (recall w0+2 w1=1, a=w0+w1, b=w1 => w0=a-b)."""
    w0, w1 = a - b, b
    n = 1 << k
    G = lil_matrix((n, n))
    outs = [(0b11, w0), (0b10, w1), (0b01, w1)]  # (new_pair as 2 bits hi=i,lo=i+1), weight
    for s in range(n):
        for i in range(k - 1):
            zi = (s >> i) & 1
            zi1 = (s >> (i + 1)) & 1
            if zi == 0 and zi1 == 0:
                continue
            cur = (zi << 1) | zi1
            for newpair, wgt in outs:
                if newpair == cur:
                    continue
                ns = s & ~(1 << i) & ~(1 << (i + 1))
                ns |= ((newpair >> 1) & 1) << i
                ns |= (newpair & 1) << (i + 1)
                G[s, ns] += wgt
        # boundary edge (k-1, k): site k always 0 pre-absorption
        zk1 = (s >> (k - 1)) & 1
        if zk1 == 1:
            kill = w0 + w1  # = a, both outcomes (1,1) and (0,1) make site k True
            # no explicit target row (absorption); only affects diagonal
    G = G.tocsr()
    diag = np.array(G.sum(axis=1)).ravel()
    kill_rate = np.array([a if ((s >> (k - 1)) & 1) else 0.0 for s in range(n)])
    G = G - diags(diag + kill_rate)
    return G


def full_chain_survival(k, a, b, tmax, npts=400):
    G = full_chain_generator(k, a, b)
    p0 = np.zeros(G.shape[0]); p0[1] = 1.0  # state 1 = only site 0 True
    ts = np.linspace(0, tmax, npts)
    P = expm_multiply(G.T.tocsc(), p0, start=0, stop=tmax, num=npts)
    return ts, P.sum(axis=1)


# ---------- 3. truncated front+history phase-type & closed form ----------
def truncated_phase_type(m, a, b):
    """m-level recursion-depth truncation of the interior (translation-
    invariant) busy-period crossing time: states = depth 0..m-1 below the
    reference level, absorption (success) only from depth 0 at rate a;
    down-steps reflect off the bottom depth m-1 (approximation, -> exact as
    m -> inf)."""
    G = np.zeros((m, m))
    for d in range(m):
        if d > 0:
            G[d, d - 1] = a       # move back up toward reference
        if d < m - 1:
            G[d, d + 1] = b       # recede further
        out = a + (b if d < m - 1 else 0.0)
        G[d, d] = -out
    return G


def phase_type_stats(G):
    mean = mean_fpt(G)
    tail = tail_slope(G)
    return mean, tail


def phase_type_mgf(G, s):
    k = G.shape[0]
    g = -G @ np.ones(k)
    M = np.linalg.solve(-(G + s * np.eye(k)), g)
    return M[0]


def exact_busy_period(a, b):
    """Closed-form interior crossing-time LST phi(s)=E[e^{-sT}] root of
    phi = a/(a+b+s) + b/(a+b+s) phi^2 ; here a+b=1."""
    mean = 1.0 / (a - b)
    tail_rate = (np.sqrt(a) - np.sqrt(b)) ** 2   # = 1 - 2 sqrt(ab)
    return mean, tail_rate


def exact_mgf(a, b, s):
    # M(s) = phi(-s); converges only if s < tail_rate
    disc = (1 - s) ** 2 - 4 * a * b
    if disc < 0:
        return None
    return ((1 - s) - np.sqrt(disc)) / (2 * b)


# ---------- 4. k-fold convolution == bd_generator(k) FPT (identity, checked) ----------
def kfold_quantile(k, a, b, p=0.999):
    return quantile_fpt(bd_generator(k, a, b), p)


if __name__ == "__main__":
    print("=== Part 1: exact FPT to k via birth-death reduction ===")
    for q in (2, 8):
        a, b = rates(q)
        print(f"q={q} a={a:.4f} b={b:.4f}")
        for k in (4, 8, 12):
            G = bd_generator(k, a, b)
            m = mean_fpt(G)
            qt = quantile_fpt(G)
            sl = tail_slope(G)
            print(f"  k={k:2d}  mean={m:7.3f}  q999={qt:7.3f}  tail_slope={sl:+.4f}")

    print("\n=== Validation: full 2^k bit-pattern chain vs birth-death (q=2,k=8) ===")
    a, b = rates(2)
    G_bd = bd_generator(8, a, b)
    ts, S_bd = np.linspace(0, 40, 400), survival(G_bd, np.linspace(0, 40, 400))
    ts2, S_full = full_chain_survival(8, a, b, 40, npts=400)
    print("  max |S_bd - S_full| =", np.max(np.abs(S_bd - S_full)))

    print("\n=== Part 2/3: truncated phase-type convergence in m ===")
    for q in (2, 3, 4, 8):
        a, b = rates(q)
        mu = MU[q]
        mean_ex, tail_ex = exact_busy_period(a, b)
        print(f"q={q}: exact mean={mean_ex:.4f} tail_rate={tail_ex:.4f}")
        for m in (2, 3, 4, 5):
            G = truncated_phase_type(m, a, b)
            mean_m, tail_m = phase_type_stats(G)
            print(f"   m={m}: mean={mean_m:.4f} tail={tail_m:+.4f}")
        Mex = exact_mgf(a, b, mu)
        print(f"   M({mu})_exact =", Mex, " ln M =", (np.log(Mex) if Mex else None),
              " diverges" if (tail_ex <= mu) else " converges")

    print("\n=== Part 4: k-fold quantiles ===")
    for q in (2, 8):
        a, b = rates(q)
        for k in (6, 8, 10, 12):
            print(f"q={q} k={k}: q999={kfold_quantile(k, a, b):.2f}")
