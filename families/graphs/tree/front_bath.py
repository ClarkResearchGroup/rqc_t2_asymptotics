#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Front-with-bath chain on a semi-infinite spine (approximate tree closure).

State: M = the historical-maximum spine position ever made non-identity
("front" in the loose sense), which is monotone non-decreasing -- exactly
like front_chain.py's front, M can only advance via the edge (M, M+1), and
site M+1 is guaranteed pristine (never touched: its only two neighbours,
M and its own off-spine y_{M+1}, have never fired) so this reduction is
EXACT, not approximate. Behind M we track a WINDOW of w sites (depths
0..w-1, depth 0 = M itself) each carrying BOTH its spine occupancy s_i and
its off-spine neighbour's occupancy y_i -- no assumption that s_0 = 1;
site M can flicker back to identity and later revive (the "re-seeding" the
task describes) without any information loss, because both bits at every
tracked depth are carried across an M-advance by a plain shift register
(exact within the window, y_{M+1}=0 and s after the shift set by which of
the two advancing outcomes fired).

This is the key structural fix over a "front-as-coordinate" chain: because
M never decreases, the window shift on advance is lossless; only the FAR
edge of the window (depth w-1's continuation further behind) is where the
model must approximate, via a WALL edge to a frozen exterior partner:
  - closure='rho': the wall partner is redrawn i.i.d. Bernoulli(rho) every
    time the wall edge fires (mean-field bath at the true stationary
    density) -- collapses to two closed-form rates (see below).
  - closure='vac': the wall partner is fixed at 0 (vacuum/pristine, i.e.
    the window has a free boundary and nothing revives depth w-1 once it
    dies) -- the "y truncated at depth 1, no further bath" variant.
Every off-spine y_i (all depths, not just the boundary) has no dynamics of
its own beyond the single edge (site_i, y_i) -- its own subtree is not
modelled at any depth, consistent with "y itself only, its own subtree
frozen" for every tracked site.

Kernel: every edge rings at rate 1; if its current pair is (0,0) [both
identity] ringing does nothing; otherwise it resamples to (1,1) w.p.
w0=(q^2-1)/(q^2+1), or to each of (1,0)/(0,1) w.p. w1=1/(q^2+1) (front_mc.py's
mixed-sector law, `a = w0+w1 = q^2/(q^2+1)`).

Wall-edge algebra (worked out once, used directly): with a fresh
Bernoulli(rho) partner each ring, if s_{w-1}=1 the flip-to-0 rate is w1
(independent of rho -- both partner values give the same w1 contribution);
if s_{w-1}=0 the flip-to-1 rate is a*rho (only the partner=1 draw can ever
fire, since partner=0 + s=0 is the silent (0,0) case).

Outputs:
  1. Front speed = a * P_stationary(s_0=1) from the window-only (level-free)
     chain's stationary law -- a is the *conditional* advance rate whenever
     site M itself is currently non-identity, so this identity is exact
     given the window truncation.
  2. Killed-chain tail rate: sub-generator on (M in 0..k-1) x window,
     absorbing at M=k; ARPACK eigenvalue of least |Re| (slowest decay of
     first-passage survival) vs mu(q).
"""
import itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

MU = {2: 0.3392, 3: 0.55237, 4: 0.67173, 8: 0.8497}


def rates(q):
    q2 = q * q
    w0 = (q2 - 1) / (q2 + 1)
    w1 = 1.0 / (q2 + 1)
    a = w0 + w1
    rho = (q2 - 1) / q2
    return w0, w1, a, rho


def all_windows(w):
    for s in itertools.product([0, 1], repeat=w):
        for y in itertools.product([0, 1], repeat=w):
            yield s, y


def window_transitions(s, y, w, w0, w1, a, rho, closure):
    """Yield (rate, dlevel, new_s, new_y) for all edges touching the window."""
    out = []

    # -- forward M-edge: only active if s[0] == 1 (else site M+1's pair is
    #    the silent (0,0)) --
    if s[0] == 1:
        def shifted(new_s0):
            if w == 1:
                return (1,), (0,)
            ns = (1, new_s0) + s[1:w - 1]
            ny = (0, y[0]) + y[1:w - 1]
            return ns, ny
        out.append((w0, +1, *shifted(1)))
        out.append((w1, 0, s, y))          # no-op branch
        out.append((w1, +1, *shifted(0)))
    # if s[0] == 0: forward edge is a true (0,0) no-op, no transition

    # -- interior spine edges (depth i, depth i+1), i = 0..w-2 --
    for i in range(w - 1):
        si, si1 = s[i], s[i + 1]
        if si == 0 and si1 == 0:
            continue
        def upd(a_, b_, i=i):
            t = list(s); t[i] = a_; t[i + 1] = b_; return tuple(t)
        out.append((w0, 0, upd(1, 1), y))
        out.append((w1, 0, upd(1, 0), y))
        out.append((w1, 0, upd(0, 1), y))

    # -- off-spine edges, depths 0..w-1 --
    for i in range(w):
        si, yi = s[i], y[i]
        if si == 0 and yi == 0:
            continue
        def upds(v, i=i):
            t = list(s); t[i] = v; return tuple(t)
        def updy(v, i=i):
            t = list(y); t[i] = v; return tuple(t)
        out.append((w0, 0, upds(1), updy(1)))
        out.append((w1, 0, upds(1), updy(0)))
        out.append((w1, 0, upds(0), updy(1)))

    # -- wall edge at depth w-1 (spine continuation beyond the window) --
    reff = rho if closure == 'rho' else 0.0
    if s[w - 1] == 1:
        out.append((w1, 0, s[:w - 1] + (0,), y))
    else:
        if reff > 0:
            out.append((a * reff, 0, s[:w - 1] + (1,), y))

    return out


def stationary_drift(q, w, closure):
    w0, w1, a, rho = rates(q)
    states = list(all_windows(w))
    idx = {st: i for i, st in enumerate(states)}
    n = len(states)
    Q = np.zeros((n, n))
    for (s, y) in states:
        i = idx[(s, y)]
        for (rate, dl, ns, ny) in window_transitions(s, y, w, w0, w1, a, rho, closure):
            j = idx[(ns, ny)]
            Q[i, j] += rate
        Q[i, i] -= Q[i, :].sum()
    A = np.vstack([Q.T, np.ones(n)])
    b = np.zeros(n + 1); b[-1] = 1.0
    pi, *_ = np.linalg.lstsq(A, b, rcond=None)
    p_active = sum(pi[idx[(s, y)]] for (s, y) in states if s[0] == 1)
    drift = a * p_active
    return drift, pi, states


def build_killed_generator(q, w, k, closure):
    w0, w1, a, rho = rates(q)
    windows = list(all_windows(w))
    win_idx = {st: i for i, st in enumerate(windows)}
    nwin = len(windows)
    nstates = k * nwin

    def sidx(level, s, y):
        return level * nwin + win_idx[(s, y)]

    rows, cols, vals = [], [], []
    diag = np.zeros(nstates)
    for level in range(k):
        for (s, y) in windows:
            i = sidx(level, s, y)
            for (rate, dl, ns, ny) in window_transitions(s, y, w, w0, w1, a, rho, closure):
                nl = level + dl
                if nl >= k:
                    diag[i] -= rate
                    continue
                j = sidx(nl, ns, ny)
                rows.append(i); cols.append(j); vals.append(rate)
                diag[i] -= rate
    G = sp.coo_matrix((vals, (rows, cols)), shape=(nstates, nstates)).tolil()
    for i in range(nstates):
        G[i, i] += diag[i]
    return G.tocsr()


def tail_rate(q, w, k, closure):
    G = build_killed_generator(q, w, k, closure)
    last_err = None
    for sigma in (-1e-6, -1e-3, -1e-2):
        try:
            vals = spla.eigs(G, k=1, sigma=sigma, which='LM', maxiter=20000,
                              return_eigenvectors=False)
            return float(np.real(vals[0]))
        except Exception as e:
            last_err = e
    vals = spla.eigs(G, k=1, which='LR', maxiter=20000,
                      return_eigenvectors=False)
    return float(np.real(vals[0]))


if __name__ == "__main__":
    print(f"{'q':>3} {'w':>2} {'closure':>7} {'speed':>8} {'a-b':>7} {'tail':>8} {'mu(q)':>8}   k")
    for q in (2, 3, 4, 8):
        w0, w1, a, rho = rates(q)
        for closure in ('rho', 'vac'):
            for w in (1, 2, 3, 4):
                drift, pi, states = stationary_drift(q, w, closure)
                k = 30 if w <= 3 else 24
                try:
                    tr = tail_rate(q, w, k, closure)
                    tr_s = f"{tr:8.4f}"
                except Exception:
                    tr_s = " trapped"
                print(f"{q:3d} {w:2d} {closure:>7} {drift:8.4f} {a-w1:7.4f} {tr_s} {MU[q]:8.4f}   {k}")
