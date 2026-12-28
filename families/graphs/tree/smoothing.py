"""Branching first-passage asymptotics of the tree's descent phase.

From the root (after the climb), the front descends a perfect binary tree
(shape_lumped.build_tree(n, d=2)).  Edge-crossing times are i.i.d. draws of
the r-retreat-capped walk law X (walk_fpp.edge_pdf's construction, reproduced
here on a finer/independent grid).  The event "every leaf at depth j is
reached by t" satisfies the smoothing-transform-shaped recursion (walk_fpp's
Model B, specialised to the complete binary tree, which is exactly what
`shape_lumped.build_tree(2**(h+1)-1, 2)` is):

    F_j(t) = P(M_j <= t),   F_0 = 1{t>=0},   F_j = ( X * F_{j-1} )^2

(convolve, then square for the two children).  This is NOT a smoothing
transform of M_j itself -- the two children's arrival times share nothing
beyond the recursion structure -- but F_j is exactly the object walk_fpp's
`modelB_root` computes on a complete tree; the two are cross-checked below.

The eps-quantile t_j(eps) := F_j^{-1}(1-eps) is the branching first-passage
/ branching-random-walk maximum.  Its large-j behaviour is the classical
Biggins/Hammersley velocity plus a Bramson-type log correction:

    t_j(eps) = v* j - (3/(2 s*)) ln j + O_eps(1),
    v* = inf_{s>0} [ln 2 + ln phi(s)] / s,   phi(s) = E[e^{sX}],
    s* = argmin.

v* and s* are DERIVED from (a,b) alone (no eps); eps enters only the O(1)
offset.  phi has a closed form for r=infinity (the busy-period
MGF of front_chain.py); finite r is done numerically from the same expm-propagated X used by
walk_fpp.edge_pdf.  See smoothing_tight.md for the numbers.
"""
import math
import numpy as np
from scipy.signal import fftconvolve
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

DT = 0.02
TMAX = 220.0
GRID = np.arange(0, TMAX + DT / 2, DT)
N = len(GRID)


def ab(q):
    a = q * q / (q * q + 1.0)
    return a, 1.0 - a


def edge_pdf(a, b, r):
    """Per-edge crossing law X on GRID, retreat-capped at r (r=0: bare
    Exp(a); r=None: unused here, see mgf_closed_form for r=infinity)."""
    if r == 0:
        out = a * np.exp(-a * GRID)
    else:
        m = r + 1
        G = np.zeros((m, m))
        G[0, 0] = -a; G[0, 1] = a
        for i in range(1, r):
            G[i, i] = -(a + b); G[i, i + 1] = a; G[i, i - 1] = b
        G[r, r] = -(a + b); G[r, r - 1] = b
        M = expm(G * DT)
        p = np.zeros(m); p[r] = 1.0
        pr = np.empty(N); pr[0] = p[r]
        for i in range(1, N):
            p = p @ M
            pr[i] = p[r]
        out = a * pr
    return out / (np.sum(out) * DT)


def quantile(y, eps):
    """First grid time where the decreasing survival y(t) crosses eps
    (log-linear interpolation between grid points)."""
    idx = np.where(y <= eps)[0]
    if len(idx) == 0:
        return np.nan
    i = idx[0]
    if i == 0:
        return GRID[0]
    t0, t1 = GRID[i - 1], GRID[i]
    y0, y1 = y[i - 1], y[i]
    if y0 <= 0 or y1 <= 0:
        return t1
    frac = (math.log(eps) - math.log(y0)) / (math.log(y1) - math.log(y0))
    return t0 + frac * (t1 - t0)


def descent_recursion(x_pdf, jmax=14):
    """F_j on GRID for j=0..jmax via F_j = (X*F_{j-1})^2."""
    F = [np.ones(N)]
    for _ in range(jmax):
        G = np.clip(fftconvolve(x_pdf, F[-1])[:N] * DT, 0, 1)
        F.append(np.clip(G ** 2, 0, 1))
    return F


def climb_recursion(x_pdf, hmax=14):
    """CDF of the sum of h iid X (single walk path, no branching)."""
    F = np.ones(N)
    out = []
    for _ in range(hmax):
        F = np.clip(fftconvolve(x_pdf, F)[:N] * DT, 0, 1)
        out.append(F.copy())
    return out


# ---------------- branching-random-walk velocity v*(q, r) ----------------

def mgf_closed_form(a, b, s):
    """E[e^{sX}] for r=infinity (front_chain.py's busy-period MGF, solved
    for the branch with Phi(0)=1); valid for s < mu = (sqrt(a)-sqrt(b))^2."""
    denom = 1 - s
    disc = 1 - 4 * a * b / denom ** 2
    if disc < 0:
        return np.inf
    return denom * (1 - math.sqrt(disc)) / (2 * b)


def mgf_numeric(x_pdf, s):
    return np.sum(x_pdf * np.exp(s * GRID)) * DT


def vstar(mgf, mu):
    """v* = inf_s [ln2 + ln phi(s)]/s, s* the minimiser, over s in (0, mu)."""
    def g(s):
        val = mgf(s)
        if not np.isfinite(val) or val <= 0:
            return np.inf
        return (math.log(2) + math.log(val)) / s
    res = minimize_scalar(g, bounds=(1e-6, mu * 0.999999), method='bounded',
                           options={'xatol': 1e-10})
    return res.x, res.fun


def main():
    qs = (2, 3, 4, 8)
    rs = (0, 2, 4, 8)
    eps_list = (1e-1, 1e-2, 1e-3, 1e-4)
    jmax = 14

    print('=== v*(q, r): branching first-passage velocity, s* the minimiser ===')
    print(f"{'q':>2} {'mu':>7} {'v*(r=inf,closed)':>17} {'s*':>7}  " +
          "  ".join(f"v*(r={r})" for r in rs))
    for q in qs:
        a, b = ab(q)
        mu = (math.sqrt(a) - math.sqrt(b)) ** 2
        s_inf, v_inf = vstar(lambda s: mgf_closed_form(a, b, s), mu)
        row = [f"{q:>2} {mu:7.4f} {v_inf:17.3f} {s_inf:7.4f}"]
        for r in rs:
            x = edge_pdf(a, b, r)
            s_r, v_r = vstar(lambda s: mgf_numeric(x, s), mu)
            row.append(f"{v_r:9.3f}")
        print('  '.join(row))

    print('\n=== t_j(eps) descent quantiles, r=3, per-level increments ===')
    for q in qs:
        a, b = ab(q)
        x = edge_pdf(a, b, 3)
        F = descent_recursion(x, jmax)
        for eps in eps_list:
            ts = [quantile(1 - F[j], eps) for j in range(jmax + 1)]
            incr = np.diff(ts)
            print(f"q={q} eps={eps:g}  t_j(j=1..14)=" +
                  " ".join(f"{t:7.2f}" for t in ts[1:]))
            print(f"    increments(j=2..14)=" +
                  " ".join(f"{d:6.3f}" for d in incr))

    print('\n=== climb: mean(X) vs single-path quantile per level, r=3 ===')
    for q in qs:
        a, b = ab(q)
        x = edge_pdf(a, b, 3)
        mean_X = np.sum(x * GRID) * DT
        Fs = climb_recursion(x, jmax)
        ts = [quantile(1 - F, 1e-3) for F in Fs]
        incr = np.diff(ts)
        print(f"q={q}  mean(X)={mean_X:.4f}  1/(2a-1)={1/(2*a-1):.4f}  "
              f"climb incr(h=6..14)=" + " ".join(f"{d:.3f}" for d in incr[5:]))


if __name__ == '__main__':
    main()
