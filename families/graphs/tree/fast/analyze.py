#!/usr/bin/env python3
"""
analyze.py -- final values, extrapolations and accuracy-vs-CPU from fast/results traces.

Eigenvalues (mu, nu2): every Ritz value is a rigorous upper bound (min over the trace).
Estimate = last Ritz value minus a geometric tail fitted to the last three decrements
(ratio capped at 0.9); quoted error = max(tail/2, |estimate - last EN-PT2 value|)  [HEURISTIC].
f(0)^2 functionals (w_R, omega): fit f(tau) = f_inf - C exp(-k tau) to the last 6 checkpoints
(tau = cost cutoff); error = spread of f_inf over windows of 5, 6, 7 points plus 20% of the
extrapolation distance  [HEURISTIC].
Usage: python analyze.py [files...]
"""
import sys, os, json, math, glob
import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))


def load(fn):
    return [json.loads(l) for l in open(fn) if l.strip().startswith('{')]


def lam_extrap(L):
    lam = np.array([d['lam'] for d in L])
    d = lam[:-1] - lam[1:]
    up = float(lam.min())
    if len(d) < 3 or d[-1] <= 0:
        return up, up, abs(L[-1]['e2'])
    r = np.clip(d[-2:] / np.where(d[-3:-1] > 0, d[-3:-1], np.inf), 0, 0.9)
    r = float(max(r.max(), 1e-3))
    tail = d[-1] * r / (1 - r)
    est = lam[-1] - tail
    err = max(tail / 2, abs(est - L[-1]['pt2']), 1e-15 * abs(est))
    return up, est, err


def _fit(t, f):
    t0 = t[0]
    def g(t, a, c, k):
        return a - c * np.exp(-k * (t - t0))
    k0 = 0.3
    try:
        p, _ = curve_fit(g, t, f, p0=(f[-1] + (f[-1] - f[0]) * 0.5, (f[-1] - f[0]) * 1.5, k0),
                         maxfev=20000)
        if p[2] <= 0:
            raise RuntimeError
        return p[0]
    except Exception:
        return np.nan


def f0_extrap(L, key='f0csq'):
    t = np.array([d['tau'] for d in L])
    f = np.array([d[key] for d in L])
    fits = [_fit(t[-w:], f[-w:]) for w in (5, 6, 7) if len(t) >= w]
    fits = [x for x in fits if np.isfinite(x)]
    if not fits:
        return f[-1], abs(f[-1] - f[-2])
    est = fits[1] if len(fits) > 1 else fits[0]
    err = (max(fits) - min(fits)) + 0.2 * abs(est - f[-1])
    if abs(f[-1] - f[-2]) < 1e-14:
        est, err = f[-1], abs(f[-1] - f[-3]) + 1e-14
    return est, max(err, 1e-15)


def time_to(L, ref, eps, key):
    t0 = L[0]['cpu']
    for d in L:
        if abs(d[key] - ref) <= eps:
            return d['cpu'] - t0 + d.get('t_solve', 0) * 0
    return None


def main(files):
    out = {}
    for fn in files:
        L = load(fn)
        if len(L) < 4:
            continue
        geo, q = L[0]['geo'], L[0]['q']
        up, est, err = lam_extrap(L)
        fe, ferr = f0_extrap(L)
        out[(geo, q, os.path.basename(fn))] = dict(upper=up, lam=est, lam_err=err, f0sq=fe,
                                                  f0sq_err=ferr, N=L[-1]['N'],
                                                  cpu=L[-1]['cpu'] - L[0]['cpu'])
        print(f"{os.path.basename(fn):34s} q={q:g} N={L[-1]['N']:8d} cpu={L[-1]['cpu']-L[0]['cpu']:7.1f}s  "
              f"lam <= {up:.13f}  est {est:.13f} +- {err:.1e}   f0^2 = {fe:.7f} +- {ferr:.1e}")
    return out


if __name__ == '__main__':
    files = sys.argv[1:] or sorted(glob.glob(os.path.join(HERE, 'results', 'trace_*.jsonl')))
    main(files)
