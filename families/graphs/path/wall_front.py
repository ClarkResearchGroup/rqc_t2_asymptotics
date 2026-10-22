#!/usr/bin/env python3
"""
additive_strong at fixed eps for graphs/path: the single-zero mixed row is exactly one wall
(at the bond next to the zero), moved only when a gate lands on its edge.

In the tilted variables p = c E_pi[label fn] / x_H the wall walk is stochastic and can only be
absorbed into the Haar state, so additive_strong = 2 x (survival probability) x R_T, R_T an O(1)
factor from mass near the absorbing end.  Survival is the first passage over n-1 sites of a jump
chain stepping toward the Haar end with probability p = q^2/(q^2+1), one jump per layer with
probability 1/(n-1).  Hence a ballistic front at fixed eps:

    T = (q^2+1)/(q^2-1) n^2 + v^(-3/2) z_{eps/2} n^(3/2) + O(z^2 n),   v = (q^2-1)/(q^2+1).

Run as a script: checks the exact walk against the dense curves and tabulates T/n^2 to large n.
"""
import glob
import json
import os
import sys

import numpy as np
from scipy.stats import binom, norm
from scipy.special import gammaln, logsumexp

_HERE = os.path.dirname(os.path.abspath(__file__))


def row_curve(n, q, Tmax, every=1):
    """Exact L1 = sum_a |K^T(b,a) - pi(a)| of the row 0 1^(n-1) (equivalently 1^(n-1) 0), in layers."""
    B, h, L = n - 1, q / (q * q + 1), np.log(q)
    k = np.arange(1, n)                                           # wall at bond k: Omega on sites 0..k-1
    lg = np.log1p(-q ** (-2.0 * n))
    loge = -k * L + np.log1p(-np.exp((2 * k - 2 * n) * L)) - lg  # log E_pi[q^k [leading ones >= k]]
    logr = k * L - loge
    ll = np.arange(n)
    logPl = -2 * ll * L + np.log1p(-q ** -2.0) - lg
    up, dn = np.exp(loge[1:] - loge[:-1]), np.exp(loge[:-1] - loge[1:])
    logxH = np.log(q * q - 1) - (2 * n * L + np.log1p(-q ** (-2.0 * n)))
    p, ls, out = np.zeros(n - 1), 0.0, {}
    p[-1] = np.exp((1 - n) * L + loge[-1] - logxH)
    for T in range(Tmax + 1):
        if T % every == 0 or T == Tmax:
            with np.errstate(divide='ignore'):
                lp = np.log(p) + ls
            P = np.exp(logsumexp(lp))
            cum = np.logaddexp.accumulate(lp + logr)
            A = np.where(ll >= 1, np.exp(cum[np.maximum(ll - 1, 0)] + logPl), 0.0)
            out[T] = (np.sum(np.abs(A - P * np.exp(logPl))), P)
        nxt = (1 - 1 / B) * p
        nxt[1:] += h / B * up * p[:-1]
        nxt[:-1] += h / B * dn * p[1:]
        s = nxt.max()
        p, ls = nxt / s, ls + np.log(s)
    return out


def fp_survival(D, rate, p, Ts):
    """P(first passage over D sites not yet made after T layers); one jump per layer w.p. `rate`."""
    s = np.arange(D, 40 * D + 2000, 2)
    pm = np.exp(np.log(D / s) + gammaln(s + 1) - gammaln((s + D) / 2 + 1) - gammaln((s - D) / 2 + 1)
                + (s + D) / 2 * np.log(p) + (s - D) / 2 * np.log(1 - p))
    return np.array([np.sum(pm * binom.cdf(s - 1, T, rate)) + max(0.0, 1 - pm.sum()) for T in Ts])


def T_front(n, q, eps):
    v = (q * q - 1) / (q * q + 1)
    return n * n / v + norm.isf(eps / 2) * n ** 1.5 / v ** 1.5


def _cross(Ts, vals, eps):
    a = np.log(np.asarray(vals))
    i = np.argmax(a < np.log(eps))
    return Ts[i - 1] + (np.log(eps) - a[i - 1]) / (a[i] - a[i - 1]) * (Ts[i] - Ts[i - 1])


if __name__ == '__main__':
    q = 2
    print('exact wall walk vs dense L1 curve (max |ratio-1| over T with L1 > 1e-6)')
    for f in sorted(glob.glob(os.path.join(_HERE, 'results', 'exact_dense', 'path_end_mixed_n*.json')), key=lambda f: json.load(open(f))['n']):
        d = json.load(open(f))
        Tc, L1 = d['curve']['T'], np.array(d['curve']['L1'])
        res = row_curve(d['n'], q, max(Tc))
        print(f"n={d['n']}: {max(abs(L1[i] / res[T][0] - 1) for i, T in enumerate(Tc) if L1[i] > 1e-6):.1e}")
    print('\nT(1e-3)/n^2: exact; front form; first-passage form  (front coefficient (q^2+1)/(q^2-1) = 5/3)')
    for n in [int(a) for a in sys.argv[1:]] or [32, 64, 128, 256, 384]:
        res = row_curve(n, q, int(3.6 * n * n) + 200, every=max(1, n // 16))
        Ts = sorted(res)
        Te = _cross(Ts, [res[T][0] for T in Ts], 1e-3)
        grid = np.linspace(0.5 * n * n, 1.6 * Te, 400).astype(int)
        Tfp = _cross(list(grid), 2 * fp_survival(n - 1, 1 / (n - 1), q * q / (q * q + 1), grid), 1e-3)
        print(f'n={n}: {Te / n**2:.4f}  {T_front(n, q, 1e-3) / n**2:.4f}  {Tfp / n**2:.4f}')


def front_constants(q):
    """Fixed-eps strong-additive constants (layers): T = a n^2 + b z_{eps/2} n^{3/2} + O(z^2 n)."""
    v = (q * q - 1) / (q * q + 1)
    return {'a_n2': (q * q + 1) / (q * q - 1), 'b_zn32': v ** -1.5}


def emit(ns=(32, 48, 64, 96, 128, 192, 256, 384, 512, 768), q=2, epss=(1e-1, 1e-2, 1e-3)):
    """results/wall_front.json: exact one-wall T_reach(eps) with the front and first-passage forms."""
    rows = []
    for n in ns:
        res = row_curve(n, q, int(3.6 * n * n) + 200, every=max(1, n // 32))
        Ts = sorted(res)
        rec = {'n': n}
        for eps in epss:
            Te = _cross(Ts, [res[T][0] for T in Ts], eps)
            grid = np.linspace(0.4 * n * n, 1.6 * Te, 500).astype(int)
            Tfp = _cross(list(grid), 2 * fp_survival(n - 1, 1 / (n - 1), q * q / (q * q + 1), grid), eps)
            rec[str(eps)] = {'exact': Te, 'front': T_front(n, q, eps), 'first_passage': Tfp}
        rows.append(rec)
        print(n, {e: round(rec[str(e)]['exact'] / n**2, 4) for e in epss}, flush=True)
    out = {'family': 'graphs/path', 'q': q, 'row': '0 1^(n-1) (single zero at a chain end), mixed sector',
           'unit': 'layers (= gates); eps is L1 = 2 TVD', 'route': 'exact one-wall walk (wall_front.row_curve)',
           'gate': 'matches dense 2^n curves to <= 4e-10 at every depth, n = 5..30',
           'constants': front_constants(q), 'rows': rows}
    with open(os.path.join(_HERE, 'results', 'wall_front.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
