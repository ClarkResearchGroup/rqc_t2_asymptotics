#!/usr/bin/env python3
"""
additive_strong at fixed eps for graphs/cycle: the single-zero mixed row is exactly one wall
pair (an I-arc of one site), moved only when a gate lands on its edge.

In the tilted variables p = c E_pi[label fn] / x_H the wall walk is stochastic and can only be
absorbed into the Haar state, so additive_strong = 2 x (survival probability) x R_T, R_T an O(1)
factor from mass near the absorbing end.  Survival is the first passage over n-1 sites of a jump
chain stepping toward the Haar end with probability p = q^2/(q^2+1), one jump per layer with
probability 2/n (either wall).  Hence a ballistic front at fixed eps:

    T = (q^2+1)/(2(q^2-1)) n^2 + v^(-3/2)/2 z_{eps/2} n^(3/2) + O(z^2 n),   v = (q^2-1)/(q^2+1).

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


def row_curve(n, q, Tlist, N=20000, seed=0):
    """L1 of the row 1^(n-1)0 at T in Tlist: L1 = 2 P_tot R_T with P_tot exact and
    R_T = E_pi[(1 - S/M)^+] by Monte Carlo (bounded in [0,1]); c(X1, D) by exact 2D DP.
    Returns {T: (L1, P_tot, R_T)}."""
    rng = np.random.default_rng(seed)
    h, L = q / (q * q + 1), np.log(q)
    c = np.zeros((n, n + 1))
    c[n - 1, 1] = 1.0                                             # I-arc [X1, X1+D) = {n-1}
    Dv = np.arange(n + 1)
    with np.errstate(divide='ignore'):
        loge = (n - Dv) * L + np.log(np.maximum(q ** (-2.0 * (n - Dv)) - q ** (-2.0 * n), 0)) - np.log1p(-q ** (-2.0 * n))
    e = np.exp(loge)
    logc0_xH = (1 - n) * L - np.log(q * q - 1) + 2 * n * L + np.log1p(-q ** (-2.0 * n))
    A = rng.random((N, n)) < q ** -2.0                            # label 1 = Omega projector, weight 1 vs q^2-1
    A = A[~A.all(1)]
    a2 = np.concatenate([A, A], axis=1).astype(np.int32)
    r = np.zeros_like(a2)
    r[:, -1] = a2[:, -1]
    for i in range(2 * n - 2, -1, -1):
        r[:, i] = a2[:, i] * (1 + r[:, i + 1])
    R = np.minimum(r[:, :n], n - 1)                               # run of ones starting at each site
    Lv = np.arange(1, n)
    uu = np.arange(n)[:, None]
    want, out, ls = set(Tlist), {}, 0.0
    for T in range(max(Tlist) + 1):
        if T in want:
            M = np.sum(c * e)
            W = c[(uu + Lv) % n, n - Lv] * q ** Lv.astype(float) / M   # Omega-arc [u, u+L) inside the ones
            CW = np.concatenate([np.zeros((n, 1)), np.cumsum(W, axis=1)], axis=1)
            RT = np.mean(np.maximum(1 - CW[np.arange(n), R].sum(1), 0))
            P = np.exp(np.log(M) + ls + logc0_xH)
            out[T] = (2 * P * RT, P, RT)
        new = (1 - 2 / n) * c
        new[:, 1:] += h / n * (np.roll(c, -1, axis=0)[:, :-1] + c[:, :-1])
        new[:, :-1] += h / n * (np.roll(c, 1, axis=0)[:, 1:] + c[:, 1:])
        new[:, 0] = new[:, n] = 0
        s = new.max()
        c, ls = new / s, ls + np.log(s)
    return out


def fp_survival(D, rate, p, Ts):
    s = np.arange(D, 40 * D + 2000, 2)
    pm = np.exp(np.log(D / s) + gammaln(s + 1) - gammaln((s + D) / 2 + 1) - gammaln((s - D) / 2 + 1)
                + (s + D) / 2 * np.log(p) + (s - D) / 2 * np.log(1 - p))
    return np.array([np.sum(pm * binom.cdf(s - 1, T, rate)) + max(0.0, 1 - pm.sum()) for T in Ts])


def T_front(n, q, eps):
    v = (q * q - 1) / (q * q + 1)
    return n * n / (2 * v) + norm.isf(eps / 2) * n ** 1.5 / (2 * v ** 1.5)


def _cross(Ts, vals, eps):
    a = np.log(np.asarray(vals))
    i = np.argmax(a < np.log(eps))
    return Ts[i - 1] + (np.log(eps) - a[i - 1]) / (a[i] - a[i - 1]) * (Ts[i] - Ts[i - 1])


if __name__ == '__main__':
    q = 2
    print('wall-pair model vs dense L1 curve (max |ratio-1| over 8 depths; Monte Carlo readout)')
    for n in (22, 26, 30, 32):
        d = json.load(open(os.path.join(_HERE, 'results', 'exact_dense', f'cycle_probe_mixed_n{n}.json')))
        Tc, L1 = np.array(d['curve']['T']), np.array(d['curve']['L1'])
        Ts = [int(t) for t in np.linspace(n, Tc[-1], 8)]
        res = row_curve(n, q, Ts, N=40000)
        print(f'n={n}: {max(abs(L1[np.searchsorted(Tc, T)] / res[T][0] - 1) for T in Ts):.1e}')
    print('\nT(1e-3)/n^2: model; front form; first-passage form  (front coefficient (q^2+1)/(2(q^2-1)) = 5/6)')
    for n in [int(a) for a in sys.argv[1:]] or [64, 128, 256]:
        Ts = sorted({int(t) for t in np.linspace(0.75 * T_front(n, q, 0.1), 1.25 * T_front(n, q, 1e-6) + 40 * n, 26)})
        res = row_curve(n, q, Ts, N=12000)
        Te = _cross(Ts, [res[T][0] for T in Ts], 1e-3)
        Tfp = _cross(Ts, 2 * fp_survival(n - 1, 2 / n, q * q / (q * q + 1), Ts), 1e-3)
        print(f'n={n}: {Te / n**2:.4f}  {T_front(n, q, 1e-3) / n**2:.4f}  {Tfp / n**2:.4f}')


def front_constants(q):
    """Fixed-eps strong-additive constants (layers): T = a n^2 + b z_{eps/2} n^{3/2} + O(z^2 n)."""
    v = (q * q - 1) / (q * q + 1)
    return {'a_n2': (q * q + 1) / (2 * (q * q - 1)), 'b_zn32': 0.5 * v ** -1.5}


def emit(ns=(48, 64, 96, 128, 192, 256, 384), q=2, epss=(1e-1, 1e-2, 1e-3)):
    """reference/front.json (constants) and results/wall_front.json (wall-pair T_reach with forms)."""
    with open(os.path.join(_HERE, 'reference', 'front.json'), 'w') as fh:
        json.dump({str(qq): front_constants(qq) for qq in (2, 3)}, fh, indent=1)
    rows = []
    for n in ns:
        Ts = sorted({int(t) for t in np.linspace(0.75 * T_front(n, q, 0.2), 1.2 * T_front(n, q, 1e-4) + 40 * n, 30)})
        res = row_curve(n, q, Ts, N=12000)
        rec = {'n': n}
        for eps in epss:
            rec[str(eps)] = {'exact': _cross(Ts, [res[T][0] for T in Ts], eps), 'front': T_front(n, q, eps),
                             'first_passage': _cross(Ts, 2 * fp_survival(n - 1, 2 / n, q * q / (q * q + 1), Ts), eps)}
        rows.append(rec)
        print(n, {e: round(rec[str(e)]['exact'] / n**2, 4) for e in epss}, flush=True)
    out = {'family': 'graphs/cycle', 'q': q, 'row': '1^(n-1)0 (single zero), mixed sector',
           'unit': 'layers (= gates); eps is L1 = 2 TVD',
           'route': 'wall-pair walk: exact 2D dynamics, Monte Carlo readout R_T (12000 labels)',
           'gate': 'matches dense 2^n curves to <= 0.4% (n = 22..32), enumeration to 0.1% (n = 11, 13)',
           'constants': front_constants(q), 'rows': rows}
    with open(os.path.join(_HERE, 'results', 'wall_front.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
