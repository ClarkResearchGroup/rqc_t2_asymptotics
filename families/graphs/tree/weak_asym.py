#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Two-class asymptotic model of the WEAK rows, tested against exact T.

Rates are the n -> infinity constants (not fitted):
  mu   = root bound-state gap  (mu_gap.py / TTN; results/mu_gap/validation.txt)
  nu2  = cherry (leaf-pair) gap = degree-3 Cayley-tree gap (holo_tight.md;
         q=2 value from the n=31 binary cherry mode, holo ED n=22 gives 0.4048)
Weights are measured at each n from results/weak/anatomy_n{n}_q{q}.json:
  w_R = f_1(0)^2, a_R = f_1(0) E|f_1|, W_B = total single-wall band weight.
Model, t = T/(n-1):
  anti(T) = w_R lam_R^T + W_B lam_B^T,      lam_X = 1 - g_X/(n-1)
  add(T)  = sqrt( a_R^2 lam_R^2T + (2/pi) W_B lam_B^2T )
Also prints the crossover n*(eps) and the regime boundaries gamma* for the
large-n forms (weak_tight.md).
"""
import os
import glob
import json

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, 'results', 'weak')
EXACT = os.path.join(HERE, 'results', 'notions', 'task2_same_sign_extra.json')
MU = {2: 0.337774048, 3: 0.552307008, 4: 0.671730727, 8: 0.849707744}
NU2 = {2: 0.4039, 3: 0.64948, 4: 0.77289, 8: 0.93172}
G_CUT = {2: 0.55, 3: 0.85, 4: 1.0, 8: 1.3}
CZ = np.sqrt(2/np.pi)


def solve(fun, eps):
    hi = 10.0
    while fun(hi) > eps:
        hi *= 2
    return brentq(lambda t: np.log(fun(t)) - np.log(eps), 1e-6, hi, xtol=1e-10)


def main():
    exact = {(r['n'], r['q']): r['crossing'] for r in json.load(open(EXACT))}
    out = []
    print('2-class model, asymptotic rates, measured weights: T_model/T_exact - 1 (%)')
    print(' q  n   w_R   a_R    W_B  W_B/Nch |  anti 1e-1 1e-2 1e-3 1e-6 | add 1e-1 1e-2 1e-3 1e-6')
    for q in (2, 3, 4, 8):
        files = sorted(glob.glob(os.path.join(RES, f'anatomy_n*_q{q}.json')),
                       key=lambda s: int(s.split('_n')[1].split('_')[0]))
        for fn in files:
            r = json.load(open(fn))
            n = r['n']
            ms = r['modes']
            wR = ms[0]['w']
            aR = ms[0]['w']**0.5*ms[0]['Eabs']
            WB = sum(m['w'] for m in ms[1:] if m['gap'] < G_CUT[q])
            nch = (n + 1)//4 if n % 4 == 3 else None
            mu, nu = MU[q], NU2[q]

            # per-layer factors 1 - g/(n-1): the discrete form, so the test
            # isolates the class structure from the O(g/n) e^{-gt} error
            lR = np.log1p(-mu/(n - 1))*(n - 1)
            lB = np.log1p(-nu/(n - 1))*(n - 1)

            def anti(t):
                return wR*np.exp(lR*t) + WB*np.exp(lB*t)

            def add(t):
                return np.sqrt((aR*np.exp(lR*t))**2
                               + CZ**2*WB*np.exp(2*lB*t))

            ts = {c['t']: c for c in r['curves']}
            tt = np.array(sorted(ts))

            def from_curve(key, eps):
                ys = np.array([ts[t][key] for t in tt])
                i = np.flatnonzero(ys <= eps)
                if i.size == 0 or i[0] == 0:
                    return None
                i = i[0]
                f = (np.log(ys[i-1]) - np.log(eps))/(np.log(ys[i-1]) - np.log(ys[i]))
                return float((tt[i-1] + f*(tt[i] - tt[i-1]))*(n - 1))

            row = dict(n=n, q=q, w_R=wR, a_R=aR, W_B=WB, cmp={})
            line = f'{q:2d} {n:2d} {wR:5.2f} {aR:5.2f} {WB:6.2f} '
            line += f'{WB/nch:6.2f} |' if nch else '   --  |'
            for key, fun in (('anticoncentration', anti), ('additive_weak', add)):
                for eps in (0.1, 0.01, 0.001, 1e-6):
                    ex = exact.get((n, q), {}).get(key, {}).get(str(eps))
                    if ex is None:     # mode-sum identity (validated) instead
                        ex = from_curve('anti' if key.startswith('anti')
                                        else 'L1', eps)
                    Tm = solve(fun, eps)*(n - 1)
                    rel = None if ex is None else 100*(Tm/ex - 1)
                    row['cmp'][f'{key}@{eps}'] = dict(exact=ex, model=Tm, rel_pct=rel)
                    line += '   --' if rel is None else f' {rel:+5.1f}'
                line += ' |'
            print(line)
            out.append(row)

    print('\nregime boundaries (eps = n^-gamma): band wins for gamma < gamma*')
    for q in (2, 3, 4, 8):
        mu, nu = MU[q], NU2[q]
        print(f' q={q}: 1/nu2={1/nu:.3f} 1/mu={1/mu:.3f} gamma*_anti={mu/(nu-mu):.2f} '
              f'gamma*_add={mu/(2*(nu-mu)):.2f}')
    # crossover n*(eps) with the largest-n complete-tree weights per q
    print('\ncrossover n*(eps): below it the root term sets T, above it the cherry band')
    for q in (2, 3, 4, 8):
        rows = [o for o in out if o['q'] == q and o['n'] % 4 == 3 and o['n'] >= 15]
        if not rows:
            continue
        o = max(rows, key=lambda o: o['n'])
        om = o['W_B']/((o['n'] + 1)//4)
        mu, nu = MU[q], NU2[q]
        s = (nu - mu)/mu
        res = []
        for eps in (0.1, 0.01, 1e-3, 1e-6):
            nA = 4*o['w_R']/om*(2*o['w_R']/eps)**s
            nW = 4/om*(o['a_R']/CZ)**2*(2*o['a_R']/eps)**(2*s)
            res.append(f'eps={eps:.0e}: anti {nA:6.0f} add {nW:8.0f}')
        print(f" q={q} (weights from n={o['n']}, omega={om:.2f}/cherry): " + '; '.join(res))
    json.dump(out, open(os.path.join(RES, 'asym_test.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
