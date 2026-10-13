#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Few-class model of the two WEAK rows (same sector, all-zero query) against
exact data.  Reads results/weak/anatomy_n{n}_q{q}.json (weak_anatomy.py) and
results/notions/task2_same_sign_extra.json (exact lumped crossings).

Mode classes (from the gap and the edge-energy profile):
  R  root bound state  = mode 1 (gap mu_n, weight w_R = f_1(0)^2)
  B  single-wall band  = modes with gap < G_CUT(q) other than mode 1
  M  everything else (multi-wall), gap >= G_CUT
Models, t = T/(n-1):
  anti_RB(t)  = sum over R and B modes of lam^T w           (drops M)
  anti_2(t)   = w_R lam_1^T + W_B lam_b^T                   (band at one rate,
                lam_b = its lowest gap's lam; W_B = total band weight)
  L1_2(t)     = sqrt( (E|f_1| sqrt(w_R) lam_1^T)^2 + (2/pi) W_B lam_b^(2T) )
Output: results/weak/model_q{q}.json and a printed table.
"""
import os
import sys
import json
import glob

import numpy as np
from scipy.optimize import brentq

_HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(_HERE, 'results', 'weak')
EXACT = os.path.join(_HERE, 'results', 'notions', 'task2_same_sign_extra.json')
G_CUT = {2: 0.55, 3: 0.85, 4: 1.0, 8: 1.3}


def load_exact():
    d = json.load(open(EXACT))
    out = {}
    for r in d:
        out[(r['n'], r['q'])] = r['crossing']
    return out


def classes(r):
    q = r['q']
    ms = r['modes']
    R = ms[0]
    B = [m for m in ms[1:] if m['gap'] < G_CUT[q]]
    M = [m for m in ms[1:] if m['gap'] >= G_CUT[q]]
    return R, B, M


def solve_T(fun, eps, n, lo=0.0, hi=None):
    """ smallest T with fun(T) = eps, fun decreasing (bracket by doubling) """
    hi = hi or 50.0*(n - 1)
    while fun(hi) > eps:
        hi *= 2
    return brentq(lambda T: np.log(fun(T)) - np.log(eps), lo + 1e-9, hi,
                  xtol=1e-8)


def crossing_from_curve(r, key, eps):
    ts = np.array([c['T'] for c in r['curves']])
    ys = np.array([c[key] for c in r['curves']])
    i = np.flatnonzero(ys <= eps)
    if i.size == 0 or i[0] == 0:
        return None
    i = i[0]
    f = (np.log(ys[i-1]) - np.log(eps))/(np.log(ys[i-1]) - np.log(ys[i]))
    return float(ts[i-1] + f*(ts[i] - ts[i-1]))


def analyse(r, exact):
    n, q = r['n'], r['q']
    R, B, M = classes(r)
    lamR, wR, aR = R['lam'], R['w'], R['Eabs']*np.sqrt(R['w'])
    lamB = np.array([m['lam'] for m in B]); wB = np.array([m['w'] for m in B])
    lamM = np.array([m['lam'] for m in M]); wM = np.array([m['w'] for m in M])
    WB = float(wB.sum())
    lam_b = float(lamB.max()) if len(B) else 0.0

    def anti_all(T):
        return wR*lamR**T + float(np.sum(wB*lamB**T)) + float(np.sum(wM*lamM**T))

    def anti_RB(T):
        return wR*lamR**T + float(np.sum(wB*lamB**T))

    def anti_2(T):
        return wR*lamR**T + WB*lam_b**T

    def anti_R(T):
        return wR*lamR**T

    def L1_2(T):
        return np.sqrt((aR*lamR**T)**2 + (2/np.pi)*WB*lam_b**(2*T))

    def L1_R(T):
        return aR*lamR**T

    rows = []
    for eps in (0.1, 0.01, 0.001, 1e-6, 1e-9):
        ex = exact.get((n, q), {})
        exA = ex.get('anticoncentration', {}).get(str(eps))
        exL = ex.get('additive_weak', {}).get(str(eps))
        row = dict(eps=eps, exact_anti=exA, exact_add=exL,
                   curve_anti=crossing_from_curve(r, 'anti', eps),
                   curve_add=crossing_from_curve(r, 'L1', eps),
                   anti_all=solve_T(anti_all, eps, n),
                   anti_RB=solve_T(anti_RB, eps, n),
                   anti_2=solve_T(anti_2, eps, n),
                   anti_R=solve_T(anti_R, eps, n),
                   add_2=solve_T(L1_2, eps, n),
                   add_R=solve_T(L1_R, eps, n))
        rows.append(row)
    return dict(n=n, q=q, mu=R['gap'], w_R=wR, Eabs_R=R['Eabs'],
                band=[dict(gap=m['gap'], w=m['w'], Eabs=m['Eabs'],
                           energy=m['energy']) for m in B],
                W_B=WB, nu_b=(n - 1)*(1 - lam_b) if len(B) else None,
                W_M=float(wM.sum()), rows=rows)


def main():
    q = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    exact = load_exact()
    files = sorted(glob.glob(os.path.join(RES, f'anatomy_n*_q{q}.json')),
                   key=lambda s: int(s.split('_n')[1].split('_')[0]))
    out = []
    for fn in files:
        r = json.load(open(fn))
        a = analyse(r, exact)
        out.append(a)
        print(f"n={a['n']} q={q} mu={a['mu']:.4f} w_R={a['w_R']:.3f} "
              f"E|f1|={a['Eabs_R']:.3f} W_B={a['W_B']:.3f} nu_b={a['nu_b']} "
              f"W_M(top-K)={a['W_M']:.2f}")
        for b in a['band']:
            es = ' '.join(f'{k}:{v:.3f}' for k, v in b['energy'].items())
            print(f"   band gap={b['gap']:.4f} w={b['w']:.3f} E|f|={b['Eabs']:.3f} [{es}]")
        for row in a['rows']:
            def f(x):
                return '   --  ' if x is None else f'{x:7.1f}'
            print(f"   eps={row['eps']:.0e} anti: ex {f(row['exact_anti'])} "
                  f"curve {f(row['curve_anti'])} RB {f(row['anti_RB'])} "
                  f"2cl {f(row['anti_2'])} R {f(row['anti_R'])} | add: ex "
                  f"{f(row['exact_add'])} curve {f(row['curve_add'])} "
                  f"2cl {f(row['add_2'])} R {f(row['add_R'])}")
    json.dump(out, open(os.path.join(RES, f'model_q{q}.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
