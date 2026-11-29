#!/usr/bin/env python3
"""
PATTERN S4(a) for the spiral staircase: the helix kernel is free-fermionic.

Domain walls live on ring bonds in the permutation (I/S, Walsh) basis.  The helix
co-moving step is: gate on bond 0, then shift bonds j+1 -> j.  A wall on bond 0 rides
forward (weight w = q/(q^2+1), stays on bond 0 after the shift) or is left behind
(weight w, lands on bond n-2).  Walls annihilate on contact, and the wall number never
rises, so the kernel is block-triangular in wall number.

Each gate is a limit of exponentials of fermion bilinears: G_b = 1 - n_b + w M c_b, with
M a sum of neighbouring Majoranas, satisfies G_b = lim_{beta->inf} exp(beta(-n_b + w M c_b)).
So every product of gates is Gaussian.  Check: the 2-wall block's eigenvalues equal the
products mu_a mu_b (a != b) of the single-wall eigenvalues with ANTIPERIODIC wrap
(the wall picks up -1 when it crosses the seam).

Exact gap: lambda_1 = |mu*|^2, with mu* the largest root of mu^(n-2) (mu - w) = -w.
Expansion: n ln(1/lambda_1) = c + c delta/n + A/n^2 + O(n^-3), where
  c = 2 gamma0,  gamma0 = ln((q^2-q+1)/q),  delta = (q-1)^2/(q^2-q+1),
  A = c delta^2 + w (pi^2 - gamma0^2)/(1-w)^2.

Usage: python free_fermion.py      (seconds; compares with results/spectrum.json if present)
"""
import json
import os

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def single_wall(n, w, wrap=-1.0):
    K = np.zeros((n, n))
    for b in range(n):
        if b:
            K[b - 1, b] += 1.0
        else:
            K[0, 0] += w
            K[n - 2, 0] += wrap*w
    return K


def two_wall(n, w):
    idx, st = {}, []
    for a in range(n):
        for b in range(a + 1, n):
            idx[(a, b)] = len(st)
            st.append((a, b))
    K = np.zeros((len(st), len(st)))
    for (a, b), i in idx.items():
        occ = {a, b}
        outs = [(occ, 1.0)]
        if 0 in occ:
            outs = []
            for tgt in (1, n - 1):
                o = set(occ) - {0}
                o = o - {tgt} if tgt in o else o | {tgt}
                outs.append((o, w))
        for o, wt in outs:
            if len(o) == 2:
                K[idx[tuple(sorted((x - 1) % n for x in o))], i] += wt
    return K


def top_root(n, w):
    w = mp.mpf(w)
    g = (mp.log((1 - w)/w) - 1j*mp.pi)/(n - 2 + 1/(1 - w))
    mu = mp.e**(-g)
    for _ in range(80):
        mu -= (mu**(n - 2)*(mu - w) + w)/((n - 2)*mu**(n - 3)*(mu - w) + mu**(n - 2))
    return mu


def main():
    mp.mp.dps = 30
    path = os.path.join(HERE, 'results', 'spectrum.json')
    ref = {}
    if os.path.exists(path):
        for r in json.load(open(path))['records']:
            v = r.get('value')
            if r['sector'] == 'same' and isinstance(v, dict) and 'mu1_abs' in v:
                ref[(r['n'], r['q'])] = v['mu1_abs']
    for q in (2, 3):
        w = q/(q*q + 1)
        for n in (6, 10, 16, 20):
            e2 = np.sort(abs(np.linalg.eigvals(two_wall(n, w))))[::-1][:6]
            e1 = np.linalg.eigvals(single_wall(n, w))
            pr = np.sort(abs(np.array([e1[i]*e1[j] for i in range(n)
                                       for j in range(i + 1, n)])))[::-1][:6]
            lam = float(abs(top_root(n, w))**2)
            print(f'q={q} n={n:2d}  2-wall top-6 vs products: {np.max(abs(e2 - pr)):.1e}  '
                  f'|mu*|^2={lam:.14f}  spectrum.json={ref.get((n, q))}')


if __name__ == '__main__':
    main()
