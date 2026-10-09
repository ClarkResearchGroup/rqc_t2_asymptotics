#!/usr/bin/env python3
"""cw_leg.py -- Legendre transform of L_w(theta) per window size; tables of v*, s*, c(y), theta*(y)."""
import os, sys, json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, 'results', 'cw')
YS = (0.25, 0.5)
def leg(q, w):
    d = np.load(os.path.join(D, f'U_q{q}_w{w}.npz')); th, L = d['th'], d['L']
    cs = CubicSpline(th, L)
    Y = lambda x: x * cs(x, 1) - cs(x) - np.log(2)
    out = dict(w=w, n=int(d['n']), r=float(d['r']))
    s0 = brentq(lambda x: Y(x) - 0, th[0] + 1e-6, th[-1] - 1e-6)
    out['s'] = s0; out['v'] = float(cs(s0, 1))
    for y in YS:
        t = brentq(lambda x: Y(x) - y, s0, th[-1] - 1e-6)
        out[f'c{y}'] = float(cs(t, 1)); out[f'th{y}'] = t
    return out
if __name__ == '__main__':
    res = {}
    for q in (2, 4):
        for w in range(5, 11):
            if os.path.exists(os.path.join(D, f'U_q{q}_w{w}.npz')):
                try:
                    d = np.load(os.path.join(D, f'U_q{q}_w{w}.npz'))
                    if len(d['th']) < 36: continue
                    res[f'{q},{w}'] = leg(q, w)
                except Exception as e: print('fail', q, w, e)
    json.dump(res, open(os.path.join(D, 'leg.json'), 'w'), indent=1)
    for k, r in res.items():
        print(k, f"n={r['n']} r={r['r']:.6f} v*={r['v']:.5f} s*={r['s']:.5f} c.25={r['c0.25']:.5f} th.25={r['th0.25']:.5f} c.5={r['c0.5']:.5f} th.5={r['th0.5']:.5f}")
