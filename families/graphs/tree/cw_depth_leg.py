#!/usr/bin/env python3
"""cw_depth_leg.py q name [deg...] -- Legendre quantities from Dp_q{q}_{name}_*.npz via local polynomial fit of L(theta)."""
import os, sys, glob, numpy as np
from scipy.optimize import brentq
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'cw'); LN2 = np.log(2)
def load(q, name):
    name, _, tag = name.partition('@'); tag = tag or '*'
    th, L, n, r = [], [], 0, 0
    for f in sorted(glob.glob(os.path.join(D, f'Dp_q{q}_{name}_{tag}.npz'))):
        d = np.load(f); th += list(d['th']); L += list(d['L']); n = int(d['n']); r = float(d['r'])
    o = np.argsort(th); return np.array(th)[o], np.array(L)[o], n, r
def quant(th, L, deg):
    m = th.mean(); co = np.polyfit(th - m, L, deg); dco = np.polyder(co)
    Lf = lambda x: np.polyval(co, x - m); dL = lambda x: np.polyval(dco, x - m)
    Y = lambda x: x * dL(x) - Lf(x) - LN2
    lo, hi = th.min() + 1e-4, th.max() - 1e-4
    s0 = brentq(Y, lo, hi); out = dict(s=s0, v=dL(s0))
    for y in (0.25, 0.5):
        t = brentq(lambda x: Y(x) - y, s0, hi); out[f'c{y}'] = dL(t); out[f'th{y}'] = t
    out['res'] = float(np.abs(np.polyval(co, th - m) - L).max())
    return out
if __name__ == '__main__':
    q, name = int(sys.argv[1]), sys.argv[2]; degs = [int(x) for x in sys.argv[3:]] or [6, 7]
    th, L, n, r = load(q, name)
    print(f'q={q} D={name} n={n} r={r:.5f} npts={len(th)}')
    for dg in degs:
        o = quant(th, L, dg)
        print(f' deg{dg}: v*={o["v"]:.5f} s*={o["s"]:.5f} c.25={o["c0.25"]:.5f} c.5={o["c0.5"]:.5f} th.25={o["th0.25"]:.5f} th.5={o["th0.5"]:.5f} res={o["res"]:.1e}')
