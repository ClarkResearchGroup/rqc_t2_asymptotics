#!/usr/bin/env python3
"""cwD_leg.py q name [deg...] -- v*, s*, c(y), theta*(y) (y=0,.25,.5,1) from cwD_q{q}_{name}_*.npz (also Dp_ files via name@Dp) by polynomial fit of L(theta)."""
import os, sys, glob, json, numpy as np
from scipy.optimize import brentq
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'cw'); LN2 = np.log(2)
YS = (0.25, 0.5, 1.0)
def load(q, name):
    pre = 'cwD'
    if name.endswith('@Dp'): pre, name = 'Dp', name[:-3]
    th, L, n, secs = {}, {}, 0, 0.0
    for f in sorted(glob.glob(os.path.join(D, f'{pre}_q{q}_{name}_*.npz'))):
        d = np.load(f); n = int(d['n'])
        for a, b in zip(d['th'], d['L']): th[round(float(a), 6)] = float(b)
        if 'secs' in d.files: secs += float(np.sum(d['secs']))
    k = sorted(th); return np.array(k), np.array([th[x] for x in k]), n, secs
def quant(th, L, deg):
    m = th.mean(); co = np.polyfit(th - m, L, deg); dco = np.polyder(co)
    Lf = lambda x: np.polyval(co, x - m); dL = lambda x: np.polyval(dco, x - m)
    Y = lambda x: x * dL(x) - Lf(x) - LN2
    lo, hi = th.min() + 1e-4, th.max() - 1e-4
    s0 = brentq(Y, lo, hi); out = dict(s=s0, v=dL(s0))
    for y in YS:
        try:
            t = brentq(lambda x: Y(x) - y, s0, hi); out[f'c{y}'] = dL(t); out[f'th{y}'] = t
        except ValueError: out[f'c{y}'] = float('nan'); out[f'th{y}'] = float('nan')
    out['res'] = float(np.abs(np.polyval(co, th - m) - L).max())
    return out
def report(q, name, degs=(6, 7, 8)):
    th, L, n, secs = load(q, name)
    print(f'q={q} prof={name} N={n} npts={len(th)} cpu={secs:.0f}s')
    res = {}
    for dg in degs:
        if dg >= len(th) - 1: continue
        try: o = quant(th, L, dg)
        except ValueError as e: print('  deg', dg, 'fail', e); continue
        res[dg] = o
        print(f'  deg{dg}: v*={o["v"]:.5f} s*={o["s"]:.5f} c.25={o["c0.25"]:.5f} c.5={o["c0.5"]:.5f} c1={o["c1.0"]:.5f} th.25={o["th0.25"]:.5f} th1={o["th1.0"]:.5f} res={o["res"]:.1e}')
    return res
if __name__ == '__main__':
    q, name = int(sys.argv[1]), sys.argv[2]; degs = [int(x) for x in sys.argv[3:]] or [6, 7, 8]
    report(q, name, degs)
