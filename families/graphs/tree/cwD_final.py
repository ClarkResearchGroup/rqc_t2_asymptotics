#!/usr/bin/env python3
"""cwD_final.py -- Legendre quantities (v*, s*, c(y), theta*(y), c_leaf(y)) from an estimated L(theta) on the union
(low + high) theta grid, via a quintic interpolating spline.  L_est = L_base + sum_i dL_i (dL_i = polynomial fit of
L_big - L_ref over the common thetas, anchored at theta=0 where every L vanishes)."""
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.optimize import brentq
import cwD_comb as C
LN2 = np.log(2)
def build(q, base, terms, anchor=True):
    B = C.get(q, base); th = np.array(sorted(B)); L = np.array([B[k] for k in th]); info = []
    for (big, ref, pd, *sg) in terms:
        Bg, R = C.get(q, big), C.get(q, ref); ks = sorted(set(Bg) & set(R))
        t = np.array(ks); d = np.array([Bg[k] - R[k] for k in ks])
        if anchor and 0.0 not in ks: t = np.concatenate([[0.0], t]); d = np.concatenate([[0.0], d])
        deg = min(pd, len(t) - 1); co = np.polyfit(t - 0.17, d, deg)
        res = float(np.abs(np.polyval(co, t - 0.17) - d).max())
        L = L + (sg[0] if sg else 1) * np.polyval(co, th - 0.17); info.append((big, ref, len(t), res))
    return th, L, info
def legendre(th, L, k=5):
    sp = make_interp_spline(th, L, k=k); d1 = sp.derivative()
    Y = lambda x: x * d1(x) - sp(x) - LN2
    lo, hi = th.min() + 1e-6, th.max() - 1e-6
    s0 = brentq(Y, 0.2, hi)
    out = dict(s=s0, v=float(d1(s0)), th0=0.0, c0=float(d1(s0)))
    def c_of(ya):
        t = brentq(lambda x: Y(x) - ya, lo, hi); return float(d1(t)), t
    out['mu'] = float(d1(1e-9)) if th.min() < 0.01 else float('nan')     # L'(0) = c(-ln2)
    for y in (0.25, 0.5, 1.0): out[f'c{y}'], out[f'th{y}'] = c_of(y)
    leaf = {}
    for y in (0.0, 0.25, 0.5, 1.0):
        if y < LN2 and th.min() > 0.1: leaf[y] = float('nan'); continue
        if y < LN2:
            ya = y - LN2
            c = out['mu'] if abs(ya + LN2) < 1e-12 else c_of(ya)[0]
            leaf[y] = out['v'] + c
        else:
            leaf[y] = 2 * c_of((y - LN2) / 2)[0]
    out['leaf'] = leaf
    return out
def show(label, o):
    print(f'{label}: v*={o["v"]:.5f} s*={o["s"]:.5f} c.25={o["c0.25"]:.5f} c.5={o["c0.5"]:.5f} c1={o["c1.0"]:.5f} th*={o["th0.25"]:.5f},{o["th0.5"]:.5f},{o["th1.0"]:.5f} L\'(0)={o["mu"]:.5f} leaf(0,.25,.5,1)=' + ' '.join(f'{v:.4f}' for v in o['leaf'].values()))
