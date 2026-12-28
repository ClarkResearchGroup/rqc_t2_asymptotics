#!/usr/bin/env python3
"""cw_ext.py -- c(y), theta*(y), v*, s* vs w (w=10 via a local polynomial on 9 points), geometric extrapolation -> results/cw/ext.json"""
import os, glob, json
import numpy as np
from numpy.polynomial import polynomial as P
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import cw_leg as CL
D = CL.D; LN2 = np.log(2)
def local(th, L, deg=6):
    m = th.mean(); co = np.polyfit(th - m, L, deg)
    Lf = lambda x: np.polyval(co, x - m); dLf = lambda x: np.polyval(np.polyder(co), x - m)
    return Lf, dLf
def from_local(Lf, dLf, lo, hi):
    Y = lambda x: x * dLf(x) - Lf(x) - LN2
    out = {}
    for y in CL.YS:
        t = brentq(lambda x: Y(x) - y, lo, hi); out[f'c{y}'] = float(dLf(t)); out[f'th{y}'] = t
    return out
# local-poly check on w=9 (same 9-pt design as w=10) and on w=8 spline data
def pts(q, w):
    th, L = [], []
    for f in sorted(glob.glob(os.path.join(D, f'P_q{q}_w{w}_*.npz'))):
        d = np.load(f); th += list(d['th']); L += list(d['L'])
    o = np.argsort(th); return np.array(th)[o], np.array(L)[o]
res = {}
for w in range(5, 10):
    res[w] = CL.leg(2, w)
th, L = pts(2, 10)
if len(th) == 9:
    for deg in (5, 6, 7):
        Lf, dLf = local(th, L, deg); print('w10 deg', deg, from_local(Lf, dLf, 0.265, 0.2815))
    Lf, dLf = local(th, L, 6); res[10] = from_local(Lf, dLf, 0.265, 0.2815)
# validate local-poly on w=8 spline values on the same design
d = np.load(os.path.join(D, 'U_q2_w8.npz')); cs = CubicSpline(d['th'], d['L'])
tt = np.arange(0.2625, 0.28251, 0.0025); Lf, dLf = local(tt, cs(tt), 6)
print('w8 local-poly', from_local(Lf, dLf, 0.265, 0.2815), ' spline', {k: res[8][k] for k in res[8] if k[0] in 'ct'})
ext = {}
for y in CL.YS:
    ws = [w for w in sorted(res) if w >= 6 and f'c{y}' in res[w]]
    c = np.array([res[w][f'c{y}'] for w in ws]); t = np.array([res[w][f'th{y}'] for w in ws])
    print(f'y={y} w={ws}\n  c={c}\n  dc={np.diff(c)}  ratios={np.diff(c)[1:]/np.diff(c)[:-1]}')
    def aitken(a):
        d1 = a[1:] - a[:-1]; return a[2:] - d1[1:]**2 / (d1[1:] - d1[:-1])
    ca = aitken(c); ta = aitken(t)
    # geometric tail from last difference with ratio rho from last two ratios
    rr = np.diff(c)[1:] / np.diff(c)[:-1]; rho = rr[-1]
    c_geo = c[-1] + np.diff(c)[-1] * rho / (1 - rho)
    t_geo = t[-1] + np.diff(t)[-1] * (np.diff(t)[-1]/np.diff(t)[-2]) / (1 - np.diff(t)[-1]/np.diff(t)[-2])
    print('  aitken c', ca, ' geo', c_geo, ' th aitken', ta, 'geo', t_geo)
    err = max(abs(c_geo - ca[-1]), abs(c_geo - c[-1]) * 0.5, 1e-5)
    ext[f'2,{y}'] = dict(c_inf=float(ca[-1]), c_err=float(err), th_inf=float(ta[-1]), c_w=dict(zip(map(str, ws), map(float, c))), th_w=dict(zip(map(str, ws), map(float, t))))
for y in CL.YS:
    r6 = CL.leg(4, 8); ext[f'4,{y}'] = dict(c_inf=r6[f'c{y}'], c_err=1e-5, th_inf=r6[f'th{y}'])
ext['v_s'] = {str(w): [res[w]['v'], res[w]['s']] for w in res if 'v' in res[w]}
json.dump(ext, open(os.path.join(D, 'ext.json'), 'w'), indent=1)
