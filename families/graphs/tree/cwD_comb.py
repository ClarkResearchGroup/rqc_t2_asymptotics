#!/usr/bin/env python3
"""cwD_comb.py -- incremental estimates: L_est = L_base + sum_i dL_i, with dL_i = L_big - L_ref fitted by a low-degree
polynomial in theta on the thetas where both exist (sparse big runs), evaluated on the base grid; then Legendre quantities."""
import sys, numpy as np
import cwD_leg as CL
def get(q, name):
    th, L, n, s = CL.load(q, name); return dict(zip(np.round(th, 5), L))
def dfit(q, big, ref, deg):
    B, R = get(q, big), get(q, ref); ks = sorted(set(B) & set(R))
    th = np.array(ks); d = np.array([B[k] - R[k] for k in ks])
    deg = min(deg, len(th) - 1); co = np.polyfit(th - 0.3, d, deg)
    res = np.abs(np.polyval(co, th - 0.3) - d).max() if len(th) > deg + 1 else 0.0
    return (lambda x: np.polyval(co, x - 0.3)), len(th), res
def est(q, base, terms, deg=7, label=None, quiet=False):
    """terms: list of (big, ref, polydeg, sign)"""
    B = get(q, base); th = np.array(sorted(B)); L = np.array([B[k] for k in th])
    info = []
    for (big, ref, pd, *sg) in terms:
        f, n, res = dfit(q, big, ref, pd); L = L + (sg[0] if sg else 1) * f(th); info.append((big, ref, n, res))
    o = CL.quant(th, L, deg)
    o2 = CL.quant(th, L, deg - 1)
    if not quiet:
        print(f'{label or base}: v*={o["v"]:.5f} s*={o["s"]:.5f} c.25={o["c0.25"]:.5f} c.5={o["c0.5"]:.5f} c1={o["c1.0"]:.5f} th.25={o["th0.25"]:.5f} | deg{deg-1}: c.25={o2["c0.25"]:.5f}  dfits={[(a, b, n, f"{r:.0e}") for a, b, n, r in info]}')
    return o
if __name__ == '__main__':
    # validation of the sparse-difference approach: dL(4,3,2 - 4,3) from odd thetas only, vs full
    q = 2
    B = get(q, '432'); R = get(q, '43'); ks = sorted(B)
    th = np.array(ks); d = np.array([B[k] - R[k] for k in ks])
    for sub in (slice(1, None, 2), slice(0, None, 2)):
        for deg in (2, 3, 4):
            co = np.polyfit(th[sub] - 0.3, d[sub], deg); print('sub', sub.start, 'deg', deg, 'max err on all 11:', np.abs(np.polyval(co, th - 0.3) - d).max())
