#!/usr/bin/env python3
"""leaf_theory.py -- leaf-probe version of the path law.  Uses diag_path's L(theta) grids (window w=6).
 root:   I(c) - ln2 = y                         c(y)       (cy_ext, negative argument allowed)
 FM:     c_leaf = 2 c((y-ln2)/2)                first moment over the 2^(j-1) leaves at distance 2j
 corr:   y<ln2: c_leaf = v* + c(y-ln2)          stem-correlation (shared climb) -- derived here
         y>=ln2: same as FM
CLI: python leaf_theory.py tables | dominance | exact
"""
import os, sys
import numpy as np
from scipy.interpolate import CubicSpline
import union_window as UW
HERE = os.path.dirname(os.path.abspath(__file__))
LN2 = np.log(2)


class Law:
    def __init__(self, q, w=6):
        d = np.load(os.path.join(HERE, 'results', 'diag_path', f'L_q{q}_w{w}.npz'))
        th = np.concatenate([[0.0], d['th']]); L = np.concatenate([[0.0], d['L']])
        self.q = q; self.cs = CubicSpline(th, L); self.top = th[-1]
        self.f = np.linspace(0, self.top, 8000)
        self.L = self.cs(self.f); self.c = self.cs(self.f, 1)
        self.y = self.f * self.c - self.L - LN2          # root y(theta), increasing
        self.m = self.c[0]                               # mean per-edge time
        i = np.where(np.diff(np.sign(self.y)) > 0)[0][0]
        self.s0 = np.interp(0, self.y[i:i+2], self.f[i:i+2]); self.vstar = float(self.cs(self.s0, 1))
    def c_of_y(self, y):      # root c and tilt at (possibly negative) y >= -ln2
        return np.interp(y, self.y, self.c), np.interp(y, self.y, self.f)
    def I(self, a):           # upper-tail rate, theta>=0
        a = np.atleast_1d(a)
        return np.maximum(0.0, np.max(self.f[None, :] * a[:, None] - self.L[None, :], axis=1))
    def leaf_fm(self, y):
        c, th = self.c_of_y((y - LN2) / 2); return 2 * c, th
    def leaf_corr(self, y):
        if y >= LN2: return self.leaf_fm(y)
        c, th = self.c_of_y(y - LN2); return self.vstar + c, th
    def phi(self, c, alpha=1.0):  # stem-correlated exponent per h for climb/descent length alpha*h: min over split
        u = c / alpha; x1 = np.linspace(0, u, 4001)
        cost = self.I(x1) + np.maximum(0, self.I(u - x1) - LN2)
        return alpha * cost.min()


YS = [0.0, 0.25, 0.5, 1.0, 2.0]
if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'tables':
        print('q | v* m(=c(-ln2)) | y: root c(y), th | FM c_leaf, th | corr c_leaf, th | FM-root ratio')
        for q in (2, 3, 4):
            G = Law(q)
            print(f'q={q} v*={G.vstar:.3f} s*={G.s0:.3f} mean-per-edge m={G.m:.3f}  m+v*={G.m+G.vstar:.3f}  2v*={2*G.vstar:.3f}')
            for y in YS:
                c, t = G.c_of_y(y); cf, tf = G.leaf_fm(y); cc, tc = G.leaf_corr(y)
                print(f'   y={y:4}: root c={c:7.3f} th={t:.3f} | FM c_leaf={cf:7.3f} th={tf:.3f} | corr c_leaf={cc:7.3f} th={tc:.3f} | corr/root={cc/c:.3f}')
    if cmd == 'dominance':
        print('FM dominance: F(alpha)=alpha ln2 - sup_th[th c_leaf - 2 alpha L(th)] (first-moment exponent/h of group j=alpha h); must be <= -y, equal at alpha=1')
        for q in (2, 3, 4):
            G = Law(q)
            for y in (0.0, 0.25, 0.5, 1.0, 2.0):
                cf, th = G.leaf_fm(y)
                al = np.array([0.1, 0.25, 0.5, 0.75, 0.9, 1.0])
                F = [a * LN2 - np.max(G.f * cf - 2 * a * G.L) for a in al]
                dF1 = LN2 + 2 * float(G.cs(th))
                print(f'q={q} y={y}: ' + ' '.join(f'a={a}:{f:+.3f}' for a, f in zip(al, F)) + f' | -y={-y} | dF/dalpha(1)=ln2+2L(th*)={dF1:.3f} (th*={th:.3f})')
        print('stem-correlated exponent g(alpha)=alpha*min_{x1+x2=c/alpha}[I(x1)+(I(x2)-ln2)_+] at c=c_corr(y): equals y at alpha=1, decreasing in alpha')
        for q in (2, 3, 4):
            G = Law(q)
            for y in (0.25, 0.5, 1.0):
                cc, _ = G.leaf_corr(y)
                print(f'q={q} y={y}: ' + ' '.join(f'a={a}:{G.phi(cc, a):.3f}' for a in (0.25, 0.5, 0.75, 0.9, 1.0)))
    if cmd == 'exact':
        YE = [0.25, 0.5, 1.0, 2.0]
        for q in (2, 3, 4):
            G = Law(q); mleaf = UW.LEAF_M[q]
            print(f'=== q={q}  exact leaf (Es=L1), eps=e^(-y h)')
            print('  y | t(h=2) t(3) | incr 2->3 leaf | FM  corr | root incr 2->3, 3->4, c(y) | rate_leaf h=2,3 | th*_FM th*_corr | root rate h=3,4, th*(y)')
            for y in YE:
                tl = {}; rl = {}; tr = {}; rr = {}
                for h in (2, 3):
                    n = 2 ** (h + 1) - 1; te, ee = UW.load_exact(q, n, mleaf[n]); eps = np.exp(-y * h)
                    tl[h] = UW.cross(te, ee, eps); rl[h] = UW.rate_at(te, ee, eps)
                for h in (2, 3, 4):
                    n = 2 ** (h + 1) - 1; te, ee = UW.load_exact(q, n, 0); eps = np.exp(-y * h)
                    tr[h] = UW.cross(te, ee, eps); rr[h] = UW.rate_at(te, ee, eps)
                cf, tf = G.leaf_fm(y); cc, tc = G.leaf_corr(y); c, t = G.c_of_y(y)
                print(f'  {y:4}| {tl[2]:7.3f} {tl[3]:7.3f} | {tl[3]-tl[2]:7.3f} | {cf:7.3f} {cc:7.3f} | {tr[3]-tr[2]:6.3f} {tr[4]-tr[3]:6.3f} {c:6.3f} | {rl[2]:.3f} {rl[3]:.3f} | {tf:.3f} {tc:.3f} | {rr[3]:.3f} {rr[4]:.3f} {t:.3f}')
