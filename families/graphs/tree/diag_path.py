#!/usr/bin/env python3
"""diag_path.py -- test of T(eps=e^{-y h})/(n-1) = h c(y) + o(h) on the root probe.

L(theta)=ln rho(theta) from prediction_s.MAP (window chain, D=1).  Parametric Legendre:
  c(theta)=L'(theta), y(theta)=theta L' - L - ln2, theta*(y)=theta.
CLI: python diag_path.py grid          # L(theta) grids, all (q,w), cached
     python diag_path.py tables        # the summary tables
     python diag_path.py exact         # exact comparison
     python diag_path.py model         # model
Outputs: results/diag_path/ (gitignored).
"""
import os, sys, time, json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import prediction_s as PS

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results', 'diag_path'); os.makedirs(OUT, exist_ok=True)
EXACT = os.path.join(HERE, 'results', 'cutoff_test')
MU = {2: 0.337774, 3: 0.552307, 4: 0.671731}
NTH = 60


def grid_one(args):
    q, w = args
    fn = os.path.join(OUT, f'L_q{q}_w{w}.npz')
    if os.path.exists(fn):
        return fn
    t0 = time.time()
    m = PS.MAP(q, [1] * w)
    r = m.r
    top = MU[q] if MU[q] < r * 0.997 else r * 0.997
    # grid: dense toward top (top itself included)
    u = np.linspace(0, 1, NTH)
    pw = 1.0 if top == MU[q] else 2.0   # cluster toward r when r < mu
    th = top - (top - 0.005) * (1 - u) ** pw
    th = np.unique(np.concatenate([th, [top]]))
    L = np.array([np.log(m.rho(x)) for x in th])
    np.savez(fn, th=th, L=L, r=r, mu=MU[q], secs=time.time() - t0, n=m.n)
    return fn


def load_L(q, w):
    d = np.load(os.path.join(OUT, f'L_q{q}_w{w}.npz'))
    return d['th'], d['L'], float(d['r'])


def legendre(q, w):
    th, L, r = load_L(q, w)
    cs = CubicSpline(th, L)
    f = np.linspace(th[0], th[-1], 4000)
    Lf, dL = cs(f), cs(f, 1)
    y = f * dL - Lf - np.log(2)
    # v*, s*: y=0 crossing
    i = np.where(np.diff(np.sign(y)) > 0)[0]
    if len(i) == 0:
        return None
    s0 = brentq(lambda x: x * cs(x, 1) - cs(x) - np.log(2), f[i[0]], f[i[0] + 1])
    v0 = cs(s0, 1)
    ok = f >= s0
    return dict(th=f[ok], c=dL[ok], y=y[ok], s0=s0, v0=v0, r=r, top=th[-1],
                yedge=float(y[-1]), mu_lt_r=MU[q] < r)


def c_of_y(G, yv):
    return np.interp(yv, G['y'], G['c']), np.interp(yv, G['y'], G['th'])


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'grid':
        from multiprocessing import Pool
        jobs = [(q, w) for w in (3, 4, 5, 6) for q in (2, 3, 4)]
        with Pool(6) as p:
            for fn in p.imap_unordered(grid_one, jobs):
                print(fn, flush=True)
    elif cmd == 'tables':
        ys = [0.5, 1, 1.5, 2]
        for q in (2, 3, 4):
            for w in (3, 4, 5, 6):
                G = legendre(q, w)
                if G is None:
                    print(q, w, 'no y=0'); continue
                row = f'q={q} w={w} r={G["r"]:.4f} v*={G["v0"]:.4f} s*={G["s0"]:.4f} y_edge={G["yedge"]:.3f} ({"mu" if G["mu_lt_r"] else "r"})  '
                for y in ys:
                    if y <= G['yedge']:
                        c, t = c_of_y(G, y); row += f'| y={y}: c={c:.3f} th={t:.3f} '
                    else:
                        row += f'| y={y}: --- '
                print(row)


# ---------------------------------------------------------------- tasks 2, 3
import union_window as UW
YS = [0.25, 0.5, 0.75, 1.0, 1.5, 2.0]
HS = [2, 3, 4]
MODEL_HS = list(range(2, 13))
SFLOOR = 1e-12   # model: skip if S_h at crossing below this (expm_multiply abs. accuracy)


def exact_rows(q):
    res = {}
    for h in HS:
        n = 2 ** (h + 1) - 1
        te, ee = UW.load_exact(q, n, 0)
        for y in YS:
            eps = np.exp(-y * h)
            if eps < 1.1e-4 or eps > 1.5:
                continue
            res[(y, h)] = (UW.cross(te, ee, eps), UW.rate_at(te, ee, eps))
    return res


def model_rows(q, w=4):
    t, S = UW.curves(q, w, 12, 220.0 if q == 2 else 160.0)
    res = {}
    for h in MODEL_HS:
        e = (2 ** h) * S[h - 1]
        for y in YS:
            eps = np.exp(-y * h)
            if eps / 2 ** h < SFLOOR:
                continue
            res[(y, h)] = (UW.cross(t, e, eps), UW.rate_at(t, e, eps))
    return res


def report():
    lines = []
    for q in (2, 3, 4):
        Gw = {w: legendre(q, w) for w in (4, 6)}
        ex, mo = exact_rows(q), model_rows(q)
        lines.append(f'=== q={q}  mu={MU[q]}  (window w=4: y_edge={Gw[4]["yedge"]:.2f}, w=6: y_edge={Gw[6]["yedge"]:.2f}, r6={Gw[6]["r"]:.4f})')
        for y in YS:
            c4, th4 = c_of_y(Gw[4], y); c6, th6 = c_of_y(Gw[6], y)
            lines.append(f' y={y}: c(w4)={c4:.3f} th*(w4)={th4:.3f} | c(w6)={c6:.3f} th*(w6)={th6:.3f}')
            lines.append('   h   exact t/h  incr | model4 t/h  incr | ex-mod  | rate_ex  rate_mod')
            for h in MODEL_HS:
                E = ex.get((y, h)); M = mo.get((y, h))
                Ep = ex.get((y, h - 1)); Mp = mo.get((y, h - 1))
                if h > 4:  # model-only rows at h>4: also step-2 increments
                    Mp = mo.get((y, h - 1))
                s = f'  {h:2d}  '
                s += f'{E[0]/h:8.3f} {(E[0]-Ep[0]) if (E and Ep) else float("nan"):7.3f} | ' if E else '   --        --  | '
                s += f'{M[0]/h:8.3f} {(M[0]-Mp[0]) if (M and Mp) else float("nan"):7.3f} | ' if M else '   --        --  | '
                s += f'{(E[0]-M[0]) if (E and M) else float("nan"):7.3f} | '
                s += f'{E[1]:7.3f}' if E else '   --  '
                s += f'  {M[1]:7.3f}' if M else '    --  '
                lines.append(s)
    txt = '\n'.join(lines)
    open(os.path.join(OUT, 'report.txt'), 'w').write(txt + '\n')
    print(txt)


if __name__ == '__main__' and sys.argv[1] == 'report':
    report()


def report2():
    """compact: model increments for consecutive h, 1/h fit to c; exact increments."""
    lines = ['q y | c(w4) | model w4 incr h=4,6,8,10,12 | fit c_inf (a/h, h=8..12) | exact incr h=3,4 | exact-model (t) h=2,3,4']
    for q in (2, 3, 4):
        G = legendre(q, 4); ex, mo = exact_rows(q), model_rows(q)
        for y in YS:
            c4, _ = c_of_y(G, y)
            inc = {h: mo[(y, h)][0] - mo[(y, h - 1)][0] for h in range(3, 13) if (y, h) in mo and (y, h - 1) in mo}
            hh = [h for h in (8, 9, 10, 11, 12) if h in inc]
            fit = np.nan
            if len(hh) >= 3:
                A = np.vstack([np.ones(len(hh)), 1 / np.array(hh)]).T
                fit = np.linalg.lstsq(A, np.array([inc[h] for h in hh]), rcond=None)[0][0]
            ei = [ex[(y, h)][0] - ex[(y, h - 1)][0] if (y, h) in ex and (y, h - 1) in ex else np.nan for h in (3, 4)]
            d = [ex[(y, h)][0] - mo[(y, h)][0] if (y, h) in ex else np.nan for h in (2, 3, 4)]
            lines.append(f'{q} {y:4} | {c4:6.3f} | ' + ' '.join(f'{inc.get(h, np.nan):6.3f}' for h in (4, 6, 8, 10, 12)) +
                         f' | {fit:6.3f} | ' + ' '.join(f'{x:6.3f}' for x in ei) + ' | ' + ' '.join(f'{x:6.3f}' for x in d))
    txt = '\n'.join(lines); open(os.path.join(OUT, 'report2.txt'), 'w').write(txt + '\n'); print(txt)


if __name__ == '__main__' and sys.argv[1] == 'report2':
    report2()
