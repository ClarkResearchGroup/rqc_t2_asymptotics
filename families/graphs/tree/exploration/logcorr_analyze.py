#!/usr/bin/env python3
"""logcorr_analyze.py -- O(ln h) correction tests on the root-probe path law, eps = e^{-y h}.
Data: h<=11 from results/count_tv2 (TV, unc) and results/cover_mc (G); h>=12 (new) from results/logcorr; both pooled when both exist.
Cover time:  t_cover(h) = (1-p)-quantile of G/(n-1), p = e^{-yh}/2.            [MC]
TV time:     t_TV(h): TV_best(t) = e^{-yh}/2 (count_tv2 best_joint + cross_stat). [MC]
ln ratio:    ln[P(cover>t_TV)/(e^{-yh}/2)], P from the `unc` counts.            [MC]
Fits (c fixed from diag_path, L_q{q}_w6):  t = c h - b ln h + a.  Prediction b = 1/(2 theta*).   [derived]
"""
import os, sys, glob
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
import numpy as np
from scipy.interpolate import CubicSpline
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import count_tv2 as C
import cover_mc as M
D_OLD = os.path.join(HERE, 'results', 'count_tv2'); D_NEW = os.path.join(HERE, 'results', 'logcorr')
SEFLOOR = 0.03       # floor on se(t) in weights (systematic noise below this is not believed)
LFLOOR = 0.02        # floor on se(ln ratio)


def ctheta(q, y):
    d = np.load(os.path.join(HERE, 'results', 'diag_path', f'L_q{q}_w6.npz')); th, L = d['th'], d['L']
    cs = CubicSpline(th, L); f = np.linspace(th[0], th[-1], 20000)
    yy = f * cs(f, 1) - cs(f) - np.log(2)
    return float(np.interp(y, yy, cs(f, 1))), float(np.interp(y, yy, f))


def load_tv(q, h, dirs=None):
    """pool npz from both dirs (same grid required); returns curves via count_tv2 machinery."""
    dirs = dirs or [D_OLD, D_NEW]
    fs = [f for f in sorted(sum([glob.glob(os.path.join(d, f'q{q}_h{h}_s*.npz')) for d in dirs], [])) if '.tmp' not in f]
    # pool only files sharing the grid of the largest file
    if not fs: return None
    return fs


def _acc(files):
    acc = None; N = 0
    for f in files:
        d = np.load(f)
        if acc is None: acc = {k: d[k].astype(np.int64) if k.startswith('h') or k == 'unc' else d[k] for k in d.files if k != 'N'}
        else:
            for k in ('hK', 'hC1', 'hC2', 'hS', 'hJ', 'unc'): acc[k] += d[k]
        N += int(d['N'])
    acc['N'] = N
    return acc


def _cross(q, h, y, acc, seed):
    C.load = lambda qq, hh, _a=acc: _a
    c = C.curves(q, h, with_joint=False)
    x = np.exp(-y * h) / 2
    tvb, seb, nm = C.best_joint(c)
    cs = C.cross_stat(c['t'], tvb, seb, x, seed=seed)
    if cs is None: return None
    tc, tse = cs; N = acc['N']
    lnP = np.log(np.maximum(c['unc'], 1e-300))
    lP = np.interp(tc, c['t'], lnP); Pc = np.exp(lP)
    i = np.searchsorted(c['t'], tc); i = min(max(i, 1), len(c['t']) - 1)
    slope = (lnP[i] - lnP[i - 1]) / (c['t'][i] - c['t'][i - 1])
    se_ln = np.hypot(np.sqrt((1 - Pc) / (N * Pc)), abs(slope) * tse)
    return dict(tc=tc, tse=tse, lnratio=lP - np.log(x), se_ln=se_ln, N=N, slope=slope)


def tv_point(q, h, y, dirs=None):
    fs = load_tv(q, h, dirs)
    if not fs: return None
    groups = {}
    for f in fs:
        d = np.load(f); key = tuple(d['tg'][[0, -1]]) + (len(d['tg']),)
        groups.setdefault(key, []).append(f)
    best = max(groups.values(), key=lambda L: sum(int(np.load(f)['N']) for f in L))
    r = _cross(q, h, y, _acc(best), h * 100 + q)
    if r is None: return dict(h=h, N=sum(int(np.load(f)['N']) for f in best), tc=np.nan)
    r['h'] = h; r['m'] = len(best); r['tse_boot'] = r['tse']; r['se_ln_boot'] = r['se_ln']
    # empirical scatter between independent files (>=3): se of the pooled value ~ std/sqrt(m) for equal-N files
    if len(best) >= 3:
        pts = [_cross(q, h, y, _acc([f]), i) for i, f in enumerate(best)]
        pts = [p for p in pts if p]
        if len(pts) >= 3:
            w = np.array([p['N'] for p in pts], float); w /= w.sum()
            m_t = np.sum(w * [p['tc'] for p in pts]); m_l = np.sum(w * [p['lnratio'] for p in pts])
            neff = 1 / np.sum(w ** 2)
            st = np.sqrt(np.sum(w * ([p['tc'] for p in pts] - m_t) ** 2) * len(pts) / (len(pts) - 1))
            sl = np.sqrt(np.sum(w * ([p['lnratio'] for p in pts] - m_l) ** 2) * len(pts) / (len(pts) - 1))
            r['tse_emp'] = st / np.sqrt(neff); r['se_ln_emp'] = sl / np.sqrt(neff)
            r['tse'] = max(r['tse'], r['tse_emp']); r['se_ln'] = max(r['se_ln'], r['se_ln_emp'])
    return r


def cover_point(q, h, y):
    fs = sorted(glob.glob(os.path.join(D_OLD.replace('count_tv2', 'cover_mc'), f'G_q{q}_h{h}_s*.npy')) + glob.glob(os.path.join(D_NEW, f'G_q{q}_h{h}_s*.npy')))
    if not fs: return None
    G = np.sort(np.concatenate([np.load(f) for f in fs])); n = 2 ** (h + 1) - 1
    p = np.exp(-y * h) / 2
    t, lo, hi, cnt = M.quantile_t(G, n, p)
    return dict(h=h, N=len(G), cnt=cnt, t=t, se=(hi - lo) / 2)


def wls(A, yv, se):
    W = 1 / se ** 2
    cov = np.linalg.inv(A.T @ (A * W[:, None])); beta = cov @ (A.T @ (W * yv))
    r = yv - A @ beta; chi2 = float(np.sum(W * r ** 2)); dof = len(yv) - A.shape[1]
    return beta, np.sqrt(np.diag(cov)), chi2, dof, r


def fit_t(pts, c, hmin, hmax=99, free=False, tkey='t', skey='se'):
    P = [p for p in pts if hmin <= p['h'] <= hmax and np.isfinite(p[tkey])]
    h = np.array([p['h'] for p in P], float); t = np.array([p[tkey] for p in P]); se = np.maximum([p[skey] for p in P], SEFLOOR)
    if free:
        A = np.vstack([h, -np.log(h), np.ones_like(h)]).T; yv = t
    else:
        A = np.vstack([-np.log(h), np.ones_like(h)]).T; yv = t - c * h
    return wls(A, yv, se), len(h)


def fit_ratio(P, hmin, hmax=99):
    P = [p for p in P if hmin <= p['h'] <= hmax and np.isfinite(p['tc'])]
    h = np.array([p['h'] for p in P], float); L = np.array([p['lnratio'] for p in P]); se = np.maximum([p['se_ln'] for p in P], LFLOOR)
    out = {}
    for name, A in (('beta ln h', np.vstack([np.log(h), np.ones_like(h)]).T), ('kappa h', np.vstack([h, np.ones_like(h)]).T)):
        b, s, chi2, dof, r = wls(A, L, se)
        out[name] = (b[0], s[0], b[1], chi2, dof, float(np.sqrt(np.mean(r ** 2))))
    return out, len(h)


def main(hmax=13):
    for q in (2, 4):
        for y in (0.25, 0.5):
            c, th = ctheta(q, y)
            print(f'\n===== q={q} y={y}: c(y)={c:.3f} theta*={th:.4f}  predicted b=1/(2 theta*)={1/(2*th):.3f}  [derived, diag_path w=6]')
            cov = [p for p in (cover_point(q, h, y) for h in range(2, hmax + 1)) if p and p['cnt'] >= 100]
            tv = [p for p in (tv_point(q, h, y) for h in range(2, hmax + 1)) if p and np.isfinite(p['tc'])] if y == 0.25 else []
            tvd = {p['h']: p for p in tv}
            print('  h   N_cov  tail_cnt  t_cover+-se    |  N_TV   t_TV+-se     ln ratio+-se')
            covd = {p['h']: p for p in cov}
            for h in sorted(set(covd) | set(tvd)):
                s = f'  {h:2d}'
                if h in covd:
                    p = covd[h]; s += f' {p["N"]:8d} {p["cnt"]:7.0f}  {p["t"]:8.3f}+-{p["se"]:.3f}'
                else:
                    s += ' ' * 40
                if h in tvd:
                    z = tvd[h]; s += f'  | {z["N"]:8d} {z["tc"]:8.3f}+-{z["tse"]:.3f}  {z["lnratio"]:6.3f}+-{z["se_ln"]:.3f}'
                print(s)
            for hmin in (5, 8):
                (b, s, chi2, dof, r), n = fit_t(cov, c, hmin)
                print(f'  [cover, c fixed] h>={hmin} (n={n}): b={b[0]:.3f}+-{s[0]:.3f} a={b[1]:.3f}+-{s[1]:.3f} chi2/dof={chi2:.1f}/{dof}  (pred b={1/(2*th):.3f})')
                if n >= 4:
                    (b, s, chi2, dof, r), n = fit_t(cov, c, hmin, free=True)
                    print(f'  [cover, free 3-par] h>={hmin}: c={b[0]:.3f}+-{s[0]:.3f} b={b[1]:.3f}+-{s[1]:.3f} a={b[2]:.3f}  chi2/dof={chi2:.1f}/{dof}')
            if tv:
                for hmin in (5, 8):
                    (b, s, chi2, dof, r), n = fit_t(tv, c, hmin, tkey='tc', skey='tse')
                    print(f'  [TV, c fixed] h>={hmin} (n={n}): b_TV={b[0]:.3f}+-{s[0]:.3f} a={b[1]:.3f}  chi2/dof={chi2:.1f}/{dof}')
                    if n >= 4:
                        (b, s, chi2, dof, r), n = fit_t(tv, c, hmin, free=True, tkey='tc', skey='tse')
                        print(f'  [TV, free 3-par] h>={hmin}: c={b[0]:.3f}+-{s[0]:.3f} b={b[1]:.3f}+-{s[1]:.3f}  chi2/dof={chi2:.1f}/{dof}')
                for hmin in (5, 7, 9):
                    o, n = fit_ratio(tv, hmin)
                    for k, v in o.items():
                        print(f'  [ln ratio] h>={hmin} (n={n}) {k:9s}: slope={v[0]:.3f}+-{v[1]:.3f} const={v[2]:.3f} chi2={v[3]:.1f} dof={v[4]} rms={v[5]:.3f}')
                    d = o['kappa h'][3] - o['beta ln h'][3]
                    print(f'      AIC(kappa h) - AIC(beta ln h) = {d:+.1f}  ({"ln h" if d > 0 else "linear h"} favoured)')


def check_h11():
    print('\nCONSISTENCY CHECK h=11, y=0.25: original run vs independent run with a different time grid (results/logcorr/chk)  [MC]')
    for q in (2, 4):
        for lab, dirs in (('orig', [D_OLD]), ('chk ', [os.path.join(D_NEW, 'chk')])):
            p = tv_point(q, 11, 0.25, dirs)
            if p and np.isfinite(p['tc']): print(f'  q={q} {lab} N={p["N"]:8d} t_TV={p["tc"]:.3f}+-{p["tse"]:.3f} ln ratio={p["lnratio"]:.3f}+-{p["se_ln"]:.3f}')


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 13); check_h11()
