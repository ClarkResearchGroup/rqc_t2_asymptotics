#!/usr/bin/env python3
"""leaf_analyze.py -- analysis of leaf_mc.py output.  python leaf_analyze.py validate | table [ys] | all"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import count_tv2 as C2
import union_window as UW
import leaf_theory as LT
import leaf_mc  # sets C2.OUT
LEAF_M = UW.LEAF_M


def exact_leaf(q, h):
    n = 2 ** (h + 1) - 1
    d = np.load(os.path.join(C2.EXACT, f'curve_q{q}_n{n}_m{LEAF_M[q][n]}.npz'))
    return d['Ts'].astype(float), d['Es']


def validate(hs=(2, 3), ys=(0.5, 1.0, 2.0)):
    print('VALIDATION (leaf MC vs exact leaf eps).  TV_stat/(Es/2) at the gate time where exact Es = e^{-yh}.  [MC, +-se]')
    for q in (2, 3, 4):
        for h in hs:
            c = C2.curves(q, h); 
            if c is None: continue
            Ts, Es = exact_leaf(q, h)
            tex = c['tg'].astype(int); ok = tex < len(Es); Eg = Es[tex[ok]]
            bj = C2.best_joint(c)
            for y in ys:
                x = np.exp(-y * h)
                if not (Eg.min() < x < Eg.max()): continue
                j = np.where(Eg < x)[0][0]
                f = (np.log(Eg[j - 1]) - np.log(x)) / (np.log(Eg[j - 1]) - np.log(Eg[j]))
                parts = []
                for k in ('K', 'C1', 'C2', 'J', 'best'):
                    if k not in c and k != 'best': continue
                    tv, se = (bj[0], bj[1]) if k == 'best' else c[k]
                    v = tv[j - 1] + f * (tv[j] - tv[j - 1]); s = np.hypot(se[j - 1], se[j]) / 1.4
                    parts.append(f'{k} {v/(x/2):.3f}+-{s/(x/2):.3f}')
                # cover tail
                u = c['unc']; Pc = np.exp(np.log(u[j - 1]) + f * (np.log(u[j]) - np.log(u[j - 1])))
                parts.append(f'Pcov/(Es/2) {Pc/(x/2):.2f}')
                print(f'q={q} h={h} y={y} N={c["N"]}  ' + ' | '.join(parts))


def cover_cross(c, x):
    p = c['unc']; N = c['N']
    se = np.sqrt(np.maximum(p * (1 - p), 1e-300) / N)
    return C2.cross_stat(c['t'], p, se, x, seed=7)


def table(q, y, hmax=14, verbose=True):
    G = LT.Law(q)
    cf, thf = G.leaf_fm(y); cc, thc = G.leaf_corr(y); croot, _ = G.c_of_y(y)
    if verbose:
        print(f'--- q={q} y={y}: crossing at x=e^(-yh)/2.  c_leaf FM={cf:.3f} corr={cc:.3f} | root c(y)={croot:.3f} c(y-ln2/2)={G.c_of_y(y-np.log(2)/2)[0]:.3f}')
        print('  h      N   t_cover   incr | t_K     t_best+-se   incr   (best stat) | TV/x: K  C1  C2 best | P(cov>t_b)/x  cover-tbest')
    rows = {}; pc = pb = pk = None
    for h in range(2, hmax + 1):
        c = C2.curves(q, h)
        if c is None: continue
        x = np.exp(-y * h) / 2
        tvb, seb, nm = C2.best_joint(c)
        cs = C2.cross_stat(c['t'], tvb, seb, x, seed=h * 100 + q)
        cv = cover_cross(c, x)
        if cv is None: continue
        tb, tse = cs if cs is not None else (np.nan, np.nan); tcv, cse = cv
        ck = C2.cross_stat(c['t'], c['K'][0], c['K'][1], x, seed=h * 100 + q + 1)
        tK = ck[0] if ck else np.nan
        rel = {k: np.interp(tb if np.isfinite(tb) else 0.0, c['t'], c[k][0]) / x for k in ('K', 'C1', 'C2')}
        relb = np.interp(tb if np.isfinite(tb) else 0.0, c['t'], tvb) / x
        Pc = np.exp(np.interp(tb if np.isfinite(tb) else 0.0, c['t'], np.log(np.maximum(c['unc'], 1e-300))))
        nmb = nm[np.argmin(np.abs(c['t'] - tb))] if np.isfinite(tb) else '-'
        ic = tcv - pc if pc is not None else np.nan
        ib = tb - pb if pb is not None else np.nan
        if verbose:
            print(f'  {h:2d} {c["N"]:9d}  {tcv:7.3f}+-{cse:5.3f} {ic:6.3f} | {tK:7.3f} {tb:7.3f}+-{tse:5.3f} {ib:6.3f}  {nmb:>5s} | {rel["K"]:5.2f} {rel["C1"]:5.2f} {rel["C2"]:5.2f} {relb:5.2f} | {Pc/x:7.3f}  {tcv-tb:7.3f}')
        rows[h] = dict(tcv=tcv, cse=cse, tb=tb, tse=tse, tK=tK, N=c['N'], ratio=Pc / x)
        pc, pb = tcv, tb
    return rows


def secants(allrows, ys, tse_max=0.3):
    print('SECANT SLOPES over 3 levels ending at the last h with tse<%.1f (TV) / last h (cover); percent below c_leaf(corr) in []' % tse_max)
    print(' q    y  | cover h-range   slope+-se [%]  | bestTV h-range  slope+-se [%] | K-TV slope | c_leaf FM corr | root c(y)')
    for q in (2, 3, 4):
        G = LT.Law(q)
        for y in ys:
            rows = allrows.get((q, y))
            if not rows or len(rows) < 4: continue
            cc = G.leaf_corr(y)[0]
            hs = sorted(rows)
            hB = hs[-1]; hA = hB - 3
            a, b = rows[hB], rows[hA]
            sc = (a['tcv'] - b['tcv']) / 3; scs = np.hypot(a['cse'], b['cse']) / 3
            good = [h for h in hs if rows[h]['tse'] < tse_max and h - 3 in rows and rows[h - 3]['tse'] < tse_max]
            if good:
                hb = good[-1]; a, b = rows[hb], rows[hb - 3]
                sb = (a['tb'] - b['tb']) / 3; sbs = np.hypot(a['tse'], b['tse']) / 3; sk = (a['tK'] - b['tK']) / 3
                tv = f'h{hb-3}-{hb}  {sb:6.3f}+-{sbs:.3f} [{100*(1-sb/cc):4.1f}%] | {sk:6.3f}'
            else:
                tv = 'n/a'
            print(f' {q}  {y:4} | h{hA}-{hB}  {sc:6.3f}+-{scs:.3f} [{100*(1-sc/cc):4.1f}%] | {tv} | {G.leaf_fm(y)[0]:7.3f} {cc:7.3f} | {G.c_of_y(y)[0]:7.3f}')


if __name__ == '__main__':
    cmd = sys.argv[1]
    ys = (0.25, 0.5)
    if cmd in ('validate', 'all'):
        validate()
    if cmd in ('table', 'all'):
        allrows = {}
        qs = [int(a) for a in sys.argv[2:]] or [2, 3, 4]
        for q in qs:
            for y in ys:
                allrows[(q, y)] = table(q, y)
        secants(allrows, ys)
