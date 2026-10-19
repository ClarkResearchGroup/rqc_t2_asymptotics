#!/usr/bin/env python3
"""
dualmc_analyze.py -- tables from results/dualmc/est_*.npz (dualmc_run.py).

  python dualmc_analyze.py validate [tag]   MC eps(t) vs exact results/cutoff_test curves
  python dualmc_analyze.py large [tag]      crossing depths t_y(h), increments vs c(y), proxies

eps is L1 (= 2 TV).  Crossing t_x: first grid time with eps < x, log-linear interpolation.
Central value: leave-one-batch-out jackknife of the crossing time (bias-corrected),
se from the jackknife plus b-sampling noise; bracket [t(Lo), t(U)] where Lo is the
unbiased lower bound and U the upward-biased plug-in.
"""
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, 'results', 'dualmc')
EXACT = os.path.join(HERE, 'results', 'cutoff_test')


def load(tag=''):
    out = {}
    for f in sorted(glob.glob(os.path.join(RES, f'est_q*_h*_*_s*{tag}.npz'))):
        d = dict(np.load(f, allow_pickle=True))
        key = (int(d['q']), int(d['h']), str(d['probe']))
        out.setdefault(key, []).append((f, d))
    return out


def cross(t, e, x):
    e = np.asarray(e, float)
    ok = np.isfinite(e) & (e > 0)
    idx = np.flatnonzero(ok & (e < x))
    if len(idx) == 0:
        return np.nan
    i = idx[0]
    if i == 0:
        return np.nan
    j = i - 1
    while j >= 0 and not ok[j]:
        j -= 1
    if j < 0:
        return np.nan
    f = (np.log(e[j]) - np.log(x))/(np.log(e[j]) - np.log(e[i]))
    return t[j] + f*(t[i] - t[j])


def crossing(d, x):
    """ jackknife crossing time, se, bracket (t_Lo, t_U), plain t_U. """
    t = d['t']
    B = d['Uj'].shape[1]
    tU = cross(t, d['U'], x)
    tj = np.array([cross(t, d['Uj'][:, j], x) for j in range(B)])
    if not np.isfinite(tU) or not np.all(np.isfinite(tj)):
        return dict(t=np.nan, se=np.nan, lo=np.nan, hi=np.nan, tU=tU)
    tjk = B*tU - (B - 1)*tj.mean()
    se = np.sqrt((B - 1)/B*((tj - tj.mean())**2).sum())
    # b-noise via local slope
    i = np.flatnonzero(d['U'] < x)[0]
    sl = -(np.log(d['U'][i]) - np.log(d['U'][i - 1]))/(t[i] - t[i - 1])
    seb = (d['se_b'][i]/d['U'][i])/max(sl, 1e-9)
    tLo = cross(t, np.where(d['Lo'] > 0, d['Lo'], np.nan), x)
    return dict(t=tjk, se=float(np.hypot(se, seb)), lo=tLo, hi=tU, tU=tU)


def combine(rows):
    rows = [r for r in rows if np.isfinite(r['t']) and r['se'] > 0]
    if not rows:
        return dict(t=np.nan, se=np.nan, lo=np.nan, hi=np.nan)
    w = np.array([1/r['se']**2 for r in rows])
    t = float((w*[r['t'] for r in rows]).sum()/w.sum())
    return dict(t=t, se=float(1/np.sqrt(w.sum())), lo=min(r['lo'] for r in rows),
                hi=max(r['hi'] for r in rows))


def validate(tag=''):
    data = load(tag)
    print('VALIDATION: Ujk/exact over the grid (exact = results/cutoff_test Es, L1), and crossing times')
    for (q, h, probe), lst in sorted(data.items()):
        n = 2**(h + 1) - 1
        if n > 31:
            continue
        m = 0 if probe == 'root' else 2**h - 1
        fe = os.path.join(EXACT, f'curve_q{q}_n{n}_m{m}.npz')
        if not os.path.exists(fe):
            continue
        Es = np.load(fe)['Es']
        for f, d in lst:
            g = d['gates']; ok = g < len(Es)
            ex = Es[g[ok]]
            se = np.hypot(d['se_jk'][ok], d['se_b'][ok])
            z = (d['Ujk'][ok] - ex)/se
            rel = d['Ujk'][ok]/ex - 1
            band = [(1, 1e-1), (1e-1, 1e-2), (1e-2, 1e-3), (1e-3, 1e-4)]
            parts = []
            for a, b in band:
                s = (ex <= a) & (ex > b)
                if s.any():
                    parts.append(f'[{b:.0e},{a:.0e}]: {np.mean(rel[s])*100:+.1f}% (se {np.mean(se[s]/ex[s])*100:.1f}%)')
            print(f'q={q} n={n:2d} {probe:4s} roots={int(d["B"])*int(d["Mb"])} {"exact-b" if d["exact"] else "MC-b"} '
                  f'rms z={np.sqrt(np.mean(z**2)):.2f} max|z|={np.abs(z).max():.1f} | ' + ' '.join(parts)
                  + f'  {os.path.basename(f)}')
            tt = []
            for x in (1e-1, 1e-2, 1e-3):
                c = crossing(dict(d, t=d['t']), x)
                te = cross(np.arange(len(Es))/(n - 1), Es, x)
                tt.append(f'eps={x:.0e}: {c["t"]:.3f}+-{c["se"]:.3f} vs {te:.3f}')
            print('      t_x  ' + ' | '.join(tt))


def refc():
    R = json.load(open(os.path.join(HERE, 'reference', 'addstrong_r3.json')))
    out = {}
    for q in ('2', '3', '4'):
        for y in ('0.25', '0.5', '1.0'):
            out[(int(q), 'root', float(y))] = R['root_c'][q]['rows'][y]['c_w6']
            out[(int(q), 'leaf', float(y))] = R['leaf_c'][q]['rows'][y]['c_leaf_w6']
    return out, R


def proxies():
    """ (q, probe, y, h) -> dict(cover=t, tv=t): cover time with P(tau > t) = eps/2 and best
    count-statistic TV crossing TV = eps/2 (a lower bound on eps), from reference/addstrong_r3.json
    (root cover, leaf cover + TV) and results/count_tv2/analysis.txt (root TV). """
    R = json.load(open(os.path.join(HERE, 'reference', 'addstrong_r3.json')))['mc_validation']
    out = {}
    for k, v in R['root_cover_time']['by_q_y'].items():
        q, y = k.split(',')
        for row in v['rows']:
            out.setdefault((int(q), 'root', float(y), row['h']), {})['cover'] = row['t']
    for k, v in R['leaf_cover_time_and_TV']['by_q_y'].items():
        q, y = k.split(',')
        for row in v['rows']:
            d = out.setdefault((int(q), 'leaf', float(y), row['h']), {})
            d['cover'] = row['t_cover']; d['tv'] = row['t_best_TV']
    fn = os.path.join(HERE, 'results', 'count_tv2', 'analysis.txt')
    key = None
    for line in open(fn):
        if line.startswith('--- q='):
            q = int(line.split('q=')[1].split()[0]); y = float(line.split('y=')[1].split(':')[0])
            key = (q, y)
        elif key and line.strip() and line.strip()[0].isdigit() and '+-' in line:
            tok = line.split()
            out.setdefault((key[0], 'root', key[1], int(tok[0])), {})['tv'] = float(tok[3].split('+-')[0])
        elif line.startswith('SUMMARY'):
            key = None
    return out


def large(tag=''):
    data = load(tag)
    C, R = refc()
    P = proxies()
    print('LARGE n: crossing depth t = T/(n-1) at eps = e^{-yh} (jackknife, se) [bracket t(Lo)..t(U)]; '
          'incr = t(h) - t(h-1)')
    table = {}
    for q in (2, 3, 4):
        for probe in ('root', 'leaf'):
            hs = sorted(h for (qq, h, p) in data if qq == q and p == probe)
            if not hs:
                continue
            for y in (0.25, 0.5, 1.0, None):
                lab = f'y={y}' if y is not None else 'eps=1e-3'
                cy = C.get((q, probe, y), np.nan) if y is not None else np.nan
                print(f'--- q={q} {probe} {lab}' + (f'  c={cy:.3f}' if y is not None else ''))
                prev = None
                for h in hs:
                    x = np.exp(-y*h) if y is not None else 1e-3
                    rows = [crossing(d, x) for f, d in data[(q, h, probe)]]
                    c = combine(rows)
                    table[(q, probe, y, h)] = c
                    inc = c['t'] - prev['t'] if prev is not None else np.nan
                    ise = np.hypot(c['se'], prev['se']) if prev is not None else np.nan
                    extra = f'  incr={inc:.3f}+-{ise:.3f}' + (f' ({inc/cy:.3f} c)' if y is not None else '')
                    pr = P.get((q, probe, y, h), {})
                    ptxt = f'  | cover {pr["cover"]:.2f}' if 'cover' in pr else ''
                    ptxt += f' TVbest {pr["tv"]:.2f}' if 'tv' in pr else ''
                    print(f'  h={h:2d} n={2**(h+1)-1:5d} t={c["t"]:8.3f}+-{c["se"]:.3f} '
                          f'[{c["lo"]:.3f}..{c["hi"]:.3f}] t/log2n={c["t"]/np.log2(2**(h+1)-1):.3f}' + extra + ptxt)
                    prev = c
    return table


if __name__ == '__main__':
    cmd = sys.argv[1]
    tag = sys.argv[2] if len(sys.argv) > 2 else ''
    if cmd == 'validate':
        validate(tag)
    elif cmd == 'large':
        large(tag)
