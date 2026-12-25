"""additive_strong depth per site: brickwork open / brickwork periodic / path / cycle.

Unit: gates per site, T_gates / n, q = 2, eps = 1e-3 (2*TVD = L1).
  path               1 gate per layer, so T/n = layers/n.  Filled diamonds: dense 2^n
                     propagation of the chain-end single-zero mixed row, n = 4..30 (EXACT; single
                     row beyond n = 16, argmax certified only n <= 14).  Hollow diamonds: exact
                     one-wall walk, n = 32..768 (families/graphs/path/results/wall_front.json,
                     'exact'; equals the dense data to 4e-10 for n <= 30, EXACT).
  cycle              1 gate per layer.  Filled triangles: dense single-zero probe row
                     (exact_weekend.cycle_strong(), EXACT at that row, argmax not certified for
                     n > 16), n = 8..32.  Hollow triangles: wall-pair walk with Monte Carlo
                     readout, n = 48..384 (families/graphs/cycle/results/wall_front.json
                     'exact'; matches the dense data to 0.4%, so APPROXIMATE at the 0.4% level).
  brickwork open     (n-1)/2 gates per layer: gates/site = layers (n-1)/(2n).  Exact all-label
                     max, mixed sector, odd depth, n = 6..34 (compressed route).  Dashed: boxed
                     finite-n form wall_band.T_as_fp.
  brickwork periodic n/2 gates per layer: gates/site = layers/2.  Exact all-label max, mixed
                     sector, odd depth, n = 6..40.  Dashed: wall_pair.T_as_fp.
Thick solid lines for path and cycle: the ballistic FRONT, T = a n^2 + b z n^(3/2),
z = norm.isf(eps/2), divided by n.  a = 5/3, b = 2.1517 (path); a = 5/6, b = 1.0758 (cycle);
read from the 'constants' of each wall_front.json.  This is the fixed-eps asymptotic form
(asymptotic/conditional curve, not a fit: no free parameter).  Thin dotted red line (path only):
the old rank-2 wall model, the ln(1/eps) >> n limit
(path__additive_strong__mixed__formula.json, n <= 40), kept for comparison.

Panels: (left) linear axes, n <= 42, where the brickwork data live; (middle) log-log, all data up
to n = 768 (legend for the left and middle panels below the figure); (right) local slope d(T/n)/dn between consecutive n on a log n axis (hollow markers:
pairs that involve a walk point), thin solid line = slope of the front, a + b z/(2 sqrt n).
Dotted horizontal guides = fixed-eps ballistic rates a: path 5/3, cycle 5/6, brickwork open 5/6
(overlaps cycle), brickwork periodic 5/12.

    python figures/compare_addstrong_brick_path.py
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import figstyle as FS
import exact_weekend as W
import brickwork_forms as BF

EPS = 1e-3
Z = norm.isf(EPS / 2)
G = f'{ROOT}/families/graphs'
COL = {'path': '#c00000', 'cycle': '#7b3fa0', 'open': '#1f4e79', 'periodic': '#2e7d32'}
MK = {'open': 'o', 'periodic': 's', 'path': 'D', 'cycle': '^'}
LAB = {'open': 'brickwork open', 'periodic': 'brickwork periodic', 'path': 'path', 'cycle': 'cycle'}
GUIDE = {'open': 5 / 6, 'periodic': 5 / 12, 'path': 5 / 3, 'cycle': 5 / 6}


def brick(cell):
    rows = BF.build(cell)
    r = next(x for x in rows if x['key'] == 'as')
    n, T = r['merged'][EPS]
    fac = (n - 1) / (2 * n) if cell == 'open' else np.full_like(n, 0.5)
    ns = np.arange(int(n.min()), int(n.max()) + 1, 2)
    model = np.array([r['box'](int(m), EPS) for m in ns])
    modfac = (ns - 1) / (2 * ns) if cell == 'open' else np.full(len(ns), 0.5)
    return n, T * fac, ns, model * modfac


def wall(fam):
    """wall_front.json at EPS: n, exact T (layers), a, b; None if the file is absent."""
    p = f'{G}/{fam}/results/wall_front.json'
    if not os.path.exists(p):
        print(f'[warn] {p} missing: {fam} walk points and front line skipped')
        return None
    d = json.load(open(p))
    rows = sorted(d['rows'], key=lambda r: r['n'])
    n = np.array([r['n'] for r in rows], float)
    T = np.array([r[str(EPS)]['exact'] for r in rows])
    return dict(n=n, T=T, a=d['constants']['a_n2'], b=d['constants']['b_zn32'])


def front_per_site(n, a, b):
    """(a n^2 + b z n^(3/2)) / n."""
    return a * n + b * Z * np.sqrt(n)


def dense_per_site(loader):
    d = loader()
    n = np.array(sorted(d), float)
    return n, np.array([d[int(k)] for k in n]) / n


def path_rank2():
    js = json.load(open(f'{G}/path/results/path__additive_strong__mixed__formula.json'))
    js = [r for r in js if r.get('T_reach_0.001') is not None and r.get('q') == 2]
    mn = np.array([r['n'] for r in js], float)
    mT = np.array([r['T_reach_0.001'] for r in js])
    keep = mn <= 40
    return mn[keep], mT[keep] / mn[keep]


def main():
    brk = {'open': brick('open'), 'periodic': brick('periodic')}
    dense = {'path': dense_per_site(W.path_strong), 'cycle': dense_per_site(W.cycle_strong)}
    wl = {'path': wall('path'), 'cycle': wall('cycle')}
    r2n, r2y = path_rank2()
    fig, ax = plt.subplots(1, 3, figsize=(18.5, 5.6),
                           gridspec_kw=dict(width_ratios=[1, 1.05, 1.05]))
    nf = np.geomspace(8, 800, 300)
    lw_front = 2.2
    handles = {}

    def mark(a, x, y, k, hollow, ms=5):
        kw = dict(mfc='white', mew=1.3) if hollow else {}
        a.plot(x, y, ls='none', marker=MK[k], ms=ms, color=COL[k], zorder=5, **kw)

    for pi, a in enumerate(ax[:2]):
        for k in ('open', 'periodic'):
            n, y, mn_, my = brk[k]
            a.plot(mn_, my, color=COL[k], lw=1.1, ls='--', alpha=.7, zorder=2)
            a.plot(n, y, marker=MK[k], ms=4.5, lw=1.6, color=COL[k], zorder=3)
            handles[k] = (Line2D([], [], color=COL[k], marker=MK[k], ms=4.5, lw=1.6),
                          f'{LAB[k]}: exact all-label max (markers), boxed form (dashed)')
        a.plot(r2n, r2y, color=COL['path'], lw=1.1, ls=':', zorder=2)
        handles['rank2'] = (Line2D([], [], color=COL['path'], lw=1.1, ls=':'),
                            r'path: rank-2 wall model, $\ln(1/\epsilon)\gg n$ limit')
        for k in ('path', 'cycle'):
            n, y = dense[k]
            ms = 5 if pi == 0 else 4
            mark(a, n, y, k, False, ms)
            nmax = int(n[-1])
            handles[k + 'd'] = (Line2D([], [], color=COL[k], marker=MK[k], ls='none', ms=5),
                                f'{k}: dense 2$^n$ single-zero row, exact (n$\\leq${nmax})')
            w = wl[k]
            if w is None:
                continue
            mark(a, w['n'], w['T'] / w['n'], k, True, ms + 1)
            handles[k + 'w'] = (
                Line2D([], [], color=COL[k], marker=MK[k], mfc='white', mew=1.3, ls='none', ms=5),
                f'{k}: ' + ('exact one-wall walk' if k == 'path'
                            else 'wall-pair walk, Monte Carlo readout (0.4%)'))
            a.plot(nf, front_per_site(nf, w['a'], w['b']), color=COL[k], lw=lw_front,
                   alpha=.75, zorder=4)
            handles[k + 'f'] = (
                Line2D([], [], color=COL[k], lw=lw_front, alpha=.75),
                f'{k}: front $a n+bz\\sqrt{{n}}$, $a$={w["a"]:.3f}, $b$={w["b"]:.3f}')
    order = ['open', 'periodic', 'pathd', 'pathw', 'pathf', 'rank2', 'cycled', 'cyclew', 'cyclef']
    hl = [handles[k] for k in order if k in handles]
    ax[0].set_xlim(0, 42)
    ax[0].set_ylim(0, 125)
    ax[0].set_xlabel('$n$')
    ax[0].set_ylabel(r'depth per site $T_{\rm gates}/n$')
    ax[0].set_title('small $n$, linear axes', fontsize=10)
    FS.grid(ax[0])
    ax[1].set_xscale('log')
    ax[1].set_yscale('log')
    ax[1].set_xlim(4, 1100)
    ax[1].set_ylim(1.5, 4000)
    ax[1].set_xlabel('$n$')
    ax[1].set_title('all $n$ up to 768, log-log', fontsize=10)
    fig.legend([h for h, _ in hl], [t for _, t in hl], fontsize=8, loc='lower center', ncol=3,
               framealpha=.95)
    FS.grid(ax[1])

    # right panel: local slope of the per-site depth, on a log n axis
    print('family            n range     T/n at largest n   last local slope   '
          'front slope there  guide')
    a2 = ax[2]
    ser = {k: (brk[k][0], brk[k][1], None) for k in brk}
    for k in ('path', 'cycle'):
        n, y = dense[k]
        w = wl[k]
        isw = np.zeros(len(n), bool)
        if w is not None:
            n = np.concatenate([n, w['n']])
            y = np.concatenate([y, w['T'] / w['n']])
            isw = np.concatenate([isw, np.ones(len(w['n']), bool)])
        ser[k] = (n, y, isw)
    for k, (n, y, isw) in ser.items():
        o = np.argsort(n)
        n_, y_ = np.asarray(n)[o], np.asarray(y)[o]
        slope = np.diff(y_) / np.diff(n_)
        xm = 0.5 * (n_[1:] + n_[:-1])
        a2.plot(xm, slope, lw=1.2, color=COL[k], alpha=.6, zorder=2)
        fs = ''
        if isw is None:
            a2.plot(xm, slope, ls='none', marker=MK[k], ms=4.5, color=COL[k], zorder=3,
                    label=LAB[k])
        else:
            sw = np.asarray(isw)[o]
            pw = sw[1:] | sw[:-1]
            a2.plot(xm[~pw], slope[~pw], ls='none', marker=MK[k], ms=4.5, color=COL[k],
                    zorder=3, label=f'{LAB[k]}: dense')
            if pw.any():
                a2.plot(xm[pw], slope[pw], ls='none', marker=MK[k], ms=5.5, mfc='white',
                        mew=1.3, color=COL[k], zorder=3, label=f'{LAB[k]}: pair has a walk point')
            w = wl[k]
            if w is not None:
                a2.plot(nf, w['a'] + w['b'] * Z / (2 * np.sqrt(nf)), color=COL[k], lw=1.6,
                        alpha=.9, zorder=4)
                fs = f'{w["a"] + w["b"] * Z / (2 * np.sqrt(xm[-1])):.3f}'
            else:
                fs = 'n/a'
        a2.axhline(GUIDE[k], color=COL[k], lw=1.0, ls=':', alpha=.9)
        print(f'{k:17s} {int(n_[0])}..{int(n_[-1]):<5d}   {y_[-1]:10.2f}        {slope[-1]:7.3f}'
              f'            {fs:>7s}          {GUIDE[k]:.3f}')
    a2.set_xscale('log')
    a2.set_xlim(4, 1100)
    a2.set_ylim(0, 4.6)
    a2.set_xlabel('$n$ (midpoint of consecutive data)')
    a2.set_ylabel(r'local slope  $\Delta(T/n)/\Delta n$')
    a2.set_title('slope of the per-site depth; solid = slope of the front; dotted = $a$',
                 fontsize=10)
    a2.text(1060, 5 / 3 - .06, 'path $a=5/3$', ha='right', va='top', fontsize=8,
            color=COL['path'])
    a2.text(1060, 5 / 6 - .06, 'cycle, brickwork open $a=5/6$', ha='right', va='top',
            fontsize=8, color=COL['cycle'])
    a2.text(1060, 5 / 12 - .06, 'brickwork periodic $a=5/12$', ha='right', va='top',
            fontsize=8, color=COL['periodic'])
    a2.legend(fontsize=7.4, loc='upper right', framealpha=.95, ncol=2)
    FS.grid(a2)
    fig.suptitle(r'additive_strong, $\epsilon=10^{-3}$, $q=2$: depth per site (gates per site), '
                 r'brickwork vs path vs cycle; thick lines = ballistic front '
                 r'$T=an^2+bz_{\epsilon/2}n^{3/2}$', fontsize=11)
    fig.tight_layout(rect=(0, .13, 1, .95))
    os.makedirs(HERE, exist_ok=True)
    fig.savefig(f'{HERE}/compare_addstrong_brick_path.png', dpi=150)
    print('wrote figures/compare_addstrong_brick_path.png')
    for k in ('path', 'cycle'):
        w = wl[k]
        if w is None:
            continue
        f = w['a'] * w['n'] ** 2 + w['b'] * Z * w['n'] ** 1.5
        res = f - w['T']
        print(f'{k}: front - exact at n={int(w["n"][-1])}: {res[-1]:+.1f} layers '
              f'({100 * res[-1] / w["T"][-1]:+.3f}%)')


if __name__ == '__main__':
    main()
