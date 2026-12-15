#!/usr/bin/env python3
"""
Strong additive depth (q = 2) for two fixed-sequence spiral variants on the star graph, against
the ensembles already studied.  Each variant is one fixed random sample, known to the observer
(graphs/star/quenched.py, ensembles 'sweep' and 'rotate'):
  A  fresh random leaf order every period
  B  fixed leaf order, random starting leaf every period (the spiral with a random chunk of gates
     skipped at each period boundary)
Left: exact T(1e-2)/n, median and IQR over seeds (20 seeds n <= 11 dense; 10 seeds n = 12..24,
forward word only, a slight lower bound).  Right: cover-time proxy, start on leaf 1, median cover
time over 200 samples, median and min-max over 5 fixed words, n = 128..16384 (approximate).
Runtime: about a second.
"""
import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import five_ensembles as F   # noqa: E402

RES = os.path.join(F.FAM, 'results')
NOTION, NMAX = 'additive_strong', 26
PURPLE, BROWN = '#7b5cd6', '#9c6b30'
FIXED = (('B: fixed order, random start each period, one fixed sample', 'quenched_rotate.json', PURPLE, 'P', 'rotate'),
         ('A: fresh random order each period, one fixed sample', 'quenched_sweep.json', BROWN, 'X', 'sweep'))


def band(ax, ns, med, lo, hi, col, mk, label, ms=6):
    ax.fill_between(ns, lo, hi, color=col, alpha=0.2, lw=0)
    ax.plot(ns, med, '-', color=col, lw=1.2, alpha=0.6)
    ax.plot(ns, med, mk, color=col, ms=ms, mec='white', mew=0.9, label=label)


def left(ax):
    for label, src, col, mk in (('spiral: fixed order', F.spiral, F.BLUE, 'o'),
                                ('random star, averaged', F.star, F.ORANGE, 's'),
                                ('spiral: fresh random order each sweep, averaged', F.sweep, F.YELLOW, 'D')):
        pts = {n: T for n, T in sorted(src(NOTION).items()) if n <= NMAX}
        ns = np.array(list(pts))
        y = np.array([pts[n] for n in ns])/ns
        ax.plot(ns, y, '-', color=col, lw=1.2, alpha=0.6)
        ax.plot(ns, y, mk, color=col, ms=5.5, mec='white', mew=0.9, label=label)
    for label, path, col, mk in [('random star, one fixed sample', os.path.join(F.STAR, 'quenched.json'),
                                  F.MAGENTA, 'v')] + [(l, os.path.join(RES, f), c, m) for l, f, c, m, _ in FIXED]:
        q = {n: v for n, v in sorted(F.quenched(NOTION, path).items()) if n <= NMAX}
        ns = np.array(list(q))
        band(ax, ns, *(np.array([q[n][i] for n in ns])/ns for i in range(3)), col, mk, label)
    ax.set_xlim(4, NMAX + 1)
    ax.set_ylim(0, None)
    ax.set_xlabel('n (sites)')
    ax.set_ylabel('T / n (gates per site), ε = 10⁻²')
    ax.set_title('exact, n ≤ 26', loc='left', fontsize=12)


def right(ax):
    recs = json.load(open(os.path.join(RES, 'quenched_typ.json')))
    for ens, label, col, mk in (('spiral', 'spiral: fixed order', F.BLUE, 'o'),
                                ('rotate', FIXED[0][0], PURPLE, 'P'),
                                ('star', 'random star, one fixed sample', F.MAGENTA, 'v'),
                                ('sweep', FIXED[1][0], BROWN, 'X')):
        by = {}
        for r in recs:
            if r['ens'] == ens:
                by.setdefault(r['n'], []).append(r['P0p5']/r['n'])
        ns = np.array(sorted(by))
        band(ax, ns, np.array([np.median(by[n]) for n in ns]), np.array([min(by[n]) for n in ns]),
             np.array([max(by[n]) for n in ns]), col, mk, label)
    g = np.geomspace(100, 21000, 50)
    for y, txt in ((0.25*g, '∝ n'), (0.43*np.sqrt(g)*np.log(g), '∝ √n ln n')):
        ax.plot(g, y, '-', color=F.INK2, lw=0.8, alpha=0.5, zorder=0)
        ax.text(g[-1]*1.05, y[-1], txt, color=F.INK2, fontsize=9, va='center')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlim(90, 40000)
    ax.set_xlabel('n (sites, log scale)')
    ax.set_ylabel('T / n (median cover time), log scale')
    ax.set_title('cover-time proxy, typical start, n ≤ 16384', loc='left', fontsize=12)


def main():
    plt.rcParams.update({'font.size': 11, 'axes.edgecolor': F.INK2, 'axes.labelcolor': F.INK,
                         'xtick.color': F.INK2, 'ytick.color': F.INK2, 'text.color': F.INK})
    fig, axes = plt.subplots(1, 2, figsize=(13, 6))
    left(axes[0])
    right(axes[1])
    for ax in axes:
        ax.grid(True, color=F.GRID, lw=0.8)
        ax.set_axisbelow(True)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', bbox_to_anchor=(0.5, 0.06), ncol=3, fontsize=8.5, frameon=False)
    fig.suptitle('Strong additive, q = 2: a random restart once per period turns the spiral\'s n² into about $n^{3/2}\\,\\ln n$',
                 x=0.01, ha='left', fontsize=12)
    fig.text(0.01, 0.01, 'Left, all exact: bands are the IQR over fixed samples (20 seeds at n ≤ 11, 10 at n = 12..24 for A '
             'and B; fixed-sample values at n ≥ 12 use the forward word only, a slight lower bound).\nRight, approximate: '
             'first gate at which every site has carried the operator, starting on leaf 1; median over 200 gate-randomness '
             'samples, then median and min-max over 5 fixed words.\nGrey lines are slope guides placed by eye, not fits. '
             'Exact/proxy (worst start) at n = 12..24: A 0.76, B 0.91.', fontsize=7.5, color=F.INK2)
    fig.tight_layout(rect=(0, 0.17, 1, 0.95))
    out = os.path.join(HERE, 'quenched_variants.png')
    fig.savefig(out, dpi=160)
    print('wrote', out)


if __name__ == '__main__':
    main()
