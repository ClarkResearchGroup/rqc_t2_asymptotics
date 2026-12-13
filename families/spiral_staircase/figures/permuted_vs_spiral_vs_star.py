#!/usr/bin/env python3
"""
Does the observer's ignorance of the spoke order matter?  Exact T/n at eps = 1e-2, q = 2, for
  - the spiral staircase (fixed known spoke order),
  - the permuted spiral (one uniformly random spoke order, kept for the whole circuit;
    kernel = spiral kernel averaged over leaf relabelings; permuted_avg.py),
  - the random star (a fresh random spoke every gate).
Left: strong additive.  Right: weak additive.  Exact points only (no fits).

Sources (all exact):
  spiral   results/notions_all_curves.json (full max, n <= 12), results/row_exact.json (worst row, n > 12)
  permuted results/permuted_avg.json: 'dense' (full max, n <= 12), 'rows' (lumped worst row, n > 12)
  star     families/graphs/star/results/notions_all_curves.json (full max, even n <= 28)
Runtime: about a second.
"""
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FAM = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(FAM))
EPS = 1e-2
NMAX = 30
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'   # categorical slots 1-3 (dataviz reference palette)
INK, INK2, GRID = '#1f1f1f', '#6b6b6b', '#e6e6e6'
NOTIONS = (('additive_strong', 'strong additive'), ('additive_weak', 'weak additive'))


def spiral(notion):
    pts = {r['n']: r[f'{notion}@{EPS:g}']
           for r in json.load(open(os.path.join(FAM, 'results', 'notions_all_curves.json')))
           if r.get('q', 2) == 2 and f'{notion}@{EPS:g}' in r}
    for r in json.load(open(os.path.join(FAM, 'results', 'row_exact.json')))['records']:
        if r['notion'] == notion and r['q'] == 2 and r['n'] > 12:
            pts[r['n']] = r[f'T@{EPS:g}']
    return pts


def permuted(notion):
    d = json.load(open(os.path.join(FAM, 'results', 'permuted_avg.json')))
    pts = {r['n']: r[f'{notion}@{EPS:g}'] for r in d['dense']}
    for r in d['rows']:
        if r['n'] > 12:
            pts[r['n']] = r[f'{notion}@{EPS:g}']
    return pts


def star(notion):
    path = os.path.join(ROOT, 'families', 'graphs', 'star', 'results', 'notions_all_curves.json')
    return {r['n']: r[f'{notion}@{EPS:g}'] for r in json.load(open(path))}


def main():
    plt.rcParams.update({'font.size': 11, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                         'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), sharey=False)
    series = (('spiral (known order)', spiral, BLUE, 'o'),
              ('permuted spiral (unknown fixed order)', permuted, AQUA, '^'),
              ('random star (random spoke each gate)', star, ORANGE, 's'))
    for ax, (notion, title) in zip(axes, NOTIONS):
        for label, src, col, mk in series:
            pts = {n: T for n, T in sorted(src(notion).items()) if n <= NMAX}
            ns = list(pts)
            ax.plot(ns, [pts[n]/n for n in ns], '-', color=col, lw=1.2, alpha=0.6)
            ax.plot(ns, [pts[n]/n for n in ns], mk, color=col, ms=6, mec='white', mew=1.0, label=label)
        ax.set_xlim(0, NMAX + 1)
        ax.set_ylim(0, None)
        ax.grid(True, color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        ax.set_xlabel('n (sites)')
        ax.set_title(title, loc='left', fontsize=12)
    axes[0].set_ylabel('T / n (gates per site), ε = 10⁻²')
    axes[0].legend(loc='upper left', fontsize=9, frameon=False)
    fig.suptitle('Does not knowing the spoke order help?  Strong additive: barely.  Weak additive: a lot.',
                 x=0.01, ha='left', fontsize=12)
    fig.text(0.01, 0.01, 'All points exact, q = 2. Full max over labels for n ≤ 12; worst row only above '
             '(spiral and permuted spiral, n ≤ 30 and n ≤ 24). Star: even n ≤ 28.',
             fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.04, 1, 0.95))
    out = os.path.join(HERE, 'permuted_vs_spiral_vs_star.png')
    fig.savefig(out, dpi=160)
    print('wrote', out)


if __name__ == '__main__':
    main()
