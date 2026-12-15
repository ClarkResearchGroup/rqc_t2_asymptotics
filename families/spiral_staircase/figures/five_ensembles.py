#!/usr/bin/env python3
"""
Strong and weak additive depth (T/n, eps = 1e-2, q = 2) for five ways of choosing the spoke
sequence on the star graph:
  spiral            fixed cyclic order, known              (spiral_staircase)
  permuted spiral   one random order for the whole circuit (permuted_avg.py)
  sweep-permuted    fresh random order every sweep         (sweep_permuted.py)
  random star       fresh random spoke every gate          (graphs/star)
  quenched star     one fixed random spoke sequence, known (graphs/star/quenched.py; median and
                    interquartile range over 20 sequences, 10 at n = 25, 26)
All values exact, except the quenched star at n >= 12. There, strong additive uses the forward word
only and weak additive uses row 0 only; both are lower bounds on T (hollow markers).
Runtime: about a second.
"""
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FAM = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(FAM))
STAR = os.path.join(ROOT, 'families', 'graphs', 'star', 'results')
EPS, NMAX = 1e-2, 30
INK, INK2, GRID = '#1f1f1f', '#6b6b6b', '#e6e6e6'
# categorical slots 1-5 of the dataviz reference palette, fixed per ensemble
BLUE, ORANGE, AQUA, YELLOW, MAGENTA = '#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac'
key = lambda notion: f'{notion}@{EPS:g}'


def spiral(notion):
    pts = {r['n']: r[key(notion)] for r in json.load(open(os.path.join(FAM, 'results', 'notions_all_curves.json')))
           if r.get('q', 2) == 2 and key(notion) in r}
    for r in json.load(open(os.path.join(FAM, 'results', 'row_exact.json')))['records']:
        if r['notion'] == notion and r['q'] == 2 and r['n'] > 12:
            pts[r['n']] = r[f'T@{EPS:g}']
    return pts


def permuted(notion):
    d = json.load(open(os.path.join(FAM, 'results', 'permuted_avg.json')))
    pts = {r['n']: r[key(notion)] for r in d['dense']}
    pts.update({r['n']: r[key(notion)] for r in d['rows'] if r['n'] > 12})
    return pts


def sweep(notion):
    d = json.load(open(os.path.join(FAM, 'results', 'sweep_permuted.json')))
    return {r['n']: r[key(notion)] for r in d['runs'] if r.get(key(notion)) is not None}


def star(notion):
    return {r['n']: r[key(notion)] for r in json.load(open(os.path.join(STAR, 'notions_all_curves.json')))}


def quenched(notion, path=os.path.join(STAR, 'quenched.json')):
    """Fixed-word ensembles: {n: (median, q25, q75, all-exact)} over seeds."""
    d = json.load(open(path))
    by = {}
    for r in d['dense']:
        if r.get(key(notion)) is not None:
            by.setdefault(r['n'], {})[r['seed']] = (r[key(notion)], True)
    for r in d['rows']:
        if r['n'] >= 12 and r.get(key(notion)) is not None:
            by.setdefault(r['n'], {})[r['seed']] = (r[key(notion)], False)
    out = {}
    for n, s in by.items():
        v = np.array([x for x, _ in s.values()])
        out[n] = (np.median(v), np.percentile(v, 25), np.percentile(v, 75), all(e for _, e in s.values()))
    return out


def main():
    plt.rcParams.update({'font.size': 11, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                         'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK})
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.8))
    plain = (('spiral: fixed order, known', spiral, BLUE, 'o'),
             ('spiral: one random order, unknown', permuted, AQUA, '^'),
             ('spiral: fresh random order each sweep', sweep, YELLOW, 'D'),
             ('random star: fresh random spoke each gate', star, ORANGE, 's'))
    for ax, (notion, title) in zip(axes, (('additive_strong', 'strong additive'), ('additive_weak', 'weak additive'))):
        for label, src, col, mk in plain:
            pts = {n: T for n, T in sorted(src(notion).items()) if n <= NMAX}
            ns = np.array(list(pts))
            Ts = np.array([pts[n] for n in ns])
            ax.plot(ns, Ts/ns, '-', color=col, lw=1.2, alpha=0.6)
            ax.plot(ns, Ts/ns, mk, color=col, ms=5.5, mec='white', mew=0.9, label=label)
        q = {n: v for n, v in sorted(quenched(notion).items()) if n <= NMAX}
        ns = np.array(list(q))
        med = np.array([q[n][0] for n in ns])/ns
        lo = np.array([q[n][1] for n in ns])/ns
        hi = np.array([q[n][2] for n in ns])/ns
        exact = np.array([q[n][3] for n in ns])
        ax.plot(ns, med, '-', color=MAGENTA, lw=1.2, alpha=0.6)
        ax.fill_between(ns, lo, hi, color=MAGENTA, alpha=0.18, lw=0)
        ax.plot(ns[exact], med[exact], 'v', color=MAGENTA, ms=6, mec='white', mew=0.9,
                label='random star, one fixed sequence, known (median and IQR of 20)')
        ax.plot(ns[~exact], med[~exact], 'v', mfc='white', mec=MAGENTA, mew=1.4, ms=6,
                label='  same, lower bound (n ≥ 12, see note)')
        ax.set_xlim(0, NMAX + 1)
        ax.set_ylim(0, None)
        ax.grid(True, color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        ax.set_xlabel('n (sites)')
        ax.set_title(title, loc='left', fontsize=12)
    axes[0].set_ylabel('T / n (gates per site), ε = 10⁻²')
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', bbox_to_anchor=(0.5, 0.055), ncol=3, fontsize=8.5, frameon=False)
    fig.suptitle('Which spoke-order randomness matters?  Strong additive is n² only when one order is kept for the whole circuit',
                 x=0.01, ha='left', fontsize=12)
    fig.text(0.01, 0.01, 'All exact, q = 2. Full max over labels at small n, worst row only above (spiral n > 12, permuted '
             'n > 12). Quenched star, n ≥ 12 (hollow): strong additive uses the forward word only (moves the median\n'
             'by < 0.1% where checked, n ≤ 11) and weak additive row 0 only; both are lower bounds on T. Random star: even n ≤ 28.\n'
             'Fresh-order-each-sweep data continue to n = 400 (T/(n ln n) = 1.89 for strong additive at n = 400). '
             'Quenched star to n = 384: quenched_star_large_n.png.', fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.17, 1, 0.95))
    out = os.path.join(HERE, 'five_ensembles.png')
    fig.savefig(out, dpi=160)
    print('wrote', out)


if __name__ == '__main__':
    main()
