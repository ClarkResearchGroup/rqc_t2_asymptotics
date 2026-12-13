#!/usr/bin/env python3
"""
Standalone strong-additive panel (T/n, eps = 1e-2, q = 2) for four spoke-order ensembles:
fixed-order spiral, one-random-order spiral, fresh-order-each-sweep spiral, random star.
Exact points only.  Data loaders are shared with five_ensembles.py.  Runtime: about a second.
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import five_ensembles as F   # noqa: E402


def main():
    plt.rcParams.update({'font.size': 11, 'axes.edgecolor': F.INK2, 'axes.labelcolor': F.INK,
                         'xtick.color': F.INK2, 'ytick.color': F.INK2, 'text.color': F.INK})
    fig, ax = plt.subplots(figsize=(7.4, 5.0))
    series = (('spiral: fixed order', F.spiral, F.BLUE, 'o'),
              ('spiral: one random order, unknown', F.permuted, F.AQUA, '^'),
              ('spiral: fresh random order each sweep', F.sweep, F.YELLOW, 'D'),
              ('random star: fresh random spoke each gate', F.star, F.ORANGE, 's'))
    for label, src, col, mk in series:
        pts = {n: T for n, T in sorted(src('additive_strong').items()) if n <= F.NMAX}
        ns = np.array(list(pts))
        Ts = np.array([pts[n] for n in ns])
        ax.plot(ns, Ts/ns, '-', color=col, lw=1.2, alpha=0.6)
        ax.plot(ns, Ts/ns, mk, color=col, ms=6, mec='white', mew=1.0, label=label)
    ax.set_xlim(0, F.NMAX + 1)
    ax.set_ylim(0, None)
    ax.grid(True, color=F.GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    ax.set_xlabel('n (sites)')
    ax.set_ylabel('T / n (gates per site), ε = 10⁻²')
    ax.set_title('Strong additive, q = 2: which spoke-order randomness matters', loc='left', fontsize=12)
    ax.legend(loc='upper left', fontsize=9, frameon=False)
    fig.text(0.01, 0.01, 'All exact. Full max over labels at small n, worst row only above (spiral and one-order '
             'spiral, n > 12). Random star: even n ≤ 28.\nFresh-order-each-sweep data continue to n = 400 '
             '(T/(n ln n) = 1.89 at n = 400).', fontsize=7.5, color=F.INK2)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    out = os.path.join(HERE, 'strong_additive_four.png')
    fig.savefig(out, dpi=160)
    print('wrote', out)


if __name__ == '__main__':
    main()
