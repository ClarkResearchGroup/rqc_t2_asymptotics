#!/usr/bin/env python3
"""
Strong additive depth T/n (eps = 1e-2, q = 2) out to n = 400, log n axis, for the spoke-order
ensembles that have large-n data:
  spiral, fixed order          exact (notions_all_curves.json, row_exact.json), n <= 30
  spiral, fresh order/sweep    exact lumped chain (sweep_permuted.json), n <= 400
  random star (averaged)       exact (star additive_strong.json, G_recorded), n <= 40, and the star's
                               depth form T_form (two fitted constants h, c; 1.4-3% below exact at n = 16..40)
  quenched star                one fixed known random spoke sequence (graphs/star/quenched.py):
                               exact, median and IQR over 20 sequences, n <= 26 (forward word only at
                               n >= 12); cover-time proxy (worst start, P(not covered) = 0.01, 2000 samples
                               per start), median and IQR over 20 sequences, n = 12..384, multiplied by the
                               pooled exact/proxy ratio 0.861 measured at n = 12..24.
The proxy rescaling assumes the exact/proxy ratio stays near its n = 12..24 value (per-n medians
0.81-0.88, no visible drift).  Runtime: about a second.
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
sys.path.insert(0, os.path.join(F.ROOT, 'families', 'graphs', 'star'))
import additive_strong as STAR   # noqa: E402

NOTION, NMAX = 'additive_strong', 420


def quenched_proxy():
    d = json.load(open(os.path.join(F.STAR, 'quenched.json')))
    ratio = float(np.median([r['ratio_1e2'] for r in d['cover_vs_exact']]))
    by = {}
    for r in d['cover_proxy']:
        by.setdefault(r['n'], []).append(ratio*r['T_P0p01']/r['n'])
    ns = np.array(sorted(by))
    v = [np.array(by[n]) for n in ns]
    return ratio, ns, np.array([np.median(x) for x in v]), np.array([np.percentile(x, 25) for x in v]), \
        np.array([np.percentile(x, 75) for x in v])


def star_exact():
    d = json.load(open(os.path.join(F.STAR, 'additive_strong.json')))
    return {r['n']: r['meas@0.01'] for r in d['G_recorded'] if r['q'] == 2}


def main():
    plt.rcParams.update({'font.size': 11, 'axes.edgecolor': F.INK2, 'axes.labelcolor': F.INK,
                         'xtick.color': F.INK2, 'ytick.color': F.INK2, 'text.color': F.INK})
    fig, ax = plt.subplots(figsize=(8.2, 5.6))

    def pts(d, nmin=0):
        ns = np.array([n for n in sorted(d) if nmin <= n <= NMAX])
        return ns, np.array([d[n] for n in ns])/ns

    ns, y = pts(F.spiral(NOTION))
    ax.plot(ns, y, '-', color=F.BLUE, lw=1.2, alpha=0.6)
    ax.plot(ns, y, 'o', color=F.BLUE, ms=5.5, mec='white', mew=0.9, label='spiral: fixed order (exact)')
    ns, y = pts(F.sweep(NOTION))
    ax.plot(ns, y, '-', color=F.YELLOW, lw=1.2, alpha=0.6)
    ax.plot(ns, y, 'D', color=F.YELLOW, ms=5, mec='white', mew=0.9,
            label='spiral: fresh random order each sweep (exact)')
    ns, y = pts(star_exact())
    nf = np.geomspace(16, NMAX, 60)
    ax.plot(nf, [STAR.T_form(n, 2, F.EPS)/n for n in nf], '-', color=F.ORANGE, lw=1.2, alpha=0.6)
    ax.plot(ns, y, 's', color=F.ORANGE, ms=5, mec='white', mew=0.9,
            label='random star, averaged (exact; line: depth form, 2 fitted constants)')

    q = {n: v for n, v in F.quenched(NOTION).items() if n <= NMAX}
    ns = np.array(sorted(q))
    med, lo, hi = (np.array([q[n][i] for n in ns])/ns for i in range(3))
    ax.fill_between(ns, lo, hi, color=F.MAGENTA, alpha=0.25, lw=0)
    ax.plot(ns, med, 'v', color=F.MAGENTA, ms=6, mec='white', mew=0.9,
            label='random star, one fixed known sequence: exact (median, IQR of 20)')
    ratio, ns, med, lo, hi = quenched_proxy()
    keep = ns >= 28
    ax.fill_between(ns[keep], lo[keep], hi[keep], color=F.MAGENTA, alpha=0.12, lw=0)
    ax.plot(ns[keep], med[keep], '-', color=F.MAGENTA, lw=1.2, alpha=0.6)
    ax.plot(ns[keep], med[keep], 'v', mfc='white', mec=F.MAGENTA, mew=1.4, ms=6,
            label=f'  same, cover-time proxy × {ratio:.2f} (approximate)')

    ax.set_xscale('log')
    ax.set_xticks([8, 16, 32, 64, 128, 256, 400])
    ax.set_xticklabels(['8', '16', '32', '64', '128', '256', '400'])
    ax.minorticks_off()
    ax.set_xlim(5.5, NMAX + 30)
    ax.set_ylim(0, 32)
    ax.grid(True, color=F.GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    ax.set_xlabel('n (sites, log scale)')
    ax.set_ylabel('T / n (gates per site), ε = 10⁻²')
    ax.set_title('Strong additive, q = 2, large n: a fixed known star sequence grows like n ln n',
                 loc='left', fontsize=12)
    ax.legend(loc='upper left', fontsize=8.5, frameon=False)
    fig.text(0.01, 0.01, 'On a log-n axis, T ∝ n ln n is a straight line and T ∝ n² curves upward. Proxy = worst-start '
             'cover time of the operator support,\nP(not covered) = 0.01, rescaled by the median exact/proxy ratio '
             f'{ratio:.3f} over 260 (n, sequence) pairs at n = 12..24 (per-n medians 0.81-0.88).\nQuenched exact at '
             'n ≥ 12 uses the forward word only (a slight lower bound). Fixed-order spiral exact data stop at n = 30 '
             '(T ≈ n²/3.75 + ...).', fontsize=7.5, color=F.INK2)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    out = os.path.join(HERE, 'quenched_star_large_n.png')
    fig.savefig(out, dpi=160)
    print('wrote', out)


if __name__ == '__main__':
    main()
