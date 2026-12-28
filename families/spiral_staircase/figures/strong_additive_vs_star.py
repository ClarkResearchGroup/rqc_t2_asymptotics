#!/usr/bin/env python3
"""
Strong additive (= strong measurable) depth: spiral staircase vs random star, q = 2,
eps = 1e-2 in the shared L1 unit (2 x max-row TVD).

Spiral:
  - exact: dense full max over labels for n <= 12 (results/notions_all_curves.json),
    and the exact worst row for n = 13..30 (results/row_exact.json);
  - form: n^2/v + z sqrt(D/v^3) n^1.5, with v = (q^4-1)/q^2 = 15/4
    and D = q^2(q^2+1) + (q^2+1)/q^4 = 20.3125 (theory.tex), rounded to 20.3 here.
Star:
  - exact: families/graphs/star results (notions_all_curves n <= 28, additive_strong.json
    G_recorded n <= 40);
  - form: the star's own T_form (additive_strong.py, h(q), c(q) fitted, mean-field rate).

A short cover-time Monte Carlo at n = 12, 20 compares the exact L1 readout with P(not covered)
at matched depths, which fixes the eps used in the CLT term (printed).  Plotted: T/n for n <= 100,
exact points and the two forms only.  Runtime: ~10 s, one core.
"""
import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numba as nb
import numpy as np
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
FAM = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(FAM))
sys.path.insert(0, ROOT)
from families.graphs.star import additive_strong as STAR   # noqa: E402

Q, EPS = 2, 1e-2
NMAX = 100
V = (Q**4 - 1)/Q**2
D = 20.3
BLUE, ORANGE = '#257de0', '#f47230'      # categorical slots 1, 2 (dataviz reference palette)
INK, INK2, GRID = '#1f1f1f', '#6b6b6b', '#e6e6e6'


@nb.njit
def cover_times(n, M, seed, q):
    np.random.seed(seed)
    w1 = 1/(q*q + 1)
    w0 = 1 - 2*w1
    out = np.zeros(M, np.int64)
    S = np.ones(n, np.int8)
    ever = np.zeros(n, np.bool_)
    for m in range(M):
        S[:] = 1
        S[n - 1] = 0
        ever[:] = False
        ever[n - 1] = True
        cnt, t = 1, 0
        while cnt < n:
            i = t % n
            j = (i + 1) % n
            if not (S[i] == 1 and S[j] == 1):
                u = np.random.random()
                if u < w0:
                    S[i] = 0
                    S[j] = 0
                elif u < w0 + w1:
                    S[i] = 0
                    S[j] = 1
                else:
                    S[i] = 1
                    S[j] = 0
                if S[i] == 0 and not ever[i]:
                    ever[i] = True
                    cnt += 1
                if S[j] == 0 and not ever[j]:
                    ever[j] = True
                    cnt += 1
            t += 1
        out[m] = t
    return out


def load_spiral_exact():
    pts = {}
    for r in json.load(open(os.path.join(FAM, 'results', 'notions_all_curves.json'))):
        if r.get('q', 2) == Q and f'additive_strong@{EPS:g}' in r:
            pts[r['n']] = r[f'additive_strong@{EPS:g}']
    for r in json.load(open(os.path.join(FAM, 'results', 'row_exact.json')))['records']:
        if r['notion'] == 'additive_strong' and r['q'] == Q and r['n'] > 12:
            pts[r['n']] = r[f'T@{EPS:g}']
    return dict(sorted(pts.items()))


def load_star_exact():
    sd = os.path.join(ROOT, 'families', 'graphs', 'star', 'results')
    pts = {r['n']: r[f'additive_strong@{EPS:g}']
           for r in json.load(open(os.path.join(sd, 'notions_all_curves.json')))}
    for r in json.load(open(os.path.join(sd, 'additive_strong.json')))['G_recorded']:
        pts[r['n']] = r[f'meas@{EPS:g}']
    return dict(sorted(pts.items()))


def main():
    # 1. which eps does the cover probability correspond to?  exact L1 vs MC P(not covered)
    ratios = []
    for n in (12, 20):
        ct = cover_times(n, 40000, 7, Q)
        c = json.load(open(os.path.join(FAM, 'results', 'row_exact_parts', f'probe_n{n}.json')))['curve']
        T, L1 = np.array(c['T']), np.array(c['L1'])
        for e in (1e-1, 3e-2, 1e-2):
            t = int(T[np.flatnonzero(L1 <= e)[0]])
            P = (ct > t).mean()
            ratios.append(L1[T == t][0]/P)
            print(f'n={n} T={t}: exact L1={L1[T == t][0]:.4f}  MC P(not covered)={P:.4f}  ratio={ratios[-1]:.2f}')
    k = float(np.median(ratios))
    print(f'median L1 / P(not covered) = {k:.2f}  -> CLT term uses P = eps/{k:.2f}')
    z = norm.ppf(1 - EPS/k)

    sp, st = load_spiral_exact(), load_star_exact()
    nn = np.linspace(4, NMAX, 300)
    sp_form = nn**2/V + z*np.sqrt(D/V**3)*nn**1.5
    star_form = np.array([STAR.T_form(n, Q, EPS) for n in nn])

    plt.rcParams.update({'font.size': 11, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                         'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK})
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    ax.plot(nn, sp_form/nn, color=BLUE, lw=2, label=r'spiral form: $n^2/v + z_\varepsilon\sqrt{D/v^3}\,n^{3/2}$, $v=15/4$')
    ax.plot(nn, star_form/nn, color=ORANGE, lw=2, label=r'star form ($\sim n\ln n$; $h, c$ fitted)')
    n1, T1 = zip(*sp.items())
    ax.plot(n1, np.array(T1)/np.array(n1), 'o', ms=6, color=BLUE, mec='white', mew=1.2, label='spiral exact')
    n3, T3 = zip(*st.items())
    ax.plot(n3, np.array(T3)/np.array(n3), 'o', ms=6, color=ORANGE, mec='white', mew=1.2, label='star exact')
    ax.set_xlim(0, NMAX)
    ax.set_ylim(0, None)
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for sp_ in ('top', 'right'):
        ax.spines[sp_].set_visible(False)
    ax.set_xlabel('n (sites)')
    ax.set_ylabel('T / n (gates per site)')
    ax.set_title('Strong additive, q = 2, ε = 10⁻²: spiral staircase vs random star', loc='left', fontsize=12)
    ax.legend(loc='upper left', fontsize=9, frameon=False)
    fig.text(0.01, 0.01, 'Spiral exact: full max over labels for n ≤ 12, worst row only for 13 ≤ n ≤ 30. '
             'Star exact: n ≤ 40.\nSpiral form: v and D from the derived front laws (D rounded to 20.3); '
             'omits an O(n) remainder.', fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    out = os.path.join(HERE, 'strong_additive_vs_star.png')
    fig.savefig(out, dpi=160)
    print('wrote', out)
    print('spiral exact n=30:', sp[30], ' form:', 30**2/V + z*np.sqrt(D/V**3)*30**1.5,
          ' | star exact n=28:', st[28], ' form:', STAR.T_form(28, Q, EPS))


if __name__ == '__main__':
    main()
