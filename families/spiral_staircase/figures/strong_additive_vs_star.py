#!/usr/bin/env python3
"""
Strong additive (= strong measurable) depth: spiral staircase vs random star, q = 2,
eps = 1e-2 in the shared L1 unit (2 x max-row TVD).

Spiral:
  - exact: dense full max over labels for n <= 12 (results/notions_all_curves.json),
    and the exact worst row for n = 13..30 (results/row_exact.json);
  - Monte Carlo: eps-quantile of the operator-support cover time, n = 40..240
    (the mechanism behind the form; not exact);
  - form: n^2/v (leading) and n^2/v + z sqrt(D/v^3) n^1.5, with v = (q^4-1)/q^2 = 15/4
    and D ~ 20.3 (front_speed.py).
Star:
  - exact: families/graphs/star results (notions_all_curves n <= 28, additive_strong.json
    G_recorded n <= 40);
  - form: the star's own T_form (additive_strong.py, h(q), c(q) fitted, mean-field rate).

The exact L1 readout is compared with the Monte Carlo P(not covered) at matched depths,
which fixes the eps used in the CLT term (printed).  Runtime: ~15 s, one core.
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

    # 2. Monte Carlo quantiles at larger n
    mc = {}
    for n in (40, 60, 90, 120, 180, 240):
        ct = cover_times(n, 20000, n, Q)
        mc[n] = float(np.quantile(ct, 1 - EPS/k))
    json.dump({'q': Q, 'eps': EPS, 'L1_over_P': k, 'quantile_level': 1 - EPS/k, 'T_quantile': mc,
               'samples': 20000, 'status': 'Monte Carlo (cover time), not exact'},
              open(os.path.join(FAM, 'results', 'cover_time_mc.json'), 'w'), indent=1)

    sp, st = load_spiral_exact(), load_star_exact()
    nn = np.linspace(4, 250, 400)
    sp_lead = nn**2/V
    sp_clt = sp_lead + z*np.sqrt(D/V**3)*nn**1.5
    star_form = np.array([STAR.T_form(n, Q, EPS) for n in nn])
    star_lead = nn/(1 - Q**-2)*((0.5 + Q**-2)*np.log(nn) + np.log(1/EPS))

    plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                         'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK})
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    for ax, per_site in zip(axes, (False, True)):
        f = (lambda n, T: np.asarray(T)/np.asarray(n)) if per_site else (lambda n, T: np.asarray(T))
        ax.plot(nn, f(nn, sp_clt), color=BLUE, lw=2, label=r'spiral form: $n^2/v + z_\varepsilon\sqrt{D/v^3}\,n^{3/2}$')
        ax.plot(nn, f(nn, sp_lead), color=BLUE, lw=1.5, ls='--', label=r'spiral leading: $n^2/v$, $v=15/4$')
        ax.plot(nn, f(nn, star_form), color=ORANGE, lw=2, label=r'star form ($h,c$ fitted; $\sim n\ln n$)')
        ax.plot(nn, f(nn, star_lead), color=ORANGE, lw=1.5, ls='--', label=r'star leading: $\frac{n}{1-q^{-2}}[(\frac{1}{2}+q^{-2})\ln n+\ln\frac{1}{\varepsilon}]$')
        n1, T1 = zip(*sp.items())
        ax.plot(n1, f(n1, T1), 'o', ms=6, color=BLUE, mec='white', mew=1.2, label='spiral exact (n ≤ 30)')
        n2, T2 = zip(*mc.items())
        ax.plot(n2, f(n2, T2), 's', ms=6, mfc='white', mec=BLUE, mew=1.6, label='spiral Monte Carlo cover time')
        n3, T3 = zip(*st.items())
        ax.plot(n3, f(n3, T3), 'o', ms=6, color=ORANGE, mec='white', mew=1.2, label='star exact (n ≤ 40)')
        ax.grid(True, color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        ax.set_xlabel('n (sites)')
    axes[0].set_xscale('log')
    axes[0].set_yscale('log')
    axes[0].set_ylabel('T (gates = layers)')
    axes[0].set_title('depth to reach ε = 10⁻²', loc='left', fontsize=11)
    axes[1].set_xlim(0, 250)
    axes[1].set_ylim(0, 110)
    axes[1].set_ylabel('T / n (gates per site)')
    axes[1].set_title('per site: spiral grows like n, star like ln n', loc='left', fontsize=11)
    axes[1].legend(loc='upper left', fontsize=8, frameon=False)
    fig.suptitle('Strong additive, q = 2: spiral staircase (fixed spoke order) vs random star',
                 x=0.01, ha='left', fontsize=12)
    fig.text(0.01, 0.005, 'Spiral exact: full max over labels for n ≤ 12, worst row only for 13 ≤ n ≤ 30.  '
             f'Monte Carlo (not exact): (1 − ε/{k:.2f}) quantile of the operator-support cover time, 20000 samples;\n'
             f'exact L1 ≈ {k:.2f} × P(not covered) at n = 12, 20.  '
             'v = 15/4 (front speeds: numerical, closed form conjectured), D ≈ 20.3 (Monte Carlo).\n'
             'The spiral form omits an O(n) remainder (about 2n gates at n = 30).  '
             'Star form and its fitted constants h, c: graphs/star/additive_strong.py.',
             fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.07, 1, 0.95))
    out = os.path.join(HERE, 'strong_additive_vs_star.png')
    fig.savefig(out, dpi=160)
    print('wrote', out)
    print('spiral exact n=30:', sp[30], ' form:', 30**2/V + z*np.sqrt(D/V**3)*30**1.5,
          ' | star exact n=28:', st[28], ' form:', STAR.T_form(28, Q, EPS))


if __name__ == '__main__':
    main()
