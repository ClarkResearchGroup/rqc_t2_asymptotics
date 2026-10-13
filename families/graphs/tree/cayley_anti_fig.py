#!/usr/bin/env python3
"""figures/cayley_vs_binary_anti.png: T(eps)/(n-1) vs log2 n, degree-3 Cayley tree vs binary tree.
usage: cayley_anti_fig.py [q]   (q=2 -> cayley_vs_binary_anti.png, q=3 -> ..._q3.png)
Markers = EXACT (Aut-lumped propagation).  Lines = two-class MODEL (approximate, calibrated on
n=22 Cayley modes / n=31 (q=2) or n=23 (q=3) binary anatomy).  Shading = model with band
weight per site c in [1, 2] x calibrated, beyond the largest exact n (unknown convergence)."""
import os, sys, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import cayley_anti_model as M

HERE = M.HERE
q = int(sys.argv[1]) if len(sys.argv) > 1 else 2
S = json.load(open(os.path.join(M.RES, f'summary_q{q}.json')))
cp, bp = S['cayley_params'], S['binary_params']
CB, CR = '#1f4e79', '#c00000'
EPS = {0: 1e-3, 1: 1e-2, 2: 1e-4}       # index into t_exact lists is by M.EPSS order
IDX = {1e-2: 0, 1e-3: 1, 1e-4: 2}
nn = np.unique(np.round(np.logspace(np.log10(7), np.log10(1500), 120)).astype(int))
nC = nn[nn >= 8]


def tC(n, eps, c=1.0):
    p = dict(cp); p['c'] = cp['c']*c
    return np.array([M.model_cayley(int(x), eps, q, p) / (x - 1) for x in n])


def tB(n, eps, c=1.0):
    saved = dict(M.PAR[q]); M.PAR[q]['cB'] = saved['cB']*c
    out = np.array([M.model_binary(int(x), eps, q) / (x - 1) for x in n])
    M.PAR[q].update(saved)
    return out


def draw(ax, eps, legend=False):
    i = IDX[eps]
    # exact
    cx = [(r['n'], r['t_exact'][i]) for r in S['cayley'] if r['pairfilled'] and r['t_exact'][i] is not None and r['n'] >= 4]
    bx = [(r['n'], r['t_exact'][i]) for r in S['binary'] if r['t_exact'][i] is not None]
    cfull = {4, 10, 22}; bfull = {7, 15, 31}
    for (n, t) in cx:
        ax.plot(np.log2(n), t, 'o', color=CB, ms=7.5 if n in cfull else 4.5,
                mec='k' if n in cfull else CB, mew=1.0, zorder=5)
    for (n, t) in bx:
        ax.plot(np.log2(n), t, 's', color=CR, ms=7.5 if n in bfull else 4.2,
                mec='k' if n in bfull else CR, mew=1.0, zorder=5)
    # model lines + weight-per-site shading beyond the last exact n
    ax.plot(np.log2(nC), tC(nC, eps), '-', color=CB, lw=1.6, zorder=3)
    ax.plot(np.log2(nn), tB(nn, eps), '-', color=CR, lw=1.6, zorder=3)
    big = nC[nC >= 22]
    ax.fill_between(np.log2(big), tC(big, eps), tC(big, eps, 2.0), color=CB, alpha=.13, lw=0, zorder=1)
    bigB = nn[nn >= 31]
    ax.fill_between(np.log2(bigB), tB(bigB, eps), tB(bigB, eps, 2.0), color=CR, alpha=.13, lw=0, zorder=1)
    # asymptotes
    ng = np.linspace(8, 1500, 400)
    ax.plot(np.log2(ng), np.log(cp['c']*ng/eps)/cp['nu'], '--', color=CB, lw=1.0, zorder=2)
    ax.plot(np.log2(ng), np.log(bp['cB']*ng/eps)/bp['nu2'], '--', color=CR, lw=1.0, zorder=2)
    ax.axhline(np.log(bp['wR']/eps)/bp['mu'], color=CR, ls=':', lw=1.0, zorder=2)
    ax.set_xlim(1.8, 10.6)
    ax.grid(alpha=.28)
    ax.set_xlabel(r'$\log_2 n$')
    ax.set_ylabel(rf'$T(\varepsilon={eps:g})/(n-1)$')
    ax.set_title(rf'anticoncentration depth, $\varepsilon={eps:g}$, $q={q}$', fontsize=10)


fig = plt.figure(figsize=(12.6, 5.6))
gs = fig.add_gridspec(2, 2, width_ratios=[1.55, 1], hspace=.38, wspace=.22)
a0 = fig.add_subplot(gs[:, 0]); a1 = fig.add_subplot(gs[0, 1]); a2 = fig.add_subplot(gs[1, 1])
draw(a0, 1e-3); draw(a1, 1e-2); draw(a2, 1e-4)
for a in (a1, a2):
    a.tick_params(labelsize=8)
a0.set_ylim(8 if q == 2 else 6, a0.get_ylim()[1])
nu, nu2 = cp['nu'], bp['nu2']
keys = [
    Line2D([], [], marker='o', ls='', color=CB, mec='k', ms=8, label=f'Cayley tree (deg 3): EXACT, complete n=4, 10, 22 (big), leaf-pair-filled between (small)'),
    Line2D([], [], marker='s', ls='', color=CR, mec='k', ms=8, label='binary tree: EXACT, complete n=7, 15, 31 (big), BFS-filled between (small)'),
    Line2D([], [], color=CB, lw=1.6, label=rf'MODEL Cayley: pure band, $W_B={cp["c"]:.3f}\,n$, $\nu={nu:.4f}$'),
    Line2D([], [], color=CR, lw=1.6, label=rf'MODEL binary: root ($w_R={bp["wR"]}$, $\mu={bp["mu"]}$) + band ($W_B={bp["cB"]:.3f}\,n$, $\nu_2={nu2}$)'),
    Line2D([], [], color='k', ls='--', lw=1.0, label=r'asymptotes $\ln(c\,n/\varepsilon)/\nu$ (band)'),
    Line2D([], [], color=CR, ls=':', lw=1.0, label=r'binary root plateau $\ln(w_R/\varepsilon)/\mu$'),
    Patch(facecolor='gray', alpha=.25, label=r'model with $W_B/n$ up to 2x (unknown depth convergence)'),
]
a0.legend(handles=keys, loc='lower right', fontsize=6.8, framealpha=.92)
fig.suptitle('Anticoncentration depth: degree-3 Cayley tree vs binary tree (EXACT markers; APPROXIMATE two-class model lines, '
             'conditional on band weight W_B/n staying at its largest-exact-n value)', fontsize=9.2)
out = os.path.join(HERE, 'figures', 'cayley_vs_binary_anti' + ('' if q == 2 else f'_q{q}') + '.png')
fig.savefig(out, dpi=170, bbox_inches='tight')
print(out)
