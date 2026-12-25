"""The rank-truncation ablation for `graphs/complete`, `additive_strong`,
mixed sector: exact vs. rank-2 vs. rank-1, everything else numerically exact
(`families/graphs/complete/rank_ablation.py` -- no closed form anywhere in
that file; run it first to produce `results/rank_ablation.json`).

Left panel: circuit size PER SITE.  `complete` is `edge_averaged`, one gate
per layer, so `T` (layers) IS gate count and gates/site = `T/n` -- labelled
as such because a mislabelled depth/gate-count axis has bitten this family
before. Solid = exact, dashed = rank-2, dotted = rank-1, colour = `eps`.

Right panel: `|T_route - T_exact| / n`, log scale -- the residual in the SAME
units as the left panel, so a reader can see directly how many gates/site the
truncation costs.

    python figures/complete_rank_ablation.py
"""
import os
import json

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import figstyle as FS

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f'{ROOT}/families/graphs/complete/results/rank_ablation.json'

d = json.load(open(RES))
rows = sorted(d['rows'], key=lambda r: r['n'])
n = np.array([r['n'] for r in rows], float)
epss = d['eps_targets']

fig, (axL, axR) = plt.subplots(1, 2, figsize=(11.5, 4.9))

ROUTE_LS = dict(exact='-', rank2='--', rank1=':')
ROUTE_MARK = dict(exact='o', rank2='s', rank1='^')

for i, eps in enumerate(epss):
    c = FS.SERIES[i]
    key = f'{eps:g}'
    Tex = np.array([r[f'exact@{key}'] for r in rows], float)
    Tr2 = np.array([r[f'rank2@{key}'] for r in rows], float)
    Tr1 = np.array([r[f'rank1@{key}'] for r in rows], float)

    axL.plot(n, Tex / n, ROUTE_MARK['exact'] + ROUTE_LS['exact'],
              color=c, ms=FS.MS * 0.55, lw=FS.LW, zorder=3)
    axL.plot(n, Tr2 / n, ROUTE_MARK['rank2'] + ROUTE_LS['rank2'],
              color=c, ms=FS.MS * 0.5, lw=FS.LW, zorder=2, fillstyle='none')
    axL.plot(n, Tr1 / n, ROUTE_MARK['rank1'] + ROUTE_LS['rank1'],
              color=c, ms=FS.MS * 0.5, lw=FS.LW, zorder=2, fillstyle='none')

    axR.plot(n, np.abs(Tr2 - Tex) / n, ROUTE_MARK['rank2'] + ROUTE_LS['rank2'],
              color=c, ms=FS.MS * 0.5, lw=FS.LW, zorder=3, fillstyle='none')
    axR.plot(n, np.abs(Tr1 - Tex) / n, ROUTE_MARK['rank1'] + ROUTE_LS['rank1'],
              color=c, ms=FS.MS * 0.5, lw=FS.LW, zorder=2, fillstyle='none')

wall = d.get('wall_n')
if wall is not None:
    for ax in (axL, axR):
        ax.axvline(wall, color='#7f7f7f', ls=':', lw=1.0, zorder=1)

route_keys = [
    plt.Line2D([], [], color=FS.INK, marker='o', ls='-', ms=5, label='exact'),
    plt.Line2D([], [], color=FS.INK, marker='s', ls='--', ms=5,
               fillstyle='none', label='rank-2 (projector, numeric)'),
    plt.Line2D([], [], color=FS.INK, marker='^', ls=':', ms=5,
               fillstyle='none', label='rank-1 (numeric)'),
]
FS.legend(axL, route_keys + FS.eps_keys(epss), loc='upper left')

axL.set_xlabel('$n$')
axL.set_ylabel('circuit size per site,  gates/site $= T/n$')
axR.set_xlabel('$n$')
axR.set_ylabel(r'$|T_{\rm route}-T_{\rm exact}|\,/\,n$   (gates/site)')

ticks = [4, 6, 8, 12, 16, 24, 32, 48]
FS.logticks(axL, ticks, axis='x')
FS.logticks(axR, ticks, axis='x')
FS.logminor(axR, 'y')
FS.grid(axL)
FS.grid(axR)

fig.suptitle(r"graphs/complete, mixed sector, additive$_{\rm strong}$: "
             r"exact vs. rank-2 vs. rank-1 (same functional, numeric "
             r"eigenpairs only) $-$ $q=2$", fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.95))
os.makedirs(f'{ROOT}/families/graphs/complete/figures', exist_ok=True)
fig.savefig(f'{ROOT}/families/graphs/complete/figures/complete_rank_ablation.png', dpi=170)
print('wrote families/graphs/complete/figures/complete_rank_ablation.png')

for eps in epss:
    key = f'{eps:g}'
    Tex = np.array([r[f'exact@{key}'] for r in rows], float)
    Tr2 = np.array([r[f'rank2@{key}'] for r in rows], float)
    Tr1 = np.array([r[f'rank1@{key}'] for r in rows], float)
    print(f'eps={eps:g}  n={int(n[-1])}:  '
          f'exact={Tex[-1]:.2f}  rank2={Tr2[-1]:.2f} '
          f'(rel {abs(Tr2[-1]-Tex[-1])/Tex[-1]*100:.3f}%)  '
          f'rank1={Tr1[-1]:.2f} '
          f'(rel {abs(Tr1[-1]-Tex[-1])/Tex[-1]*100:.1f}%)')
