"""Rank `r = 1..20` on `graphs/path`, against this family's asymptotic form.

`r` is the number of EIGENPAIRS KEPT, from one converged `eigsh` solve
(`k = 20`, `ncv = 41`) per `(n, sector)` -- not a Krylov dimension. Run
`families/graphs/path/rank_r_ablation.py` stages `sweep`, `form` and `basis`
first; this script only draws what they wrote.

Left panel: same-sign, read at the `additive_weak` argmax row `10...01`.
Right panel: mixed, read at the `additive_strong` argmax row `1...10`.
Both: `y` is the RELATIVE DEPTH ERROR at `eps = 1e-3`,
`|T_r - T_exact| / T_exact`, `|.|` on a log axis with decade minors.

Filled marker = a legal cut. OPEN marker = the cut splits a degenerate
eigenspace, so the point is a property of the solver's basis and not of the
operator; measured spread under an in-eigenspace rotation is on the same axis
as the point itself. Every mixed-sector ODD `r` is one of these.

Dashed horizontal line = this family's own asymptotic form's relative depth
error at the same `eps` and the same row, per `(sector, n)`.

    python figures/path_rank_r.py
"""
import os
import json

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import figstyle as FS

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f'{ROOT}/families/graphs/path/results'

sweep = json.load(open(f'{RES}/rank_r_ablation__sweep.json'))['rows']
form = json.load(open(f'{RES}/rank_r_ablation__form.json'))['rows']

#: three `n`, three house colours.  `figstyle.SERIES` is documented as
#: "taken in order of the figure's list", and here the list is `n`, not `eps`
#: -- said in the legend title so no reader carries the eps reading over.
NS = [8, 12, 16]
FLOOR = 1e-15          # nothing below this is a truncation error

fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.9), sharey=True)

for ax, sector, title in zip(
        axes, ('same', 'mixed'),
        (r'same-sign, $\mathrm{additive\_weak}$ row $10\ldots01$',
         r'mixed, $\mathrm{additive\_strong}$ row $1\ldots10$')):
    for i, n in enumerate(NS):
        c = FS.SERIES[i]
        row = next((r for r in sweep if r['n'] == n and r['sector'] == sector),
                   None)
        if row is None:
            continue
        e = np.array([np.nan if v is None else max(v, FLOOR)
                      for v in row['depth_rel_err']])
        r = np.arange(1, len(e) + 1)
        split = np.array(row['splits_multiplet'], bool)
        ax.plot(r, e, color=c, lw=FS.LW, zorder=2)
        ax.plot(r[~split], e[~split], color=c, marker='.', ls='none',
                ms=FS.MS, zorder=3)
        ax.plot(r[split], e[split], color=c, marker='o', ls='none',
                ms=FS.BIG_MS, mfc='none', mew=1.2, zorder=3)
        f = next((x for x in form if x['n'] == n and x['sector'] == sector),
                 None)
        if f is not None:
            ax.axhline(f['depth_rel_err'], color=c, ls='--', lw=FS.LW,
                       alpha=.85, zorder=1)
    ax.set_yscale('log')
    ax.set_xlabel(r'$r$  (eigenpairs kept)')
    ax.set_xlim(0.4, 20.6)
    ax.set_xticks([1, 2, 3, 5, 10, 15, 20])
    ax.set_title(title, fontsize=10)
    FS.logminor(ax, 'y')
    FS.grid(ax)

axes[0].set_ylabel(r'relative depth error at $\varepsilon=10^{-3}$,'
                   '\n' r'$|T_r - T_{\mathrm{exact}}|/T_{\mathrm{exact}}$')
axes[0].set_ylim(1e-16, 30)

handles = [Line2D([], [], color=FS.SERIES[i], lw=FS.LW, marker='.',
                  ms=FS.MS, label=f'$n={n}$') for i, n in enumerate(NS)]
handles += [
    FS.form_key('asymptotic form, same row', ls='--'),
    Line2D([], [], color=FS.INK, marker='o', ls='none', ms=FS.BIG_MS,
           mfc='none', mew=1.2, label='cut splits a multiplet (not a number)'),
]
FS.legend(axes[0], handles, loc='center right', title=r'colour $= n$')

fig.tight_layout()
out = f'{ROOT}/families/graphs/path/figures/path_rank_r.png'
os.makedirs(os.path.dirname(out) or '.', exist_ok=True)
fig.savefig(out, dpi=170)
print(f'wrote {out}')
