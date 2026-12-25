"""The five brickwork depth families, both families: exact data from the compressed
`2^(n/2)` pair-label route (n = 18..40) beside the class-reduced matrix-product
route (approximate, n <= 14), and the diagonal-collapse check.

CAPTION (the figure carries no title and no floating text).
TOP -- depth to reach eps = 1e-3, per notion; left open, right periodic.  Dots:
EXACT, max over ALL 2^n labels, float64 (compressed route; same sector gives the
weak notions, mixed the strong ones, read at odd depth and interpolated within
the odd subsequence -- hollow dots).  Triangles: EXACT, single label 0
(`single_*.json`, n = 44, 48, 52): anticoncentration, and on the ring also
relative-weak (label 0 is the ring's leader).  Crosses (faded): APPROXIMATE,
matrix-product route with rtol 1e-11, `results/tn_classes.json`, n <= 14.
Additive and measurable coincide (prop:meas at k=2).  The open chain has no
exact anticoncentration between n = 14 and n = 44.
MIDDLE -- the same depths as ratios to relative-weak at the same n; a merge is
a ratio of 1.  Open ratios exist only where an all-label relative-weak exists.
BOTTOM -- APPROXIMATE route only: relative gap between the matrix-product
relative-weak and the max over all 2^n labels of the diagonal, n <= 14.  The
dotted line is the truncation floor of that route (rtol 1e-11).

Data: `exact_results/compressed/` (globbed; newly merged files are picked up on
rerun) and both families' `results/tn_classes.json`.
"""
import json
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import figstyle as FS
import brickwork_exact as BX

ROOT = BX.ROOT
EPS = 1e-3
COL, STRONG = BX.COL, BX.STRONG
NOTIONS = ('anticoncentration', 'relative_weak', 'additive_weak',
           'relative_strong', 'additive_strong')
LAB = {'anticoncentration': 'anticoncentration',
       'relative_weak': 'relative error, weak',
       'additive_weak': 'additive = measurable, weak',
       'relative_strong': 'relative error, strong',
       'additive_strong': 'additive = measurable, strong'}
CELLS = ('open', 'periodic')
TICKS = [6, 8, 12, 16, 24, 32, 48]

fig, axes = plt.subplots(3, 2, figsize=(11.6, 12.6))


def draw(ax, ex, sg, tn, ratio_to=None, notions=NOTIONS):
    for k in sorted(notions, key=lambda k: k == 'anticoncentration'):
        kw = dict(color=COL[k], mfc='none' if k in STRONG else COL[k], ls='none')
        for src, m, ms, extra in ((tn, 'x', 5, dict(alpha=.55, mfc=COL[k])),
                                  (ex, 'o', 4.5, {}),
                                  (sg, '^', 5 if k == 'anticoncentration' else 9, {})):
            if k not in src or not len(src[k][0]):
                continue
            ns, v = src[k]
            if ratio_to is not None:
                bn, bv = ratio_to[src is tn][0], ratio_to[src is tn][1]
                bmap = dict(zip(bn, bv))
                keep = [i for i, n in enumerate(ns) if n in bmap and bmap[n] == bmap[n]]
                ns, v = ns[keep], v[keep]/np.array([bmap[n] for n in ns])
            if m == 'x':
                ax.plot(ns, v, m, ms=ms, mew=1.1, **{**kw, **extra})
            else:
                ax.plot(ns, v, m, ms=ms, **kw)


for j, cell in enumerate(CELLS):
    ex, sg, tn = BX.reach_exact(cell, EPS), BX.reach_single(cell, EPS), BX.reach_tn(cell, EPS)
    # ---------------------------------------------------------------- top
    ax = axes[0, j]
    draw(ax, ex, sg, tn)
    FS.logticks(ax, TICKS)
    ax.set_xlim(5, 62)
    FS.grid(ax)
    ax.set_xlabel('$n$')
    if j == 0:
        ax.set_ylabel(r'$T_{\rm reach}(\varepsilon=10^{-3})$   (layers)')
    # -------------------------------------------------------------- middle
    ax = axes[1, j]
    base = (ex['relative_weak'], tn['relative_weak'])
    if cell == 'periodic':      # anticoncentration = relative_weak on the ring
        sg_r = {'anticoncentration': (sg['anticoncentration'][0],
                                      np.ones_like(sg['anticoncentration'][0]))}
    else:
        sg_r = {}
    draw(ax, ex, {}, tn, ratio_to=base,
         notions=('anticoncentration', 'additive_weak', 'relative_strong', 'additive_strong'))
    for k, (ns, v) in sg_r.items():
        ax.plot(ns, v, '^', ms=5, color=COL[k], ls='none')
    ax.axhline(1.0, color='0.3', lw=1.0)
    ax.set_xscale('log')
    ax.set_yscale('log')
    FS.logticks(ax, TICKS)
    ax.set_xlim(5, 62)
    FS.logticks(ax, [0.5, 1, 2, 5, 10], axis='y')
    FS.grid(ax)
    ax.set_xlabel('$n$')
    if j == 0:
        ax.set_ylabel(r'$T_{\rm reach}$ / $T_{\rm reach}$(relative error, weak)')
    # -------------------------------------------------------------- bottom
    ax = axes[2, j]
    rec = json.load(open(f'{ROOT}/families/brickwork/{BX.CELLDIR[cell]}/results/tn_classes.json'))
    ns = np.array([r['n'] for r in rec['reach']], float)
    g = np.array([r['diagonal_collapse_max_rel_gap'] for r in rec['reach']], float)
    ax.plot(ns, np.abs(g), 'x', ms=6, mew=1.2, color='0.3')
    ax.axhline(1e-11, color='0.6', ls=':', lw=1.0)
    FS.logticks(ax, [6, 8, 10, 12, 14])
    FS.logminor(ax, 'y')
    FS.grid(ax)
    ax.set_xlabel('$n$')
    if j == 0:
        ax.set_ylabel('relative gap (approximate route)')

FS.legend(axes[0, 0], [Patch(facecolor=COL[k], label=LAB[k]) for k in NOTIONS],
          loc='upper left')
axes[0, 1].legend(handles=[
    Line2D([], [], color='k', marker='o', ls='none', ms=4.5, label='exact, max over all labels'),
    Line2D([], [], color='k', marker='^', ls='none', ms=6,
           label='exact, single label (ring: anticoncentration = relative weak)'),
    Line2D([], [], color='k', marker='x', ls='none', ms=5, alpha=.55,
           label='approximate: matrix-product route'),
    Line2D([], [], color='k', marker='o', mfc='none', ls='none', ms=4.5,
           label='hollow = strong (odd depth)')],
    fontsize=8.5, loc='upper left', framealpha=.95)
axes[0, 1].set_ylim(top=150)
axes[0, 0].set_ylim(top=260)
axes[2, 0].legend(handles=[
    Line2D([], [], color='0.3', marker='x', ls='none', label='|relative-weak - max diag| / relative-weak'),
    Line2D([], [], color='0.6', ls=':', label='truncation floor, rtol $10^{-11}$')],
    fontsize=8.5, loc='upper left', framealpha=.95)

fig.tight_layout()
out = f'{ROOT}/families/brickwork/figures/tn_brickwork_notions.png'
os.makedirs(os.path.dirname(out) or '.', exist_ok=True)
fig.savefig(out, dpi=170)
print('wrote', out)
