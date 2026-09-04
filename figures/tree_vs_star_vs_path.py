"""`additive_strong` depth, three tree-like graph families on one axis.

WHY THESE THREE.  All are trees (acyclic), all share `LAYER_RULE =
'edge_averaged'`, and they sit at the three extremes of the same axis --
diameter.  Star: diameter 2, degree `n-1`.  Incomplete binary tree: diameter
`~2 log2 n`, degree `<= 3`.  Path: diameter `n-1`, degree `<= 2`.  So the
overlay isolates what diameter costs, with connectivity class and layer rule
held fixed.

COMPARABILITY.  Checked, not assumed -- all three are `q = 2`, `eps = 1e-3` in
`2*TVD = L1` units, log-interpolated crossing on the unit integer depth grid,
and `additive_strong = max over labels then over the two sectors`, with the
MIXED sector attaining it at every `n` in all three.  The load-bearing check is
numerical rather than a docstring reading: the BFS-fill binary tree on 4 nodes
IS the 4-path, and the two independent pipelines agree there to 3.4e-13
(`52.509243271334434` from `tree/shape_lumped.py`, `52.5092432713362` from
`path/deliverables.py`) -- which pins the operator, the eps unit and the
readout at once.

WHAT IS EXACT AND WHAT IS NOT, drawn rather than captioned:
  solid    exact
  dashed   path's rank-2 wall model above `n = 14`; it OVER-predicts by a
           growing amount, +2e-7 at `n = 4` rising to +0.95% at `n = 14`, and
           is unbounded above that, so it is a guide and not data
  open     tree `n = 32, 33`: float32 and a PARTIAL site sweep (root and leaf
           orbits only), hence a strict lower bound even within its own
           candidate family

RIGHT PANEL is the one that carries the result.  `T/n` against `log n` sorts
the three into growth classes: star and tree are `n log n` with very different
prefactors (1.46 vs 8.90 per doubling), the path is a different class
entirely, `T/n` linear in `n`, i.e. `T ~ n^2`.

Data: `families/graphs/{star,path,tree}/results/`.  No re-run required.
"""
import json

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import LogLocator, NullFormatter, ScalarFormatter

ROOT = '/Users/danielbelkin/vibecoding/rqc_t2_asymptotics'
MAJOR, MINOR = .28, .18
C = {'star': '#2e7d32', 'tree': '#1f4e79', 'path': '#c00000'}
INK = '#111111'

# --- star: exact, true max over all 2^n labels, gated against dense 2^n ------
STAR = [(6, 71.6187), (8, 102.5007), (10, 134.2588), (12, 165.7020),
        (14, 198.3636), (16, 230.6096), (18, 263.8998), (20, 296.7346),
        (22, 330.4567), (24, 363.7554), (28, 431.4958), (32, 499.8403),
        (36, 568.7066), (40, 638.0327)]
# --- path: exact dense 2^n to n=14; rank-2 wall model above ------------------
PATH_X = [(4, 52.5092432713362), (6, 139.5108968326588), (8, 251.95336506010545),
          (10, 385.38583786122825), (12, 538.6328045898132), (14, 711.196272460154)]
PATH_M = [(14, 718.0008223652162), (16, 917.5082675183136), (24, 1953.254622754296),
          (32, 3386.7980529387405), (48, 7493.843794037199), (64, 13290.360727610732)]
# --- tree: this session's exact orbit route ----------------------------------
M = json.load(open(f'{ROOT}/families/graphs/tree/results/shape_lumped_merged.json'))['rows']
tre = {}
for r in M:
    if r['sector'] != 'mixed' or not r['T_reach_max_over_single_zero_sites']:
        continue
    tre[r['n']] = (r['T_reach_max_over_single_zero_sites'], r['complete'])
TREE_X = sorted((n, v) for n, (v, ok) in tre.items() if ok)
TREE_P = sorted((n, v) for n, (v, ok) in tre.items() if not ok)

fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.6))


def series(ax, pts, key, transform, **kw):
    x = np.array([p[0] for p in pts], float)
    y = np.array([p[1] for p in pts], float)
    ax.plot(x, transform(x, y), color=C[key], **kw)


for ax, tf, ylab, title in (
        (axes[0], lambda x, y: y, r'$T_{\rm reach}(\epsilon=10^{-3})$  [layers]',
         'the depth itself'),
        (axes[1], lambda x, y: y/x, r'$T_{\rm reach}/n$  [gates per site]',
         r'divided by $n$: the growth class')):
    series(ax, PATH_X, 'path', tf, lw=1.9, marker='o', ms=4.0, zorder=4)
    series(ax, PATH_M, 'path', tf, lw=1.4, ls='--', marker='o', ms=3.2,
           mfc='white', alpha=.9, zorder=3)
    series(ax, TREE_X, 'tree', tf, lw=1.9, marker='s', ms=3.6, zorder=4)
    if TREE_P:
        series(ax, [TREE_X[-1]] + TREE_P, 'tree', tf, lw=1.4, ls=':',
               marker='s', ms=4.2, mfc='white', zorder=3)
    series(ax, STAR, 'star', tf, lw=1.9, marker='^', ms=4.0, zorder=4)
    ax.set_xscale('log')
    ax.set_xlabel('$n$  (sites)')
    ax.set_ylabel(ylab)
    ax.set_title(title, fontsize=10, color=INK)
    ax.grid(True, which='major', alpha=MAJOR, lw=.6)
    ax.grid(True, which='minor', alpha=MINOR, lw=.4)
    ax.set_xticks([4, 6, 8, 12, 16, 24, 32, 48, 64])
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_formatter(NullFormatter())

axes[0].set_yscale('log')
axes[0].yaxis.set_major_locator(LogLocator(base=10))
axes[0].yaxis.set_minor_formatter(NullFormatter())

# the growth-class fits, drawn UNDER the data over the range each was fitted on
gx = np.linspace(6, 33, 60)
axes[1].plot(gx, 8.898*np.log2(gx) - 3.773, color=C['tree'], lw=2.6, ls='-',
             alpha=.22, zorder=1)
sx = np.array([p[0] for p in STAR], float)
sy = np.array([p[1] for p in STAR])/sx
cs = np.polyfit(np.log2(sx), sy, 1)
sres = np.abs(sy - np.polyval(cs, np.log2(sx))).max()
gx2 = np.linspace(6, 40, 60)
axes[1].plot(gx2, np.polyval(cs, np.log2(gx2)), color=C['star'], lw=2.6, ls='-',
             alpha=.22, zorder=1)

# power-law guides on the left panel: the three families land near n^1, n^1.5, n^2
for pw, yat, lab in ((1.0, 62.0, r'$\propto n$'), (2.0, 165.0, r'$\propto n^2$')):
    gl = np.linspace(4.2, 70, 30)
    axes[0].plot(gl, yat*(gl/6.0)**pw, color=INK, lw=.8, ls=(0, (1, 3)), alpha=.55,
                 zorder=1)
    axes[0].annotate(lab, xy=(58, yat*(58/6.0)**pw), fontsize=8.5, color=INK,
                     alpha=.75, va='center', ha='left')

# keep the right panel on the star/tree story; the path model leaves the frame
axes[1].set_ylim(8, 60)
axes[1].annotate(r'$T/n\ \propto\ n$  (i.e. $T\sim n^2$)' + '\n'
                 + r'off-scale: 105 at $n{=}32$, 208 at $n{=}64$',
                 xy=(15.6, 56.6), xytext=(23.0, 51.0), fontsize=8.2, color=C['path'],
                 ha='left', va='top',
                 arrowprops=dict(arrowstyle='->', color=C['path'], lw=.9, alpha=.8))
axes[1].annotate(r'tree:  $T/n = 8.90\,\log_2 n - 3.77$' + '\n'
                 + r'(band-end fit, max resid 0.24)',
                 xy=(30.0, 40.1), xytext=(33.0, 30.0), fontsize=8.2, color=C['tree'],
                 ha='left', va='center',
                 arrowprops=dict(arrowstyle='->', color=C['tree'], lw=.9, alpha=.8))
axes[1].annotate(rf'star:  $T/n = {cs[0]:.2f}\,\log_2 n + {cs[1]:.2f}$' + '\n'
                 + rf'(max resid {sres:.2f})',
                 xy=(34.0, 15.8), xytext=(17.0, 10.4), fontsize=8.2, color=C['star'],
                 ha='left', va='center',
                 arrowprops=dict(arrowstyle='->', color=C['star'], lw=.9, alpha=.8))

axes[0].legend(handles=[
    Line2D([], [], color=C['path'], lw=1.9, marker='o', ms=4,
           label=r'path — diameter $n-1$'),
    Line2D([], [], color=C['tree'], lw=1.9, marker='s', ms=3.6,
           label=r'binary tree — diameter $\sim 2\log_2 n$'),
    Line2D([], [], color=C['star'], lw=1.9, marker='^', ms=4,
           label='star — diameter 2'),
    Line2D([], [], color=INK, lw=1.4, ls='--', marker='o', ms=3.2, mfc='white',
           label='path: rank-2 model, over-predicts'),
    Line2D([], [], color=INK, lw=1.4, ls=':', marker='s', ms=4.2, mfc='white',
           label='tree: float32, partial site sweep'),
], fontsize=8.2, loc='upper left', framealpha=.92)

fig.suptitle(r'$\mathrm{additive\_strong}$ depth vs $n$ — three tree families, '
             r'$q=2$, edge-averaged layers, $\epsilon=10^{-3}$',
             fontsize=10.5, y=.99)
fig.tight_layout(rect=(0, 0, 1, .95))
fig.savefig(f'{ROOT}/figures/tree_vs_star_vs_path.png', dpi=170)
print('star  T/n fit:  %.3f log2 n %+.3f   max resid %.3f' % (cs[0], cs[1], sres))
print('exact n available: star %s, path %s, tree %d..%d (+%d partial)'
      % ([p[0] for p in STAR][:3] + ['...'], [p[0] for p in PATH_X],
         TREE_X[0][0], TREE_X[-1][0], len(TREE_P)))
for n in (6, 8, 10, 12, 14):
    s = dict(STAR)[n]; p = dict(PATH_X)[n]; t = dict(TREE_X)[n]
    print(f'  n={n:2d}  star {s:8.3f}   tree {t:8.3f}   path {p:8.3f}'
          f'   (path/tree {p/t:.2f}, tree/star {t/s:.2f})')
print('wrote figures/tree_vs_star_vs_path.png')
