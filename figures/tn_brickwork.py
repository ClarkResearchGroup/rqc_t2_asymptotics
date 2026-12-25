"""The brickwork matrix-product route: the paper's figure, extended, and the
two things extending it shows.

TOP -- `plots/brickwork_nscaling.png` rebuilt and carried past its own endpoint.
Points are `eps_diag` at the entangled-boundaries label `[1 0 ... 0 1]` from
`families/brickwork/tn.py`; lines are the paper's closed form
`f(n,q,eps) = alpha (ln n - ln eps) + beta`
(Belkin, Allen, Clark, arXiv:2510.23726, the brickwork alpha and beta equations);
this compares it against data (`theory.tex` open question
4.  The dashed vertical line at `n = 50` is where the paper's figure stops.

MIDDLE -- the residual, which is the actual result and is not visible in the top
panel because it is under one layer everywhere.  The paper says the deviations
*"will shrink as eps -> 0 and n -> infinity"*.  **The first half is measured
true -- the curves are ordered by eps and the drift per ln n falls monotonically
from +0.237 at 1e-1 to +0.101 at 1e-6 -- and the second half is measured
false**: at every fixed eps the residual GROWS with n across the whole range.
The residual is positive, which is the sign a lower bound should have.

The zigzag below n ~ 14 is **the odd/even-n alternation, not noise**: the open
chain's odd half-layer has floor((n-1)/2) gates, so odd and even n are
structurally different circuits, and `f` is a smooth function of n that cannot
follow that.  It washes out once n is large enough for the one-gate difference
to stop mattering, which is exactly where the residual starts its clean climb.

BOTTOM -- why the ring stops where it does.  Depth-to-reach for both families (left
axis) against the peak MPS bond (right axis).  The chain's bond SATURATES at 37
and its cost is linear in n; the ring's does not, because an MPS cut of a ring
is two cuts of the physical system, and its cost is roughly the cube of that.
The same wrap bond is behind the exponent 4 rather than 2 in `lambda_1`, the
parity blocks not being isospectral, and the leader label -- four differences,
one cause.

Data: both families' `results/tn.json`.  No re-run required.

CAPTION (no titles, no floating text).  Colour = eps.  Crosses: APPROXIMATE,
matrix-product route (eps_diag at the entangled-boundaries label, rtol 1e-11,
n <= 256).  Dots: EXACT float64, relative-weak = max over ALL labels from the
compressed 2^(n/2) route (`exact_results/compressed/merged_*_same.json`,
open n = 18..36, periodic n = 18..40).  Lines: the paper's f.
TOP -- depth to reach, open chain.  MIDDLE -- |T - f| on a log axis (sign
changes at small n with the odd/even alternation); legend gives the drift of the TN residual per ln n.  BOTTOM --
depth to eps = 1e-6, both families (left axis; crosses/lines TN, dots exact), and
the TN route's peak MPS bond (right axis, dashed, approximate route only).
Exact files are globbed, so newly merged sizes appear on rerun.
"""
import os
import json
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import figstyle as FS                                              # noqa: E402
import brickwork_exact as BX                                       # noqa: E402
from families.brickwork import tn_curves as TC                     # noqa: E402

OPEN = json.load(open(f'{ROOT}/families/brickwork/open_boundary/results/tn.json'))
RING = json.load(open(f'{ROOT}/families/brickwork/periodic_boundary/results/tn.json'))

EPS = ('0.1', '0.01', '0.001', '0.0001', '1e-05', '1e-06')
COL = {'0.1': '#7b3fa0', '0.01': '#1f4e79', '0.001': '#2e7d32',
       '0.0001': '#c07000', '1e-05': '#c00000', '1e-06': '#444444'}
EXO = {e: BX.reach_exact('open', float(e))['relative_weak'] for e in EPS}
EXR = {e: BX.reach_exact('periodic', float(e))['relative_weak'] for e in EPS}


def series(rec, key):
    ns = np.array([r['n'] for r in rec['reach']], float)
    v = np.array([r.get(key, np.nan) if r.get(key) is not None else np.nan
                  for r in rec['reach']], float)
    return ns, v


fig, axes = plt.subplots(3, 1, figsize=(7.8, 10.4))
NMAX = max(r['n'] for r in OPEN['reach'])
TICKS = [t for t in (4, 6, 8, 12, 16, 24, 32, 50, 80, 128, 256) if t <= NMAX]

# ---------------------------------------------------------------- top
ax = axes[0]
grid = np.logspace(np.log10(4), np.log10(NMAX*1.1), 300)
for e in ('0.01', '0.0001', '1e-06'):
    ns, v = series(OPEN, f'T_{e}')
    ax.plot(grid, [TC.paper_depth(n, float(e), 2) for n in grid], '-',
            color=COL[e], lw=1.1, alpha=.85, zorder=1)
    ax.plot(ns, v, 'x', color=COL[e], ms=5, mew=1.1, alpha=.7, zorder=2)
    ax.plot(*EXO[e], 'o', color=COL[e], ms=4.5, zorder=3)
ax.axvline(50, color='0.25', ls='--', lw=1.0)
FS.logticks(ax, TICKS)
ax.set_xlim(3.6, NMAX*1.15)
ax.set_ylabel('depth to reach, in LAYERS')
ax.set_xlabel('$n$')
FS.grid(ax)
FS.legend(ax, [Patch(facecolor=COL[e], label=FS.eps_label(float(e)))
               for e in ('0.01', '0.0001', '1e-06')]
          + [FS.form_key("paper's $f(n,q,\\varepsilon)$"),
             Line2D([], [], color='k', marker='o', ls='none', ms=4.5,
                    label='exact, max over all labels'),
             Line2D([], [], color='k', marker='x', ls='none', ms=5, alpha=.7,
                    label='approximate: matrix-product route')],
          loc='upper left')
ax.set_ylim(top=135)

# -------------------------------------------------------------- middle
ax = axes[1]
for e in EPS:
    ns, T = series(OPEN, f'T_{e}')
    f = np.array([TC.paper_depth(n, float(e), 2) for n in ns])
    ax.plot(ns, np.abs(T - f), 'x', color=COL[e], ms=5, mew=1.1, alpha=.7)
    xn, xv = EXO[e]
    ax.plot(xn, np.abs(xv - np.array([TC.paper_depth(n, float(e), 2) for n in xn])),
            'o', color=COL[e], ms=4.5)
FS.logticks(ax, TICKS)
FS.logminor(ax, 'y')
ax.set_xlim(3.6, NMAX*1.15)
ax.set_ylabel(r'$|T - f|$  (layers)')
ax.set_xlabel('$n$')
FS.grid(ax)
FS.legend(ax, [Patch(facecolor=COL[e],
                     label=rf'{FS.eps_label(float(e))}: drift/$\ln n$ '
                           rf'$={OPEN["model_drift"][e]["slope_per_ln_n"]:+.3f}$')
               for e in EPS], loc='lower right')

# -------------------------------------------------------------- bottom
ax = axes[2]
for rec, ex, name, c, m in ((OPEN, EXO, 'open', '#1f4e79', 'o'),
                            (RING, EXR, 'periodic', '#c00000', 's')):
    ns, v = series(rec, 'T_1e-06')
    ax.plot(ns, v, 'x', color=c, ms=5, mew=1.1, alpha=.7)
    ax.plot(*ex['1e-06'], m, color=c, ms=4.5)
FS.logticks(ax, [t for t in (4, 8, 16, 32, 64, 128, 256) if t <= NMAX])
ax.set_xlim(3.6, NMAX*1.15)
ax.set_ylim(top=125)
ax.set_ylabel(r'depth to reach $\varepsilon=10^{-6}$, LAYERS')
ax.set_xlabel('$n$')
FS.grid(ax)
ax2 = ax.twinx()
for rec, c, m in ((OPEN, '#1f4e79', 'o'), (RING, '#c00000', 's')):
    ns = np.array([r['n'] for r in rec['reach']], float)
    bd = np.array([r['bond'] for r in rec['reach']], float)
    ax2.plot(ns, bd, m + '--', color=c, ms=3.5, lw=1.0, alpha=.45)
ax2.set_yscale('log')
ax2.set_ylabel('peak MPS bond (dashed, approximate route)')
ax.legend(handles=[
    Patch(facecolor='#1f4e79', label='open'), Patch(facecolor='#c00000', label='periodic'),
    Line2D([], [], color='k', marker='o', ls='none', ms=4.5, label='exact, max over all labels'),
    Line2D([], [], color='k', marker='x', ls='none', ms=5, alpha=.7,
           label='approximate: matrix-product route')],
    fontsize=8.5, loc='upper left', framealpha=.95)

fig.tight_layout()
out = f'{ROOT}/families/brickwork/open_boundary/figures/tn_brickwork.png'
os.makedirs(os.path.dirname(out) or '.', exist_ok=True)
fig.savefig(out, dpi=170)
print('wrote', out)
