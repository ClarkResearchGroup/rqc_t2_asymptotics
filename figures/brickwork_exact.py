"""Brickwork depth-to-reach at fixed eps from the EXACT compressed data, all five
notions, open and periodic.  Also the loader the two `tn_brickwork*.py` figures
use for the exact curves.

    python figures/brickwork_exact.py

Routes (all float64, q=2, depths in LAYERS):
  * exact, max over ALL 2^n labels: `families/brickwork/exact_results/compressed/
    merged_{cell}_n{N}_{same,mixed}.json` (compressed 2^(n/2) pair-label route).
    same sector -> weak notions, mixed sector -> strong notions (odd depth only,
    interpolated within the odd subsequence).  additive = measurable (prop:meas).
  * exact, single label: `single_{cell}_n{N}.json`.  anticoncentration = diag of
    label 0.  For the ring label 0 is the leader, so this is also relative_weak.
    Open relative_weak is NOT drawn from it (two labels only, not the max).
  * approximate: matrix-product route, class-reduced (`results/tn_classes.json`,
    rtol 1e-11, n <= 14).
New merged/single files are picked up by globbing; rerun to refresh.
"""
import glob
import json
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, f'{ROOT}/figures')
from shared.solvers import depth_to_reach                           # noqa: E402
import figstyle as FS                                               # noqa: E402

D = f'{ROOT}/families/brickwork/exact_results/compressed'
CELLDIR = {'open': 'open_boundary', 'periodic': 'periodic_boundary'}

#: notion -> (sector, quantity, odd depth only)
NOTIONS = {'additive_weak': ('same', 'additive', False),
           'relative_weak': ('same', 'relative', False),
           'additive_strong': ('mixed', 'additive', True),
           'relative_strong': ('mixed', 'relative', True)}
COL = {'anticoncentration': '#7b3fa0', 'relative_weak': '#1f4e79',
       'additive_weak': '#2e7d32', 'relative_strong': '#c07000',
       'additive_strong': '#c00000'}
STRONG = ('relative_strong', 'additive_strong')


def eps_key(eps):
    return str(float(eps))


def reach_exact(cell, eps):
    """{notion: (ns, T_reach)} from every merged file present (all labels)."""
    out = {k: ([], []) for k in NOTIONS}
    for f in sorted(glob.glob(f'{D}/merged_{cell}_n*_*.json')):
        n, sec = re.search(r'_n(\d+)_(same|mixed)\.json', f).groups()
        c = json.load(open(f))['curve']
        T = np.array([r['T'] for r in c], float)
        for k, (s, quant, odd) in NOTIONS.items():
            if s != sec:
                continue
            E = np.array([r[quant] for r in c], float)
            if odd:
                m = T % 2 == 1
                t = depth_to_reach(T[m], E[m], eps)
            else:
                t = depth_to_reach(T, E, eps)
            if t is not None:
                out[k][0].append(int(n)); out[k][1].append(t)
    res = {}
    for k, (ns, v) in out.items():
        o = np.argsort(ns)
        res[k] = (np.array(ns, float)[o], np.array(v, float)[o])
    return res


def reach_single(cell, eps):
    """{notion: (ns, T_reach)} from the single-label files: anticoncentration
    (label-0 diagonal); relative_weak too on the ring, where label 0 is the leader."""
    out = {'anticoncentration': ([], []), 'relative_weak': ([], [])}
    for f in sorted(glob.glob(f'{D}/single_{cell}_n*.json')):
        s = json.load(open(f))
        c = s['curve']
        T = np.array([r['T'] for r in c], float)
        t = depth_to_reach(T, np.array([r['diag0'] for r in c], float), eps)
        if t is not None:
            out['anticoncentration'][0].append(s['n']); out['anticoncentration'][1].append(t)
        if cell == 'periodic':
            t = depth_to_reach(T, np.array([r['relative'][0] for r in c], float), eps)
            if t is not None:
                out['relative_weak'][0].append(s['n']); out['relative_weak'][1].append(t)
    return {k: (np.array(ns, float), np.array(v, float)) for k, (ns, v) in out.items()}


def reach_tn(cell, eps):
    """{notion: (ns, T_reach)} from the class-reduced matrix-product route (approximate)."""
    rec = json.load(open(f'{ROOT}/families/brickwork/{CELLDIR[cell]}/results/tn_classes.json'))
    ns = np.array([r['n'] for r in rec['reach']], float)
    res = {}
    for k in list(NOTIONS) + ['anticoncentration']:
        v = np.array([r.get(f'T_{eps_key(eps)}_{k}') if r.get(f'T_{eps_key(eps)}_{k}') is not None
                      else np.nan for r in rec['reach']], float)
        res[k] = (ns, v)
    return res


if __name__ == '__main__':
    EPS = 1e-3
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.8), sharey=True)
    for ax, cell in zip(axes, ('open', 'periodic')):
        ex, sg, tn = reach_exact(cell, EPS), reach_single(cell, EPS), reach_tn(cell, EPS)
        for k in sorted(COL, key=lambda k: k == 'anticoncentration'):
            hollow = k in STRONG
            kw = dict(color=COL[k], mfc='none' if hollow else COL[k])
            if k in tn:
                ax.plot(*tn[k], 'x', ms=5, mew=1.1, color=COL[k], alpha=.55, ls='none')
            if k in ex:
                ax.plot(*ex[k], 'o', ms=4.5, ls='none', **kw)
            if k in sg and len(sg[k][0]):
                ax.plot(*sg[k], '^', ms=5 if k == 'anticoncentration' else 9, ls='none', **kw)
        FS.logticks(ax, [6, 8, 12, 16, 24, 32, 48])
        ax.set_xlim(5, 62)
        ax.set_xlabel('$n$')
        FS.grid(ax)
    axes[0].set_ylabel(r'$T_{\rm reach}(\varepsilon=10^{-3})$   (layers)')
    FS.legend(axes[0],
              [Patch(facecolor=COL['anticoncentration'], label='anticoncentration'),
               Patch(facecolor=COL['relative_weak'], label='relative error, weak'),
               Patch(facecolor=COL['relative_strong'], label='relative error, strong'),
               Patch(facecolor=COL['additive_weak'], label='additive = measurable, weak'),
               Patch(facecolor=COL['additive_strong'], label='additive = measurable, strong')],
              loc='upper left')
    axes[1].legend(handles=[
        Line2D([], [], color='k', marker='o', ls='none', ms=4.5, label='exact, max over all labels'),
        Line2D([], [], color='k', marker='^', ls='none', ms=6, label='exact, single label (ring: anticoncentration = relative weak)'),
        Line2D([], [], color='k', marker='x', ls='none', ms=5, alpha=.55,
               label='approximate: matrix-product route'),
        Line2D([], [], color='k', marker='o', mfc='none', ls='none', ms=4.5,
               label='hollow = strong (odd depth)')],
        fontsize=8.5, loc='upper left', framealpha=.95)
    fig.tight_layout()
    out = f'{ROOT}/families/brickwork/figures/brickwork_exact.png'
    os.makedirs(os.path.dirname(out) or '.', exist_ok=True)
    fig.savefig(out, dpi=170)
    print('wrote', out)
