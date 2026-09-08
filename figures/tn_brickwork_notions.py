"""Seven of the nine notions, both brickwork cells, from the `2^(n/2)`
label-class reduction — and the two things a plot is needed to judge.

This is the figure the status chart's `plots` row is about, and the chart's own
invariant is why it exists: *a data cell may be green only if that family's
plots cell is green, because whether a sequence has converged to a clean
asymptotic form is a judgement made FROM a plot.* Before this, the brickwork
`data` block was entirely red — the numbers existed and nobody had looked at
them.

TOP — depth-to-reach at `eps = 1e-4`, per notion, per cell. Every point is an
EXACT maximum over all `2^n` labels (`tn_curves.max_over_classes`; the row
functional is exactly a class function, so `2^(n/2)` representatives suffice).
The four strong notions exist at ODD depth only — `A1` is false at even
brickwork depth — so they are interpolated within the odd subsequence, and that
is what the open circles mark.

MIDDLE — which notions MERGE, which is the whole content of the summary table's
five rows against nine notions. Ratios to `relative_weak`, so a merge is a
horizontal line at 1. The ring's `anticoncentration = relative_weak` exactly
(its leader IS the all-zeros label); the chain's does not, and the gap is the
dominant-label question made visible.

BOTTOM — the diagonal collapse, `max_{b,a} = max_b diag(b)`, CHECKED rather than
assumed. It is one of the two unproved claims the single-label route to `n = 256`
rests on, and it was `[V]` only to `n = 12`. The line is the relative gap
between the exact `relative_weak` and the max of the diagonal over all `2^n`
labels; it sits at the truncation floor, which is what "holds exactly" looks
like when the route carrying it is truncated.

Data: both cells' `results/tn_classes.json`. No re-run required.
"""
import json

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = '/Users/danielbelkin/vibecoding/rqc_t2_asymptotics'
CELLS = [('open', f'{ROOT}/families/brickwork/open_boundary/results/'
                  'tn_classes.json', '#1f4e79', 'o'),
         ('periodic', f'{ROOT}/families/brickwork/periodic_boundary/results/'
                      'tn_classes.json', '#c00000', 's')]
D = {name: (json.load(open(path)), col, mk) for name, path, col, mk in CELLS}

WEAK = ('anticoncentration', 'relative_weak', 'additive_weak')
STRONG = ('relative_strong', 'additive_strong')
COL = {'anticoncentration': '#7b3fa0', 'relative_weak': '#1f4e79',
       'additive_weak': '#2e7d32', 'relative_strong': '#c07000',
       'additive_strong': '#c00000'}
EPS = '0.0001'

fig, axes = plt.subplots(3, 1, figsize=(7.8, 10.6))


def reach(rec, key):
    ns = np.array([r['n'] for r in rec['reach']], float)
    v = np.array([r.get(key) if r.get(key) is not None else np.nan
                  for r in rec['reach']], float)
    return ns, v


# ------------------------------------------------------------------ top
ax = axes[0]
for name, (rec, col, mk) in D.items():
    ls = '-' if name == 'open' else '--'
    for notion in WEAK + STRONG:
        ns, v = reach(rec, f'T_{EPS}_{notion}')
        if np.all(np.isnan(v)):
            continue
        strong = notion in STRONG
        ax.plot(ns, v, mk + ls, color=COL[notion], ms=4.5 if not strong else 5,
                lw=1.1, mfc='none' if strong else COL[notion], alpha=.9,
                label=(f'{notion}' if name == 'open' else None))
ax.set_xscale('log')
ax.set_xticks([6, 8, 10, 12, 14, 16])
ax.set_xticklabels(['6', '8', '10', '12', '14', '16'])
ax.minorticks_off()
ax.set_xlabel('$n$')
ax.set_ylabel(r'depth to reach $\varepsilon=10^{-4}$, LAYERS')
ax.set_title('Seven notions, exact maxima over all $2^n$ labels\n'
             'solid = open, dashed = periodic; hollow = strong (odd depth only,'
             ' $A1$ false at even)', fontsize=10)
ax.grid(alpha=.25)
ax.legend(fontsize=7.5, loc='upper left', ncol=2)

# --------------------------------------------------------------- middle
ax = axes[1]
for name, (rec, col, mk) in D.items():
    ls = '-' if name == 'open' else '--'
    ns, base = reach(rec, f'T_{EPS}_relative_weak')
    for notion in ('anticoncentration', 'additive_weak', 'relative_strong',
                   'additive_strong'):
        _, v = reach(rec, f'T_{EPS}_{notion}')
        if np.all(np.isnan(v)):
            continue
        ax.plot(ns, v/base, mk + ls, color=COL[notion], ms=4, lw=1.1,
                mfc='none' if notion in STRONG else COL[notion], alpha=.9,
                label=(f'{notion} / relative_weak' if name == 'open' else None))
ax.axhline(1.0, color='0.3', lw=1.0)
ax.set_xscale('log')
ax.set_xticks([6, 8, 10, 12, 14, 16])
ax.set_xticklabels(['6', '8', '10', '12', '14', '16'])
ax.minorticks_off()
ax.set_xlabel('$n$')
ax.set_ylabel('depth ratio to $\\mathrm{relative\\_weak}$')
ax.set_title('Which notions merge: a merge is the line at 1', fontsize=10)
ax.grid(alpha=.25)
ax.legend(fontsize=7.5, loc='best', ncol=2)

# --------------------------------------------------------------- bottom
ax = axes[2]
for name, (rec, col, mk) in D.items():
    ns = np.array([r['n'] for r in rec['reach']], float)
    g = np.array([r['diagonal_collapse_max_rel_gap'] for r in rec['reach']],
                 float)
    ax.plot(ns, g, mk + '-', color=col, ms=5, lw=1.2,
            label=f'{name}: $|$relative_weak $-\\max_b|$diag$||$ / relative_weak')
ax.axhline(1e-11, color='0.6', ls=':', lw=1.0)
ax.text(6.1, 1.3e-11, 'truncation floor of this route ($rtol=10^{-11}$)',
        fontsize=7.5, color='0.4')
ax.set_xscale('log')
ax.set_yscale('log')
ax.set_xticks([6, 8, 10, 12, 14, 16])
ax.set_xticklabels(['6', '8', '10', '12', '14', '16'])
ax.minorticks_off()
ax.set_xlabel('$n$')
ax.set_ylabel('relative gap')
ax.set_title('The diagonal collapse, CHECKED not assumed — it was $[V]$ only '
             'to $n=12$', fontsize=10)
ax.grid(alpha=.25, which='both')
ax.legend(fontsize=7.5, loc='upper left')

fig.tight_layout()
out = f'{ROOT}/families/brickwork/figures/tn_brickwork_notions.png'
fig.savefig(out, dpi=170)
print('wrote', out)
