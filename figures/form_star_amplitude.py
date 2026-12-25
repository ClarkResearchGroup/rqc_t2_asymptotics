"""ONE figure for ONE written-out formula: the star's two boxed amplitude
constants,

    A_anticonc / n  ->  s ((q+1)/q)^{2/q^2},
    A_rel.weak  / n  ->  (1/s)((q-1)/q)^{2/q^2},        s = (q-1)/(q+1),

which are the two constants that moved [F] -> [D] when the dominant eigenvector
was derived.  A/n is ALREADY the scaling that makes the form a horizontal line,
so the y-axis reads the boxed quantity directly (log scale, because the two
constants differ by a factor 5).

Two q, not four: q = 2 carries 11 sizes and is the primary curve; q = 3 is on
the plot because these constants are the case where a q = 2 decimal was right
for the wrong reason (PATTERN.md 2.5b), so ONE q would restate the coincidence
the derivation retired.  q = 4, 5 are a verification step and live in
theory.tex's numbers.

Data: q = 2 from results/amplitude.json (11 sizes, n = 16..448, the direct
amplitude route); q = 3 from results/eigenvector.json D_pointwise (6 sizes,
n = 16..448).  The two routes agree where they overlap -- both give
A_anti/n = 0.533271 at q = 3, n = 256.
"""
import os
import json

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f'{ROOT}/families/graphs/star/results'

amp = json.load(open(f'{RES}/amplitude.json'))
eig = json.load(open(f'{RES}/eigenvector.json'))
CF = eig['closed_forms']                       # c_anti, c_leader, per q

series = {}
rows = amp['q2']
series[2] = (np.array([r['n'] for r in rows], float),
             np.array([r['anti']['A_E'] / r['n'] for r in rows]),
             np.array([r['leader']['A_E'] / r['n'] for r in rows]),
             'results/amplitude.json')
d3 = [r for r in eig['D_pointwise'] if r['q'] == 3]
series[3] = (np.array([r['n'] for r in d3], float),
             np.array([r['anti_A_over_n'] for r in d3]),
             np.array([r['leader_A_over_n'] for r in d3]),
             'results/eigenvector.json')

cols = {2: '#1f4e79', 3: '#c00000'}
fig, axes = plt.subplots(2, 1, figsize=(7.6, 6.4), sharex=True)

panels = (
    (axes[0], 1, 's', r'A_{\rm rel.weak}/n', 'c_leader',
     r'$A_{\rm rel.weak}/n\ \to\ s^{-1}\,((q-1)/q)^{2/q^2}$'),
    (axes[1], 0, 'o', r'A_{\rm anticonc}/n', 'c_anti',
     r'$A_{\rm anticonc}/n\ \to\ s\,((q+1)/q)^{2/q^2}$'),
)
for ax, idx, mk, nm, key, sub in panels:
    for q, (ns, a_anti, a_lead, _src) in series.items():
        val = (a_anti, a_lead)[idx]
        cf = CF[str(q)][key]
        ax.axhline(cf, color=cols[q], lw=1.3, ls='--', alpha=.85, zorder=1)
        ax.plot(ns, val, mk + '-', color=cols[q], ms=5.5, lw=1.3, zorder=3,
                mew=1.4,
                label=fr'$q={q}$ ({len(ns)} pts):  form $={cf:.6g}$,  '
                      fr'exact within {abs(val[-1]-cf)/cf*100:.2f}%')
    ax.set_ylabel(f'${nm}$')
    ax.set_title(sub, fontsize=10.5, pad=4)
    ax.legend(fontsize=9, loc='center right', framealpha=.95)
    ax.grid(alpha=.25)

axes[1].set_xscale('log')
axes[1].set_xticks([16, 32, 64, 128, 256, 448])
axes[1].set_xticklabels(['16', '32', '64', '128', '256', '448'])
axes[1].minorticks_off()
axes[1].set_xlabel('$n$')
fig.suptitle('Exact against the asymptotic form: the two amplitude constants\n'
             'markers = exact amplitudes   |   dashed = the form   |   '
             'graphs/star, same-sign', fontsize=10.5)
fig.tight_layout(rect=[0, 0, 1, 0.94])
os.makedirs(f'{ROOT}/families/graphs/star/figures', exist_ok=True)
fig.savefig(f'{ROOT}/families/graphs/star/figures/form_star_amplitude.png', dpi=170)

for q, (ns, a_anti, a_lead, src) in series.items():
    print(f'q={q} ({src}): n={ns[-1]:.0f}  anti {a_anti[-1]:.6f} vs '
          f"{CF[str(q)]['c_anti']:.6f}  rel {abs(a_anti[-1]-CF[str(q)]['c_anti'])/CF[str(q)]['c_anti']:.3e}"
          f"   leader {a_lead[-1]:.6f} vs {CF[str(q)]['c_leader']:.6f}  "
          f"rel {abs(a_lead[-1]-CF[str(q)]['c_leader'])/CF[str(q)]['c_leader']:.3e}")
