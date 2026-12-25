"""ONE figure for ONE written-out formula: the star's boxed depth gap

    T_2design(eps) - T_anticoncentration(eps)  ->  2 n ln((q+1)/(q-1)).

Convention (figures/formfig.py is the template): plot the quantity SCALED so
the asymptotic form is a HORIZONTAL LINE and the correction shows as the
approach.  Here that scaling is gap/n, and the form is 2 ln((q+1)/(q-1)).

The three eps curves are the second thing the box asserts -- that the gap is
eps-INDEPENDENT.  They are plotted together for that reason and not for
decoration: they visibly separate at small n (the parity-block drift of the
subsection's own T_cross) and coincide over the [F] range
n = 68..448, where T_cross ~ 2^68 and the drift is zero in float64.

q = 2 only: no per-n series at q = 3, 4 exists in results/ (qdep.json stores
gap/n at n = 128, 256 alone, two points, plus the Richardson value).  Varying q
is a verification step and lives in theory.tex's numbers, not in this picture.

Data: results/phase1.json (n = 6..60, full max over all leaf weights) +
      results/phase1_large.json + results/phase1_xl.json (n = 68..448, max over
      the documented h subset, recorded as h_set in every row).
"""
import os
import json
import math

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f'{ROOT}/families/graphs/star/results'

rows = []
for f in ('phase1', 'phase1_large', 'phase1_xl'):
    rows += json.load(open(f'{RES}/{f}.json'))
rows = sorted((r for r in rows if r['n'] >= 16), key=lambda r: r['n'])

# Full max over ALL rows (not the h subset), weak notions, exact float64:
# results/weak_reach/n*_full_q2.json.  These replace the subset-max rows at the
# same n (they agree to ~1e-13) and add sizes the older runs lacked; n=68 is
# the only size left on the documented h subset.
import glob
_have = {r['n']: r for r in rows}
for f in glob.glob(f'{RES}/weak_reach/n*_full_q2.json'):
    w = json.load(open(f))
    _have[w['n']] = dict(n=w['n'], h_set='all',
                         **{k: w[k] for k in w if '@' in k and
                            k.split('@')[0] in ('relative_weak', 'anticoncentration')})
rows = sorted(_have.values(), key=lambda r: r['n'])
subset_only = [r for r in rows if r['n'] >= 68 and r.get('h_set') == 'subset']

q = 2
form = 2 * math.log((q + 1) / (q - 1))          # 2 ln 3 = 2.1972245773
ns = np.array([r['n'] for r in rows], float)

fig, ax = plt.subplots(figsize=(7.4, 4.7))
ax.axhline(form, color='#111111', lw=1.4, ls='--', alpha=.9, zorder=1)

styles = {'0.1': ('#9dc3e6', 'o'), '0.01': ('#1f4e79', 'o'), '0.001': ('#c00000', 'o')}
for eps, (col, mk) in styles.items():
    g = np.array([(r[f'relative_weak@{eps}'] - r[f'anticoncentration@{eps}']) / r['n']
                  for r in rows])
    ax.plot(ns, g, mk + '-', color=col, ms=4.5, lw=1.3, zorder=3,
            label=fr'$\varepsilon={float(eps):g}$ ({len(ns)} pts):  '
                  fr'form $={form:.4f}$,  exact within {abs(g[-1]-form)/form*100:.2f}%')

for eps, (col, mk) in styles.items():   # subset-only sizes: open, behind a filled dot
    ax.plot([r['n'] for r in subset_only],
            [(r[f'relative_weak@{eps}'] - r[f'anticoncentration@{eps}']) / r['n']
             for r in subset_only], 'o', mfc='white', mec=col, ms=7, mew=1.3, zorder=4)

# the [F] range the boxed claim carries, and the h_set boundary, are the same n
ax.axvline(68, color='#7f7f7f', ls=':', lw=1.3, zorder=2)
ax.annotate("$n\\geq68$: the claim's $[F]$ range.\nFull max over all rows for $n\\geq64$\n(open circle, $n=68$: documented $h$ subset only)",
            xy=(73, 1.90), fontsize=8.5, color='#5a5a5a', va='center')
ax.annotate('the three $\\varepsilon$ separate only here\n'
            '(parity-block drift below $T_{\\rm cross}$)',
            xy=(19.5, 1.755), xytext=(16.3, 2.10), fontsize=8.5, color='#5a5a5a',
            va='center', arrowprops=dict(arrowstyle='->', color='#5a5a5a', lw=1.0))

ax.set_xscale('log')
ax.set_xticks([16, 32, 64, 128, 256, 448])
ax.set_xticklabels(['16', '32', '64', '128', '256', '448'])
ax.minorticks_off()
ax.set_xlabel('$n$')
ax.set_ylabel(r'$[\,T_{\rm 2\text{-}design}(\varepsilon)-T_{\rm anticonc}(\varepsilon)\,]\,/\,n$')
ax.set_title('Exact against the asymptotic form:   '
             r'$T_{\rm 2\text{-}design}-T_{\rm anticonc}\to 2n\ln\frac{q+1}{q-1}$'
             '\ncircles = exact depth curves   |   dashed = the form   |   '
             'graphs/star, same-sign, $q=2$', fontsize=10.5)
ax.legend(fontsize=9, loc='lower right', framealpha=.95)
ax.grid(alpha=.25)
fig.tight_layout()
os.makedirs(f'{ROOT}/families/graphs/star/figures', exist_ok=True)
fig.savefig(f'{ROOT}/families/graphs/star/figures/form_star_depthgap.png', dpi=170)

for eps in styles:
    g = [(r[f'relative_weak@{eps}'] - r[f'anticoncentration@{eps}']) / r['n'] for r in rows]
    print(f'eps={eps:>6}  n=16 {g[0]:.5f}   n=448 {g[-1]:.5f}   '
          f'form {form:.6f}   rel err {abs(g[-1]-form)/form:.4e}')
