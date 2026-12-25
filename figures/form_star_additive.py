"""ONE figure for ONE written-out formula: the star's `additive_weak` (and, by
the k=2 identity, `measurable_weak`) amplitude,

    eps_a(T) -> sqrt(2 c_lead n / pi) lam_1^T,
    c_lead = (1/s)((q-1)/q)^{2/q^2},   s = (q-1)/(q+1),

derived in theory.tex 4.4 from the dominant eigenvector: |u_1(b*)| ->
sqrt(c_lead n) and E_pi[(u_1)^+] -> 1/sqrt(2 pi).  Nothing is fitted.

TOP PANEL -- the amplitude, in the scaling that makes the form a horizontal
line: the plateau of eps_a(T) lam_1^-T divided by sqrt(n), against
sqrt(2 c_lead/pi).  Four q, because the two q=2 decimals this family was once
caught on (PATTERN.md 2.5b) are exactly what a single-q plot would restate: the
prefactor moves 1.162 -> 0.969 across q = 2..5 and a q-blind constant cannot
follow it.

BOTTOM PANEL -- the same form read as a depth, against data recorded BEFORE the
form existed: results/phase1*.json's additive_weak@eps at q = 2, n = 6..448,
plotted as measured/predicted so the form is the line at 1.  It converges from
BELOW, which is the sign a leading-order form should have here (the neglected
O(n^-2) gap shift runs the prediction long).

Data: results/additive.json (D_amplitude, I_recorded).  No re-run required.
"""
import os
import json

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
add = json.load(open(f'{ROOT}/families/graphs/star/results/additive.json'))
CF = add['closed_forms']

cols = {2: '#1f4e79', 3: '#c00000', 4: '#2e7d32', 5: '#7b3fa0'}
fig, axes = plt.subplots(2, 1, figsize=(7.6, 6.6))

ax = axes[0]
for q in (2, 3, 4, 5):
    rows = [r for r in add['D_amplitude'] if r['q'] == q]
    ns = np.array([r['n'] for r in rows], float)
    val = np.array([r['plateau_over_sqrt_n'] for r in rows])
    form = CF[str(q)]['prefactor']
    ax.axhline(form, color=cols[q], lw=1.2, ls='--', alpha=.85, zorder=1)
    ax.plot(ns, val, 'o-', color=cols[q], ms=5, lw=1.2, zorder=3,
            label=fr'$q={q}$:  form $={form:.6f}$,  exact within '
                  fr'{abs(val[-1]-form)/form*100:.2f}%')
ax.set_xscale('log')
ax.set_xticks([16, 32, 64, 128, 256, 448])
ax.set_xticklabels(['16', '32', '64', '128', '256', '448'])
ax.minorticks_off()
ax.set_ylabel(r'$\varepsilon_a(T)\,\lambda_1^{-T}/\sqrt{n}$')
ax.set_xlabel('$n$')
ax.set_title(r'$\varepsilon_a(T)\ \to\ \sqrt{2c_{\rm lead}n/\pi}\ \lambda_1^{T}$'
             '   (amplitude; plateau over 6--11 relaxation times)',
             fontsize=10.5, pad=4)
ax.legend(fontsize=8.5, loc='center right', framealpha=.95)
ax.grid(alpha=.25)

ax = axes[1]
rows = [r for r in add['I_recorded'] if 'ratio@0.01' in r]

# Full max over all rows, exact float64 (results/weak_reach/n*_full_q2.json),
# replaces the recorded values at the same n (they agree to ~1e-13) and adds
# sizes the recorded runs lacked.  The form is the one printed in the title.
import glob, math
_q = 2
_c = (1 / ((_q - 1) / (_q + 1))) * ((_q - 1) / _q) ** (2 / _q ** 2)
_lam_n = lambda n: n / (1 - _q ** -2)
_form = lambda n, e: _lam_n(n) * (math.log(1 / e) + .5 * math.log(n) + .5 * math.log(2 * _c / math.pi))
_by = {r['n']: r for r in rows}
for f in glob.glob(f'{ROOT}/families/graphs/star/results/weak_reach/n*_full_q2.json'):
    w = json.load(open(f))
    _by[w['n']] = {**_by.get(w['n'], {}), 'n': w['n'], 'h_set': 'all',
                   **{f'ratio@{e:g}': w[f'additive_weak@{e:g}'] / _form(w['n'], e)
                      for e in (0.1, 0.01, 0.001)}}
rows = [_by[n] for n in sorted(_by)]
ns = np.array([r['n'] for r in rows], float)
for eps, mk in ((0.1, 's'), (0.01, 'o'), (0.001, '^')):
    y = np.array([r[f'ratio@{eps:g}'] for r in rows])
    ax.plot(ns, y, mk + '-', ms=4.5, lw=1.1,
            label=fr'$\varepsilon=10^{{{int(np.log10(eps))}}}$:  '
                  fr'{y[-1]:.4f} at $n=448$')
ax.axhline(1.0, color='k', lw=1.2, ls='--', alpha=.8)
ax.set_xscale('log')
ax.set_xticks([6, 12, 24, 48, 96, 192, 448])
ax.set_xticklabels(['6', '12', '24', '48', '96', '192', '448'])
ax.minorticks_off()
ax.set_ylabel('measured / derived')
ax.set_xlabel('$n$')
ax.set_title(r'$T_a(\varepsilon)\ \to\ \frac{n}{1-q^{-2}}'
             r'[\ln\frac{1}{\varepsilon}+\frac{1}{2}\ln n'
             r'+\frac{1}{2}\ln\frac{2c_{\rm lead}}{\pi}]$'
             '   (depth to reach; $q=2$)', fontsize=10.5, pad=4)
ax.text(0.30, 0.20, 'exact. $n\\geq64$: full max over\nall rows (weak_reach, float64);\nsmaller $n$: earlier recorded runs',
        transform=ax.transAxes, fontsize=8, color='#5a5a5a')
ax.legend(fontsize=9, loc='lower right', framealpha=.95)
ax.grid(alpha=.25)

fig.suptitle('Exact against the derived form: additive_weak (= measurable_weak '
             'at $k=2$)\nmarkers = exact   |   dashed = the form, nothing '
             'fitted   |   graphs/star, same-sign', fontsize=10.5)
fig.tight_layout(rect=[0, 0, 1, 0.93])
os.makedirs(f'{ROOT}/families/graphs/star/figures', exist_ok=True)
fig.savefig(f'{ROOT}/families/graphs/star/figures/form_star_additive.png', dpi=170)

for q in (2, 3, 4, 5):
    r = [x for x in add['D_amplitude'] if x['q'] == q][-1]
    print(f"q={q} n={r['n']}: plateau/sqrt(n)={r['plateau_over_sqrt_n']:.6f} "
          f"form={r['form']:.6f} rel={r['rel_err']:+.2e}")
print('depth ratio at n=448:',
      {f'{e:g}': round(rows[-1][f'ratio@{e:g}'], 5)
       for e in (0.1, 0.01, 0.001)})
