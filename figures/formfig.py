""" Writes families/graphs/star/figures/form_star_gap.png: the exact
`-n ln lambda_1` of graphs/star (same-sign, q = 2, 3) against the asymptotic
value `1 - q^-2`.  Reads families/graphs/star/results/amplitude.json.  The output
path is relative to figures/, so run it from that directory. """
import os
import json, math, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
J=os.path.join(ROOT, 'families/graphs/star/results/amplitude.json')
d=json.load(open(J))
cols={2:'#1f4e79',3:'#c00000'}
fig,ax=plt.subplots(figsize=(7.4,4.7))
for q in (2,3):
    rows=d[f'q{q}']
    ns=np.array([r['n'] for r in rows],float)
    lam=np.array([r['anti']['lambda_1'] for r in rows])
    y=-ns*np.log(lam)                      # the depth-meaningful normalisation
    cf=1-q**-2.0
    ax.axhline(cf,color=cols[q],lw=1.3,ls='--',alpha=.8)
    ax.plot(ns,y,'o-',color=cols[q],ms=6,lw=1.4,
            label=f'$q={q}$ ({len(ns)} pts):  form $={cf:.4g}$,  exact within {abs(y[-1]-cf)/cf*100:.2f}%')
ax.set_xscale('log'); ax.set_xticks([16,32,64,128,256,448])
ax.set_xticklabels(['16','32','64','128','256','448']); ax.minorticks_off()
ax.set_xlabel('$n$'); ax.set_ylabel(r'$-n\ln\lambda_1$')
ax.set_title('Exact against the asymptotic form:   '
             r'$1-\lambda_1=(1-q^{-2})/n+O(n^{-2})$'+'\n'
             'circles = exact eigensolve   |   dashed = the form   |   graphs/star, same-sign',
             fontsize=10.5)
ax.legend(fontsize=9,loc='upper right',framealpha=.95); ax.grid(alpha=.25)
os.makedirs('../families/graphs/star/figures', exist_ok=True)
fig.tight_layout(); fig.savefig('../families/graphs/star/figures/form_star_gap.png',dpi=170)
for q in (2,3):
    rows=d[f'q{q}']; ns=np.array([r['n'] for r in rows],float)
    lam=np.array([r['anti']['lambda_1'] for r in rows]); cf=1-q**-2.0
    print(f'q={q}  -n ln lam: {-ns[-1]*math.log(lam[-1]):.6f}   n(1-lam): {ns[-1]*(1-lam[-1]):.6f}   form {cf}')
