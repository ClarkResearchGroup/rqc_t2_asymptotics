import json, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
J='/Users/danielbelkin/vibecoding/rqc_t2_asymptotics/families/graphs/star/results/qdep.json'
G=json.load(open(J))['gap_constant']
cols={2:'#1f4e79',3:'#c00000',4:'#548235',5:'#7030a0'}
fig,ax=plt.subplots(figsize=(7.4,4.7))
for e in G:
    q=e['q']; cf=e['closed_form_1_minus_q^-2']
    ns=np.array(sorted(int(k) for k in e['n_times_gap']))
    ys=np.array([e['n_times_gap'][str(k)] for k in ns])
    rel=abs(ys[-1]-cf)/cf*100
    ax.axhline(cf,color=cols[q],lw=1.3,ls='--',alpha=.8)
    ax.plot(ns,ys,'o-',color=cols[q],ms=6.5,lw=1.4,
            label=f'$q={q}$:  form $={cf:.4g}$,  exact within {rel:.2f}%')
ax.set_xscale('log'); ax.set_xticks([16,64,256,1024]); ax.set_xticklabels(['16','64','256','1024'])
ax.minorticks_off(); ax.set_xlim(14,1250); ax.set_ylim(0.72,1.06)
ax.set_xlabel('$n$'); ax.set_ylabel(r'$n\,(1-\lambda_1)$')
ax.set_title('Exact against the asymptotic form:  '
             r'$1-\lambda_1=(1-q^{-2})/n+O(n^{-2})$'+'\n'
             'circles = exact eigensolve   |   dashed = the form   |   graphs/star, same-sign',
             fontsize=10.5)
ax.legend(fontsize=8.8,loc='upper right',framealpha=.95); ax.grid(alpha=.25)
fig.tight_layout(); fig.savefig('form_star_gap.png',dpi=170); print('ok')
