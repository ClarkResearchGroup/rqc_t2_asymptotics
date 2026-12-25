import os
import json, math, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
J=os.path.join(ROOT, 'families/graphs/star/results/amplitude.json')
d=json.load(open(J))
rows={r['n']:r for r in d['q2']}
reach={}
for e in d['reach']:
    reach.setdefault(e['n'],{})[tuple(e['label'])]=e

fig,ax=plt.subplots(1,3,figsize=(15.5,4.8))

# --- panel 1: the two curves at n=128
n=128; r=rows[n]
for key,col,nm in (('anti','#1f4e79','anticoncentration label $(0,0)$'),
                   ('leader','#c00000','relative-weak label $(0,n{-}1)$')):
    rp=r[key]['route_P']; T=np.array(sorted(int(t) for t in rp)); E=np.array([rp[str(t)]['eps'] for t in T])
    A,lam=r[key]['A_E'],r[key]['lambda_1']
    Tc=np.linspace(600,3000,200)
    ax[0].semilogy(Tc,A*lam**Tc,'-',color=col,lw=1.6,label=nm)
    ax[0].semilogy(T,E,'o',color=col,ms=5,mfc='white',mew=1.4)
ax[0].axhline(1e-2,color='#548235',ls=':',lw=1.4)
for key,col in (('anti','#1f4e79'),('leader','#c00000')):
    lab=(0,0) if key=='anti' else (0,n-1)
    ax[0].axvline(reach[n][lab]['T_reach_exact@0.01'],color=col,ls='--',lw=1.1)
g=reach[n][(0,n-1)]['T_reach_exact@0.01']-reach[n][(0,0)]['T_reach_exact@0.01']
ax[0].annotate('',xy=(reach[n][(0,0)]['T_reach_exact@0.01'],3e-4),
               xytext=(reach[n][(0,n-1)]['T_reach_exact@0.01'],3e-4),
               arrowprops=dict(arrowstyle='<->',color='k',lw=1.5))
ax[0].text(1590,4.5e-4,f'gap $={g:.0f}$ layers',ha='center',fontsize=9)
ax[0].set_xlabel('depth $T$ (layers)'); ax[0].set_ylabel(r'$\varepsilon$')
ax[0].set_title(f'Same rate, different amplitude ($n={n}$)\ncircles = measured, lines = $A\\lambda^T$',fontsize=10)
ax[0].set_ylim(1e-5,6); ax[0].legend(fontsize=8.5,loc='upper right'); ax[0].grid(alpha=.25)

# --- panel 2: amplitude ratio
N=np.array(sorted(rows)); R=np.array([rows[k]['leader']['A_E']/rows[k]['anti']['A_E'] for k in N])
ax[1].plot(N,R,'o-',color='#7030a0',ms=5)
ax[1].axhline(3**1.5,color='#548235',ls='--',lw=1.6)
ax[1].text(20,5.10,r'$3^{3/2}=5.196$',color='#548235',fontsize=10)
ax[1].set_ylim(3.7,5.35)
ax[1].set_xscale('log'); ax[1].set_xticks([16,32,64,128,256,448])
ax[1].set_xticklabels(['16','32','64','128','256','448'])
ax[1].minorticks_off(); ax[1].set_xlabel('$n$'); ax[1].set_ylabel(r'$A_{\rm leader}/A_{\rm anti}$')
ax[1].set_title('The amplitude ratio is the whole story\nand it converges to a constant',fontsize=10)
ax[1].grid(alpha=.25)

# --- panel 3: the gap, two units
ns=np.array([k for k in N if (0,0) in reach.get(k,{}) and (0,k-1) in reach.get(k,{})])
gap=np.array([reach[k][(0,k-1)]['T_reach_exact@0.01']-reach[k][(0,0)]['T_reach_exact@0.01'] for k in ns])
# exact float64, full max over all rows (results/weak_reach): relative_weak minus
# anticoncentration at eps=0.01, n=64..448; supersedes the fixed-label values
# at the same n (agree: the argmax labels are (0,n-1) and (0,0)) and extends to 448
import glob
_g=dict(zip(ns.tolist(),gap.tolist()))
for f in glob.glob('../families/graphs/star/results/weak_reach/n*_full_q2.json'):
    w=json.load(open(f)); _g[w['n']]=w['relative_weak@0.01']-w['anticoncentration@0.01']
ns=np.array(sorted(_g)); gap=np.array([_g[k] for k in ns])
ax[2].plot(ns,gap,'o-',color='#1f4e79',ms=5,label='gap, layers (exact; $n\\geq64$: full max)')
ax[2].plot(ns,2*math.log(3)*ns,'--',color='#548235',lw=1.6,label=r'$2n\ln 3$')
ax[2].set_xlabel('$n$'); ax[2].set_ylabel('gap in layers',color='#1f4e79')
a2=ax[2].twinx(); a2.plot(ns,gap/ns,'s-',color='#c00000',ms=4.5,label='gap, gates per site')
a2.axhline(2*math.log(3),color='#c00000',ls=':',lw=1.4)
a2.set_ylabel('gap in gates per site',color='#c00000'); a2.set_ylim(0,3)
a2.text(150,2.32,r'$2\ln 3=2.197$',color='#c00000',fontsize=9.5)
ax[2].set_title('Linear in layers, CONSTANT in gates per site',fontsize=10)
ax[2].legend(fontsize=8,loc='lower right'); ax[2].grid(alpha=.25)

fig.suptitle('graphs/star: anticoncentration and relative weak do NOT merge  '
             r'($q=2$, $\varepsilon=10^{-2}$)',fontsize=12)
os.makedirs('../families/graphs/star/figures', exist_ok=True)
fig.tight_layout(rect=[0,0,1,0.94]); fig.savefig('../families/graphs/star/figures/star_relweak.png',dpi=165)
print('gap layers:', dict(zip(ns.tolist(),[round(x,1) for x in gap])))
print('gap per site:', [round(x,4) for x in (gap/ns)])
print('2 ln 3 =', 2*math.log(3))
