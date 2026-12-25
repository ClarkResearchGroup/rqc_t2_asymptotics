import sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
d=np.load('elbow.npz'); Ts,eps=d['Ts'],d['eps']

FLOOR=1e-12                      # below this the curve is float64 noise
ok=(eps>FLOOR)&(Ts>=16)          # clean single-exponential window
sl,ic=np.polyfit(Ts[ok],np.log(eps[ok]),1)
lam1,A=np.exp(sl),np.exp(ic); single=A*lam1**Ts
rel=np.abs(single/eps-1.0)
usable=eps>FLOOR
Th=next(t for i,t in enumerate(Ts) if (rel[i:][usable[i:]]<0.01).all())
print(f"lam1={lam1:.6f}  A={A:.4g}  T_h={Th}")
cross={e:Ts[np.argmax(eps<e)] for e in (1e-1,1e-2,1e-3,1e-8)}
print("crossings:",cross)

fig,ax=plt.subplots(figsize=(9,5.6))
m=Ts<=42
ax.semilogy(Ts[m],eps[m],'o-',ms=3.5,lw=1.6,color='#1f4e79',
            label=r'exact $\varepsilon_r(T)$  (all modes)',zorder=3)
ax.semilogy(Ts[m],single[m],'--',lw=1.8,color='#c00000',
            label=r'single exponential $A\lambda_1^{\,T}$  (rank 1)',zorder=2)

ax.axvspan(cross[1e-1],cross[1e-3],color='#ffd966',alpha=.45,zorder=0)
ax.text((cross[1e-1]+cross[1e-3])/2,3e-11,'deliverable\n'+r'band $\varepsilon\in[10^{-3},10^{-1}]$',
        ha='center',fontsize=9,color='#7f6000')
ax.axvline(Th,color='#548235',lw=2,zorder=1)
ax.text(Th+.6,2e-2,f'handover depth $T_h={Th}$\n'+r'(rank 1 within 1% from here on)',
        fontsize=9,color='#548235')
ax.axvline(cross[1e-8],color='#7030a0',lw=1.4,ls=':',zorder=1)
ax.text(cross[1e-8]+.6,1e-3,r'deep target $\varepsilon=10^{-8}$',fontsize=9,color='#7030a0')

ax.annotate('THE ELBOW\nmany modes still alive:\nthe curve is steeper than\nits eventual slope',
            xy=(7,3e0),xytext=(15.5,3e4),fontsize=9.5,color='#1f4e79',
            arrowprops=dict(arrowstyle='->',color='#1f4e79',lw=1.4))
ax.annotate('straight in $\\log\\varepsilon$:\none mode left',xy=(34,1e-12),xytext=(24,3e-16),
            fontsize=9.5,color='#c00000',
            arrowprops=dict(arrowstyle='->',color='#c00000',lw=1.4))

ax.set_xlabel('depth $T$ (layers)'); ax.set_ylabel(r'relative error $\varepsilon_r$')
ax.set_title('The elbow: perfect matching, $n=256$, $q=2$, same-sign\n'
             'the band we quote in sits at or below the handover',fontsize=11)
ax.set_ylim(1e-16,1e8); ax.set_xlim(1,42); ax.grid(alpha=.25); ax.legend(loc='upper right',fontsize=9)
fig.tight_layout(); fig.savefig('elbow.png',dpi=170)
print('wrote elbow.png')
