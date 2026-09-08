import numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
d=np.load('elbow.npz'); Ts,eps=d['Ts'],d['eps']
ok=eps>1e-12                       # stay above the float64 floor
T,e=Ts[ok],eps[ok]

# 2-point fits on ADJACENT depths: no window, no global fit
lam=e[1:]/e[:-1]                   # local rate
Tm=T[:-1]
A=e[:-1]/lam**Tm                   # local amplitude implied by that pair

# Richardson in 1/T on the local rate (successive pairs)
rich=lambda x,t: x[1:]+ (x[1:]-x[:-1])*t[:-1]/(t[1:]-t[:-1])
lam_R=rich(lam,Tm); A_R=rich(np.log(A),Tm)

print(f"{'T':>4} {'local rate':>12} {'Richardson':>12} {'local A':>12}")
for i in range(0,len(Tm)):
    r = f"{lam_R[i-1]:12.6f}" if i>0 else " "*12
    print(f"{Tm[i]:4d} {lam[i]:12.6f} {r} {A[i]:12.4f}")

fig,(a1,a2)=plt.subplots(2,1,figsize=(9,7),sharex=True)
a1.plot(Tm,lam,'o-',ms=4,color='#1f4e79',label='2-point local rate  $\\varepsilon(T{+}1)/\\varepsilon(T)$')
a1.plot(Tm[1:],lam_R,'s--',ms=4,color='#c00000',label='Richardson in $1/T$')
a1.axhline(0.4,color='#548235',lw=1.5,ls=':',label=r'$\lambda_*=2/(q^2+1)=0.4$')
a1.set_ylabel('local rate'); a1.set_ylim(0.36,0.52); a1.grid(alpha=.25); a1.legend(fontsize=9)
a1.set_title('No fitting: adjacent-pair rates and how they move with depth\n'
             'perfect matching, $n=256$, $q=2$',fontsize=11)
a2.semilogy(Tm,A,'o-',ms=4,color='#1f4e79',label='local amplitude implied by the same pair')
a2.axvspan(10,15,color='#ffd966',alpha=.45,zorder=0)
a2.text(12.5,3e3,'deliverable band',ha='center',fontsize=9,color='#7f6000')
a2.set_xlabel('depth $T$ (layers)'); a2.set_ylabel('local $A$'); a2.grid(alpha=.25); a2.legend(fontsize=9)
fig.tight_layout(); fig.savefig('../families/perfect_matching/figures/local.png',dpi=170); print('wrote local.png')
