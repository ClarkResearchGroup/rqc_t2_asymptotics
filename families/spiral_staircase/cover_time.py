"""
Cover-time distribution of the operator support on the helix ring, starting from the
additive_strong argmax row (one non-identity Pauli at site n-1), mixed sector, q = 2.

additive_strong(T) ~ P(cover time > T): its eps-quantiles match the exact single-row
depths at n = 12, 20 (and to MC noise at 30).  Compares the quantiles with
T = n^2/v + z_eps sqrt(D/v^3) n^(3/2), v = (q^4-1)/q^2, D ~ 20.3.

Usage: python cover_time.py SAMPLES N[,N...]      e.g. 20000 12,20,30,60,120,240  (~10 s)
"""
import numpy as np, numba as nb, sys, time
from scipy.stats import norm
@nb.njit(cache=True)
def cover_times(n,M,seed,q):
    np.random.seed(seed); w1=1/(q*q+1); w0=1-2*w1
    out=np.zeros(M,np.int64); S=np.ones(n,np.int8); ever=np.zeros(n,np.bool_)
    for m in range(M):
        S[:]=1; S[n-1]=0; ever[:]=False; ever[n-1]=True; cnt=1; t=0
        while cnt<n:
            i=t%n; j=(i+1)%n
            if not (S[i]==1 and S[j]==1):
                u=np.random.random()
                if u<w0: S[i]=0; S[j]=0
                elif u<w0+w1: S[i]=0; S[j]=1
                else: S[i]=1; S[j]=0
                if S[i]==0 and not ever[i]: ever[i]=True; cnt+=1
                if S[j]==0 and not ever[j]: ever[j]=True; cnt+=1
            t+=1
        out[m]=t
    return out
q=2; v=(q**4-1)/q**2; D=20.3; M=int(sys.argv[1])
for n in [int(x) for x in sys.argv[2].split(',')]:
    t0=time.time(); ct=cover_times(n,M,n,q)
    row=[]
    for e in (1e-1,1e-2,1e-3):
        Tq=np.quantile(ct,1-e); lead=n*n/v; clt=norm.ppf(1-e)*np.sqrt(D/v**3)*n**1.5
        row.append(f'eps={e:g}: Tq={Tq:7.0f} lead={lead:6.0f} lead+clt={lead+clt:6.0f} (Tq-lead)/n^1.5={(Tq-lead)/n**1.5:.3f} [clt {clt/n**1.5:.3f}]')
    print(f'n={n} mean/n^2={ct.mean()/n**2:.4f} (1/v={1/v:.4f})  '+' | '.join(row)+f'  {time.time()-t0:.0f}s',flush=True)
