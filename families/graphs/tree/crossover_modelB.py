"""Model B root-probe eps(t) on complete binary trees h=2..9; rate/mu table, T(eps), tail rate.
Uses walk_fpp.edge_pdf with level recursion F_{l+1} = (X*F_l)^2 (equal to subtree_F on complete trees)."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[k]='1'
import json, numpy as np
from scipy.signal import fftconvolve
import walk_fpp as W
from walk_fpp import GRID, DT, N, ab, edge_pdf, _quantile
MU={2:0.337774,3:0.552307,4:0.671731}
EPS=[0.5,0.1,1e-2,1e-3,1e-4,1e-6]
WIN=0.25  # half-window in time units

def levels(q,r,hmax=9):
    a,b=ab(q); x=edge_pdf(a,b,r,GRID)
    F=np.ones(N); out={}
    for h in range(1,hmax+1):
        H=np.clip(fftconvolve(x,F)[:N]*DT,0,1); F=np.clip(H*H,0,1)
        out[h]=F.copy()
    return out

def tail_rate(q,r):
    a,b=ab(q); m=r+1
    G=np.zeros((m,m)); G[0,0]=-a;G[0,1]=a
    for i in range(1,r):
        G[i,i]=-(a+b);G[i,i+1]=a;G[i,i-1]=b
    G[r,r]=-(a+b);G[r,r-1]=b
    return float(np.min(-np.linalg.eigvals(G).real))

def rate_at(y,eps):
    i=np.where(y<=eps)[0]
    if len(i)==0: return np.nan
    t=_quantile(y,eps); k=int(round(WIN/DT))
    j=min(max(i[0],k),N-1-k)
    if y[j+k]<=1e-300: return np.nan
    ly=np.log(y[j-k:j+k+1]); tt=GRID[j-k:j+k+1]
    return -np.polyfit(tt,ly,1)[0]

res={}
for r in (3,2,4):
    for q in (2,3,4):
        L=levels(q,r); lam=tail_rate(q,r)
        d={'tail_rate':lam,'tail_over_mu':lam/MU[q],'h':{}}
        for h,F in L.items():
            y=1-F
            d['h'][h]={'n':2**(h+1)-1,'T':{str(e):_quantile(y,e) for e in EPS},
                       'rate_over_mu':{str(e):rate_at(y,e)/MU[q] for e in EPS}}
        res[f'r{r}_q{q}']=d
json.dump(res,open('results/crossover/modelB_crossover.json','w'),indent=1)
for r in (3,2,4):
  for q in (2,3,4):
    d=res[f'r{r}_q{q}']
    print(f'\n== r={r} q={q} tail_rate={d["tail_rate"]:.4f} (={d["tail_over_mu"]:.3f} mu)')
    print('h n  rate/mu @',EPS)
    for h in range(2,10):
        e=d['h'][h]; print(h,e['n'],' '.join(f'{e["rate_over_mu"][str(x)]:.3f}' for x in EPS),'| T3,T4,T6',*(f'{e["T"][s]:.2f}' for s in ('0.001','0.0001','1e-06')))
