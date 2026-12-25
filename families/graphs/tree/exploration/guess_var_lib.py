import json, mpmath as mp
from fractions import Fraction
mp.mp.dps=60
c=json.load(open('results/museries/coeffs.json'))['coeffs']
CF=[Fraction(c[f'c{k}']) for k in range(17)]
C=[mp.mpf(f.numerator)/f.denominator for f in CF]
N=17
def mul(a,b):
    r=[mp.mpf(0)]*N
    for i,x in enumerate(a):
        if x==0: continue
        for j,y in enumerate(b):
            if i+j<N: r[i+j]+=x*y
    return r
def compose(co,pser):
    # sum co[k] pser^k, pser series with pser[0]=0
    res=[mp.mpf(0)]*N; pw=[mp.mpf(1)]+[mp.mpf(0)]*(N-1)
    for k in range(N):
        res=[r+co[k]*x for r,x in zip(res,pw)]
        pw=mul(pw,pser)
    return res
def xser():
    # p = x/(1+x^2) = x - x^3 + x^5 ...
    ps=[mp.mpf(0)]*N
    for j in range(0,N):
        if 2*j+1<N: ps[2*j+1]=mp.mpf((-1)**j)
    return compose(C,ps)
def poles(co,L,M):
    P,Q=mp.pade(co[:L+M+1],L,M)
    r=mp.polyroots(Q[::-1],maxsteps=500,extraprec=200)
    out=[]
    dQ=[i*Q[i] for i in range(1,len(Q))]
    for z in r:
        out.append((z,mp.polyval(P[::-1],z)/mp.polyval(dQ[::-1],z)))
    return sorted(out,key=lambda t:abs(t[0]))
