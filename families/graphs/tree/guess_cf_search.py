import numpy as np, itertools, sys
from guess_cf_core import c
cf=[float(x) for x in c]
mu=lambda p: sum(cf[k]*p**k for k in range(17))
ps=[0.08,0.15,0.22]
mus=[mu(p) for p in ps]
vals=np.arange(-4,4.01,0.5)
D=14
best=[]
G=np.array(list(itertools.product(vals,repeat=4)))  # a,b,e,f
Cg=np.array(list(itertools.product(vals,repeat=2)))  # c,c'
J=np.arange(D)
for ci,(cc,cp) in enumerate(Cg):
    a,b,e,f=G.T
    res=[]
    w0s=[]
    for p,m in zip(ps,mus):
        W=np.zeros(len(G))
        with np.errstate(all='ignore'):
            for j in range(D-1,-1,-1):
                Dj=a+b*j+e*m+f*p
                W=1.0/(Dj-(cc+cp*j)*p*p*W)
        w0s.append((1-p-m)/(p*p*W))
    ok=(np.abs(w0s[0])>1e-2)&(np.abs(w0s[0])<1e3)
    r=np.maximum(np.abs(w0s[0]-w0s[1]),np.abs(w0s[0]-w0s[2]))/np.abs(w0s[0])
    r=np.where(ok,r,1e9)
    r=np.where(np.isfinite(r),r,1e9)
    idx=np.argsort(r)[:3]
    for i in idx:
        if r[i]<1e8: best.append((r[i],tuple(G[i]),(cc,cp),w0s[0][i]))
best.sort(key=lambda t:t[0])
for b in best[:15]: print(b)
