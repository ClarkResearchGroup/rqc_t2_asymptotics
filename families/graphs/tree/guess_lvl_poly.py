#!/usr/bin/env python3
"""Infinite-tree PT with symbolic energy denominators d_s = 1/(1-s).
Polys: dict {exps: int}, exps = tuple of length Smax+1 (index s).  Also Smax truncation option.
usage: guess_lvl_poly.py K [Smax]"""
import sys, json, time
sys.path.insert(0,'.')
from mu_series_exact import Space
from fractions import Fraction

K=int(sys.argv[1]); SM=int(sys.argv[2]) if len(sys.argv)>2 else 10**9
NV=K+2
Z=tuple([0]*NV)
def padd(a,b,c=1):
    r=dict(a)
    for e,v in b.items():
        n=r.get(e,0)+c*v
        if n: r[e]=n
        else: r.pop(e,None)
    return r
def pmul(a,b):
    r={}
    for e1,v1 in a.items():
        for e2,v2 in b.items():
            e=tuple(x+y for x,y in zip(e1,e2)); n=r.get(e,0)+v1*v2
            if n: r[e]=n
            else: r.pop(e,None)
    return r
def pd(a,s):
    r={}
    for e,v in a.items():
        l=list(e); l[s]+=1; r[tuple(l)]=v
    return r
sp=Space(None)
P=sp.oid(frozenset([2]))
Om=[{P:{Z:1}}]
H={}
for m in range(1,K+1):
    y={}
    for i,xi in Om[m-1].items():
        for j,d in sp.neighbours(i):
            if sp.size[j]>SM: continue
            y[j]=padd(y.get(j,{}),xi,-d)
    H[m]=y.get(P,{})
    if m==K: break
    r=y
    for k in range(1,m):
        for i,v in Om[m-k].items():
            r[i]=padd(r.get(i,{}),pmul(v,H[k]),-1)
    out={}
    for i,v in r.items():
        if i==P or not v: continue
        out[i]=pd(v,sp.size[i])   # times 1/(1-s)  (sign: d_s = 1/(1-s))
    Om.append(out)
    print('order',m,len(out),file=sys.stderr,flush=True)
res={}
for m in range(1,K+1):
    res[m]={ ','.join(f'{s}^{e}' for s,e in enumerate(ex) if e): v for ex,v in sorted(H[m].items())}
    print(m,len(H[m]))
json.dump(res,open(f'results/guess_lvl/poly_K{K}_S{SM}.json','w'))
# numeric check
def ev(poly):
    t=Fraction(0)
    for ex,v in poly.items():
        x=Fraction(v)
        for s,e in enumerate(ex):
            if e: x*=Fraction(1,1-s)**e
        t+=x
    return t
print([str(ev(H[m])) for m in range(1,K+1)])
