#!/usr/bin/env python3
"""Restricted-state-space PT on the infinite tree. usage: guess_lvl_trunc.py K family param"""
import sys, time, json
sys.path.insert(0,'.')
import mu_series_exact as M
from fractions import Fraction as F

def nislands(S):
    A=set()
    for e in S: A.add(e); A.add(e>>1)
    A.discard(0)
    def inc(v):
        out=[]
        if v>1: out.append(v)
        out+= [2*v,2*v+1]
        return out
    seen=set(); isl=0; sizes=[]
    for v0 in A:
        if v0 in seen: continue
        comp=[v0]; seen.add(v0); fin=True; i=0
        while i<len(comp):
            v=comp[i]; i+=1
            for e in inc(v):
                if e in S: continue
                w = e>>1 if e==v else e   # other endpoint: edge named by child e; if e==v other is parent
                if w not in A: fin=False
                elif w not in seen: seen.add(w); comp.append(w)
        if fin: isl+=1; sizes.append(len(comp))
    return isl,sizes

def make_pred(fam,par):
    if fam=='size': return lambda S: len(S)<=par
    if fam=='isl': return lambda S: nislands(S)[0]<=par
    if fam=='islsize':   # total vertices in islands <= par
        return lambda S: sum(nislands(S)[1])<=par
    if fam=='none': return lambda S: True
    raise ValueError

class RSpace(M.Space):
    pred=None
    def neighbours(self,i):
        nb=self.nbrs[i]
        if nb is not None: return nb
        nb=super().neighbours(i)
        nb=[(j,d) for j,d in nb if self.pred(self.reps[j])]
        self.nbrs[i]=nb
        return nb


def flipset(S):
    """F = vertices flipped relative to reference config sigma0 (-1 on Sub(2)); gauge chosen so F finite."""
    A=set()
    for e in S:
        x=e
        while x>=1: A.add(x); x>>=1
    def in_sub2(v):
        d=v.bit_length()-1
        return d>=1 and (v>>(d-1))==2 if d>=1 else False
    def sig0(v): return -1 if in_sub2(v) else 1
    sig={1:1}
    stack=[1]
    # propagate over A only; children outside A inherit
    def color(v,par_c):   # child edge named v
        return -par_c if v in S else par_c
    for gauge in (1,-1):
        sig={1:gauge}; F=set(); ok=True
        stack=[1]
        while stack:
            v=stack.pop()
            for c in (2*v,2*v+1):
                sc=color(c,sig[v])
                if c in A:
                    sig[c]=sc; stack.append(c)
                else:
                    if sc!=sig0(c): ok=False   # far field mismatch
        if ok:
            F={v for v in A if sig[v]!=sig0(v)}
            return F
    return None
def Fcount(S):
    F=flipset(S)
    if F is None: return 10**6
    return min(len(F),len(F^{1}))
_old=make_pred
def make_pred(fam,par):
    if fam=='nflip': return lambda S: Fcount(S)<=par
    return _old(fam,par)


if __name__=='__main__':
    K=int(sys.argv[1]); fam=sys.argv[2]; par=int(sys.argv[3]) if len(sys.argv)>3 else 0
    RSpace.pred=staticmethod(make_pred(fam,par))
    M.Space=RSpace
    t=time.time()
    P,H,n=M.bloch(K,None)
    c=[1]+[H[m][0][0] for m in range(1,K+1)]
    ex=json.load(open('results/museries/coeffs.json'))['coeffs']
    ex=[F(ex[f'c{k}']) for k in range(K+1)]
    first=next((k for k in range(K+1) if F(c[k])!=ex[k]),None)
    print(fam,par,'orbits',n,'t=%.1f'%(time.time()-t),'first deviation at k=',first)
    print('  ',[str(F(x)) for x in c[:first+3 if first is not None else K+1]])
