#!/usr/bin/env python3
"""Branch points of mu_r(p) (complex p) on the principal sheet: ground eigenvalue of diag(D)+pV is continued
along the straight ray 0->p; branch point = zero of (lam_ground - nearest other eigenvalue)^2 (secant in complex p).
usage: guess_rflip_bp.py r Dmax re im"""
import sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
sys.path.insert(0,'.')
from guess_rflip_eig import load
r=int(sys.argv[1]); D=int(sys.argv[2]); p0=complex(float(sys.argv[3]),float(sys.argv[4]))
Dg,V=load(r,D); n=len(Dg)
def spec(p,k=6):
    A=sp.diags(Dg)+p*V
    if n<=300: w=np.linalg.eigvals(A.toarray()); return w[np.argsort(w.real)][:k]
    w=sl.eigs(A.tocsr(),k=k,which='SR',ncv=80,tol=1e-12,return_eigenvectors=False,maxiter=20000); return w[np.argsort(w.real)]
def ground(p,nst=80):
    mu=1.0
    for t in np.linspace(0,1,nst+1)[1:]:
        w=spec(t*p); mu=w[np.argmin(abs(w-mu))]
    return mu,w
def g(p):
    mu,w=ground(p); d=min(abs(w[np.abs(w-mu)>1e-9]-mu)) if True else 0
    oth=[x for x in w if abs(x-mu)>1e-12]; x=min(oth,key=lambda x:abs(x-mu))
    return (mu-x)**2,(mu+x)/2
pc=p0
for it in range(40):
    g0,m=g(pc); h=1e-5
    g1,_=g(pc+h); dg=(g1-g0)/h
    step=-g0/dg
    if abs(step)>0.05: step*=0.05/abs(step)
    pc+=step
    if abs(step)<1e-10: break
g0,m=g(pc)
print('r',r,'D',D,'start',p0,'-> p_bp =',pc,' mu_bp =',m,' |g|=%.1e'%abs(g0), ' |p|=%.4f'%abs(pc))
