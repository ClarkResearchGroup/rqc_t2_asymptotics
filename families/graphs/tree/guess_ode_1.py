from guess_ode_lib import *
import itertools,sys
out=open('results/guess_ode/run1.txt','w')
def P(*a):
    s=' '.join(str(x) for x in a); print(s); out.write(s+'\n'); out.flush()
one=[F(1)]+[F(0)]*N
mu=c
def transforms():
    T={'mu':mu,'1/mu':inv(mu),'mu-1':[mu[0]-1]+mu[1:],'mu/(1-p)':mul(mu,inv([F(1),F(-1)])),
       'mu/(1+p)':mul(mu,inv([F(1),F(1)])),'mu*(1-p)':mul(mu,[F(1),F(-1)]),'mu*(1+p)':mul(mu,[F(1),F(1)]),
       'log mu':log(mu),'mu^2':mul(mu,mu),'mu*(1-p)^2':mul(mul(mu,[F(1),F(-1)]),[F(1),F(-1)]),
       'mu*(1+p)^2':mul(mul(mu,[F(1),F(1)]),[F(1),F(1)]),
       'mu*(1-2p)':mul(mu,[F(1),F(-2)]),'mu*(1+2p)':mul(mu,[F(1),F(2)]),
       'mu/(1-p^2)':mul(mu,inv([F(1),F(0),F(-1)])),'mu*(1-p^2)':mul(mu,[F(1),F(0),F(-1)]),
       'mu*(1-4p^2)':mul(mu,[F(1),F(0),F(-4)]),'mu*(1+p^2)':mul(mu,[F(1),F(0),F(1)])}
    # (1-mu)/p
    w=[-x for x in mu[1:]]; w[0]=-mu[1]*0+(-mu[1]) if False else w[0]
    w=[ -mu[k+1] for k in range(N)]  # (1-mu)/p = -c1 -c2 p ...
    T['(1-mu)/p']=w+[F(0)]
    T['p/(1-mu)']=inv(w)+[F(0)]
    return T
def test(name,g,monos,label,nvalid=None):
    # g series valid to N; g' valid to N-1. All eqns to order N-1 (16 eqs) when derivative used
    n=N  # orders 0..N-1
    d=deriv(g)  # length N
    cols=[];desc=[]
    for (a,b,k) in monos:  # p^a g^b g'^k
        s=mul(pw(g,b,N-1),pw(d,k,N-1),N-1) if True else None
        s=pshift(s,a)[:n]
        cols.append(s);desc.append((a,b,k))
    ns=nullspace(cols,n)
    u=len(cols); spare=n-u
    return u,n,ns,desc
T=transforms()
# families
fams={}
# Riccati: g' = A + B g + C g^2  i.e. monomials g' , p^i, p^i g, p^i g^2
for dA,dB,dC in [(1,1,1),(2,2,2),(2,2,1),(3,2,2),(2,3,2),(3,3,2),(2,2,3),(3,3,3),(4,3,3),(3,3,4),(4,4,3),(3,4,4),(1,2,2),(2,1,2),(2,2,0),(3,3,0),(4,4,0),(4,3,2),(2,3,4),(4,2,3)]:
    fams[('Riccati',dA,dB,dC)]=[(0,0,1)]+[(i,0,0) for i in range(dA+1)]+[(i,1,0) for i in range(dB+1)]+[(i,2,0) for i in range(dC+1)]
# also general polynomial in g,g' of total degree D, p-deg dp
for D,dp in [(2,0),(2,1),(2,2),(3,0),(3,1),(4,0)]:
    ms=[(i,j,k) for i in range(dp+1) for j in range(D+1) for k in range(D+1) if 1<=j+k<=D or (j+k==0)]
    fams[('Alg',D,dp)]=ms
# Abel-like: g' = poly in g deg 3 coeffs p-deg
for dp in [0,1]:
    fams[('Abel3',dp)]=[(0,0,1)]+[(i,j,0) for i in range(dp+1) for j in range(4)]
tot=0
for tn,g in T.items():
    for fk,ms in fams.items():
        u,n,ns,desc=test(tn,g,ms,fk)
        if u>n-3 : continue
        tot+=1
        if ns:
            P('RELATION FOUND',tn,fk,'unknowns',u,'eqs',n,'nullity',len(ns)); 
            for v in ns: P('  ',{d:str(x) for d,x in zip(desc,v) if x!=0})
P('tests run',tot)
