from guess_ode_lib import *
out=open('results/guess_ode/run2.txt','w')
def P(*a):
    s=' '.join(str(x) for x in a); print(s); out.write(s+'\n'); out.flush()
mu=c
def sub(a,m,coef):
    """a(coef * p^m) series to order N"""
    r=[F(0)]*(N+1)
    for k,x in enumerate(a):
        if k*m<=N: r[k*m]=x*coef**k
    return r
tests=0
# --- functional: monomials p^a mu^b nu^e, nu = mu(coef p^m)
coefs=[F(x) for x in ['1','2','1/2','4','1/4','-1','-2','-1/2','3','1/3','-4','-1/4','3/2','2/3','-3','-1/3','8','1/8','16','1/16']]
for m in [2,1,3]:
  for cf in coefs:
    if m==1 and cf==1: continue
    nu=sub(mu,m,cf)
    for (db,de,dp) in [(1,1,2),(1,1,1),(2,1,1),(1,2,1),(2,2,0),(2,1,0),(1,2,0),(3,1,0),(1,3,0),(1,1,3),(3,2,0),(2,3,0)]:
        ms=[(a,b,e) for a in range(dp+1) for b in range(db+1) for e in range(de+1)]
        cols=[pshift(mul(pw(mu,b),pw(nu,e)),a)[:N+1] for a,b,e in ms]
        u=len(cols); n=N+1
        if u>n-3: continue
        tests+=1
        ns=nullspace(cols,n)
        if ns:
            P('FUNC RELATION',m,cf,(db,de,dp),'u',u,'n',n,'null',len(ns))
            for v in ns: P('  ',{ms[i]:str(x) for i,x in enumerate(v) if x!=0})
P('functional tests',tests)
# --- even/odd split: mu = E(s)+p O(s). relations between E, O polynomial (s=p^2)
E=[mu[2*k] for k in range(9)]; O=[mu[2*k+1] for k in range(8)]
tests=0
def snull(gs,monos,n):
    cols=[]
    for (a,pows) in monos:
        s=[F(1)]+[F(0)]*(n-1)
        for g,k in zip(gs,pows):
            s=mul(s,pw(g,k,n-1),n-1)
        cols.append(pshift(s,a)[:n])
    return cols
# E has 9 terms (s^0..s^8), O 8 terms. valid order n=8 for both
import itertools
for D in [2,3]:
  for dp in [0,1,2]:
    ms=[(a,(i,j)) for a in range(dp+1) for i in range(D+1) for j in range(D+1) if i+j<=D]
    cols=snull([E,O],ms,8)
    if len(cols)<=8-3:
        tests+=1; ns=nullspace(cols,8)
        P('even/odd poly',D,dp,'u',len(cols),'eqs 8','null',len(ns))
# derivative-type relation among E,O: Riccati for E in s: E' = A+B E+C E^2
dE=deriv(E);dO=deriv(O)
for name,g,dg in [('E',E,dE),('O',O,dO),('1/E',inv(E,8),None),('1/O',inv(O,7),None)]:
    if dg is None: dg=deriv(g)
    n=len(dg)
    for d in [(1,1,1),(2,2,2),(1,2,2),(2,1,1)]:
        ms=[(0,0,1)]+[(i,0,0) for i in range(d[0]+1)]+[(i,1,0) for i in range(d[1]+1)]+[(i,2,0) for i in range(d[2]+1)]
        cols=[pshift(mul(pw(g,b,n-1),pw(dg,k,n-1),n-1),a)[:n] for a,b,k in ms]
        P('Riccati in s',name,d,'u',len(cols),'eqs',n,'null',len(nullspace(cols,n)) if len(cols)<n else 'under')
# second-order nonlinear: monomials of g,g',g'' degree<=2, p-degree dp
d1=deriv(mu); d2=deriv(d1)
for tn,g in [('mu',mu),('1/mu',inv(mu)),('log mu',log(mu)),('mu-1',[mu[0]-1]+mu[1:])]:
    a1=deriv(g);a2=deriv(a1);n=len(a2)
    for D,dp in [(2,0),(2,1)]:
        ms=[(a,i,j,k) for a in range(dp+1) for i in range(D+1) for j in range(D+1) for k in range(D+1) if i+j+k<=D]
        cols=[pshift(mul(mul(pw(g,i,n-1),pw(a1,j,n-1),n-1),pw(a2,k,n-1),n-1),a)[:n] for a,i,j,k in ms]
        u=len(cols)
        if u<=n-3:
            ns=nullspace(cols,n); P('2nd order quad',tn,D,dp,'u',u,'eqs',n,'null',len(ns))
        else: P('2nd order quad',tn,D,dp,'u',u,'eqs',n,'skipped')
