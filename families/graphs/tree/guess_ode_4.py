from guess_ode_lib import *
out=open('results/guess_ode/run4.txt','w')
def P(*a):
    s=' '.join(str(x) for x in a); print(s); out.write(s+'\n'); out.flush()
mu=c
pq=[F(0)]*(N+1)
for j in range(0,N//2+1):
    if 1+2*j<=N: pq[1+2*j]=F((-1)**j)
res=[F(0)]*(N+1); pk=[F(1)]+[F(0)]*N
for k in range(0,N+1):
    res=add(res,scal(pk,mu[k])); pk=mul(pk,pq)
mq=res
def tf(g):
    return {'g':g,'1/g':inv(g),'g-1':[g[0]-1]+g[1:],'log':log(g)}
tests=0;found=0
for nm,g0 in [('mu(q)',mq)]:
  for tn,g in tf(g0).items():
    d=deriv(g); n=N
    for D,dp in [(2,0),(2,1),(3,0),(1,0)]:
        pass
    for dA,dB,dC in [(1,1,1),(2,2,2),(2,2,1),(3,2,2),(2,3,2),(3,3,2),(2,2,3),(3,3,3),(4,3,3),(4,4,3),(3,4,4),(4,4,0),(3,3,0)]:
        ms=[(0,0,1)]+[(i,0,0) for i in range(dA+1)]+[(i,1,0) for i in range(dB+1)]+[(i,2,0) for i in range(dC+1)]
        if len(ms)>n-3: continue
        cols=[pshift(mul(pw(g,b,n-1),pw(d,k,n-1),n-1),a)[:n] for a,b,k in ms]
        tests+=1
        ns=nullspace(cols,n)
        if ns: found+=1;P('FOUND q-Riccati',tn,(dA,dB,dC),len(ns))
    for D,dp in [(2,0),(2,1),(3,0)]:
        ms=[(i,j,k) for i in range(dp+1) for j in range(D+1) for k in range(D+1) if j+k<=D]
        if len(ms)>n-3: continue
        cols=[pshift(mul(pw(g,j,n-1),pw(d,k,n-1),n-1),a)[:n] for a,j,k in ms]
        tests+=1
        ns=nullspace(cols,n)
        if ns: found+=1;P('FOUND q-alg',tn,(D,dp),len(ns))
P('q-variable tests',tests,'found',found)
