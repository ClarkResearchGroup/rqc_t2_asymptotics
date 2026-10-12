import json
from fractions import Fraction as F
from sympy import factorint
c=json.load(open('results/museries/coeffs.json'))['coeffs']
C=[F(c[f'c{k}']) for k in range(17)]
N=17
def mul(a,b):
    r=[F(0)]*N
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if i+j<N: r[i+j]+=x*y
    return r
def inv(a):
    r=[F(0)]*N; r[0]=1/a[0]
    for n in range(1,N):
        r[n]=-sum(a[k]*r[n-k] for k in range(1,n+1))/a[0]
    return r
def logs(a): # log of series with a0=1
    # a'/a
    da=[(k+1)*a[k+1] for k in range(N-1)]+[F(0)]
    q=mul(da,inv(a))
    return [F(0)]+[q[k-1]/k for k in range(1,N)]
def expo(a):
    r=[F(0)]*N; r[0]=F(1)
    for n in range(1,N):
        r[n]=sum(k*a[k]*r[n-k] for k in range(1,n+1))/n
    return r
def revert(a): # a[0]=0, a[1]!=0
    # solve for b with a(b(t))=t by Newton-ish iteration via Lagrange? simple iterative
    b=[F(0)]*N; b[1]=1/a[1]
    for it in range(N):
        # compute a(b)
        res=[F(0)]*N; pw=[F(1)]+[F(0)]*(N-1)
        for k in range(N):
            res=[r+a[k]*x for r,x in zip(res,pw)]
            pw=mul(pw,b)
        err=[res[i]-(1 if i==1 else 0) for i in range(N)]
        if all(e==0 for e in err): break
        # fix lowest-order error
        j=next(i for i in range(N) if err[i]!=0)
        b[j]=b[j]-err[j]/a[1]
    return b
def report(name,a):
    print(name, 'max denominator digits:', max(len(str(x.denominator)) for x in a), ' primes at k=16:', sorted(factorint(a[16].denominator).items()) if a[16]!=0 else None)
report('mu',C)
report('1/mu',inv(C))
report('log mu',logs(C))
report('mu^2',mul(C,C))
# 1-mu
m1=[-x for x in C]; m1[0]+=1
report('1-mu',m1)
rv=revert(m1)
report('p as series in (1-mu)',rv)
print([str(x) for x in rv[:10]])
# mu*(1-p) etc
for name,fac in [('mu/(1-p)',inv([F(1),F(-1)]+[F(0)]*(N-2))),('mu/(1+p)',inv([F(1),F(1)]+[F(0)]*(N-2)))]:
    report(name,mul(C,fac))

print('--- sign/regularity checks')
def sgn(a): return ''.join('+' if x>0 else ('-' if x<0 else '0') for x in a)
im=inv(C)
print('1/mu in p      ',sgn(im)); print([float(x) for x in im[:12]])
# x-variable
def compose(co,ps):
    res=[F(0)]*N; pw=[F(1)]+[F(0)]*(N-1)
    for k in range(N):
        res=[r+co[k]*x for r,x in zip(res,pw)]; pw=mul(pw,ps)
    return res
px=[F(0)]*N
for j in range(8):
    if 2*j+1<N: px[2*j+1]=F((-1)**j)
Cx=compose(C,px); print('mu in x        ',sgn(Cx))
print('1/mu in x      ',sgn(inv(Cx))); print([round(float(x),3) for x in inv(Cx)[:14]])
# u-variable about u=1: v=1-u, p=(2v-v^2)/(2(2-2v+v^2))
num=[F(0),F(2),F(-1)]+[F(0)]*(N-3); den=[F(4),F(-4),F(2)]+[F(0)]*(N-3)
pv=mul(num,inv(den)); Cv=compose(C,pv)
print('mu in v=1-u    ',sgn(Cv)); print([round(float(x),4) for x in Cv[:12]])
print('--- exact v-series, v=1-u=2/(q+1)')
for k,x in enumerate(Cv): print(k,x,float(x))
print('--- partial sums of v-series')
import itertools
for q,d in [(1.0,0),(1.1,0),(1.25,0.08139),(1.5,0.173742),(2.0,0.337774)]:
    v=2/(q+1)
    ps=list(itertools.accumulate(float(c)*v**k for k,c in enumerate(Cv)))
    print(q,d,[round(x,5) for x in ps[-6:]])
