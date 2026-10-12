from guess_ode_lib import *
from sympy import factorint
out=open('results/guess_ode/run3.txt','w')
def P(*a):
    s=' '.join(str(x) for x in a); print(s); out.write(s+'\n'); out.flush()
mu=c
w=[-mu[k+1] for k in range(N)]+[F(0)]   # (1-mu)/p
def den(f): return f.denominator
def show(name,a,mult=None):
    ds=[]
    for k,x in enumerate(a):
        ds.append(factorint(x.denominator) if x.denominator>1 else 1)
    P(name)
    P('  coeffs:',[str(x) for x in a])
    # primes seen & max prime power per order
    P('  denom factorization:',[ (k,dict(d) if d!=1 else 1) for k,d in enumerate(ds) if d!=1])
def maxbits(a): return max(len(str(x.denominator)) for x in a)
T={}
T['mu']=mu
T['log mu']=log(mu)
T['log w']=log(w,N-1)
T['w=(1-mu)/p']=w
T['1/mu']=inv(mu)
T['mu^(1/2)']=None
# sqrt
def sqrt_s(a):
    r=[F(1)]+[F(0)]*N
    for k in range(1,N+1):
        r[k]=(a[k]-sum(r[j]*r[k-j] for j in range(1,k)))/2
    return r
T['sqrt mu']=sqrt_s(mu)
T['theta log mu']=[ (k)*x for k,x in enumerate(log(mu))]
# even/odd of log mu
for k,v in list(T.items()):
    if v is None: continue
    show(k,v)
# reversion: w -> p
import sympy as sp
x=sp.symbols('x')
wser=[0]+[sp.Rational(-mu[k].numerator*-1, mu[k].denominator) for k in range(1,N+1)]  # t = mu-1? use t=1-mu = -(mu-1)
t=[F(0)]+[-mu[k] for k in range(1,N+1)]  # 1-mu = t(p)
# reversion p(t)
def revert(t):
    # find r with t(r(x))=x
    r=[F(0),1/t[1]]+[F(0)]*(N-1)
    def comp(t,r):
        res=[F(0)]*(N+1); pk=[F(1)]+[F(0)]*N
        for k in range(1,N+1):
            pk=mul(pk,r); res=add(res,scal(pk,t[k]))
        return res
    for k in range(2,N+1):
        cm=comp(t,r); r[k]=-cm[k]/t[1]
    return r
r=revert(t)
show('p as series in t=1-mu',r)
# q-expansion: mu in terms of q, p=q/(1+q^2)
pq=[F(0),F(1),F(0),F(-1),F(0),F(1)]+[F(0)]*(N-5)
pq=[F(0)]*(N+1)
for j in range(0,N//2+1):
    if 1+2*j<=N: pq[1+2*j]=F((-1)**j)
res=[F(0)]*(N+1); pk=[F(1)]+[F(0)]*N
for k in range(0,N+1):
    res=add(res,scal(pk,mu[k])); pk=mul(pk,pq)
show('mu as series in q',res)
show('log mu in q',log(res))
# in variable 2p
show('mu coeff * 2^-k  (t=p/ .. ) c_k/2^k',[mu[k]/2**k for k in range(N+1)])
show('c_k*2^k',[mu[k]*2**k for k in range(N+1)])
show('k!*c_k',[mu[k]*__import__('math').factorial(k) for k in range(N+1)])
# c_k * k(k-1)? multiply by k! and see
show('c_k*(k//2)!^2',[mu[k]*__import__('math').factorial(k//2)**2 for k in range(N+1)])
