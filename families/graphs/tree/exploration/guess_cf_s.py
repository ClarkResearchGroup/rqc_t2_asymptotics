from guess_cf_core import *
from sympy import factorint
# series in s=1/q: p = s/(1+s^2)
pS=[F(0),F(1)]+[F(0)]*(N-2)
den=[F(1),F(0),F(1)]+[F(0)]*(N-3)
pS=mul([F(0),F(1)]+[F(0)]*(N-2),inv(den),N)
pw=[[F(1)]+[F(0)]*(N-1)]
for k in range(1,N): pw.append(mul(pw[-1],pS,N))
mus=[sum(c[k]*pw[k][m] for k in range(N)) for m in range(N)]
print('mu(s)',[str(v) for v in mus])
def bigprimes(L):
    out=[]
    for v in L:
        if v is None: continue
        if isinstance(v,tuple): continue
        f=abs(v.numerator)*v.denominator
        out.append(max(factorint(f)) if f>1 else 1)
    return out
for nm,s in [('mu',mus),('1/mu',inv(mus)),('(1-mu)/s',[-mus[k+1] for k in range(N-1)]),('(1-mu-s)/s^2',[-mus[k+2] for k in range(N-2)] if mus[1]==1 else None)]:
    if s is None: continue
    for sub,a in [('s',s),('s2even',s[0::2]),('s2odd',s[1::2])]:
        print('==',nm,sub)
        print(' S',[str(v) for v in sfrac(a)][:9]); print(' T',[str(v) for v in thiele(a)][:9])
