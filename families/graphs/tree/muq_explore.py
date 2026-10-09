import numpy as np
from muq_forms import *
S4=lambda p:1-p-2*p**2+2*p**3-3*p**4
def g_of(q): p=pf(q); return (T(q)-S4(p))/p**5
qs=sorted(q for q in D if q>=2)
print([(q,round(g_of(q),4)) for q in qs if q<=12])
# rational fit of g on q in [qlo,64]: g = (1.5 + a p + b p^2)/(1 + d p + e p^2), constrained g(0)=1.5
from scipy.optimize import least_squares
def fitrat(qtrain,nu,nd,c0=1.5):
    P=np.array([pf(q) for q in qtrain]); G=np.array([g_of(q) for q in qtrain]); w=P**5/1e-12
    def res(x):
        num=c0+sum(x[i]*P**(i+1) for i in range(nu)); den=1+sum(x[nu+i]*P**(i+1) for i in range(nd))
        return (num/den-G)*np.minimum(w,1)  # weights
    r=least_squares(res,np.zeros(nu+nd),xtol=1e-14,ftol=1e-14)
    x=r.x
    return lambda p:(c0+sum(x[i]*p**(i+1) for i in range(nu)))/(1+sum(x[nu+i]*p**(i+1) for i in range(nd))), x
for lo in (5,6,8):
  qtr=[q for q in qs if lo<=q<=64]
  for nu,nd in [(1,0),(2,0),(3,0),(4,0),(2,1),(3,1)]:
    f,x=fitrat(qtr,nu,nd)
    err=[]
    for q in (2,2.25,2.5,2.75,3,3.5,4,5):
        if q in D:
            p=pf(q); mu=S4(p)+p**5*f(p); err.append((q,(mu-T(q))/T(q)))
    print(lo,nu,nd,np.round(x,3),' '.join(f'{q:g}:{e:+.1e}' for q,e in err))
