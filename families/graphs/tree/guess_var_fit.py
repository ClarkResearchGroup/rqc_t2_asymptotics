from guess_var_lib import *
import numpy as np
from scipy.optimize import least_squares
X=[float(x) for x in xser()]
def model(par,ks,gfix=None):
    Ar,Ai,xr,xi=par[:4]; g=par[4] if gfix is None else gfix
    A=Ar+1j*Ai; x0=xr+1j*xi
    return np.array([2*np.real(A*x0**(-k)*k**(-1-g)) for k in ks])
for gfix in [None,0.5]:
  for k0 in [5,6,7,8]:
    ks=np.arange(k0,17)
    y=np.array([X[k] for k in ks])
    best=None
    rng=np.random.default_rng(1)
    for trial in range(200):
        p0=[rng.normal()*0.3,rng.normal()*0.3,-0.21+rng.normal()*0.03,0.357+rng.normal()*0.03,0.5+rng.normal()*0.3]
        if gfix is not None: p0=p0[:4]
        try:
            r=least_squares(lambda p:(model(p,ks,gfix)-y)/np.abs(y).clip(1),p0)
        except Exception: continue
        if best is None or r.cost<best.cost: best=r
    x0=best.x[2]+1j*best.x[3]
    print('gfix',gfix,'k0',k0,'cost %.2e'%best.cost,'x0=%.4f%+.4fi'%(x0.real,x0.imag),'g=',best.x[4] if gfix is None else gfix, 'A=%.3g%+.3gi'%(best.x[0],best.x[1]))
