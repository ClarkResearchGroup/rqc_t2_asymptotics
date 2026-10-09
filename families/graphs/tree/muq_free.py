import numpy as np
from muq_forms import D, pf, T
base=lambda p:1-p-2*p**2
rows=[]
for lo in (5,6,8):
  for hi in (64,128):
    qs=[q for q in sorted(D) if lo<=q<=hi]
    P=np.array([pf(q) for q in qs]); M=np.array([T(q) for q in qs])
    F=(M-base(P))/P**3   # c3 + c4 p + ...
    w=np.minimum(P**3/3e-13,1)     # sigma_mu ~ 3e-13 (n/chi/Lanczos); rel weight
    for deg in (4,5,6,7):
        if len(qs)<=deg+1: continue
        A=np.vander(P,deg+1,increasing=True)
        c=np.linalg.lstsq(A*w[:,None],F*w,rcond=None)[0]
        print(f'q[{lo},{hi}] N={len(qs)} deg={deg}: c3..c{3+deg}=',np.round(c[:6],4))
