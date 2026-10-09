import numpy as np
from muq_load import load
D=load()
def best(q):
    d=D[q]; k=max(d, key=lambda k:(k[0],k[1])); return d[k]
qs=sorted(q for q in D if 6<=q<=64)
p=lambda q:q/(q*q+1)
P=np.array([p(q) for q in qs]); M=np.array([best(q) for q in qs])
G=(M-1+P+2*P**2-2*P**3+3*P**4)/P**5
print(list(zip(qs,np.round(G,4))))
for lo in (0,1,2):
  for deg in (1,2,3,4):
    sel=np.arange(lo,len(qs))
    if len(sel)<=deg+1: continue
    A=np.vander(P[sel],deg+1,increasing=True); w=P[sel]**5/1e-13  # sigma_G ~ 1e-13/p^5 -> weight p^5
    c=np.linalg.lstsq(A*w[:,None],G[sel]*w,rcond=None)[0]
    print(lo,deg,np.round(c,4))
