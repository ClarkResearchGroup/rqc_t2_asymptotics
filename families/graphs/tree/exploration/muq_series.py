import numpy as np, itertools
from muq_load import load
D=load()
def best(q):
    d=D[q]; k=max(d, key=lambda k:(k[0],k[1])); return d[k]
qs=sorted(q for q in D if q>=6)
p=lambda q:q/(q*q+1)
P=np.array([p(q) for q in qs]); M=np.array([best(q) for q in qs])
F=(M-1+P+2*P**2)/P**3
print('q',qs); print('f',F)
def fit(sel,deg):
    A=np.vander(P[sel],deg+1,increasing=True); c=np.linalg.lstsq(A,F[sel],rcond=None)[0]; return c
for lo in (0,1,2):
  for deg in (2,3,4,5):
    sel=np.arange(lo,len(qs))
    if len(sel)<=deg+1: continue
    print(lo,deg,np.round(fit(sel,deg),5))
