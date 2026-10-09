import json, numpy as np
from muq_forms import D, pf, T, series
S=[1,-1,-2,2,-3,1.5,-0.085,-4.5]          # c0..c7 (c0-c2 exact; c3,c4,c5 extracted, c6,c7 extracted given c5=3/2)
def f0(p): return series(p,S)
q2=2.0; p2=pf(q2)
c8=(T(q2)-f0(p2))/p2**8
def f1(p): return f0(p)+c8*p**8
# two-constant version, fitted on q=2,3
P=np.array([pf(2.0),pf(3.0)]); M=np.array([T(2.0),T(3.0)])
A=np.array([[p**8,p**9] for p in P])/M[:,None]; b=(M-f0(P))/M
a2=np.linalg.solve(A,b)
f2=lambda p:f0(p)+a2[0]*p**8+a2[1]*p**9
S5=lambda p:series(p,S[:6])
qs=[1.25,1.5,1.75,2,2.25,2.5,2.75,3,3.5,4,5,6,7,8,9,10,12,14,16,20,24,32,48,64,128,512]
rows=[]
print('c8=%.3f  c8,c9(2-const)=%.3f,%.2f'%(c8,*a2))
print('%6s %7s %12s %9s %9s %9s %9s'%('q','p','mu(n->inf)','S5','S7','S7+c8','S7+c8c9'))
for q in qs:
    if q not in D: continue
    p=pf(q); t=T(q)
    r=[(f(p)-t)/t for f in (S5,f0,f1,f2)]
    rows.append(dict(q=q,p=p,mu=t,rel_S5=r[0],rel_S7=r[1],rel_S7c8=r[2],rel_S7c8c9=r[3]))
    print('%6g %7.4f %12.9f '%(q,p,t)+' '.join('%+9.1e'%x for x in r))
json.dump(dict(coeffs=S,c8_fit_q2=c8,c8c9_fit_q2q3=list(a2),rows=rows),open('results/muq/summary.json','w'),indent=1)
