import numpy as np
from scipy.optimize import least_squares
from muq_load import load
D=load()
pf=lambda q:q/(q*q+1)
def truth(q):
    d=D[q]; ns=sorted({k[0] for k in d}); n=ns[-1]
    ks=[k for k in d if k[0]==n]; return d[max(ks,key=lambda k:k[1])]
# overrides with n=255 TTN values (ttn_dmrg_tight.md)
REF={2.0:0.337774046,3.0:0.552307008,4.0:0.671730727}
def T(q): return REF.get(q, truth(q))
c_exact=[1,-1,-2]
c_ext=[2.0,-3.0,1.5]        # c3,c4,c5 extracted (c3,c4 probably exact)
def series(p,c): return sum(ci*p**i for i,ci in enumerate(c))
def pade(c,m,n):
    # [m/n] from coefficients c0..c_{m+n}
    c=np.array(c,float)
    A=np.array([[c[m+i-j] if m+i-j>=0 else 0 for j in range(1,n+1)] for i in range(1,n+1)])
    b=-np.array([c[m+i] for i in range(1,n+1)])
    bq=np.linalg.solve(A,b) if n>0 else np.array([])
    den=np.concatenate([[1],bq])
    num=np.array([sum(c[i-j]*den[j] for j in range(0,min(i,n)+1)) for i in range(m+1)])
    return lambda p: np.polyval(num[::-1],p)/np.polyval(den[::-1],p)
if __name__=='__main__':
    qs=sorted(q for q in D if 2<=q<=64 and q in D)
    tr=np.array([T(q) for q in qs]); P=np.array([pf(q) for q in qs])
    forms={}
    c5=c_exact+c_ext
    forms['S3(1-p-2p2+2p3)']=lambda p:series(p,c5[:4])
    forms['S4']=lambda p:series(p,c5[:5])
    forms['S5']=lambda p:series(p,c5[:6])
    for (m,n) in [(2,2),(3,2),(2,3),(3,3),(4,1),(3,1),(4,2),(2,1),(5,0)]:
        if m+n<=5: forms[f'Pade[{m}/{n}] c0..c{m+n}']=pade(c5,m,n)
    print('q   ',' '.join(f'{q:7g}' for q in qs[:12]))
    for k,f in forms.items():
        rel=(f(P)-tr)/tr
        sel=[i for i,q in enumerate(qs) if q>=2]
        print(f'{k:22s}',' '.join(f'{r:+.1e}' for r in rel[:12]),'max',np.abs(rel).max())
