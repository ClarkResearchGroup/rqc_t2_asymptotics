import numpy as np
from muq_forms import D, pf, T, pade, series
Q_TEST=[2,2.25,2.5,2.75,3,3.5,4,5]
S4c=[1,-1,-2,2,-3]
# ---- extraction of c6,c7,(c8) from q in [5,64] with c0..c5 fixed (c5=3/2)
def extract(lo=5,hi=64,k=2,c5=1.5,excl=()):
    qs=[q for q in sorted(D) if lo<=q<=hi and q not in excl]
    P=np.array([pf(q) for q in qs]); M=np.array([T(q) for q in qs])
    G=(M-series(P,S4c+[c5]))/P**6      # = c6 + c7 p + ...
    w=P**6/1e-12; w=np.minimum(w,1)
    A=np.vander(P,k,increasing=True)
    c=np.linalg.lstsq(A*w[:,None],G*w,rcond=None)[0]
    return c
if __name__=='__main__':
    print('extract c6,c7 windows:')
    for lo in (5,6,7,8): 
        for k in (2,3,4): print(lo,k,np.round(extract(lo,64,k),3))

def table(forms, qs=Q_TEST):
    print(f'{"form":34s}'+' '.join(f'{q:>8g}' for q in qs)+'    max    mean')
    for name,f in forms.items():
        rel=np.array([(f(pf(q))-T(q))/T(q) for q in qs])
        print(f'{name:34s}'+' '.join(f'{r:+8.1e}' for r in rel)+f' {np.abs(rel).max():8.1e} {np.abs(rel).mean():8.1e}')
def run():
    c67=extract(5,64,3)      # c6,c7,c8 extracted
    c6,c7,c8=c67
    cs5=S4c+[1.5]
    forms={}
    forms['S4 (c0..c4)']=lambda p:series(p,S4c)
    forms['S5 (c0..c5)']=lambda p:series(p,cs5)
    forms['S6 (c6 extr)']=lambda p:series(p,cs5+[c6])
    forms['S7 (c6,c7 extr)']=lambda p:series(p,cs5+[c6,c7])
    forms['S8 (c6,c7,c8 extr)']=lambda p:series(p,cs5+[c6,c7,c8])
    c7l=cs5+[c6,c7]
    for m,n in [(5,2),(4,3),(3,4),(2,5),(6,1),(3,3),(4,2),(2,3),(3,2)]:
        forms[f'Pade[{m}/{n}] c0..c{m+n}']=pade(c7l,m,n)
    table(forms)
if __name__=='__main__': run()

def fit_tail(base_c, powers, train):
    """mu = series(base_c) + sum a_j p^powers[j]; a fitted by least squares in RELATIVE error on train q's."""
    P=np.array([pf(q) for q in train]); M=np.array([T(q) for q in train])
    A=np.array([[p**k for k in powers] for p in P])/M[:,None]
    b=(M-series(P,base_c))/M
    a=np.linalg.lstsq(A,b,rcond=None)[0]
    return a, (lambda p: series(p,base_c)+sum(aj*p**k for aj,k in zip(a,powers)))
def run2():
    c6,c7,c8=extract(5,64,3)
    cs5=S4c+[1.5]
    for train in ([2],[2,3],[3],[3,4],[2.5],[2,4]):
        print('train',train)
        forms={}
        a,f=fit_tail(cs5,[7],train);              forms[f'S5+c6extr..: fit p^7={a[0]:.2f}']=None
        a,f1=fit_tail(cs5+[c6],[7],train); forms[f'S6 + fit c7={a[0]:.3f}']=f1
        a,f2=fit_tail(cs5+[c6,c7],[8],train); forms[f'S7 + fit c8={a[0]:.3f}']=f2
        a,f3=fit_tail(cs5,[6,7],train) if len(train)>=2 else (None,None)
        if f3: forms[f'S5 + fit c6,c7={a[0]:.3f},{a[1]:.2f}']=f3
        a,f4=fit_tail(cs5+[c6,c7],[8,9],train) if len(train)>=2 else (None,None)
        if f4: forms[f'S7 + fit c8,c9={a[0]:.2f},{a[1]:.1f}']=f4
        forms={k:v for k,v in forms.items() if v}
        qt=[q for q in Q_TEST if q not in train]
        table(forms,qt)
if __name__=='__main__' : run2()
