"""Fits of the measured relative-strong amplitude lnA_eff(n) (q=2, mixed, eps=1e-3 crossing, and eps->1e-9 tail), several models.
Writes results/relstrong/fit_table.json and prints tables."""
import os
import json,numpy as np,os
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
H=os.path.join(ROOT, 'families/graphs/tree/')
R=H+'results/relstrong/'
N=json.load(open(H+'reference/notions.json'))
lam={}
for k,v in json.load(open(R+'lam1.json')).items(): lam[int(k)]=v[1]
lam.update({int(k):v['lam'] for k,v in json.load(open(R+'lam1_lumped.json')).items()})
lam[23]=0.9847590545903768; lam[24]=0.985436134759562
T3={c['n']:c['relative_strong']['0.001'] for c in N['crossings'] if c['q']==2 and 'relative_strong' in c}
T2={c['n']:c['relative_strong']['0.01'] for c in N['crossings'] if c['q']==2 and 'relative_strong' in c}
t3x={r['n']:r for r in json.load(open(H+'results/notions/task3_relative_strong_extra.json'))}
data={}
for n in range(4,25):
    if n not in T3 or n not in lam: continue
    l=-np.log(lam[n])
    d=dict(lnA3=np.log(1e-3)+T3[n]*l)
    if n in t3x:
        r=t3x[n]; d['lnAinf']=np.log(r['eps_final']['relative_strong_orbit_max'])+r['T_final']*l
        d['depth']=r['argmax_site_depth']
    data[n]=d
json.dump(data,open(R+'lnA_table.json','w'),indent=1)
def fit(ns,y,cols):
    A=np.array([[c(n) for c in cols] for n in ns]); y=np.array(y)
    co,res,rk,sv=np.linalg.lstsq(A,y,rcond=None); r=y-A@co
    return co,float(np.sqrt(np.mean(r**2))),float(np.max(np.abs(r))),r
one=lambda n:1.0; nn=lambda n:float(n); l2=lambda n:np.log2(n); ln2n=lambda n:n*np.log(2)
for key in ('lnA3','lnAinf'):
    print('=====',key)
    for lo in (4,7,11):
        ns=[n for n in data if n>=lo and key in data[n]]
        if len(ns)<5: continue
        y=[data[n][key] for n in ns]
        # model1: c*n (origin), model2: c n + b, model3: n ln2 + a log2 n + b, model4: n ln2 + b (a=0), model5: n ln2 + a log2^2 n + b
        out=[]
        for name,cols,fixed in (('c*n',[nn],None),('c*n+b',[nn,one],None),
                                ('nln2+a*log2n+b',[l2,one],'nln2'),('nln2+b',[one],'nln2'),
                                ('nln2+a*log2n^2+b',[lambda n:np.log2(n)**2,one],'nln2'),
                                ('c*n+a*log2n+b',[nn,l2,one],None)):
            yy=np.array(y)-(np.array([n*np.log(2) for n in ns]) if fixed else 0)
            co,rms,mx,r=fit(ns,yy,cols)
            out.append((name,co.round(4).tolist(),round(rms,3),round(mx,3)))
        print(f' n>={lo} (N={len(ns)}):')
        for o in out: print('   ',o)
