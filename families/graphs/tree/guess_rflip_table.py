#!/usr/bin/env python3
"""Collect mu_r(q) from results/guess_rflip/mu_r*_D*.json; D-extrapolate (Aitken on last 3 D); compare to TTN mu(q)."""
import json, glob, re, numpy as np, collections
QT=[1.25,1.5,1.75,2,2.5,3,4,8]
# true mu: largest n from e1.jsonl, geometric extrapolation in n when 3 sizes exist
rows=collections.defaultdict(dict)
for l in open('results/muq/e1.jsonl'):
    d=json.loads(l)
    if d['status']=='ok' and d['chi']>=12: rows[d['q']][d['n']]=d['E_S']
true={}
for q in QT:
    ns=sorted(rows[q]); v=[rows[q][n] for n in ns]
    if len(v)>=3:
        d1,d2=v[-2]-v[-3],v[-1]-v[-2]; rho=d2/d1 if abs(d1)>0 else 0.07
        rho=min(max(rho,0.02),0.2); true[q]=v[-1]+d2*rho/(1-rho)
    elif len(v)==2:
        d2=v[-1]-v[-2]; rho=0.07; true[q]=v[-1]+d2*rho/(1-rho)
    else: true[q]=v[-1]
true[2]=0.33777405; true[3]=0.55230701; true[4]=0.67173073
data=collections.defaultdict(dict)
for f in glob.glob('results/guess_rflip/mu_r*_D*.json'):
    r,D=map(int,re.findall(r'mu_r(\d+)_D(\d+)',f)[0]); data[r][D]=json.load(open(f))
def best(r,q):
    Ds=sorted(data[r]); v=[data[r][D][str(q if q!=int(q) else float(q))][0] if str(q) in data[r][D] else data[r][D][str(float(q))][0] for D in Ds]
    # the keys are str(q) with q float from QS e.g. '2' or '1.25'
    return Ds,v
def key(q): return str(q) if str(q) in next(iter(next(iter(data.values())).values())) else str(int(q))
def aitken(v):
    a,b,c=v[-3:]; den=(c-b)-(b-a)
    return c if abs(den)<1e-15 else c-(c-b)**2/den
tab={}
for r in sorted(data):
    for q in QT:
        Ds=sorted(data[r]); v=[data[r][D][key(q)][0] for D in Ds]
        tab[(r,q)]=(Ds,v)
out=[]
print('mu_r(q), best D (D-extrapolated by Aitken where >=3 D), and relative error vs true mu')
print('q     true        '+'  '.join('r=%d'%r for r in sorted(data)))
for q in QT:
    line=f'{q:<5} {true[q]:.8f} '
    for r in sorted(data):
        Ds,v=tab[(r,q)]
        m=aitken(v) if len(v)>=3 else v[-1]
        line+=f' {(m-true[q])/true[q]:+.2e}'
    print(line)
print('D-convergence detail (Ds, values) at q=2 and q=1.25')
for r in sorted(data):
    for q in (2,1.25):
        Ds,v=tab[(r,q)]; print(r,q,Ds,[f'{x:.8f}' for x in v])
json.dump({str(k):v for k,v in tab.items()},open('results/guess_rflip/table_raw.json','w'))

# ---- acceleration across r (on D-extrapolated values) ----
def wynn(seq):
    """Wynn epsilon; returns list of the even-column estimates (last of each column)."""
    e_prev=[0.0]*(len(seq)+1); e=list(seq); ests=[e[-1]]
    cols=[e_prev,e]
    for k in range(len(seq)-1):
        new=[]
        for i in range(len(cols[-1])-1):
            d=cols[-1][i+1]-cols[-1][i]
            new.append(cols[-2][i+1]+(1/d if d!=0 else 1e300))
        cols.append(new)
        if k%2==1 and new: ests.append(new[-1])
    return ests
print('\nrel. error after acceleration across r (using r=1..R of D-extrapolated mu_r)')
print('q     R=6 plain   Aitken(4,5,6)  Aitken(3,4,5)  Wynn(1..6) Wynn(1..5) Wynn(2..6)')
accel={}
for q in QT:
    m=[]
    for r in sorted(data):
        Ds,v=tab[(r,q)]; m.append(aitken(v) if len(v)>=3 else v[-1])
    m=np.array(m); t=true[q]
    ait6=aitken(list(m[:6])); ait5=aitken(list(m[:5]))
    w=[wynn(list(m[a:b]))[-1] for (a,b) in ((0,6),(0,5),(1,6))]
    accel[q]=dict(plain=m[-1],ait6=ait6,ait5=ait5,wynn=w)
    f=lambda x:(x-t)/t
    print(f'{q:<5} {f(m[-1]):+.2e}   {f(ait6):+.2e}     {f(ait5):+.2e}     '+'  '.join(f'{f(x):+.2e}' for x in w))
print('\nmu_r (D-extrapolated) at all q incl. 1.05,1.1:')
for q in [1.05,1.1]+QT:
    kk=str(q) if str(q) in data[2][16] else str(int(q))
    m=[]
    for r in sorted(data):
        v=[data[r][D][kk][0] for D in sorted(data[r])]; m.append(aitken(v) if len(v)>=3 else v[-1])
    print(q,[f'{x:.5f}' for x in m], 'Aitken(4,5,6)=%.5f'%aitken(m[-3:]))
