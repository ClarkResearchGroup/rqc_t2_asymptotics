"""Relative-strong measured amplitude lnA_eff(n) = ln(eps) + T(eps)*(-ln lam1), q=2.
Sources: reference/notions.json crossings (relative_strong), reference/spectral.json lambda1."""
import os
import json, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
H=os.path.join(ROOT, 'families/graphs/tree/')
def load(q=2):
    N=json.load(open(H+'reference/notions.json')); S=json.load(open(H+'reference/spectral.json'))
    lam={r['n']:r['lambda1'] for r in S['pattern_series'] if r['series']=='mixed/single_zero'}
    out={}
    for c in N['crossings']:
        if c['q']!=q or 'relative_strong' not in c: continue
        n=c['n']
        if n not in lam: continue
        rs=c['relative_strong']
        out[n]={e:(float(np.log(float(e))+rs[e]*(-np.log(lam[n]))) if rs.get(e) else None) for e in rs}
        out[n]['T3']=rs.get('0.001'); out[n]['lam']=lam[n]
    return out
if __name__=='__main__':
    o=load()
    for n in sorted(o): print(n,o[n])
