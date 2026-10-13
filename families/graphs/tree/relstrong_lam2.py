"""lam1(n), q=2 mixed, n in argv, via lumped Arnoldi (mn_exact.top_nontrivial_mode) at the relative-strong argmax site. -> results/relstrong/lam1_lumped.json"""
import os,sys,json,time,numpy as np
_HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.dirname(_HERE))))
from families.graphs.tree import mn_exact as ME
from families.graphs.tree.shape_lumped import build
from shared.kernels import edge_kernel
m=json.load(open(os.path.join(_HERE,'results','shape_lumped_merged.json')))
site={r['n']:r['argmax_site'] for r in m['rows'] if r['sector']=='mixed'}
p=os.path.join(_HERE,'results','relstrong','lam1_lumped.json')
res=json.load(open(p)) if os.path.exists(p) else {}
for n in map(int,sys.argv[1:]):
    t0=time.perf_counter()
    F=build(n,'mixed',site[n],query='single_zero',verbose=False)
    mode=ME.top_nontrivial_mode(F,edge_kernel(2,'mixed'),n,160,time.perf_counter()+250)
    res[str(n)]=dict(lam=mode['lam'][0],m_eff=mode['m_eff'],timed_out=mode['timed_out'],dim=mode['dim'],wall=time.perf_counter()-t0)
    print(n,res[str(n)],flush=True)
    json.dump(res,open(p,'w'))
