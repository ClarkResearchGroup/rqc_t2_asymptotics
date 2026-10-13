"""Exact mixed-sector lam1(n), q=2, n=4..16 by sparse eigsh on full 2^n space -> results/relstrong/lam1.json"""
import os,sys,json,numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
_HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.dirname(_HERE))))
from families.graphs.tree.shape_lumped import build_tree
from families.graphs.tree.eigfn_anatomy import build_M_sector
from shared.kernels import stationary
out={}
for n in range(4,17):
    edges,_,_=build_tree(n,2); M=build_M_sector(n,edges,'mixed'); pi=stationary(n,2,'mixed')
    idx=np.nonzero(pi>0)[0]; sp=np.sqrt(pi[idx]); S=diags(sp)@M[idx][:,idx]@diags(1/sp); S=(S+S.T)*.5
    ev=np.sort(eigsh(S,k=4,which='LA',return_eigenvectors=False))[::-1]
    out[n]=[float(x) for x in ev]; print(n,ev,flush=True)
json.dump(out,open(os.path.join(_HERE,'results','relstrong','lam1.json'),'w'))
