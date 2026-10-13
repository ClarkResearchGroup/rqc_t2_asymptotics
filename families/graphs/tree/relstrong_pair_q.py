"""Pair (S/A) factor of the relative-strong amplitude at q=2,3,4: lnA_inf = ln max_b' |f1(b)f1(b')+f2(b)f2(b')|, vs 2 ln|f1(b)|. b=b_v single-zero at site v."""
import os,sys,numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
_HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.dirname(_HERE))))
from families.graphs.tree.shape_lumped import build_tree
from families.graphs.tree.eigfn_anatomy import build_M_sector
import families.graphs.tree.eigfn_anatomy as EA
from shared.kernels import stationary
for q,n,v in ((2,7,3),(3,7,3),(4,7,3),(3,15,7)):
    EA.Q=q
    edges,_,_=build_tree(n,2); M=build_M_sector(n,edges,'mixed'); pi=stationary(n,q,'mixed')
    idx=np.nonzero(pi>0)[0]; sp=np.sqrt(pi[idx]); S=diags(sp)@M[idx][:,idx]@diags(1/sp); S=(S+S.T)*.5
    ev,U=eigsh(S,k=5,which='LA'); o=np.argsort(-ev); ev=ev[o][1:]; U=U[:,o][:,1:]
    f=U/sp[:,None]; full=(1<<n)-1; b=full^(1<<v); ib=int(np.searchsorted(idx,b))
    sgn=np.sign(f[ib,0]); 
    g1=f[ib,0]*f[:,0]; g2=f[ib,0]*f[:,0]+f[ib,1]*f[:,1]
    print(f'q={q} n={n}: lam1,2,3={ev[:3].round(6)} 2ln|f1(bv)|={2*np.log(abs(f[ib,0])):.4f}  lnA_inf(S-only)={np.log(np.abs(g1).max()):.4f} lnA_inf(S+A)={np.log(np.abs(g2).max()):.4f} f2(bv)/f1(bv)={f[ib,1]/f[ib,0]:.4f}  argmax=bv:{idx[np.argmax(np.abs(g2))]==b}',flush=True)
