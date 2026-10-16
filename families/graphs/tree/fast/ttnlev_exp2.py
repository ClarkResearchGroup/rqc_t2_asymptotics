import sys, time, math
import numpy as np, scipy.sparse as sp
sys.path.insert(0,'.')
import ttnlev_lib as T
q=float(sys.argv[1]) if len(sys.argv)>1 else 2.0
m=T.Model(q)
ch=T.leaf_block(m)
for L in range(1,4):
    ch=T.build_level(m,ch,T.sym_basis(ch['c']))
print('V3 dim',ch['c'])
def spar(A,tol=1e-14):
    A=np.where(np.abs(A)<tol,0,A); return sp.csr_matrix(A)
for k in ('H','n','sp'):
    ch[k]=spar(ch[k]); print(k,ch[k].nnz)
np.savez('/tmp/ttnlev_V3_q%g.npz'%q, H=ch['H'].toarray(), n=ch['n'].toarray(), sp=ch['sp'].toarray(), g=ch['g'])
c=ch['c']; X=np.random.rand(2,c,c); X=X+X.transpose(0,2,1)
t0=time.time(); Y=T.apply_Hdir(m,ch,X); print('matvec',time.time()-t0)
