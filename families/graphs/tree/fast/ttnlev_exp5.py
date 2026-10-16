"""Krylov-enriched selection of the V3 subspace without the 1806-dim look-ahead."""
import sys, time
import numpy as np, scipy.sparse as sp
sys.path.insert(0,'.')
import ttnlev_lib as T, ttnlev_ladder as Lr
q=float(sys.argv[1]); chi=int(sys.argv[2]); m=T.Model(q)
chs=Lr.exact_levels(m,3); V3=chs[3]
H=V3['H']+m.dir*V3['n']
w,U=np.linalg.eigh(H)
idx=[i for i in range(len(w)) if w[i]>1e-9][:60]
v=np.zeros(1806); v[0]=1
S=np.hstack([v[:,None],U[:,idx]])
ops=[V3['H'],V3['n'],V3['sp'],V3['sp'].T]
t00=time.time()
for it in range(6):
    ch=T.rotate(V3,S)
    lam,Ph,its,rn=T.top_solve_dav(m,ch,tol=1e-11)
    f0=T.f0_of(m,ch,Ph)
    print(it,'dim',S.shape[1],'lam=%.12f omega=%.6f'%(lam,f0*f0/8),'t=%.1f'%(time.time()-t00),flush=True)
    rho=T.rdm_child(Ph)
    W,ev=Lr.select(rho,chi,1e-18)
    B=S@W      # chi states in the full V3 basis
    cols=[B]+[O@B for O in ops]
    Z=np.hstack(cols)
    # orthonormalise, vacuum first
    Q,R=np.linalg.qr(Z)
    # keep numerically independent columns
    keep=np.abs(np.diag(R))>1e-10
    S=Q[:,keep]
    # ensure vacuum is column 0 exactly
    v=np.zeros(1806); v[0]=1
    S=S-np.outer(v,v@S); 
    S,_=np.linalg.qr(np.hstack([v[:,None],S])); 
    S=S[:,:min(S.shape[1],300)]
