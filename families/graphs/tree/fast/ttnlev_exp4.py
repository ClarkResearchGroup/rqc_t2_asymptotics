"""Cheap look-ahead: replace exact V3 (1806) by its m lowest eigenvectors of H3+dir*n (+vacuum)."""
import sys, time
import numpy as np, scipy.sparse as sp
sys.path.insert(0,'.')
import ttnlev_lib as T, ttnlev_ladder as Lr
q=float(sys.argv[1]); m=T.Model(q)
chs=Lr.exact_levels(m,3); V3=chs[3]
H=V3['H']+m.dir*V3['n']
H=H.copy(); 
w,U=np.linalg.eigh(H)
print('lowest H3D eigs',w[:8])
for mm in [int(a) for a in sys.argv[2:]]:
    idx=[i for i in range(len(w)) if w[i]>1e-9][:mm]
    v=np.zeros(1806); v[0]=1
    W=np.hstack([v[:,None],U[:,idx]])
    ch=T.rotate(V3,W)
    t0=time.time()
    lam,Ph,its,rn=T.top_solve_dav(m,ch,tol=1e-11)
    f0=T.f0_of(m,ch,Ph)
    print('m',mm,'lam=%.12f omega=%.6f its %d t=%.1f'%(lam,f0*f0/8,its,time.time()-t0),flush=True)
