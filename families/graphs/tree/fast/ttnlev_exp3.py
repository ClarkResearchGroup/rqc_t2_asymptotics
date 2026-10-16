"""Dirichlet-4 over exact V_3: lam, omega, RDM spectrum of the level-3 block, and truncation test."""
import sys, time, math, json
import numpy as np, scipy.sparse as sp
sys.path.insert(0,'.')
import ttnlev_lib as T
q=float(sys.argv[1]) if len(sys.argv)>1 else 2.0
m=T.Model(q)
ch=T.leaf_block(m)
for L in range(1,4):
    ch=T.build_level(m,ch,T.sym_basis(ch['c']))
c=ch['c']
chs=dict(ch)
for k in ('H','n','sp'): chs[k]=sp.csr_matrix(np.where(np.abs(ch[k])<1e-14,0,ch[k]))
t0=time.time()
w,Phi=T.top_solve(m,chs,tol=1e-11)
f0=abs(T.f0_of(m,chs,Phi[0]))
print('Dirichlet4 exact V3: lam=%.12f omega=%.6f'%(w[0],f0*f0/8),'t=%.1f'%(time.time()-t0),flush=True)
rho=T.rdm_child(Phi[0])
ev,U=np.linalg.eigh(rho); ev=ev[::-1]; U=U[:,::-1]
print('rho trace',ev.sum())
print('rho spectrum:',' '.join('%.2e'%e for e in ev[:60]))
np.save('/tmp/ttnlev_rho3_q%g.npy'%q,rho)
# truncated child
for chi in (10,20,30,40,60,80,120):
    W=U[:,:chi]
    # include vacuum explicitly
    v=np.zeros(c); v[0]=1.0
    W=W-np.outer(v,v@W); Q,_=np.linalg.qr(np.hstack([v[:,None],W]))
    Q=Q[:,:chi]
    cc=T.rotate(ch,Q)
    w2,Phi2=T.top_solve(m,cc,tol=1e-12)
    f2=abs(T.f0_of(m,cc,Phi2[0]))
    print('chi',chi,'lam=%.12f dlam=%.2e'%(w2[0],w2[0]-w[0]),'omega=%.6f'%(f2*f2/8),'d=%.2e'%(f2*f2/8-f0*f0/8),flush=True)
