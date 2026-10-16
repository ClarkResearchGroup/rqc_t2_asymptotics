"""omega_5(k) with and without the g-correction vector in the basis selection (canopy, L=4 -> 5)."""
import sys, time, json, os
import numpy as np
sys.path.insert(0,'.')
import ttnlev_lib as T, ttnlev_ladder as Lr
geo=sys.argv[1]; q=float(sys.argv[2]); alpha=float(sys.argv[3]); ks=[int(a) for a in sys.argv[4:]]
m=T.Model(q)
if geo=='root': m.bottom_pot=2*(1-m.a2)
chs=Lr.exact_levels(m,3); V3=chs[3]; V3s=Lr.sparsify(V3)
z=np.load('results/ttnlev_cache/phi4_%s_q%g.npz'%(geo,q)); Ph=z['Ph']; lam4=float(z['lam'])
cz='results/ttnlev_cache/zeta4_%s_q%g.npy'%(geo,q)
t0=time.time()
if os.path.exists(cz): Z=np.load(cz)
else:
    Z,rn,it=T.correction_vector(m,V3s,lam4,Ph,kind=geo,tol=1e-8)
    np.save(cz,Z); print('cg',it,rn,time.time()-t0,flush=True)
c=V3['c']
def mats(P):
    M1=P.transpose(1,0,2).reshape(c,-1)
    return [M1] if geo=='canopy' else [M1,P.transpose(2,0,1).reshape(c,-1)]
Ms=mats(Ph)
Zn=Z/np.linalg.norm(Z)
Mz=[a*alpha for a in mats(Zn)]
V3d=Lr.dense(V3)
for k in ks:
    t0=time.time()
    W,w=Lr.select_svd(Ms+Mz if alpha>0 else Ms,k+1,0.0)
    cc=T.rotate(V3d,W)
    nxt=Lr.sparsify(T.build_level(m,cc,T.sym_basis(cc['c'])))
    v0=Lr.lift_start(Ph,W,geo)
    lam,Ph5,its,rn=T.top_solve_dav(m,nxt,v0=v0,tol=1e-12,kind=geo)
    f0=T.f0_of(m,nxt,Ph5)
    val=f0*f0/2**4 if geo=='canopy' else f0*f0
    print(json.dumps(dict(geo=geo,q=q,alpha=alpha,k=k,c=nxt['c'],lam5=lam,val5=val,its=its,t=round(time.time()-t0,1))),flush=True)
