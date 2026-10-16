"""How many V3 states does Dirichlet-5 need?  kept-k scan of lam_5, omega_5 (canopy or root)."""
import sys, time, json
import numpy as np
sys.path.insert(0,'.')
import ttnlev_lib as T, ttnlev_ladder as Lr
geo=sys.argv[1]; q=float(sys.argv[2]); gmax=float(sys.argv[3]); ks=[int(a) for a in sys.argv[4:]]
m=T.Model(q)
if geo=='root': m.bottom_pot=2*(1-m.a2)
chs=Lr.exact_levels(m,3); V3=chs[3]
z=np.load('results/ttnlev_cache/phi4_%s_q%g.npz'%(geo,q)); Ph=z['Ph']
c=V3['c']
M1=Ph.transpose(1,0,2).reshape(c,-1)
Ms=[M1] if geo=='canopy' else [M1,Ph.transpose(2,0,1).reshape(c,-1)]
V3d=Lr.dense(V3)
for k in ks:
    t0=time.time()
    W,w=Lr.select_svd(Ms,k+1,0.0,V3['g'],np.outer(np.array([1.0,m.x]),V3['g']).ravel(),0.0,gmax)
    cc=T.rotate(V3d,W)
    nxt=Lr.sparsify(T.build_level(m,cc,T.sym_basis(cc['c'])))
    v0=Lr.lift_start(Ph,W,geo)
    lam,Ph5,its,rn=T.top_solve_dav(m,nxt,v0=v0,tol=float(__import__('os').environ.get('TOL','1e-12')),kind=geo)
    f0=T.f0_of(m,nxt,Ph5)
    val=f0*f0/2**4 if geo=='canopy' else f0*f0
    print(json.dumps(dict(geo=geo,q=q,gmax=gmax,k=k,c=nxt['c'],lam5=lam,val5=val,its=its,t=round(time.time()-t0,1),w_k=float(w[k-1]) if k-1<len(w) else 0)),flush=True)
