import sys, time, math
import numpy as np
sys.path.insert(0,'.')
import ttnlev_lib as T
q=float(sys.argv[1]) if len(sys.argv)>1 else 2.0
m=T.Model(q)
ch=T.leaf_block(m)
levels=[ch]
for L in range(1,4):
    t0=time.time()
    w,Phi=T.top_solve(m,levels[-1])
    f0=T.f0_of(m,levels[-1],Phi[0])
    if f0<0: f0=-f0
    print('Dirichlet',L,'lam=%.10f'%w[0],'f0^2=%.6f'%(f0*f0),'omega=f0^2/2^(L-1)=%.6f'%(f0*f0/2**(L-1)),'c_child',levels[-1]['c'],'t=%.1f'%(time.time()-t0))
    if L<3:
        Cb=T.sym_basis(levels[-1]['c'])
        levels.append(T.build_level(m,levels[-1],Cb))
        print(' built level',L,'dim',levels[-1]['c'])
