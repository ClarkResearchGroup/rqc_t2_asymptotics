# truncated lumped wall operator on infinite tree: eigenvalues near mu(p0)
import sys, numpy as np, time
import mu_series_exact as M
m=int(sys.argv[1])
sp=M.Space(None)
root=sp.oid(frozenset([2]))
layer=[root]; seen={root}
for it in range(m):
    nxt=[]
    for i in layer:
        for j,d in sp.neighbours(i):
            if j not in seen: seen.add(j); nxt.append(j)
    layer=nxt
ids=sorted(seen); idx={i:a for a,i in enumerate(ids)}
n=len(ids); print('m',m,'orbits',n,flush=True)
W=np.zeros((n,n)); diag=np.zeros(n)
for i in ids:
    diag[idx[i]]=sp.size[i]
    for j,d in sp.neighbours(i):
        if j in idx: W[idx[i],idx[j]]=d     # (A u)(S) = |S|u(S) - p sum deg u(T)
nw=diag.copy()
np.save('results/guess_var/trunc_W_m%d.npy'%m,W); np.save('results/guess_var/trunc_n_m%d.npy'%m,nw)
def eigs(p):
    A=np.diag(nw)-p*W
    return np.linalg.eigvals(A)
# check real p
for p in [0.1,0.3]:
    e=eigs(p); print('p',p,'min real eig',np.sort(e.real)[:3],flush=True)
p0=-0.2865+0.3425j
e=eigs(p0)
d=np.abs(e-(1.722+0.094j)); o=np.argsort(d)[:6]
print('eigs near mu0 at p0:',e[o])
