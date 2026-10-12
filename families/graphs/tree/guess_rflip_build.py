#!/usr/bin/env python3
"""Build r-truncated lumped operator on infinite tree. usage: guess_rflip_build.py r Dmax
Saves results/guess_rflip/op_r{r}.npz with D (|S|), V (scatter matrix V[T,S]=-deg), root index 0.
Operator = diag(D) + p*V, p=q/(q^2+1)."""
import sys, time, numpy as np, scipy.sparse as sp
sys.path.insert(0,'.')
import mu_series_exact as M
import guess_lvl_trunc as G
r=int(sys.argv[1]); DM=int(sys.argv[2])
pred0=G.make_pred('nflip',r)
pred=lambda S: max(e.bit_length()-1 for e in S)<=DM and pred0(S)
class RS(M.Space):
    def neighbours(self,i):
        nb=self.nbrs[i]
        if nb is not None: return nb
        nb=super().neighbours(i)
        nb=[(j,d) for j,d in nb if pred(self.reps[j])]
        self.nbrs[i]=nb
        return nb
t=time.time()
S=RS(None)
root=S.oid(frozenset([2]))
# BFS properly
seen={root}; queue=[root]; k=0
while k<len(queue):
    i=queue[k]; k+=1
    for j,d in S.neighbours(i):
        if j not in seen: seen.add(j); queue.append(j)
n=len(queue)
idx={o:k for k,o in enumerate(queue)}
rows=[];cols=[];vals=[]
for i in queue:
    for j,d in S.neighbours(i):
        rows.append(idx[j]); cols.append(idx[i]); vals.append(-float(d))
V=sp.csr_matrix((vals,(rows,cols)),shape=(n,n))
D=np.array([S.size[o] for o in queue],float)
np.savez(f'results/guess_rflip/op_r{r}_D{DM}.npz',D=D,V=V.data,ind=V.indices,ptr=V.indptr,n=n)
print('r',r,'Dmax',DM,'orbits',n,'t=%.1f'%(time.time()-t))
