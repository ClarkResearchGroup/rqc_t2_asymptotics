#!/usr/bin/env python3
"""mu_r(p): branch of lowest eigenvalue of diag(D)+p V connected to 1 at p=0, by continuation.
usage: guess_rflip_eig.py r Dmax   -> results/guess_rflip/mu_r{r}_D{Dmax}.json (mu at table q's)"""
import sys, json, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
QS=[1.05,1.1,1.25,1.5,1.75,2,2.5,3,4,8]
def load(r,D):
    z=np.load(f'results/guess_rflip/op_r{r}_D{D}.npz'); n=int(z['n'])
    V=sp.csr_matrix((z['V'],z['ind'],z['ptr']),shape=(n,n)); return z['D'],V
def track(Dg,V,ps):
    """lowest real eigenvalue of diag(Dg)+p V (ARPACK 'SR'); equals the branch connected to 1 at p=0 for p>0 (checked vs dense continuation)."""
    n=len(Dg); res={}
    for p in ps:
        A=(sp.diags(Dg)+p*V).tocsr()
        if n<=400:
            w=np.linalg.eigvals(A.toarray())
        else:
            w=sl.eigs(A,k=2,which='SR',ncv=60,tol=1e-13,return_eigenvectors=False,maxiter=20000)
        k=np.argmin(w.real); res[p]=(float(w[k].real),float(abs(w[k].imag)))
    return res
if __name__=='__main__':
    r=int(sys.argv[1]); D=int(sys.argv[2])
    Dg,V=load(r,D)
    ps=[q/(q*q+1) for q in QS]; ps=sorted(ps)
    res=track(Dg,V,ps)
    out={str(q):res[q/(q*q+1)] for q in QS}
    json.dump(out,open(f'results/guess_rflip/mu_r{r}_D{D}.json','w'))
    for q in QS: print(q,out[str(q)])
