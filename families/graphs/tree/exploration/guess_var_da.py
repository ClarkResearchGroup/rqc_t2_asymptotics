import json, mpmath as mp, itertools
from fractions import Fraction
mp.mp.dps=60
c=json.load(open('results/museries/coeffs.json'))['coeffs']
C=[mp.mpf(Fraction(c[f'c{k}']).numerator)/Fraction(c[f'c{k}']).denominator for k in range(17)]

def da1(dq,dr,ds,co=C,K=None):
    # Q f' - R f - S = 0 through order p^(Nord-1); f' coeffs d_j=(j+1)c_{j+1}
    n_unk=(dq+1)+(dr+1)+(ds+1)
    Nord=n_unk-1   # equations count with normalization Q(0)... use nullspace instead: need n_unk-1 eqs
    # f' known up to order 15 (needs c16) -> eq index m<=15
    if Nord>16: return None
    d=[(j+1)*co[j+1] for j in range(16)]
    rows=[]
    for m in range(Nord):
        row=[]
        for i in range(dq+1): row.append(d[m-i] if 0<=m-i<16 else 0)
        for i in range(dr+1): row.append(-co[m-i] if m-i>=0 else 0)
        for i in range(ds+1): row.append(-1 if m==i else 0)
        rows.append(row)
    A=mp.matrix(rows)
    # nullspace: fix Q coefficient normalization by setting last Q coeff =1 -> solve
    # use SVD-free: set Q[dq]=1
    cols=list(range(n_unk)); fixed=dq
    free=[j for j in cols if j!=fixed]
    M=mp.matrix(Nord,len(free)); b=mp.matrix(Nord,1)
    for r in range(Nord):
        for jj,j in enumerate(free): M[r,jj]=A[r,j]
        b[r]=-A[r,fixed]
    try: x=mp.lu_solve(M,b)
    except ZeroDivisionError: return None
    v=[None]*n_unk
    for jj,j in enumerate(free): v[j]=x[jj]
    v[fixed]=mp.mpf(1)
    Q=v[:dq+1]; R=v[dq+1:dq+1+dr+1]
    return Q,R
def analyze(Q,R,rmax=0.9):
    roots=mp.polyroots(Q[::-1],maxsteps=500,extraprec=200)
    dQ=[i*Q[i] for i in range(1,len(Q))]
    out=[]
    for z in roots:
        if abs(z)<rmax:
            # f' ~ R/Q f -> f~(z-p)^(g), g = -R(z)/Q'(z)?  f'/f = R/Q ≈ R(z)/(Q'(z)(p-z)) => f ~ (p-z)^{R/Q'}
            g=mp.polyval(R[::-1],z)/mp.polyval(dQ[::-1],z)
            out.append((z,g))
    return sorted(out,key=lambda t:abs(t[0]))
import sys
if __name__=="__main__":
    res=[]
    for dq in range(3,9):
      for dr in range(3,9):
        for ds in range(0,9):
            if (dq+1)+(dr+1)+(ds+1)-1>16: continue
            if (dq+1)+(dr+1)+(ds+1)-1<13: continue
            out=da1(dq,dr,ds)
            if out is None: continue
            sing=analyze(*out)
            print(dq,dr,ds,' '.join(f"[{mp.nstr(z,5)} g={mp.nstr(g,4)}]" for z,g in sing[:5]))
