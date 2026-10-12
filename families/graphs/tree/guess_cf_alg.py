from guess_cf_core import *
import sympy as sp
from sympy import Matrix, Rational, factorint
cs=[Rational(v.numerator,v.denominator) for v in c]
# powers of mu series
def smul(a,b): return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(N)]
pw=[[Rational(1)]+[Rational(0)]*(N-1)]
for d in range(1,6): pw.append(smul(pw[-1],cs))
for d in range(1,5):
  for m in range(1,16):
    nun=(d+1)*(m+1)
    if nun>16: break
    cols=[]
    for i in range(d+1):
        for k in range(m+1):
            cols.append([0]*k+pw[i][:N-k])
    M=Matrix(cols).T
    ns=M.nullspace()
    if ns: print('ALG relation found',d,m,len(ns))
    else: print('no relation deg_mu',d,'deg_p',m,'unknowns',nun,'eqs',N)
