import json
from fractions import Fraction as F
N=16
c=[F(x) for x in json.load(open('results/museries/coeffs.json'))['coeffs'].values()]
def trunc(a,n): return (list(a)+[F(0)]*(n+1))[:n+1]
def mul(a,b,n=N):
    r=[F(0)]*(n+1)
    for i,x in enumerate(a[:n+1]):
        if x==0: continue
        for j,y in enumerate(b[:n+1-i]): r[i+j]+=x*y
    return r
def add(a,b): return [x+y for x,y in zip(a,b)]
def scal(a,s): return [x*s for x in a]
def deriv(a): return [i*a[i] for i in range(1,len(a))]  # length-1
def inv(a,n=N):
    r=[F(0)]*(n+1); r[0]=1/a[0]
    for k in range(1,n+1):
        r[k]=-sum(a[j]*r[k-j] for j in range(1,k+1) if j<len(a))/a[0]
    return r
def log(a,n=N):  # a[0]=1
    d=deriv(a); q=mul(d,inv(a,n),n-1)
    return [F(0)]+[q[i]/(i+1) for i in range(n)]
def pw(a,k,n=N):
    r=[F(1)]+[F(0)]*n
    for _ in range(k): r=mul(r,a,n)
    return r
def pshift(a,m): return [F(0)]*m+list(a)
def nullspace(cols,n):
    """cols: list of series (length n). return nullspace basis of matrix with these columns"""
    m=len(cols)
    rows=[[cols[j][i] for j in range(m)] for i in range(n)]
    piv=[];r=0
    for col in range(m):
        p=None
        for i in range(r,n):
            if rows[i][col]!=0: p=i;break
        if p is None: continue
        rows[r],rows[p]=rows[p],rows[r]
        pv=rows[r][col]; rows[r]=[x/pv for x in rows[r]]
        for i in range(n):
            if i!=r and rows[i][col]!=0:
                f=rows[i][col]; rows[i]=[x-f*y for x,y in zip(rows[i],rows[r])]
        piv.append(col); r+=1
    free=[j for j in range(m) if j not in piv]
    basis=[]
    for f in free:
        v=[F(0)]*m; v[f]=F(1)
        for k,pc in enumerate(piv): v[pc]=-rows[k][f]
        basis.append(v)
    return basis
def fmt(f): return str(f)
