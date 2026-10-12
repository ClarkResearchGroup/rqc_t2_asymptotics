import json, sympy as sp
from sympy import Rational as R
c=json.load(open('results/museries/coeffs.json'))['coeffs']
C=[R(c[f'c{k}']) for k in range(17)]
t=sp.symbols('t')
N=17
def mu_of(pexpr, order=N):
    # series of sum c_k pexpr^k in t, to t^order
    ps=sp.series(pexpr,t,0,order+1).removeO()
    tot=0; pw=1
    for k in range(N):
        tot+=C[k]*pw
        pw=sp.expand(pw*ps); pw=sum(pw.coeff(t,j)*t**j for j in range(order+1))
    return sp.expand(tot)
def show(name,e,order=N):
    co=[sp.nsimplify(e.coeff(t,j)) for j in range(order+1)]
    print(name); 
    for j,x in enumerate(co): print('  ',j,x,float(x))
# x=1/q : p = t/(1+t^2)
show('x=1/q (order<=16)',mu_of(t/(1+t**2),16),16)
# s=1/sqrt(q^2+1): p= s*sqrt(1-s^2)
show('s=sqrt(b)',mu_of(t*sp.sqrt(1-t**2),16),16)
# v = 1-u =2/(q+1)? p=(1-u^2)/(2(1+u^2)) ; u=1-v
