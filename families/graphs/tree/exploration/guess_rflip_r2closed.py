"""r=2 closed-form reduction (exact; verified vs truncated numerics to 1e-15 and vs exact series c_0..c_20 at p=0.01,0.02).
Left eigenvector y of diag(|S|)+pV on lumped orbits: (|S|-mu) y_S = p sum_T deg(S->T) y_T.
Head = 9 orbits (|S|<=5, walker at depth<=3). For walker depth l>=4 there are 6 orbits/level
(a,b = walker with root wall on same/other branch; alpha,beta = walker-hop intermediates; c,d = split-wall states, no walker hop).
Sectors S=a+b, U=a-b decouple in the tail; each is a 3-term recurrence with the decaying root
  sym : 2p k z^2 + (3pk - Om) z + p k = 0, k=2p/(5-mu-p), Om=4-mu-p-2p^2/(5-mu)   (with constant source, particular solution S*)
  anti: same with p -> -p (k'=2p/(5-mu+p)), no source.
Discriminants are sextics in mu (divided by (5-mu)^2(5-mu-+p)^2). Boundary values y11=alpha_4, y12=beta_4 follow from
S_4=S*+(S_3-S*)z, U_4=z' U_3. mu_2(p) = lowest root of det(9x9 head matrix; z,z') = 0.
"""
import sympy as sp, numpy as np, scipy.optimize as so
mu,p,z,zp=sp.symbols('mu p z zp')
y=sp.symbols('y0:9')
S3=y[5]+y[6]; U3=y[5]-y[6]
kap=2*p/(5-mu-p); kapp=2*p/(5-mu+p)
Om=4-mu-p-2*p**2/(5-mu)
# sym sector: 2 p kap z^2 + (3 p kap - Om) z + p kap = 0
Ssym=p*(6*y[0]+6*p*y[1]/(5-mu))/(Om-6*p*kap)
S4=Ssym+(S3-Ssym)*z
Sig4=kap*(S3+S4)
# antisym: (4-mu)u = p[2v_{l+1} - u + w + v_l], v=kapp(u_{l-1}+u_l), w=2p u/(5-mu)
Omp=4-mu+p-2*p**2/(5-mu)
# (4-mu+p-2p^2/(5-mu)) u_l = p[2 kapp(u_l+u_{l+1}) + kapp(u_{l-1}+u_l)]
# => 2 p kapp u_{l+1} + (3 p kapp - Omp) u_l + p kapp u_{l-1} = 0
U4=zp*U3
V4=kapp*(U3+U4)
a4a=(Sig4+V4)/2; b4b=(Sig4-V4)/2   # alpha_4, beta_4  (y11,y12)
y11,y12=a4a,b4b
eqs=[
 (1-mu)*y[0]-p*(y[0]+y[1]),
 (2-mu)*y[1]-p*(2*y[0]+2*y[4]),
 (4-mu)*y[2]-p*(2*y[1]+3*y[0]+y[3]+2*y[7]),
 (5-mu)*y[3]-p*(y[3]+3*y[1]+2*y[2]),
 (3-mu)*y[4]-p*(y[5]+2*y[1]),
 (4-mu)*y[5]-p*(y[6]+2*y[4]+3*y[0]+2*y11),
 (4-mu)*y[6]-p*(y[5]+y[7]+y[8]+3*y[0]+2*y12),
 (5-mu)*y[7]-p*(2*y[4]+2*y[6]+2*y[2]),
 (5-mu)*y[8]-p*(2*y[6]+3*y[1]),
]
A=sp.Matrix([[sp.diff(e,v) for v in y] for e in eqs])
detf=sp.lambdify((mu,p,z,zp),A.det(method='berkowitz') if False else A,'numpy')
def roots(m,pp):
    k=2*pp/(5-m-pp); kp=2*pp/(5-m+pp)
    Om_=4-m-pp-2*pp**2/(5-m); Omp_=4-m+pp-2*pp**2/(5-m)
    def small(a,b,c):
        d=np.sqrt(complex(b*b-4*a*c)); r=[(-b+d)/(2*a),(-b-d)/(2*a)]; return min(r,key=abs)
    return small(2*pp*k,3*pp*k-Om_,pp*k), small(2*pp*kp,3*pp*kp-Omp_,pp*kp)
def f(m,pp):
    zz,zzp=roots(m,pp)
    M=np.array(detf(m,pp,zz,zzp),dtype=complex)
    return np.linalg.det(M)
def mu2(pp,guess):
    return so.brentq(lambda m:f(m,pp).real,guess-0.05,guess+0.05) if False else so.newton(lambda m:f(m,pp).real,guess,tol=1e-14)
if __name__=='__main__':
    import json
    ref=json.load(open('results/guess_rflip/mu_r2_D16.json'))
    for q in [8,4,3,2.5,2,1.5,1.25,1.1]:
        pp=q/(q*q+1); m0=ref[str(float(q)) if str(float(q)) in ref else str(q)][0]
        print(q,m0,mu2(pp,m0+1e-3))
