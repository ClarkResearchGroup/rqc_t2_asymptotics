import sys, numpy as np
m=int(sys.argv[1])
W=np.load('results/guess_var/trunc_W_m%d.npy'%m); nw=np.load('results/guess_var/trunc_n_m%d.npy'%m)
def pair(p,target):
    e=np.linalg.eigvals(np.diag(nw)-p*W)
    o=np.argsort(np.abs(e-target))[:2]
    return e[o]
def disc(p,target):
    a,b=pair(p,target); return (a-b)**2, (a+b)/2
target=1.76+0.12j
p=complex(-0.2865,0.3425)
# secant on disc(p)=0
d0,t=disc(p,target); p1=p+0.01*(1+1j)
d1,t=disc(p1,t)
for it in range(25):
    pn=p1-d1*(p1-p)/(d1-d0)
    p,d0=p1,d1
    p1=pn; d1,t=disc(p1,t)
    if abs(d1)<1e-12: break
print('m',m,'orbits',len(nw),'p_EP=%.5f%+.5fi'%(p1.real,p1.imag),' lambda_EP=%.4f%+.4fi'%(t.real,t.imag),'|disc|=%.1e'%abs(d1), 'iters',it)
