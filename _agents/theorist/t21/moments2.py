"""Fractional moments of W, Mellin continuation done analytically on [0,1]:
   M(z) = sum_j (-1)^j mu_j /(j!(z+j))  +  int_1^inf u^{z-1} phi(u) du
   E[W^s] = M(-s)/Gamma(-s).
Gates: (i) reproduce integer moments off-integer; (ii) match direct Laplace for
negative moments; (iii) mu_j/j! must actually decay (series convergence)."""
import sys, mpmath as mp
sys.path.insert(0,'/Users/danielbelkin/vibecoding/rqc_t2_asymptotics/_agents/theorist/t20')
import koenigs
from branch import phi

def int_moments(q, K):
    lam = mp.mpf(2)/(q*q+1); m = mp.mpf(2*q*q)/(q*q+1)
    mu = [mp.mpf(1), mp.mpf(1)]
    for k in range(2, K+1):
        S = sum(mp.binomial(k,j)*mu[j]*mu[k-j] for j in range(1,k))
        mu.append((1-lam)*S/(m**k - m))
    return mu

def mellin(z, q, mu):
    z = mp.mpf(z)
    S = mp.nsum(lambda j: (-1)**int(j)*mu[int(j)]/(mp.factorial(int(j))*(z+int(j))),
                [0, len(mu)-1]) if False else \
        sum((-1)**j*mu[j]/(mp.factorial(j)*(z+j)) for j in range(len(mu)))
    I1 = mp.quad(lambda u: u**(z-1)*phi(u,q), [1, 10, 1e3, 1e6, 1e10, mp.inf])
    return S + I1

def EW(s, q, mu):
    return mellin(-mp.mpf(s), q, mu)/mp.gamma(-mp.mpf(s))

mp.mp.dps = 40
for q in (2,3):
    c = koenigs.constants(q); al = mp.mpf(c['alpha'])
    mu = int_moments(q, 90)
    print(f'--- q={q}  alpha={mp.nstr(al,10)} ---')
    print('  GATE(iii) mu_j/j! at j=20,50,89:',
          ' '.join(mp.nstr(mu[j]/mp.factorial(j),4) for j in (20,50,89)))
    for k in (2,3,4,5):
        v = EW(mp.mpf(k)+mp.mpf('1e-8'), q, mu)
        rel = abs(v-mu[k])/mu[k]
        print(f'  GATE(i)  E[W^{k}+1e-8] = {mp.nstr(v,12)}  recursion {mp.nstr(mu[k],12)}  rel {mp.nstr(rel,3)}')
    a = al*mp.mpf('0.6')
    lap = mp.quad(lambda s_: s_**(a-1)*phi(s_,q), [0,1,100,mp.mpf('1e5'),mp.mpf('1e9'),mp.inf])/mp.gamma(a)
    print(f'  GATE(ii) E[W^-{mp.nstr(a,6)}]: Mellin {mp.nstr(EW(-a,q,mu),12)}  Laplace {mp.nstr(lap,12)}')
    Ea, E2a = EW(al,q,mu), EW(2*al,q,mu)
    print(f'  E[W^alpha]  = {mp.nstr(Ea,10)}')
    print(f'  E[W^2alpha] = {mp.nstr(E2a,10)}')
    print(f'  E[W^alpha]^2= {mp.nstr(Ea**2,10)}')
    print(f'  E[W^2a]/E[W^a]^2 = {mp.nstr(E2a/Ea**2,10)}')
    W = mp.sqrt(2*mp.pi*(q*q-1))
    print(f'  width sqrt(2 pi (q^2-1)) = {mp.nstr(W,10)};  E[W^2a]*W = {mp.nstr(E2a*W,10)};'
          f'  E[W^2a]/W = {mp.nstr(E2a/W,10)}')
