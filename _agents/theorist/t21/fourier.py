"""Fourier coefficients of Pi (the phi-frame / Lambda-frame modulation) and the
Gamma factor relating them to the modulation of the LEFT TAIL of W.

  Pi(x)  = sum_k pi_k e^{2 pi i k x},  phi(s) ~ s^-alpha Pi(log_m s)
  F(w)   = P(W<=w) = sum_k qq_k w^{alpha + 2 pi i k/ln m}   (Dubuc)
  Residue matching at z = alpha + 2 pi i k/ln m  gives   pi_k = Gamma(beta_k+1) qq_k.
So the two 1-periodic functions have the same period and Fourier support but
their coefficients differ by Gamma(alpha+1+2 pi i k/ln m)."""
import sys, mpmath as mp
sys.path.insert(0,'/Users/danielbelkin/vibecoding/rqc_t2_asymptotics/_agents/theorist/t20')
import koenigs
from branch import phi

mp.mp.dps = 60
for q in (2,3):
    c = koenigs.constants(q); al = mp.mpf(c['alpha']); m = mp.mpf(2*q*q)/(q*q+1)
    K = 40; M = 64
    vals = [phi(m**(K+mp.mpf(j)/M), q)*(m**(K+mp.mpf(j)/M))**al for j in range(M)]
    pi0 = sum(vals)/M
    pi1 = sum(vals[j]*mp.e**(-2j*mp.pi*1j*0 - 2*mp.pi*1j*j/M) for j in range(M))/M
    pi2 = sum(vals[j]*mp.e**(-4*mp.pi*1j*j/M) for j in range(M))/M
    om = 2*mp.pi/mp.log(m)
    G0 = mp.gamma(al+1); G1 = mp.gamma(al+1+1j*om); G2 = mp.gamma(al+1+2j*om)
    print(f'--- q={q}  alpha={mp.nstr(al,10)}  2pi/ln m = {mp.nstr(om,8)} ---')
    print(f'  pi_0 = {mp.nstr(pi0,12)}   |pi_1/pi_0| = {mp.nstr(abs(pi1/pi0),4)}'
          f'   |pi_2/pi_0| = {mp.nstr(abs(pi2/pi0),4)}')
    print(f'  Gamma(a+1) = {mp.nstr(G0,8)}   |Gamma(a+1+i w)| = {mp.nstr(abs(G1),4)}'
          f'   |Gamma(a+1+2i w)| = {mp.nstr(abs(G2),4)}')
    print(f'  amplification G0/|G1| = {mp.nstr(G0/abs(G1),6)}')
    print(f'  => |q_1/q_0| (LEFT-TAIL modulation of W) = {mp.nstr(abs(pi1/pi0)*G0/abs(G1),4)}'
          f'   vs |pi_1/pi_0| = {mp.nstr(abs(pi1/pi0),4)}')
    print(f'  peak-to-peak: phi frame ~{mp.nstr(2*abs(pi1/pi0),3)},'
          f'  W left tail ~{mp.nstr(2*abs(pi1/pi0)*G0/abs(G1),3)}')
