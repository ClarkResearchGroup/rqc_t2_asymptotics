"""Diagnostic: run the SAME machinery on the MEAN readout, whose profile is
exactly the inverse Koenigs function -- computable, no Gaussian, no mixture.
If beta_mean comes out right, m_0 and C are right and the l^1 profile is the
problem.  If it does not, the framework is."""
import mpmath as mp, numpy as np
from math import log, exp, lgamma
import koenigs
from beta import m0            # reuses the validated regularised moment

mp.mp.dps = 30


def u_of_ell(ell, q):
    """v-1 as a function of the linearizer value: inverse Koenigs. u ~ ell at
    0, -> q^2-1 as ell -> inf."""
    lo, hi = mp.mpf(0), mp.mpf(q*q - 1)          # u = v-1 in (0, q^2-1)
    t = mp.log(ell)
    for _ in range(200):
        mid = (lo + hi)/2
        val = koenigs.log_Lam(float(q*q - 1 - mid), q)   # delta = q^2 - v
        if val < t:
            lo = mid
        else:
            hi = mid
    return (lo + hi)/2


for q in (2, 3):
    c = koenigs.constants(q); lam = c['lam']; al = c['alpha']
    M, C, _, _ = m0(q)
    f = lambda x: u_of_ell(x, q)
    A = mp.quad(lambda l: (f(l) - l)/l**2, [mp.mpf('1e-6'), 1])
    B = mp.quad(lambda l: f(l)/l**2, [1, 10, 100, mp.inf])
    psi = A + B
    beta_pred = psi + M/C
    K = -mp.log(c['C_kappa']) + 2*al*mp.log(q)
    print(f'q={q}: psi_0(mean) = {mp.nstr(psi,8)}   m_0/C = {mp.nstr(M/C,8)}'
          f'   ==> beta_mean(predicted) = {mp.nstr(beta_pred,8)}')
    print(f'      implied tau-origin b_0 = -(K+beta)/ln(1/lam) = '
          f'{mp.nstr(-(K+beta_pred)/mp.log(1/mp.mpf(lam)),8)}')
