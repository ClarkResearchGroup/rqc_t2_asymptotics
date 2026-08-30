"""beta_G from the branching process alone.  No chain, no N, nothing fitted.

    U(X) := sqrt(2pi) eps(X)/X = C ( ln(1/X) + beta ),   X -> 0

Mellin at the double pole s = -1 gives  beta = sqrt(2pi) psi_0 + m_0/C  with

  psi_0 = regularised Mellin of the EFFECTIVE readout profile at s = -1,
  m_0   = lim_{a->alpha^-} ( E[W^-a] - C alpha/(alpha-a) ).

EFFECTIVE PROFILE.  The readout is the TVD of a MIXTURE against one Gaussian,
not the average of per-component TVDs.  A mixture of same-sign shifts has a
single crossing y*, and y* ~ 1/ln(1/X) -> 0, so the profile is
Psi(u) = Phi(u) - 1/2  (one threshold at 0), NOT 2 Phi(u/2) - 1 (each
component at its own optimal threshold).  They agree to O(u) at small u --
same log coefficient -- and differ by a factor 2 at large u, which is why the
distinction is invisible in the clock and decides beta.
"""
import mpmath as mp
import koenigs
from branch import phi

mp.mp.dps = 40


def psi0(profile, sq2pi):
    """int_0^1 (P(u) - u/sqrt(2pi)) u^-2 du + int_1^inf P(u) u^-2 du."""
    A = mp.quad(lambda u: (profile(u) - u/sq2pi)/u**2, [0, 1])
    B = mp.quad(lambda u: profile(u)/u**2, [1, mp.inf])
    return A + B


def m0(q, S=mp.mpf('1e7')):
    c = koenigs.constants(q)
    al = mp.mpf(c['alpha'])
    C = mp.mpf(c['C_kappa'])*mp.mpf(q*q - 1)**(-al - 1)/mp.gamma(al + 1)
    I = mp.quad(lambda s: s**(al - 1)*phi(s, q), [0, 1, 100, mp.mpf('1e4'), S])
    return I/mp.gamma(al) - C*al*mp.log(S), C, al, c


sq2pi = mp.sqrt(2*mp.pi)
mix = lambda u: mp.ncdf(u) - mp.mpf(1)/2          # mixture, one threshold
avg = lambda u: 2*mp.ncdf(u/2) - 1                 # average of per-comp TVDs
p_mix, p_avg = psi0(mix, sq2pi), psi0(avg, sq2pi)
print(f'profile integrals:  psi0(mixture) = {mp.nstr(p_mix,10)}   '
      f'psi0(avg) = {mp.nstr(p_avg,10)}')
print(f'  sqrt(2pi)*psi0 :  mixture {mp.nstr(sq2pi*p_mix,10)}   '
      f'avg {mp.nstr(sq2pi*p_avg,10)}   difference '
      f'{mp.nstr(sq2pi*(p_avg-p_mix),10)}')
print()
for q in (2, 3):
    for S in ('1e5', '1e6', '1e7', '1e8'):
        M, C, al, c = m0(q, mp.mpf(S))
        b_mix = sq2pi*p_mix + M/C
        b_avg = sq2pi*p_avg + M/C
        print(f'q={q} S={S}:  m_0 = {mp.nstr(M,10)}  m_0/C = {mp.nstr(M/C,10)}'
              f'   beta(mixture) = {mp.nstr(b_mix,8)}   beta(avg) = {mp.nstr(b_avg,8)}')
    print()
