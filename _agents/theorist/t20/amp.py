"""U = eps_l1 / eps_fluid should be a*(tau_1 - b'), a DERIVED, one origin free.
V = M_exact / M_fluid should be a*(tau  - b0), the T19 measurement, same a."""
import sys, json, numpy as np
from math import log, sqrt, pi, exp
import koenigs

q = int(sys.argv[1])
d = json.load(open(f'dev_q{q}.json'))
c = koenigs.constants(q); lam = c['lam']; alpha = c['alpha']; m = c['m']; a = c['a']
S = (alpha + 0.5)/log(1/lam)
print(f'q={q}   derived a = {a:.6f}')
print(f'  {"n":>6} {"slope of U (l1)":>16} {"slope of V (mean)":>18} '
      f'{"tau1 origin b\'":>15} {"tau origin b0":>14}')
for n in sorted(d, key=int):
    N = int(n)
    lLam = koenigs.log_Lam(q*q/N, q)
    lMfl = lLam                                    # M_fluid = Lam * lam^T
    T = np.array([r['T'] for r in d[n]], float)
    M = np.array([r['M'] for r in d[n]])
    E = np.array([r['tvd'] for r in d[n]])
    ok = (E < 1e-2) & (E > 1e-6)
    T, M, E = T[ok], M[ok], E[ok]
    if len(T) < 5:
        continue
    Mfl = np.exp(lMfl + T*log(lam))
    efl = Mfl*sqrt(N/(2*pi*(q*q - 1.0)))
    from scipy.special import erfinv
    U = 2*sqrt(2)*sqrt((q*q - 1.0)/N)*erfinv(E)/Mfl     # l1 -> effective mean
    V = M/Mfl
    tau1 = T - S*log(N)
    tau = T - log(N)/log(m)
    cu = np.polyfit(T, U, 1); cv = np.polyfit(T, V, 1)
    print(f'  {N:6d} {cu[0]:16.5f} {cv[0]:18.5f} '
          f'{-(np.polyval(cu, S*log(N)))/cu[0]:15.4f} '
          f'{-(np.polyval(cv, log(N)/log(m)))/cv[0]:14.4f}')
