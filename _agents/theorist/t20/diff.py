"""THE TEST WITH NO UNKNOWNS.  beta(l1) - beta(mean) = sqrt(2pi) psi0(profile)
- psi0(mean):  m_0 and C cancel exactly, so this is PURE READOUT PROFILE and is
derived with nothing fitted.  It also DISCRIMINATES: the mixture profile
Phi(u)-1/2 and the average-of-TVDs profile 2Phi(u/2)-1 predict different values.
"""
import json, numpy as np
from math import log, sqrt, pi, exp, lgamma
from scipy.special import erfinv
import koenigs

PRED = {}   # from meanprofile.py / beta.py, all mpmath-computed
PRED[2] = dict(mix=1.057160108 - 0.46932098, avg=1.750681563 - 0.46932098)
PRED[3] = dict(mix=1.057160108 - 0.92728004, avg=1.750681563 - 0.92728004)

for q in (2, 3):
    d = json.load(open(f'dev_q{q}.json'))
    c = koenigs.constants(q); lam = c['lam']; al = c['alpha']
    C = c['C_kappa']*(q*q - 1.0)**(-al - 1.0)/exp(lgamma(al + 1.0))
    print(f'q={q}   PREDICTED  mixture profile {PRED[q]["mix"]:.4f}   '
          f'average-of-TVDs profile {PRED[q]["avg"]:.4f}')
    print(f'   {"n":>6}  ' + '  '.join(f'{e:8.0e}' for e in (1e-3, 1e-4, 1e-5, 1e-6)))
    for n in sorted(d, key=int):
        N = int(n); sv = sqrt((q*q - 1.0)/N); lL = koenigs.log_Lam(q*q/N, q)
        T = np.array([r['T'] for r in d[n]], float)
        M = np.array([r['M'] for r in d[n]]); E = np.array([r['tvd'] for r in d[n]])
        Mfl = np.exp(lL + T*log(lam)); X = Mfl/sv
        b_mean = (M/Mfl)/C - np.log(1.0/Mfl)
        b_l1 = (np.sqrt(2*pi)*E/X)/C - np.log(1.0/X)
        row = []
        for e in (1e-3, 1e-4, 1e-5, 1e-6):
            k = np.argmin(np.abs(np.log(E) - log(e)))
            row.append(b_l1[k] - b_mean[k] if 1e-9 < E[k] < 0.5 else np.nan)
        print(f'   {N:6d}  ' + '  '.join(f'{v:8.4f}' for v in row))
