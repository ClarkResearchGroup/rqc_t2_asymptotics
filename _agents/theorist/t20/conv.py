"""Is the measured beta converged in n?  Read beta_hat at MATCHED eps."""
import json, numpy as np
from math import log, sqrt, pi, exp, lgamma
import koenigs

for q in (2, 3):
    d = json.load(open(f'dev_q{q}.json'))
    c = koenigs.constants(q); lam = c['lam']; al = c['alpha']
    C = c['C_kappa']*(q*q - 1.0)**(-al - 1.0)/exp(lgamma(al + 1.0))
    print(f'q={q}  beta_hat(MEAN readout) at matched eps, vs n')
    print(f'   {"n":>6}  ' + '  '.join(f'{e:8.0e}' for e in (1e-3, 1e-4, 1e-5, 1e-6)))
    for n in sorted(d, key=int):
        N = int(n); lL = koenigs.log_Lam(q*q/N, q)
        T = np.array([r['T'] for r in d[n]], float)
        M = np.array([r['M'] for r in d[n]])
        E = np.array([r['tvd'] for r in d[n]])
        Mfl = np.exp(lL + T*log(lam))
        bh = (M/Mfl)/C - np.log(1.0/Mfl)
        row = []
        for e in (1e-3, 1e-4, 1e-5, 1e-6):
            k = np.argmin(np.abs(np.log(E) - log(e)))
            row.append(bh[k] if 1e-9 < E[k] < 0.5 else np.nan)
        print(f'   {N:6d}  ' + '  '.join(f'{v:8.4f}' for v in row))
    print(f'   predicted (Mellin, branching only): see meanprofile.py')
