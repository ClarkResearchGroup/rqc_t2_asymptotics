"""Direct: U(n,T)/C - ln(1/X) should tend to beta.  No b' inversion, no clock."""
import json, numpy as np
from math import log, sqrt, pi, exp, lgamma
from scipy.special import erfinv
import koenigs

for q in (2, 3):
    d = json.load(open(f'dev_q{q}.json'))
    c = koenigs.constants(q); lam = c['lam']; al = c['alpha']
    C = c['C_kappa']*(q*q - 1.0)**(-al - 1.0)/exp(lgamma(al + 1.0))
    print(f'q={q}  C={C:.6f}  a=C ln(1/lam)={C*log(1/lam):.6f} '
          f'(derived a={c["a"]:.6f})')
    print(f'   {"n":>6}   beta_hat = U/C - ln(1/X), over the eps window')
    for n in sorted(d, key=int):
        N = int(n); sv = sqrt((q*q - 1.0)/N)
        lL = koenigs.log_Lam(q*q/N, q)
        T = np.array([r['T'] for r in d[n]], float)
        E = np.array([r['tvd'] for r in d[n]])
        ok = (E < 1e-2) & (E > 1e-6)
        T, E = T[ok], E[ok]
        if len(T) < 4:
            continue
        Mfl = np.exp(lL + T*log(lam))
        X = Mfl/sv
        U = np.sqrt(2*pi)*E/X                    # sqrt(2pi) eps / X
        bh = U/C - np.log(1.0/X)
        print(f'   {N:6d}   ' + ' '.join(f'{v:7.4f}' for v in bh[:9]))
