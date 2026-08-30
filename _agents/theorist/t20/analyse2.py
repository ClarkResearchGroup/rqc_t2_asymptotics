import sys, json, numpy as np
from math import log, sqrt, pi
from scipy.special import erfinv
import koenigs

q = int(sys.argv[1])
LO, HI = float(sys.argv[2]), float(sys.argv[3])
d = json.load(open(f'dev_q{q}.json'))
c = koenigs.constants(q); lam = c['lam']; m = c['m']
DER = 1.0/(2*log(1/lam))
print(f'q={q}   window eps in [{LO:.0e},{HI:.0e}]   DERIVED slope 1/(2 ln(1/lam)) = {DER:.6f}')
print(f'  {"n":>6} {"pts":>4} {"T0l - T0m":>11} {"rms/|y|":>9}  {"local d/dlnN":>13}')
prev = None
xs, ys = [], []
for n in sorted(d, key=int):
    N = int(n); sv = sqrt((q*q - 1.0)/N)
    T = np.array([r['T'] for r in d[n]], float)
    M = np.array([r['M'] for r in d[n]])
    E = np.array([r['tvd'] for r in d[n]])
    ok = (E < HI) & (E > LO) & (M > 0)
    T, M, E = T[ok], M[ok], E[ok]
    if len(T) < 6:
        continue
    r = 2*sqrt(2)*sv*erfinv(np.clip(E, 0, 1 - 1e-16))/M
    y = 1.0/(1.0/r - 1.0)
    A = np.vstack([T, np.ones_like(T)]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    rel = np.sqrt(np.mean((A @ coef - y)**2))/np.abs(y).mean()
    gap = 1.0/coef[0]
    loc = '' if prev is None else f'{(gap-prev[1])/(log(N)-prev[0]):13.4f}'
    print(f'  {N:6d} {len(T):4d} {gap:11.4f} {rel:9.1e}  {loc}')
    prev = (log(N), gap); xs.append(log(N)); ys.append(gap)
xs, ys = np.array(xs), np.array(ys)
print()
for k in (3, 4, 5):
    A = np.vstack([xs[-k:], np.ones(k)]).T
    cf, *_ = np.linalg.lstsq(A, ys[-k:], rcond=None)
    print(f'  slope over the last {k} sizes: {cf[0]:.4f}   (derived {DER:.4f}, '
          f'ratio {cf[0]/DER:.3f})')
