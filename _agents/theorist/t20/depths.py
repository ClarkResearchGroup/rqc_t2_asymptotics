"""The sharp test: T_eps(n) - S*ln n should be a function of eps ALONE,
with S = (alpha+1/2)/ln(1/lam_inf), the depth row's own n-slope."""
import sys, json, numpy as np
from math import log
import koenigs

q = int(sys.argv[1])
d = json.load(open(f'dev_q{q}.json'))
c = koenigs.constants(q); lam = c['lam']; alpha = c['alpha']; m = c['m']
S = (alpha + 0.5)/log(1/lam)          # predicted here
S19 = 1.0/log(m)                      # the clock T19 used (tau = T - log_m N)
EPS = [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]


def cross(rows, eps):
    T = np.array([r['T'] for r in rows], float)
    y = np.log(np.array([r['tvd'] for r in rows]))
    t = np.log(eps)
    i = np.where(y > t)[0]
    if len(i) == 0 or i[-1] + 1 >= len(y):
        return np.nan
    k = i[-1]
    return T[k] + (y[k] - t)/(y[k] - y[k + 1])


print(f'q={q}   S = (alpha+1/2)/ln(1/lam) = {S:.6f}   '
      f'[T19 clock 1/ln m = {S19:.6f}]')
print()
print('  T_eps(n) - S ln n     (prediction: constant down each column)')
hdr = '  '.join(f'{e:9.0e}' for e in EPS)
print(f'  {"n":>6}  ' + hdr)
tab = {}
for n in sorted(d, key=int):
    N = int(n)
    row = [cross(d[n], e) - S*log(N) for e in EPS]
    tab[N] = [cross(d[n], e) for e in EPS]
    print(f'  {N:6d}  ' + '  '.join(f'{v:9.4f}' for v in row))
print()
print('  same, with the T19 clock  T_eps(n) - (1/ln m) ln n')
print(f'  {"n":>6}  ' + hdr)
for N in tab:
    print(f'  {N:6d}  ' + '  '.join(f'{v - S19*log(N):9.4f}' for v in tab[N]))
print()
ns = sorted(tab)
print('  drift over the last 4 sizes (n=2048 -> 16384), layers:')
for j, e in enumerate(EPS):
    a = tab[ns[-4]][j] - S*log(ns[-4]); b = tab[ns[-1]][j] - S*log(ns[-1])
    a2 = tab[ns[-4]][j] - S19*log(ns[-4]); b2 = tab[ns[-1]][j] - S19*log(ns[-1])
    print(f'    eps={e:.0e}   this clock {b-a:+7.4f}    T19 clock {b2-a2:+7.4f}')
