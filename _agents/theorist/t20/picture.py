"""Decisive test of the PICTURE, with no Mellin and no m_0.

Claim under test: a trajectory carrying branching value W follows the fluid
orbit with linearizer value Lambda_0 W^-alpha, so

    M(T) = E_h[ u( Lambda(v(h_t)) lam^(T-t) ) ],   u = Lambda^-1, v(h)=q^2(1-h/N)

with h_t the EXACT branching law at a handover time t (h_t << N).  Compare
against the exact chain's measured mean offset at n = 16384.  Nothing fitted.
"""
import json, sys, numpy as np
from math import log, exp
import koenigs

Q = int(sys.argv[1]) if len(sys.argv) > 1 else 2
THAND = int(sys.argv[2]) if len(sys.argv) > 2 else 12
N = 16384
c = koenigs.constants(Q); lam = c['lam']; al = c['alpha']
w0 = (Q*Q - 1.0)/(Q*Q + 1.0)

# exact branching law of h_t, h_0 = 1
p = np.zeros(2); p[1] = 1.0
for t in range(THAND):
    nxt = np.zeros(2*len(p))
    hs = np.nonzero(p)[0]
    for h in hs:
        j = np.arange(h + 1)
        from scipy.stats import binom
        nxt[h + j] += p[h]*binom.pmf(j, h, w0)
    p = nxt
h = np.arange(len(p))
print(f'q={Q} t={THAND}: E[h_t]={float(h@p):.4f}  m^t={c["m"]**THAND:.4f}  '
      f'mass={p.sum():.12f}  max h={h[p>0].max()}  h/N max={h[p>1e-18].max()/N:.3f}')

def u_of_ell(ell):                                  # inverse Koenigs, vectorised
    lo = np.zeros_like(ell); hi = np.full_like(ell, Q*Q - 1.0)
    t = np.log(ell)
    for _ in range(80):
        mid = 0.5*(lo + hi)
        val = np.array([koenigs.log_Lam(Q*Q - 1.0 - m, Q) for m in mid])
        lo = np.where(val < t, mid, lo); hi = np.where(val < t, hi, mid)
    return 0.5*(lo + hi)

sel = p > 1e-16
hs, ps = h[sel], p[sel]
lLam = np.array([koenigs.log_Lam(Q*Q*hh/N, Q) for hh in hs])   # Lambda(v(h))
d = json.load(open(f'dev_q{Q}.json'))['16384']
print(f'   {"T":>4} {"M_chain":>13} {"M_picture":>13} {"ratio":>9}')
for r in d:
    T = r['T']
    if not (8 <= T <= 44) or T % 4:
        continue
    ell = np.exp(lLam + (T - THAND)*log(lam))
    M = float(ps @ u_of_ell(ell))
    print(f'   {T:>4} {r["M"]:13.6e} {M:13.6e} {M/r["M"]:9.5f}')
