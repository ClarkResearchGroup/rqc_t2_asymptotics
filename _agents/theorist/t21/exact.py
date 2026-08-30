"""h(s) := chi(phi(s)); claim h(ms) = lam h(s) EXACTLY (not asymptotically), so
h(s)s^alpha is the SAME 1-periodic function at ALL s, moderate s included --
where neither the s->0 nor the s->infty asymptotic is in force.  This is what
turns 'the two oscillations look alike' into 'phi = chi^{-1}(s^-a Pi(log_m s))'."""
import sys, mpmath as mp
sys.path.insert(0,'/Users/danielbelkin/vibecoding/rqc_t2_asymptotics/_agents/theorist/t20')
import koenigs
from branch import phi

def chi(z, q, dps=40):
    """Koenigs linearizer of f at 0, chi(f(z))=lam chi(z), chi(z)~z.  z in [0,1)."""
    mp.mp.dps = dps
    Q = mp.mpf(q*q+1); lam = mp.mpf(2)/Q
    z = mp.mpf(z); acc = mp.mpf(1); k = 0
    while z > mp.mpf(10)**(-dps//2):
        z = (2*z + (q*q-1)*z*z)/Q; k += 1
        if k > 100000: break
    return z/lam**k

mp.mp.dps = 40
for q in (2,3):
    c = koenigs.constants(q); al = mp.mpf(c['alpha']); m = mp.mpf(2*q*q)/(q*q+1)
    print(f'--- q={q} ---  h(s)s^alpha at s and at m*s (should be equal exactly)')
    for s0 in ('0.05','0.5','2','7','40'):
        s = mp.mpf(s0)
        vals = []
        for j in range(4):
            ss = s*m**j
            vals.append(chi(phi(ss,q), q)*ss**al)
        rng = (max(vals)-min(vals))/vals[0]
        print(f'  s={s0:>5}: ' + '  '.join(mp.nstr(v,14) for v in vals) +
              f'   spread {mp.nstr(rng,3)}')
