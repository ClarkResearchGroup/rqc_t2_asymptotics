"""(1) Fable's varphi(u)=lim f^oT(1-u M^-T) vs my phi(s)=lim f^ok(exp(-s/m^k)).
   (2) MEASURE the left-tail exponent tau of W (log-log slope of phi at large s),
       rather than assuming it, at q=2,3.  Compare to alpha = ln(1/lam)/ln m."""
import sys, mpmath as mp
sys.path.insert(0, '/Users/danielbelkin/vibecoding/rqc_t2_asymptotics/_agents/theorist/t20')
import koenigs
from branch import phi

def varphi_fable(u, q, dps=None):
    """Fable's form, verbatim: lim_T f^oT(1 - u M^-T).  Same guard discipline."""
    Q = mp.mpf(q*q+1); M = mp.mpf(2*q*q)/Q
    u = mp.mpf(u)
    guard = max(12, mp.mp.dps//3)
    T = int(mp.ceil((mp.log(u) + guard*mp.log(10))/mp.log(M)))
    T = max(T, 1)
    z = 1 - u/M**T
    for _ in range(T):
        z = (2*z + (q*q-1)*z*z)/Q
    return z

mp.mp.dps = 60
print('=== varphi (Fable linear seed) vs phi (exp seed): same function? ===')
for q in (2,3):
    for u in ('1e-3','1','1e3','1e8'):
        a = varphi_fable(u,q); b = phi(mp.mpf(u),q)
        print(f'  q={q} u={u:>5}  varphi={mp.nstr(a,15)}  phi={mp.nstr(b,15)}  '
              f'reldiff={mp.nstr(abs(a-b)/b,3)}')

print()
print('=== MEASURED left-tail exponent: -d ln phi / d ln s at large s ===')
for q in (2,3):
    c = koenigs.constants(q); al = c['alpha']
    print(f'  q={q}  alpha (derived) = {al:.12f}')
    prev=None
    for e in (4,6,8,10,12,14,16):
        s1 = mp.mpf(10)**e; s2 = mp.mpf(10)**(e+1)
        slope = -(mp.log(phi(s2,q))-mp.log(phi(s1,q)))/(mp.log(s2)-mp.log(s1))
        print(f'    s in [1e{e},1e{e+1}]  slope = {mp.nstr(slope,12)}   '
              f'slope-alpha = {mp.nstr(slope-al,3)}')

print()
print('=== E[W]=1 assertion (the guard that caught the underflow fixed point) ===')
for q in (2,3):
    for f_ in (varphi_fable, lambda u,qq: phi(mp.mpf(u),qq)):
        m1 = (1-f_(mp.mpf('1e-25'),q))/mp.mpf('1e-25')
        print(f'  q={q}  {f_.__name__ if hasattr(f_,"__name__") else "phi"}: E[W] = {mp.nstr(m1,15)}')
