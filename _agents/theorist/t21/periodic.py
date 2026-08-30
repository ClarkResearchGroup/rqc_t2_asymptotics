"""PHASE-LOCKED test of the attracting<->repelling connection.

Claim (derived): h(s) = chi(phi(s)) satisfies h(ms) = lam h(s) EXACTLY, so
h(s) s^alpha is exactly 1-periodic in log_m s.  Matching s->0 (phi ~ 1-s) gives
that periodic function = C_chi, chi's blow-up amplitude at the REPELLING fixed
point; matching s->infty (chi(z) ~ z) gives phi(s) ~ s^-alpha C_chi(log_m s).
So the two 1-periodic functions are the SAME FUNCTION WITH THE SAME PHASE.

Test:  Pi_rep(x) = phi(m^{K+x}) m^{alpha(K+x)}         [repelling frame, large s]
   vs  Pi_att(x) = chi(1-m^{-J+x}) m^{-alpha(J-x)}      [attracting frame, small d]
       with chi(1-d) = C_kappa((q^2-1)d) ((q^2-1)d)^-alpha / (q^2-1).
A mean-only check cannot see the phase; this one can.
"""
import sys, mpmath as mp
sys.path.insert(0,'/Users/danielbelkin/vibecoding/rqc_t2_asymptotics/_agents/theorist/t20')
import koenigs
from branch import phi

def chi_delta_pow(d, q, al):
    """chi(1-d) * d^alpha, computed through Lambda (the ATTRACTING-frame object)."""
    dL = (q*q-1.0)*float(d)                       # delta for Lambda about v_*=q^2
    lg = koenigs.log_Lam(dL, q)                   # log Lambda(q^2 - dL)
    # chi(1-d) = Lambda(q^2 - (q^2-1)d)/(q^2-1)
    return mp.e**(mp.mpf(lg) - mp.log(q*q-1.0)) * mp.mpf(d)**al

mp.mp.dps = 50
for q in (2,3):
    c = koenigs.constants(q); al = mp.mpf(c['alpha']); m = mp.mpf(2*q*q)/(q*q+1)
    K, J = 30, 100        # s ~ m^30 (1e6..), d ~ m^-100 (1e-20..)
    print(f'--- q={q}  alpha={mp.nstr(al,10)}  m={mp.nstr(m,8)} ---')
    print('   x      Pi_rep (phi frame)     Pi_att (Lambda frame)     rel.diff')
    rows=[]
    for i in range(10):
        x = mp.mpf(i)/10
        s = m**(K+x); d = m**(-(J-x))
        R = phi(s,q)*s**al
        A = chi_delta_pow(d,q,al)
        rows.append((float(x),R,A))
        print(f'  {float(x):4.1f}   {mp.nstr(R,12):>20}  {mp.nstr(A,12):>20}   {mp.nstr((R-A)/A,3)}')
    Rs=[r[1] for r in rows]; As=[r[2] for r in rows]
    def ptp(v): return (max(v)-min(v))/ (sum(v)/len(v))
    print(f'   peak-to-peak / mean:  repelling frame {mp.nstr(ptp(Rs),4)}   '
          f'attracting frame {mp.nstr(ptp(As),4)}')
    print(f'   max |rel diff| over the period: '
          f'{mp.nstr(max(abs((r-a)/a) for _,r,a in rows),4)}')
    # PHASE discrimination: does a HALF-PERIOD shift do worse?  If not, the test
    # is only checking the mean and the phase claim is untested.
    sh = [Rs[(i+5)%10] for i in range(10)]
    print(f'   max |rel diff| with a HALF-PERIOD shift applied: '
          f'{mp.nstr(max(abs((sh[i]-As[i])/As[i]) for i in range(10)),4)}')
