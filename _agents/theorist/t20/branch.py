"""The branching process ALONE -- no chain, no N, no finite-size anything.

W = lim h_t/m^t for offspring pgf f(z) = (2z + (q^2-1)z^2)/(q^2+1).
Fixed point W =_d (W_1+...+W_xi)/m gives phi(m s) = f(phi(s)), phi = E[e^{-sW}],
evaluated as phi(s) = f^(k)(exp(-s/m^k)) with k chosen per s.  mpmath so the
tail (phi ~ C Gamma(a+1) s^-a, tiny) does not lose the digits it needs.
"""
import mpmath as mp
import koenigs


def phi(s, q, guard=None):
    """E[e^{-sW}], s > 0, at the current mp.mp.dps."""
    Q = mp.mpf(q*q + 1); m = mp.mpf(2*q*q)/Q
    s = mp.mpf(s)
    if guard is None:
        guard = max(12, mp.mp.dps//3)
    k = int(mp.ceil((mp.log(s) + guard*mp.log(10))/mp.log(m))) if s > 0 else 1
    k = max(k, 1)
    z = mp.e**(-s/m**k)
    for _ in range(k):
        z = (2*z + (q*q - 1)*z*z)/Q
    return z


def tail_C(q, dps=60):
    """C in P(W<=w) ~ C w^alpha, read off phi(s) ~ C Gamma(a+1) s^-a."""
    mp.mp.dps = dps
    c = koenigs.constants(q); al = mp.mpf(c['alpha'])
    out = []
    for e in (6, 8, 10, 12):
        S = mp.mpf(10)**e
        out.append(phi(S, q)*S**al/mp.gamma(al + 1))
    return out, c


for q in (2, 3):
    mp.mp.dps = 60
    p1 = phi(mp.mpf('1e-20'), q)
    c = koenigs.constants(q)
    al = c['alpha']
    Cder = mp.mpf(c['C_kappa'])*mp.mpf(q*q - 1)**(-al - 1)/mp.gamma(al + 1)
    Cs, _ = tail_C(q)
    print(f'q={q}')
    print(f'  E[W] check: -(phi(s)-1)/s at s=1e-20 -> {mp.nstr((1-p1)/mp.mpf("1e-20"), 12)}  (want 1)')
    print(f'  C from phi tail, s=1e6..1e12: {" ".join(mp.nstr(x,10) for x in Cs)}')
    print(f'  C from C_kappa (q^2-1)^(-a-1)/Gamma(a+1) = {mp.nstr(Cder,10)}')
    print(f'  a = C ln(1/lam):  phi-route {mp.nstr(Cs[-1]*mp.log(1/mp.mpf(c["lam"])),10)}'
          f'   derived {c["a"]:.10f}')
