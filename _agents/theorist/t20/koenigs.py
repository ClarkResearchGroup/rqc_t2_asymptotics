"""Koenigs linearizer of F(v)=(v^2+q^2)/(q^2+1) at v=1, boundary-stable."""
from math import log, log1p, exp, lgamma


def log_Lam(delta0, q, tol=1e-18):
    """log Lambda(q^2 - delta0), delta0 > 0 small."""
    Q = q*q + 1.0
    d = float(delta0)
    s = 0.0
    while q*q - 1.0 - d > 0.5:              # delta phase (x = q^2-1-delta big)
        s += log(0.5*(Q - d))
        d = d*(2.0*q*q - d)/Q
    x = q*q - 1.0 - d
    while x > tol:                           # interior phase
        s += log1p(0.5*x)
        x = x*(x + 2.0)/Q
    lx0 = log(q*q - 1.0) + log1p(-delta0/(q*q - 1.0))
    return lx0 + s


def constants(q):
    lam = 2.0/(q*q + 1.0)
    m = 2.0*q*q/(q*q + 1.0)
    alpha = log(1.0/lam)/log(m)
    d = 1e-60
    C = exp(log_Lam(d, q) + alpha*log(d))
    a = C*(q*q - 1.0)**(-alpha - 1.0)*log(m)/exp(lgamma(alpha))
    return dict(lam=lam, m=m, alpha=alpha, C_kappa=C, a=a)


if __name__ == '__main__':
    for q in (2, 3, 4, 5):
        c = constants(q)
        print(f'q={q}  alpha={c["alpha"]:.6f}  C_kappa={c["C_kappa"]:.6f}  '
              f'a={c["a"]:.6f}  1/(2 ln(1/lam))={1/(2*(-__import__("math").log(c["lam"]))):.6f}')
