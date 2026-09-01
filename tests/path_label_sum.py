"""Generator for `theory/convergence_reductions.tex` sec:labelsum and
`theory/approximations.tex` sec:l1l2ratio.

STANDALONE ON PURPOSE.  Nothing here imports `families/graphs/path/` or
`shared/`: the layer kernel below is rebuilt from the Weingarten/projector
argument so that agreement with the family's closed form is evidence about the
theorem rather than about a shared constructor.  Same discipline, and same
reason, as `tests/orbit_cut.py`.

The per-site basis is the symmetric/antisymmetric projector Pi_0/Pi_1, which is
ORTHOGONAL, with d_a = Tr Pi_a = prod_i q(q +/- 1)/2.  A 2-site Haar twirl is
the orthogonal projector onto span{I2, S2} = span{Pi_00+Pi_11, Pi_01+Pi_10}, so
in that basis one gate is

    aligned pair  ->  00 w.p. 1/2 + c,  11 w.p. 1/2 - c      (c = q/(q^2+1))
    anti-aligned  ->  01 or 10 w.p. 1/2 each

which is row-stochastic and reversible w.r.t. d.  Layer = mean over the n-1
edges.  Deriving `c` this way rather than taking it from the family is the
point: it is the same c that appears in the closed form's wall term.

What each function certifies, in the order the documents use it:

  eigenvector_residual  the closed form IS the eigenvector (independent kernel)
  correlation_residual  E[s_j s_l] = (rho^|j-l| + sigma rho^(n-|j-l|))/(1+sigma rho^n)
  norm_residual         E_pi[raw^2] = (n/2) kappa (1-nu)/(1+nu)  [p=0], nu = q^-n
  amplitude_residual    A_ac, A_rw against their large-n forms; O(n^-4) relative
  kurtosis_residual     E_pi|u_1| against sqrt(2/pi)(1 + c1/n); O(n^-2) relative
"""
import numpy as np

# --------------------------------------------------------------- the kernel
def d_weights(n, q):
    w = np.bitwise_count(np.arange(1 << n, dtype=np.int64)).astype(float)
    return (q*(q + 1)/2.0)**(n - w)*(q*(q - 1)/2.0)**w


def layer_kernel(n, q):
    """The `edge_averaged` same-sign layer kernel, built from scratch."""
    c = q/(q*q + 1.0)
    N = 1 << n
    K = np.zeros((N, N))
    for b in range(N):
        for i in range(n - 1):
            bi, bj = (b >> i) & 1, (b >> (i + 1)) & 1
            base = b & ~((1 << i) | (1 << (i + 1)))
            if bi == bj:
                K[b, base] += 0.5 + c
                K[b, base | (1 << i) | (1 << (i + 1))] += 0.5 - c
            else:
                K[b, base | (1 << i)] += 0.5
                K[b, base | (1 << (i + 1))] += 0.5
    return K/(n - 1)


# ------------------------------------------------- the closed-form objects
def spins(n):
    """s[a, j] = 1 - 2 sigma_j(a), the wall spins; j = 0..n-2."""
    a = np.arange(1 << n)
    s = np.empty((1 << n, n - 1))
    run = np.zeros(1 << n, dtype=np.int64)
    for j in range(n - 1):
        run ^= (a >> j) & 1
        s[:, j] = 1.0 - 2.0*run
    return s


def consts(n, q):
    th = np.pi/n
    D = q*q - 2*q*np.cos(th) + 1.0
    return dict(theta=th, rho=1.0/q, kappa=(q*q - 1.0)/D,
                absw=2*q*np.sin(th)/D, S=1.0/np.tan(th/2), nu=float(q)**(-n),
                c=q/(q*q + 1.0))


def raw(n, q, k, p):
    C = consts(n, q)
    w = 0.0
    if (k + p) % 2 == 1:
        w = -2*C['c']*np.sin(k*np.pi/n)/(1 - 2*C['c']*np.cos(k*np.pi/n))
    return spins(n) @ np.sin(k*np.pi*np.arange(1, n)/n) + w


def pi_block(n, q, p):
    d = d_weights(n, q)
    par = np.bitwise_count(np.arange(1 << n, dtype=np.int64)) & 1
    d = np.where(par == p, d, 0.0)
    return d/d.sum()


def closed_corr(n, q, p):
    rho, sg = 1.0/q, (1 if p == 0 else -1)
    e, j = rho**n, np.arange(n - 1)
    D = np.abs(j[:, None] - j[None, :])
    return ((rho**(j + 1) + sg*rho**(n - 1 - j))/(1 + sg*e),
            (rho**D + sg*rho**(n - D))/(1 + sg*e))


# ------------------------------------------------------------- the checks
def eigenvector_residual(n, q):
    """max |K u - (1-e_k) u| over both parities and every one-wall k."""
    K = layer_kernel(n, q)
    par = np.bitwise_count(np.arange(1 << n, dtype=np.int64)) & 1
    c, worst = q/(q*q + 1.0), 0.0
    for p in (0, 1):
        m = par == p
        for k in range(1, n):
            v = raw(n, q, k, p)
            lam = 1 - (1 - 2*c*np.cos(k*np.pi/n))/(n - 1)
            r = K @ np.where(m, v, 0.0)
            worst = max(worst, np.abs(r[m] - lam*v[m]).max(), np.abs(r[~m]).max())
    return worst


def correlation_residual(n, q, p):
    pi, s = pi_block(n, q, p), spins(n)
    c1, c2 = closed_corr(n, q, p)
    return max(np.abs((pi[:, None]*s).sum(0) - c1).max(),
               np.abs(s.T @ (pi[:, None]*s) - c2).max())


def V_closed(n, q, p):
    C = consts(n, q)
    r = (1 - C['nu'])/(1 + C['nu'])
    return (n/2)*C['kappa']*(r if p == 0 else 1/r)


def norm_residual(n, q, p):
    pi, v = pi_block(n, q, p), raw(n, q, 1, p)
    return abs((pi*v*v).sum()/V_closed(n, q, p) - 1)


def amplitudes_exact(n, q):
    """A_ac and A_rw from the closed form, exact at finite n."""
    C = consts(n, q)
    V0 = V_closed(n, q, 0)
    return (C['S'] - C['absw'])**2/V0, (C['S'] + C['absw'])**2/V0


def amplitudes_asymptotic(n, q):
    L = (8/np.pi**2)*(q - 1)/(q + 1)*n
    return (L*(1 - (np.pi**2/n**2)*(q/(q - 1)**2 + 1.0/6)),
            L*(1 + (np.pi**2/n**2)*(3*q/(q - 1)**2 - 1.0/6)))


def amplitude_residual(n, q):
    e, a = amplitudes_exact(n, q), amplitudes_asymptotic(n, q)
    return abs(e[0]/a[0] - 1), abs(e[1]/a[1] - 1)


def char_fn(n, q, p, ts):
    """E_pi[exp(i t raw_1)] by transfer matrix over the wall-spin Ising chain."""
    C = consts(n, q)
    w = -C['absw'] if p == 0 else 0.0
    col = 0 if p == 0 else 1
    phi = np.sin(np.pi*np.arange(1, n)/n)
    tr = (q - 1.0)/(q + 1.0)
    W = np.array([[1.0, tr], [tr, 1.0]])
    vals = np.array([1.0, -1.0])
    v = np.tile(W[0].astype(complex), (len(ts), 1))*np.exp(1j*np.outer(ts, phi[0]*vals))
    v0 = W[0].copy()
    for j in range(1, n - 1):
        v = (v @ W)*np.exp(1j*np.outer(ts, phi[j]*vals))
        v0 = v0 @ W
    return (v @ W[:, col])/(v0 @ W[:, col])*np.exp(1j*ts*w)


def E_abs(n, q, p, segs=((0.0, 120.0, 30000), (120.0, 6000.0, 15000))):
    """E_pi|raw_1| via E|X| = (2/pi) int_0^inf (1 - Re psi)/t^2 dt.

    NOT a Monte Carlo and not a 2^n sum: psi is a transfer-matrix product, so
    this is exact up to quadrature.  x = t*scale keeps the grid n-independent.
    """
    sc = np.sqrt((n/2)*consts(n, q)['kappa'])
    tot = 0.0
    for lo, hi, M in segs:
        ts = (lo + (np.arange(M) + 0.5)*(hi - lo)/M)/sc
        tot += ((1 - char_fn(n, q, p, ts).real)/ts**2).sum()*((hi - lo)/M/sc)
    return (2/np.pi)*(tot + sc/segs[-1][1])


def kurtosis_residual(n, q, p):
    """E_pi|u_1| against sqrt(2/pi)(1 + (q^2+4q+1)/(8(q^2-1) n)); should be O(n^-2)."""
    Eu = E_abs(n, q, p)/np.sqrt(V_closed(n, q, p))
    return Eu/(np.sqrt(2/np.pi)*(1 + (q*q + 4*q + 1)/(8*(q*q - 1)*n))) - 1


if __name__ == '__main__':
    for q in (2, 3, 5):
        print(f'=== q={q}')
        for n in (4, 6, 8, 9):
            print(f'  n={n}  eigenvector residual {eigenvector_residual(n, q):.2e}')
        for n in (6, 8, 10):
            print(f'  n={n}  correlation {max(correlation_residual(n, q, p) for p in (0,1)):.2e}'
                  f'   norm {max(norm_residual(n, q, p) for p in (0,1)):.2e}')
        for n in (16, 32, 64, 128, 256):
            ac, rw = amplitude_residual(n, q)
            k = kurtosis_residual(n, q, 0)
            print(f'  n={n:4d}  A_ac {ac:.2e} (x n^4 {ac*n**4:7.2f})  A_rw {rw:.2e}'
                  f'   E|u| {k:+.2e} (x n^2 {k*n*n:6.2f})')
