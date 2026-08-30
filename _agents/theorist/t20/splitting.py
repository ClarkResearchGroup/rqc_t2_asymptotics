"""The e^{-Theta(n)} rate: measure lambda_1(even) - lambda_1(odd) for the
same-sign WEIGHT chain in exact rational arithmetic, at three q so the q=2
numerical collisions are broken.  Chain built here (see parity.py)."""
import sys
from fractions import Fraction as Fr
from math import log
import mpmath as mp


def dfact(k):                       # (k-1)!! for k >= 0 even/odd handled by use
    r = 1
    while k > 1:
        r *= k; k -= 2
    return r


def weight_chain_exact(n, q):
    """W[w][w'] as exact Fractions.  Equal-pair edges -> weight 0 w.p. p,
    weight 2 w.p. r; mixed edges -> weight 1.  p-r = 2q/(q^2+1), p+r = 1."""
    Q = q*q + 1
    p = Fr((q + 1)**2, 2*Q)
    r = Fr((q - 1)**2, 2*Q)
    M = n//2
    from math import comb, factorial
    tot = dfact(n - 1)
    W = [[Fr(0)]*(n + 1) for _ in range(n + 1)]
    for w in range(n + 1):
        z = n - w
        for k in range(min(w, z) + 1):
            if (w - k) % 2 or (z - k) % 2:
                continue
            ways = (comb(w, k)*comb(z, k)*factorial(k)
                    * dfact(w - k - 1)*dfact(z - k - 1))
            pk = Fr(ways, tot)
            e = M - k
            for j in range(e + 1):
                W[w][k + 2*j] += pk*comb(e, j)*(r**j)*(p**(e - j))
    for w in range(n + 1):
        s = sum(W[w])
        assert s == 1, (n, q, w, s)
    return W


def block_top(W, n, par, dps=80):
    mp.mp.dps = dps
    idx = [w for w in range(n + 1) if w % 2 == par]
    A = mp.matrix(len(idx), len(idx))
    for i, w in enumerate(idx):
        for j, wp in enumerate(idx):
            A[i, j] = mp.mpf(W[w][wp].numerator)/mp.mpf(W[w][wp].denominator)
    ev = mp.eig(A, left=False, right=False)
    ev = sorted((abs(x) for x in ev), reverse=True)
    return ev[1]                                  # top non-unit


print(f'{"q":>2} {"n":>4} {"lam1(even)":>22} {"lam1(odd)":>22} {"split":>12} '
      f'{"-ln(split)/n":>13}')
for q in (2, 3, 5):
    prev = None
    for n in range(16, 49, 8):
        W = weight_chain_exact(n, q)
        e = block_top(W, n, 0); o = block_top(W, n, 1)
        d = abs(e - o)
        rate = float(-mp.log(d)/n)
        loc = ''
        if prev is not None:
            loc = f'  local rate {float(-mp.log(d/prev[1])/(n-prev[0])):.5f}'
        print(f'{q:>2} {n:>4} {mp.nstr(e,18):>22} {mp.nstr(o,18):>22} '
              f'{float(d):12.3e} {rate:13.5f}{loc}')
        prev = (n, d)
    print(f'      ln q = {log(q):.5f}   ln((q+1)/(q-1)) = {log((q+1)/(q-1)):.5f}'
          f'   ln(q^2-1) = {log(q*q-1):.5f}   ln(p/r) = '
          f'{2*log((q+1)/(q-1)):.5f}')
