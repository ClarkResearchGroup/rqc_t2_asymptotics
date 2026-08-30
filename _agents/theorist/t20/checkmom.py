"""Validate E[W^-a] (the object m_0 regularises) two independent ways:
(i) from the Laplace transform, (1/Gamma(a)) int s^{a-1} phi(s) ds
(ii) from the exact branching law, E[(h_t/m^t)^-a], t = 8..14 extrapolated."""
import numpy as np, mpmath as mp
from scipy.stats import binom
import koenigs
from branch import phi

mp.mp.dps = 30
for q in (2, 3):
    c = koenigs.constants(q); al = c['alpha']; m = c['m']
    w0 = (q*q - 1.0)/(q*q + 1.0)
    p = np.zeros(2); p[1] = 1.0
    hist = {}
    for t in range(1, 15):
        nxt = np.zeros(2*len(p))
        for h in np.nonzero(p)[0]:
            j = np.arange(h + 1)
            nxt[h + j] += p[h]*binom.pmf(j, h, w0)
        p = nxt
        hist[t] = p.copy()
    print(f'q={q}  alpha={al:.6f}')
    for frac in (0.3, 0.6, 0.9):
        a = al*frac
        lap = float(mp.quad(lambda s: s**(a - 1)*phi(s, q),
                            [0, 1, 100, mp.mpf('1e5'), mp.mpf('1e9')])/mp.gamma(a))
        seq = []
        for t in (10, 12, 14):
            pt = hist[t]; h = np.arange(len(pt)); s = h > 0
            seq.append(float(np.sum(pt[s]*(h[s]/m**t)**(-a))))
        rich = seq[-1] + (seq[-1] - seq[-2])   # crude extrapolation in t
        print(f'   a={a:.4f}:  Laplace {lap:.8f}   branching t=10,12,14 '
              f'{seq[0]:.6f} {seq[1]:.6f} {seq[2]:.6f}  -> ~{rich:.6f}')
