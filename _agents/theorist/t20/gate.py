"""Gate the (h,b) chain against the full 2^n route in shared/kernels.py."""
import sys, numpy as np
sys.path.insert(0, '/Users/danielbelkin/vibecoding/rqc_t2_asymptotics')
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent))
from shared import kernels as KK
from chain import MixedChain


def matchings(n):
    out = []
    def rec(rem, acc):
        if not rem:
            out.append([tuple(e) for e in acc]); return
        a = rem[0]
        for i in range(1, len(rem)):
            rec(rem[1:i] + rem[i+1:], acc + [(a, rem[i])])
    rec(list(range(n)), [])
    return out


def check(n, q, T=6):
    N = 1 << n
    ms = matchings(n)
    S = np.zeros((2,)*n + (1,))
    idx = tuple([0] + [1]*(n - 1)) + (0,)   # site 0 in support (bit 0), rest not
    S[idx] = 1.0
    haar = KK.stationary(n, q, 'mixed')
    ch = MixedChain(n, q)
    p = ch.start()
    hw = np.array([bin(a).count('1') for a in range(N)])
    supp = n - hw
    has0 = (np.arange(N) < (N >> 1)).astype(int)   # site 0 is the leading axis
    res = []
    for t in range(T):
        S = KK.apply_layer(S, ms, q, 'mixed')
        p = ch.step(p)
        r = S.reshape(N)
        lump = np.zeros((n + 1, 2))
        np.add.at(lump, (supp, has0), r)
        res.append((t + 1, np.abs(lump - p).max(),
                    abs(0.5*np.abs(r - haar).sum() - ch.tvd_full(p)),
                    abs(float(supp @ r) - ch.mean_h(p))))
    return res


print('gate: exact (h,b) chain vs the full 2^n route, mixed sector, h=1 row')
for q in (2, 3):
    for n in (4, 6, 8):
        res = check(n, q, 6)
        print(f'  q={q} n={n}  max|lump-full|={max(r[1] for r in res):.2e}'
              f'  max|dTVD|={max(r[2] for r in res):.2e}'
              f'  max|dE[h]|={max(r[3] for r in res):.2e}')
