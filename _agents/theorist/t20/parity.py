"""Is the mixed SIZE chain's spectrum the same-sign WEIGHT chain's, split by
parity?  Built independently of Iggy's shell/pair chains."""
import sys, pathlib, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
sys.path.insert(0, '/Users/danielbelkin/vibecoding/rqc_t2_asymptotics')
from scipy.special import gammaln
from chain import Rest, _lgam, _ldfact_odd
from shared import kernels as KK


def samesign_weight_chain(n, q):
    """W[w, w'] for the same-sign sector, uniform random perfect matching.
    Equal-pair edges output weight 0 w.p. p, weight 2 w.p. r; mixed edges
    output weight 1 always."""
    p, r = KK.gate_weights(q)
    M = n//2
    W = np.zeros((n + 1, n + 1))
    for w in range(n + 1):
        z = n - w
        for k in range(0, min(w, z) + 1):            # k = mixed edges
            if (w - k) % 2 or (z - k) % 2:
                continue
            lp = (_lgam(w) - _lgam(k) - _lgam(w - k)
                  + _lgam(z) - _lgam(k) - _lgam(z - k) + _lgam(k)
                  + _ldfact_odd((w - k)//2) + _ldfact_odd((z - k)//2)
                  - _ldfact_odd(M))
            pk = float(np.exp(lp))
            e = M - k                                 # equal-pair edges
            j = np.arange(e + 1)                      # how many go to 11
            lb = (_lgam(e) - _lgam(j) - _lgam(e - j)
                  + j*np.log(r) + (e - j)*np.log(p))
            W[w, k + 2*j] += pk*np.exp(lb)
    return W/W.sum(1, keepdims=True)


def mixed_size_chain(n, q):
    R = Rest(n, q)
    A = np.zeros((n + 1, n + 1))
    for h in range(n + 1):
        e = np.zeros(n + 1); e[h] = 1.0
        A[h] = R.apply(e)
    return A


for q in (2, 3):
    for n in (16, 32):
        W = samesign_weight_chain(n, q)
        ev_e = np.sort(np.abs(np.linalg.eigvals(W[::2, ::2])))[::-1]
        ev_o = np.sort(np.abs(np.linalg.eigvals(W[1::2, 1::2])))[::-1]
        A = mixed_size_chain(n, q)
        ev_m = np.sort(np.abs(np.linalg.eigvals(A)))[::-1]
        both = np.sort(np.concatenate([ev_e, ev_o]))[::-1]
        print(f'q={q} n={n}  multiset |mixed-size - (even U odd)|_max = '
              f'{np.abs(ev_m - both).max():.2e}')
        print(f'   same-sign even top2: {ev_e[0]:.12f} {ev_e[1]:.12f}')
        print(f'   same-sign odd  top2: {ev_o[0]:.12f} {ev_o[1]:.12f}')
        print(f'   mixed size     top3: {ev_m[0]:.12f} {ev_m[1]:.12f} {ev_m[2]:.12f}')
