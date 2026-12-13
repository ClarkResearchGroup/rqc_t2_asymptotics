#!/usr/bin/env python3
"""
Cover-time proxy for strong additive on the quenched star (one fixed random spoke sequence,
known to the observer).  Mixed-sector support chain: 0 = non-identity, 1 = identity; a gate on
(hub, leaf) != (1, 1) outputs 00 / 01 / 10 with weights (q^2-1, 1, 1)/(q^2+1).

For a fixed word (the same words as quenched.py: rng([20261213, seed, n])), start from a single
non-identity Pauli on leaf j, record the first gate at which every site has been non-identity,
and take the observer's worst start: max over j of the (1-P) quantile.

Calibration against exact strong additive (quenched.json rows, forward word, eps = 1e-2):
exact / proxy = 0.81-0.93 at n = 12..24, drifting down slowly.  On the star one uncovered leaf
does not push the row's TVD to 1 (unlike an uncovered block on the spiral).  So this is a proxy
for the scaling, not an equality.

Result (q = 2, 2000 samples per start, 3 seeds; group computer, 2026-12-13): max_j T / (n ln n)
is flat at 3.7-4.5 (P = 0.1) and 4.5-5.4 (P = 0.01) over n = 24..192, while T / n^2 falls from
0.55 to 0.10.  So it is n ln n, not n^2.

Usage: python quenched_cover.py N SEED SAMPLES     (n = 192 takes about 16 s, one core)
"""
import sys
import time

import numba as nb
import numpy as np


@nb.njit
def cover(word, n, j, M, seed, q):
    np.random.seed(seed)
    w1 = 1/(q*q + 1)
    w0 = 1 - 2*w1
    out = np.full(M, -1, np.int64)
    S = np.ones(n, np.int8)
    ever = np.zeros(n, np.bool_)
    for m in range(M):
        S[:] = 1
        S[j] = 0
        ever[:] = False
        ever[j] = True
        cnt = 1
        for t in range(word.shape[0]):
            k = word[t]
            if not (S[0] == 1 and S[k] == 1):
                u = np.random.random()
                if u < w0:
                    S[0] = 0
                    S[k] = 0
                elif u < w0 + w1:
                    S[0] = 0
                    S[k] = 1
                else:
                    S[0] = 1
                    S[k] = 0
                if S[0] == 0 and not ever[0]:
                    ever[0] = True
                    cnt += 1
                if S[k] == 0 and not ever[k]:
                    ever[k] = True
                    cnt += 1
            if cnt == n:
                out[m] = t + 1
                break
    return out


def word(n, seed, length):
    return np.random.default_rng([20261213, seed, n]).integers(1, n, size=length)


def worst_start_quantiles(n, seed, M, Ps=(0.1, 0.01), q=2):
    L = int(60*n*np.log(n))
    w = word(n, seed, L).astype(np.int64)
    best = {P: 0.0 for P in Ps}
    for j in range(1, n):
        ct = cover(w, n, j, M, 1000 + j, q)
        ct = np.where(ct < 0, L, ct)
        for P in Ps:
            best[P] = max(best[P], float(np.quantile(ct, 1 - P)))
    return best


def main():
    n, seed, M = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    t0 = time.time()
    b = worst_start_quantiles(n, seed, M)
    print(f'n={n} seed={seed} M={M}: ' + ' | '.join(
        f'max_j T(P={P:g})={T:.0f} T/n^2={T/n**2:.3f} T/(n ln n)={T/(n*np.log(n)):.3f}'
        for P, T in b.items()) + f'  [{time.time() - t0:.0f}s]', flush=True)


if __name__ == '__main__':
    main()
