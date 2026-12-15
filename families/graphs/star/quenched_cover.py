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


MODEL_ID = {'sweep': 1, 'rotate': 2}
_RBLK = 1024


def word(n, seed, length, ens='star', rforce=None):
    """ spoke sequence s_1..s_length (entry i is s_{i+1}), leaves 1..n-1.
    'star'  : i.i.d. uniform, rng([20261213, seed, n])  (the original quenched star)
    'sweep' : each period (n-1 gates) an independent uniform permutation of 1..n-1
    'rotate': each period the cyclic order r, r+1, .., n-1, 1, .., r-1, r uniform and
              independent per period (r drawn in blocks of 1024, so any length is a
              prefix of any longer one); `rforce` fixes r (r=1 gives the spiral)
    'spiral': 1, 2, .., n-1 repeated.
    sweep/rotate use rng([20261214, seed, n, model_id]). """
    if ens == 'star':
        return np.random.default_rng([20261213, seed, n]).integers(1, n, size=length)
    m = n - 1
    nper = -(-length // m)
    if ens == 'spiral':
        return np.tile(np.arange(1, n), nper)[:length]
    rng = np.random.default_rng([20261214, seed, n, MODEL_ID[ens]])
    if ens == 'sweep':
        return np.concatenate([rng.permutation(m) + 1 for _ in range(nper)])[:length]
    if ens == 'rotate':
        r = period_r(n, seed, nper, rforce)
        k = np.arange(m)
        return (((r[:, None] - 1 + k[None, :]) % m) + 1).ravel()[:length]
    raise ValueError(ens)


def period_r(n, seed, nper, rforce=None):
    """ the per-period rotation offsets r of the 'rotate' word. """
    if rforce is not None:
        return np.full(nper, int(rforce), np.int64)
    rng = np.random.default_rng([20261214, seed, n, MODEL_ID['rotate']])
    out = [rng.integers(1, n, size=_RBLK) for _ in range(-(-nper // _RBLK))]
    return np.concatenate(out)[:nper]


def length_for(n, ens):
    """ word length: the original 60 n ln n for 'star'; max(60 n ln n, 3 n^2)
    for the fixed-sequence variants (their cover time can be ~ n^2/3.75). """
    L = int(60*n*np.log(n))
    return L if ens == 'star' else max(L, 3*n*n)


def worst_start_quantiles(n, seed, M, Ps=(0.1, 0.01), q=2, ens='star'):
    L = length_for(n, ens)
    w = word(n, seed, L, ens).astype(np.int64)
    best = {P: 0.0 for P in Ps}
    for j in range(1, n):
        ct = cover(w, n, j, M, 1000 + j, q)
        ct = np.where(ct < 0, L, ct)
        for P in Ps:
            best[P] = max(best[P], float(np.quantile(ct, 1 - P)))
    return best


def start_chunk(n, seed, M, jlo, jhi, ens, q=2):
    """ per-start quantiles for starts jlo..jhi (inclusive) of one word, plus the
    number of samples that never cover within the word (set to L in the quantile).
    Same per-start random stream as worst_start_quantiles (seed 1000 + j). """
    L = length_for(n, ens)
    w = word(n, seed, L, ens).astype(np.int64)
    out = []
    for j in range(jlo, jhi + 1):
        ct = cover(w, n, j, M, 1000 + j, q)
        never = int((ct < 0).sum())
        ct = np.where(ct < 0, L, ct)
        out.append(dict(j=j, T_P0p1=float(np.quantile(ct, 0.9)),
                        T_P0p01=float(np.quantile(ct, 0.99)), never=never,
                        mean=float(ct.mean())))
    return L, out


# ---------------------------------------------------------------------------
# typical-start scaling to large n: compact word, expanded inside the loop
KIND = {'star': 0, 'sweep': 1, 'rotate': 2, 'spiral': 3}


@nb.njit
def cover_typ(kind, data, n, start, M, base_seed, cap):
    """ cover times (-1 = never within `cap` gates) of M samples, one fixed word.
    kind 0: data = the word (flat); 1: data = permutations, period p at
    data[p*(n-1):(p+1)*(n-1)]; 2: data = r per period (rotate); 3: data unused. """
    m = n - 1
    w1 = 1/5.0
    w0 = 1 - 2*w1
    out = np.full(M, -1, np.int64)
    S = np.ones(n, np.int8)
    ever = np.zeros(n, np.bool_)
    for s in range(M):
        np.random.seed(base_seed + s)
        S[:] = 1
        S[start] = 0
        ever[:] = False
        ever[start] = True
        cnt = 1
        for t in range(cap):
            if kind == 0:
                if t >= data.shape[0]:
                    break
                k = data[t]
            elif kind == 1:
                if t >= data.shape[0]:
                    break
                k = data[t]
            elif kind == 2:
                p = t // m
                if p >= data.shape[0]:
                    break
                k = (data[p] - 1 + t % m) % m + 1
            else:
                k = t % m + 1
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
                    out[s] = t + 1
                    break
    return out


def typ_data(ens, n, seed):
    """ compact word data and the adaptive gate cap for `cover_typ`. """
    m = n - 1
    if ens == 'star':
        L = int(30*n*np.log(n))
        return np.random.default_rng([20261213, seed, n]).integers(
            1, n, size=L).astype(np.int64), L
    if ens == 'spiral':
        return np.zeros(1, np.int64), int(0.6*n*n)
    nper = int(0.6*n*n/m) + 2 if ens == 'rotate' else 60
    if ens == 'rotate':
        return period_r(n, seed, nper).astype(np.int64), nper*m
    rng = np.random.default_rng([20261214, seed, n, MODEL_ID['sweep']])
    return np.concatenate([rng.permutation(m) + 1 for _ in range(nper)]
                          ).astype(np.int64), nper*m


def typ_chunk(ens, n, seed, mlo, mhi, start=1):
    data, cap = typ_data(ens, n, seed)
    out = cover_typ(KIND[ens], data, n, start, mhi - mlo, 777*seed + 7919*mlo + 13, cap)
    return cap, out


def main():
    n, seed, M = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    t0 = time.time()
    b = worst_start_quantiles(n, seed, M)
    print(f'n={n} seed={seed} M={M}: ' + ' | '.join(
        f'max_j T(P={P:g})={T:.0f} T/n^2={T/n**2:.3f} T/(n ln n)={T/(n*np.log(n)):.3f}'
        for P, T in b.items()) + f'  [{time.time() - t0:.0f}s]', flush=True)


if __name__ == '__main__':
    main()
