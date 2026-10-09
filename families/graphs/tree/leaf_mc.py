#!/usr/bin/env python3
"""leaf_mc.py -- leaf-probe MC.  Same chain / estimators as count_tv2.py (statistics K, C1, C2, S_j, J; split-sample TV;
cover time via 'unc'), but the support starts at ONE deepest leaf (heap index n-1) instead of the root.
Stores only histograms.  Output dir results/leaf_path/mc/.
CLI: python leaf_mc.py run q h N seed budget a_lo a_hi nt      (grid in t/h)
"""
import os, sys, time
import numpy as np
from numba import njit
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import count_tv2 as C2
OUT = os.path.join(HERE, 'results', 'leaf_path', 'mc'); os.makedirs(OUT, exist_ok=True)
C2.OUT = OUT
setsite = C2.setsite


@njit(cache=False)
def sim(h, w0, nsamp, tg, ch1, ch2, wa, wb, offs, usej, hK, hC1, hC2, hS, hJ, unc, st):
    n = 2 ** (h + 1) - 1
    first_leaf = 2 ** h - 1
    L = n - first_leaf
    N1 = 2 ** (h - 1); N2 = 2 ** (h - 2)
    nw = wa.shape[0]
    nt = tg.shape[0]
    gmax = tg[nt - 1]
    start = n - 1
    non = np.zeros(n, np.uint8)
    cov = np.zeros(n, np.uint8)
    cnt = np.zeros(2, np.int64)
    x = st[0]
    for _ in range(50):
        x ^= x >> np.uint64(12); x ^= x << np.uint64(25); x ^= x >> np.uint64(27)
    C1 = np.uint64(0x2545F4914F6CDD1D); C2_ = np.uint64(0x9E3779B97F4A7C15)
    n1 = np.uint64(n - 1); w0i = np.uint64(w0 * 4294967296.0); w1i = np.uint64((w0 + 0.5 * (1.0 - w0)) * 4294967296.0)
    for s in range(nsamp):
        half = s & 1
        non[:] = 0
        cov[:] = 0
        cnt[0] = N1
        cnt[1] = N2
        setsite(non, start, 1, ch1, ch2, cnt)
        cov[start] = 1
        c = 1
        nl = 1
        ti = 0
        for g in range(1, gmax + 1):
            x ^= x >> np.uint64(12); x ^= x << np.uint64(25); x ^= x >> np.uint64(27)
            v = 1 + np.int64(((x * C1) >> np.uint64(32)) * n1 >> np.uint64(32))
            p = (v - 1) // 2
            if non[v] != 0 or non[p] != 0:
                ov = non[v]; op = non[p]
                u = (x * C2_) >> np.uint64(32)
                if u < w0i:
                    nv = 1; np_ = 1
                elif u < w1i:
                    nv = 1; np_ = 0
                else:
                    nv = 0; np_ = 1
                if nv != ov: setsite(non, v, nv, ch1, ch2, cnt)
                if np_ != op: setsite(non, p, np_, ch1, ch2, cnt)
                if v >= first_leaf:
                    nl += nv - ov
                    if nv == 1 and cov[v] == 0:
                        cov[v] = 1
                        c += 1
            while ti < nt and tg[ti] == g:
                K = L - nl
                a1 = cnt[0]; a2 = cnt[1]
                hK[half, ti, K] += 1
                hC1[half, ti, a1] += 1
                hC2[half, ti, a2] += 1
                for j in range(nw):
                    hS[half, ti, offs[j] + K + wa[j] * a1 + wb[j] * a2] += 1
                if usej:
                    hJ[half, ti, (K * (N1 + 1) + a1) * (N2 + 1) + a2] += 1
                if c < L:
                    unc[ti] += 1
                ti += 1
    st[0] = x


def run(q, h, N, seed, budget, a_lo, a_hi, nt, W=None):
    W = C2.DEFW if W is None else W
    w0 = (q * q - 1.0) / (q * q + 1.0)
    L, N1, N2, ssum, offs = C2.sizes(h, W)
    tg = C2.grid_gates(h, a_lo, a_hi, nt); nt = len(tg)
    ch1, ch2 = C2.subtree_maps(h)
    wa = np.array([a for a, b in W], np.int64); wb = np.array([b for a, b in W], np.int64)
    st = np.array([(seed * 7919 + 13 * h + q + 3000017) * 0x9E3779B97F4A7C15 % (2**63) | 1], np.uint64)
    usej = h <= C2.JMAX
    hK = np.zeros((2, nt, L + 1), np.int32); hC1 = np.zeros((2, nt, N1 + 1), np.int32); hC2 = np.zeros((2, nt, N2 + 1), np.int32)
    hS = np.zeros((2, nt, ssum), np.int32)
    hJ = np.zeros((2, nt, (L + 1) * (N1 + 1) * (N2 + 1) if usej else 1), np.int32)
    unc = np.zeros(nt, np.int64)
    chunk = int(max(2, min(20000, 2e8 // tg[-1]) // 2 * 2))
    t0 = time.time(); done = 0; tsave = 0
    fn = os.path.join(OUT, f'q{q}_h{h}_s{seed}.npz')

    def save():
        np.savez_compressed(fn + '.tmp.npz', tg=tg, hK=hK, hC1=hC1, hC2=hC2, hS=hS, hJ=hJ, unc=unc, N=done, W=np.array(W), offs=offs)
        os.replace(fn + '.tmp.npz', fn)
    while done < N and time.time() - t0 < budget:
        k = min(chunk, N - done); k -= k % 2
        if k <= 0: break
        sim(h, w0, k, tg, ch1, ch2, wa, wb, offs, usej, hK, hC1, hC2, hS, hJ, unc, st); done += k
        if time.time() - tsave > 60:
            save(); tsave = time.time()
        print(f'q={q} h={h} seed={seed} done={done}/{N} secs={time.time()-t0:.1f}', flush=True)
    save()
    print(f'FINISHED q={q} h={h} seed={seed} done={done} secs={time.time()-t0:.1f}', flush=True)


if __name__ == '__main__':
    if sys.argv[1] == 'run':
        q, h, N, seed = map(int, sys.argv[2:6]); budget = float(sys.argv[6])
        run(q, h, N, seed, budget, float(sys.argv[7]), float(sys.argv[8]), int(sys.argv[9]))
