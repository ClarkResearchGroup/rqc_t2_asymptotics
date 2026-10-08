#!/usr/bin/env python3
"""cover_mc.py -- Monte Carlo (true dynamics) cover time of the root-probe Pauli-support chain
on the complete binary tree of height h (n=2^(h+1)-1, heap labelling, root 0).

Chain: state = support set S, start {root}.  Each gate picks a uniform edge (child v>=1, parent
(v-1)//2); if both endpoints identity: nothing; else pair -> (non,non) w.p. (q^2-1)/(q^2+1),
(non,id) or (id,non) w.p. 1/(q^2+1) each  (shared.kernels.edge_kernel(q,'mixed')).
G = number of gates until every leaf has been in S at least once; tau = G/(n-1).

CLI: python cover_mc.py run q h N seed budget   -> results/cover_mc/G_q{q}_h{h}_s{seed}.npy (int32 G samples)
     python cover_mc.py analyze                 -> tables
"""
import os, sys, time, glob
import numpy as np
from numba import njit

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results', 'cover_mc'); os.makedirs(OUT, exist_ok=True)
EXACT = os.path.join(HERE, 'results', 'cutoff_test')


@njit(cache=False)
def seed_rng(s):
    np.random.seed(s)


@njit(cache=False)
def sample_G(h, w0, nsamp, tlimit_gates):
    n = 2 ** (h + 1) - 1
    ne = n - 1
    first_leaf = 2 ** h - 1
    L = n - first_leaf
    out = np.empty(nsamp, np.int64)
    non = np.zeros(n, np.uint8)
    cov = np.zeros(n, np.uint8)
    for s in range(nsamp):
        non[:] = 0
        cov[:] = 0
        non[0] = 1
        c = 0
        g = 0
        while c < L and g < tlimit_gates:
            g += 1
            v = np.random.randint(1, n)          # child endpoint; parent (v-1)//2
            p = (v - 1) // 2
            if non[v] == 0 and non[p] == 0:
                continue
            u = np.random.random()
            if u < w0:
                non[v] = 1; non[p] = 1
            elif u < w0 + 0.5 * (1.0 - w0):
                non[v] = 1; non[p] = 0
            else:
                non[v] = 0; non[p] = 1
            if v >= first_leaf and non[v] == 1 and cov[v] == 0:
                cov[v] = 1
                c += 1
        out[s] = g
    return out


def run(q, h, N, seed, budget, chunk=2000):
    w0 = (q * q - 1.0) / (q * q + 1.0)
    seed_rng(seed * 7919 + 13 * h + q)
    n = 2 ** (h + 1) - 1
    t0 = time.time(); res = []; done = 0
    while done < N and time.time() - t0 < budget:
        k = min(chunk, N - done)
        res.append(sample_G(h, w0, k, 10 ** 12)); done += k
        np.save(os.path.join(OUT, f'G_q{q}_h{h}_s{seed}.npy'), np.concatenate(res).astype(np.int64))
    print(f'q={q} h={h} seed={seed} done={done}/{N} secs={time.time()-t0:.1f}', flush=True)


def load_G(q, h):
    fs = sorted(glob.glob(os.path.join(OUT, f'G_q{q}_h{h}_s*.npy')))
    return np.sort(np.concatenate([np.load(f) for f in fs])) if fs else None


if __name__ == '__main__':
    if sys.argv[1] == 'run':
        q, h, N, seed, budget = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6])
        run(q, h, N, seed, budget)


# ----------------------------------------------------------------------- analysis
CY = {2: {0.5: 7.412, 0.75: 8.294, 1.0: 9.16, 2.0: 12.52}, 3: {0.5: 4.815, 0.75: 5.338, 1.0: 5.846, 2.0: 7.794},
      4: {0.5: 4.153, 0.75: 4.590, 1.0: 5.014, 2.0: 6.628}}


def quantile_t(G, n, p):
    """ ring time t (=G/(n-1)) at which P(tau>t)=p, with 1-sigma binomial rank interval. """
    N = len(G)
    k = N * (1 - p); sd = np.sqrt(N * p * (1 - p))
    f = lambda x: G[min(max(int(np.ceil(x)) - 1, 0), N - 1)] / (n - 1)
    return f(k), f(k - sd), f(k + sd), N * p


def exact_curve(q, n):
    f = os.path.join(EXACT, f'curve_q{q}_n{n}_m0.npz')
    if not os.path.exists(f):
        return None
    d = np.load(f); return d['Ts'], d['Es']


def cross_gate(Ts, Es, x):
    i = np.where(Es < x)[0][0]
    return Ts[i - 1] + (Es[i - 1] - x) / (Es[i - 1] - Es[i]) * (Ts[i] - Ts[i - 1])


def validate():
    print('Task 1: MC cover-time tail vs exact additive error.  Es(T_ex)=e^{-yh} (L1 convention, as diag_path); P_MC(tau>T_ex) vs Es/2; t_MC: P(tau>t)=e^{-yh}/2.')
    print('q h  y   T_ex/(n-1)  P_MC(tau>T_ex)/(Es/2)  lnratio | t_MC(P=eps)/(n-1)  t_MC-t_ex')
    rows = {}
    for q in (2, 3, 4):
        for y in (0.5, 1.0, 1.5):
            for h in (2, 3, 4):
                n = 2 ** (h + 1) - 1; G = load_G(q, h); Ts, Es = exact_curve(q, n)
                eps = np.exp(-y * h)
                Tx = cross_gate(Ts, Es, eps); T0 = int(round(Tx))
                P = 1 - np.searchsorted(G, T0, side='right') / len(G)
                r = P / (Es[T0] / 2)
                tmc = quantile_t(G, n, eps / 2)[0]
                rows[(q, y, h)] = (np.log(r), tmc - Tx / (n - 1))
                print(f'{q} {h} {y:4.1f} {Tx/(n-1):9.3f} {r:12.3f} {np.log(r):9.3f} | {tmc:9.3f} {tmc - Tx/(n-1):8.3f}')
    print('per-level change of ln ratio and of (t_MC - t_ex) (ring time):')
    for q in (2, 3, 4):
        for y in (0.5, 1.0, 1.5):
            print(q, y, 'dln r:', [round(rows[(q, y, h)][0] - rows[(q, y, h-1)][0], 3) for h in (3, 4)],
                  'd(t_MC-t_ex):', [round(rows[(q, y, h)][1] - rows[(q, y, h-1)][1], 3) for h in (3, 4)])


def tables(ys=(0.5, 0.75, 1.0), hmax=14, mode='eps'):
    out = {}
    for q in (2, 3, 4):
        for y in ys:
            print(f'--- q={q} y={y}  ({mode})   h  N  tailcount  t_y(h)  [lo,hi]  incr')
            prev = None
            for h in range(2, hmax + 1):
                G = load_G(q, h)
                if G is None: break
                n = 2 ** (h + 1) - 1
                p = np.exp(-y * h) / (2 if mode == 'half' else 1)
                t, lo, hi, cnt = quantile_t(G, n, p)
                if cnt < 30: break
                inc = (t - prev) if prev is not None else float('nan')
                print(f'   {h:2d} {len(G):9d} {cnt:7.0f} {t:8.3f} [{lo:.3f},{hi:.3f}] {inc:7.3f}')
                out[(q, y, h)] = (t, (hi - lo) / 2)
                prev = t
    return out


def slopes(out, ys=(0.5, 0.75, 1.0), span=3):
    print(f'secant slope over last {span} levels, (t(h)-t(h-{span}))/{span} +- sigma, and c(y) (model):')
    for q in (2, 3, 4):
        for y in ys:
            hs = sorted(h for (qq, yy, h) in out if qq == q and yy == y)
            row = []
            for h in hs:
                if h - span in hs:
                    a, b = out[(q, y, h)], out[(q, y, h - span)]
                    row.append(f'h{h}:{(a[0]-b[0])/span:.2f}+-{np.hypot(a[1], b[1])/span:.2f}')
            print(f'  q={q} y={y} c={CY[q][y]}: ' + '  '.join(row))


def fits(out, ys=(0.5, 0.75, 1.0), hmin=4):
    print('fit t = c h + a + b ln h over h>=%d:' % hmin)
    for q in (2, 3, 4):
        for y in ys:
            hs = sorted(h for (qq, yy, h) in out if qq == q and yy == y and h >= hmin)
            if len(hs) < 4: continue
            t = np.array([out[(q, y, h)][0] for h in hs]); s = np.array([out[(q, y, h)][1] for h in hs])
            A = np.array([[h, 1, np.log(h)] for h in hs], float)
            W = 1 / np.maximum(s, 1e-3)
            c3 = np.linalg.lstsq(A * W[:, None], t * W, rcond=None)[0]
            c2 = np.linalg.lstsq(A[:, :2] * W[:, None], t * W, rcond=None)[0]
            print(f'  q={q} y={y}: hs={hs[0]}..{hs[-1]}  c_fit(3par)={c3[0]:.3f} a={c3[1]:.2f} b={c3[2]:.2f} | c_fit(2par, no ln h)={c2[0]:.3f}'
                  + (f' | c(y) model={CY[q][y]}' if y in CY[q] else ''))


if __name__ == '__main__' and sys.argv[1] == 'analyze':
    validate()
    for mode in ('half', 'eps'):
        o = tables(mode=mode); slopes(o); fits(o)
