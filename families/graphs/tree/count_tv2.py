#!/usr/bin/env python3
"""count_tv2.py -- follow-up to count_tv.py.  Same chain (start support {root}, uniform edge gate, ring time
t = gates/(n-1)), same split-sample TV estimator, more statistics.

Statistics of the configuration (identity = non==0), tree of height h, n = 2^(h+1)-1 sites:
  K  = # identity leaves (depth h)                                   pi: Bin(2^h, r)
  C1 = # fully-identity cherries (depth h-1 site + its 2 leaves)     pi: Bin(2^(h-1), r^3)
  C2 = # fully-identity height-2 subtrees (7 sites, root at depth h-2)  pi: Bin(2^(h-2), r^7)
  S_j = K + a_j*C1 + b_j*C2   (integer weights; scalar 'joint-like' statistics)
  J  = (K,C1,C2) 3-d joint histogram (stored only for h <= JMAX)
r = 1/q^2.  All pi laws are exact.  The height-2 blocks (7 sites) are iid under pi, and K,C1,C2 are sums over blocks of a
block statistic, so the pi law of any S_j and of J is the N2=2^(h-2)-fold convolution power of the exact 128-config block
law (by squaring).  Conditioning on non-empty support (the chain never reaches the all-identity configuration) is done
exactly: subtract r^n from the all-identity cell (K=L, C1=N1, C2=N2) and divide by 1-r^n.

TV of a scalar statistic: split-sample estimator (A chosen on one half, P(A)-pi(A) on the other), unbiased for TV(A) <= TV.
For each statistic we report max(set, thr) of the two A-families (a data-driven choice of 1 of 2; bias << se).
'best' = pointwise max over {K, C1, C2, S_j}: the max of ~6 unbiased estimates is biased up by O(se); we only use points
with TV > 2 se, where se << TV.   J (3-d) uses the 'set' rule only and is unbiased.

CLI: python count_tv2.py run q h N seed budget a_lo a_hi nt [wlist]   wlist like "1,0;2,0;4,16"
     python count_tv2.py analyze
"""
import os, sys, time, glob
import numpy as np
from numba import njit
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results', 'count_tv2'); os.makedirs(OUT, exist_ok=True)
EXACT = os.path.join(HERE, 'results', 'cutoff_test')
JMAX = 6
DEFW = [(2, 0), (4, 0), (4, 16)]


@njit(cache=False)
def full1(non, r):
    return 1 if (non[r] == 0 and non[2 * r + 1] == 0 and non[2 * r + 2] == 0) else 0


@njit(cache=False)
def full2(non, r):
    return 1 if (non[r] == 0 and full1(non, 2 * r + 1) == 1 and full1(non, 2 * r + 2) == 1) else 0


@njit(cache=False)
def setsite(non, u, val, ch1, ch2, cnt):
    r1 = ch1[u]; r2 = ch2[u]
    f1 = 0; f2 = 0
    if r1 >= 0: f1 = full1(non, r1)
    if r2 >= 0: f2 = full2(non, r2)
    non[u] = val
    if r1 >= 0: cnt[0] += full1(non, r1) - f1
    if r2 >= 0: cnt[1] += full2(non, r2) - f2


@njit(cache=False)
def sim(h, w0, nsamp, tg, ch1, ch2, wa, wb, offs, usej, hK, hC1, hC2, hS, hJ, unc, st):
    n = 2 ** (h + 1) - 1
    first_leaf = 2 ** h - 1
    L = n - first_leaf
    N1 = 2 ** (h - 1); N2 = 2 ** (h - 2)
    nw = wa.shape[0]
    nt = tg.shape[0]
    gmax = tg[nt - 1]
    non = np.zeros(n, np.uint8)
    cov = np.zeros(n, np.uint8)
    cnt = np.zeros(2, np.int64)
    x = st[0]
    for _ in range(50):
        x ^= x >> np.uint64(12); x ^= x << np.uint64(25); x ^= x >> np.uint64(27)
    C1 = np.uint64(0x2545F4914F6CDD1D); C2 = np.uint64(0x9E3779B97F4A7C15)
    n1 = np.uint64(n - 1); w0i = np.uint64(w0 * 4294967296.0); w1i = np.uint64((w0 + 0.5 * (1.0 - w0)) * 4294967296.0)
    for s in range(nsamp):
        half = s & 1
        non[:] = 0
        cov[:] = 0
        non[0] = 1
        cnt[0] = N1
        cnt[1] = N2 - (1 if h == 2 else 0)
        c = 0
        nl = 0
        ti = 0
        for g in range(1, gmax + 1):
            x ^= x >> np.uint64(12); x ^= x << np.uint64(25); x ^= x >> np.uint64(27)
            v = 1 + np.int64(((x * C1) >> np.uint64(32)) * n1 >> np.uint64(32))
            p = (v - 1) // 2
            if non[v] != 0 or non[p] != 0:
                ov = non[v]; op = non[p]
                u = (x * C2) >> np.uint64(32)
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


def subtree_maps(h):
    n = 2 ** (h + 1) - 1
    ch1 = -np.ones(n, np.int64); ch2 = -np.ones(n, np.int64)
    for u in range(n):
        d = int(np.floor(np.log2(u + 1)))
        if d == h:
            ch1[u] = (u - 1) // 2; ch2[u] = ((u - 1) // 2 - 1) // 2
        elif d == h - 1:
            ch1[u] = u; ch2[u] = (u - 1) // 2
        elif d == h - 2:
            ch2[u] = u
    return ch1, ch2


def grid_gates(h, a_lo, a_hi, nt):
    n = 2 ** (h + 1) - 1
    t = np.linspace(a_lo * h, a_hi * h, nt)
    return np.unique(np.maximum(1, np.round(t * (n - 1)).astype(np.int64)))


def sizes(h, W):
    L = 2 ** h; N1 = 2 ** (h - 1); N2 = 2 ** (h - 2)
    ssz = [L + a * N1 + b * N2 + 1 for a, b in W]
    offs = np.concatenate([[0], np.cumsum(ssz)[:-1]]).astype(np.int64) if W else np.zeros(0, np.int64)
    return L, N1, N2, int(sum(ssz)), offs


def parse_w(s):
    return [tuple(int(z) for z in p.split(',')) for p in s.split(';')]


def run(q, h, N, seed, budget, a_lo, a_hi, nt, W=None):
    W = DEFW if W is None else W
    w0 = (q * q - 1.0) / (q * q + 1.0)
    L, N1, N2, ssum, offs = sizes(h, W)
    tg = grid_gates(h, a_lo, a_hi, nt); nt = len(tg)
    ch1, ch2 = subtree_maps(h)
    wa = np.array([a for a, b in W], np.int64); wb = np.array([b for a, b in W], np.int64)
    st = np.array([(seed * 7919 + 13 * h + q + 2000029) * 0x9E3779B97F4A7C15 % (2**63) | 1], np.uint64)
    usej = h <= JMAX
    hK = np.zeros((2, nt, L + 1), np.int32); hC1 = np.zeros((2, nt, N1 + 1), np.int32); hC2 = np.zeros((2, nt, N2 + 1), np.int32)
    hS = np.zeros((2, nt, ssum), np.int32)
    hJ = np.zeros((2, nt, (L + 1) * (N1 + 1) * (N2 + 1) if usej else 1), np.int32)
    unc = np.zeros(nt, np.int64)
    chunk = int(max(2, min(100000, 2e8 // tg[-1]) // 2 * 2))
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


# ----------------------------------------------------------------------- exact pi laws
def block_pmf(q):
    """exact law of (k,c1,c2) for one 7-site block: array [5,3,2]."""
    r = 1.0 / q ** 2
    P = np.zeros((5, 3, 2))
    for m in range(128):
        b = [(m >> i) & 1 for i in range(7)]       # 1 = identity: a0, b1, b2, l1, l2, l3, l4
        a0, b1, b2, l1, l2, l3, l4 = b
        k = l1 + l2 + l3 + l4
        f1 = b1 & l1 & l2; f2 = b2 & l3 & l4
        c2 = a0 & f1 & f2
        ni = sum(b)
        P[k, f1 + f2, c2] += r ** ni * (1 - r) ** (7 - ni)
    return P


def _conv(a, b):
    from scipy.signal import fftconvolve
    if a.size * b.size < 4e6 and a.ndim == 1:
        return np.convolve(a, b)
    return np.clip(fftconvolve(a, b), 0, None)


def pi_block_power(q, h):
    """joint pi pmf of (K,C1,C2), shape (L+1,N1+1,N2+1), UNCONDITIONED."""
    P = block_pmf(q)
    for _ in range(h - 2):
        P = _conv(P, P)
    return P


def scalar_pmf(P3, a, b):
    """pmf of S=k+a*c1+b*c2 from a block-level 3-d pmf (any power)."""
    kk, cc1, cc2 = np.meshgrid(np.arange(P3.shape[0]), np.arange(P3.shape[1]), np.arange(P3.shape[2]), indexing='ij')
    idx = kk + a * cc1 + b * cc2
    out = np.zeros(idx.max() + 1)
    np.add.at(out, idx.ravel(), P3.ravel())
    return out


def pi_scalar(q, h, a, b):
    """conditioned (non-empty support) pi pmf of S = K + a C1 + b C2."""
    r = 1.0 / q ** 2; n = 2 ** (h + 1) - 1
    L, N1, N2 = 2 ** h, 2 ** (h - 1), 2 ** (h - 2)
    # block-level scalar pmf then square h-2 times (never build the 3-d array)
    p = scalar_pmf(block_pmf(q), a, b)
    for _ in range(h - 2):
        p = _conv(p, p)
    p = p.copy(); p[L + a * N1 + b * N2] -= r ** n
    p = np.clip(p, 0, None)
    return p / p.sum()


def pi_joint(q, h):
    r = 1.0 / q ** 2; n = 2 ** (h + 1) - 1
    P = pi_block_power(q, h).copy()
    P[-1, -1, -1] -= r ** n
    P = np.clip(P, 0, None)
    return (P / P.sum()).ravel()


def pi_marg(q, h):
    from scipy.stats import binom
    r = 1.0 / q ** 2; n = 2 ** (h + 1) - 1
    out = []
    for N, rr in ((2 ** h, r), (2 ** (h - 1), r ** 3), (2 ** (h - 2), r ** 7)):
        p = binom.pmf(np.arange(N + 1), N, rr); p[N] -= r ** n
        p = np.clip(p, 0, None); out.append(p / p.sum())
    return out


# ----------------------------------------------------------------------- estimator (same as count_tv.py)
def _tv_dir(a, b, pi):
    na, nb = a.sum(), b.sum()
    Pa, Pb = a / na, b / nb
    A = Pa > pi
    pA = Pb[A].sum()
    e1 = pA - pi[A].sum(); v1 = pA * (1 - pA) / nb
    up = np.cumsum((Pa - pi)[::-1])[::-1]
    lo = np.cumsum(Pa - pi)
    iu, il = np.argmax(up), np.argmax(lo)
    m = np.zeros(len(pi), bool)
    if up[iu] >= lo[il]: m[iu:] = True
    else: m[:il + 1] = True
    pB = Pb[m].sum()
    e2 = pB - pi[m].sum(); v2 = pB * (1 - pB) / nb
    return e1, v1, e2, v2


def tv_split(hist, pi):
    """hist[2,nt,B] -> (nt,4): set est, set se, thr est, thr se."""
    nt = hist.shape[1]
    out = np.zeros((nt, 4))
    for i in range(nt):
        a, b = hist[0, i].astype(float), hist[1, i].astype(float)
        r1 = _tv_dir(a, b, pi); r2 = _tv_dir(b, a, pi)
        out[i] = [0.5 * (r1[0] + r2[0]), 0.5 * np.sqrt(r1[1] + r2[1]), 0.5 * (r1[2] + r2[2]), 0.5 * np.sqrt(r1[3] + r2[3])]
    return out


def best_of(o):
    """max(set, thr) per time: returns (tv, se)."""
    pick = o[:, 0] >= o[:, 2]
    return np.where(pick, o[:, 0], o[:, 2]), np.where(pick, o[:, 1], o[:, 3])


def load(q, h):
    fs = [f for f in sorted(glob.glob(os.path.join(OUT, f'q{q}_h{h}_s*.npz'))) if '.tmp' not in f]
    if not fs: return None
    acc = None; N = 0
    for f in fs:
        d = np.load(f)
        if acc is None:
            acc = {k: d[k].astype(np.int64) if k.startswith('h') or k == 'unc' else d[k] for k in d.files if k != 'N'}
        else:
            assert np.array_equal(acc['tg'], d['tg']) and np.array_equal(acc['W'], d['W'])
            for k in ('hK', 'hC1', 'hC2', 'hS', 'hJ', 'unc'): acc[k] += d[k]
        N += int(d['N'])
    acc['N'] = N
    return acc


def curves(q, h, with_joint=True):
    d = load(q, h)
    if d is None: return None
    n = 2 ** (h + 1) - 1
    W = [tuple(w) for w in d['W']]
    L, N1, N2, ssum, offs = sizes(h, W)
    pK, pC1, pC2 = pi_marg(q, h)
    res = {'t': d['tg'] / (n - 1), 'tg': d['tg'], 'N': d['N'], 'unc': d['unc'] / d['N']}
    res['K'] = best_of(tv_split(d['hK'], pK)); res['C1'] = best_of(tv_split(d['hC1'], pC1)); res['C2'] = best_of(tv_split(d['hC2'], pC2))
    for j, (a, b) in enumerate(W):
        pS = pi_scalar(q, h, a, b)
        hs = d['hS'][:, :, offs[j]:offs[j] + len(pS)]
        res[f'S{a},{b}'] = best_of(tv_split(hs, pS))
    if h <= JMAX and with_joint and d['hJ'].shape[2] > 1:
        pJ = pi_joint(q, h)
        o = tv_split(d['hJ'], pJ)
        res['J'] = (o[:, 0], o[:, 1])
    return res


def stat_names(c):
    return [k for k in c if k in ('K', 'C1', 'C2', 'J') or k.startswith('S')]


def best_joint(c):
    """pointwise max over scalar statistics (not J): returns (tv, se, argmax-name array)."""
    names = [k for k in stat_names(c) if k != 'J']
    tv = np.array([c[k][0] for k in names]); se = np.array([c[k][1] for k in names])
    ia = np.argmax(tv, axis=0)
    ar = np.arange(tv.shape[1])
    return tv[ia, ar], se[ia, ar], np.array(names)[ia]


def exact_curve(q, n):
    f = os.path.join(EXACT, f'curve_q{q}_n{n}_m0.npz')
    if not os.path.exists(f): return None
    d = np.load(f); return d['Ts'].astype(float), d['Es']


def interp_at(c_t, vals, tc):
    return np.interp(tc, c_t, vals)


def cross_time(t, lnv, x):
    ok = np.isfinite(lnv)
    if ok.sum() < 3: return None
    t, lnv = t[ok], lnv[ok]
    lx = np.log(x)
    sel = np.sort(np.argsort(np.abs(lnv - lx))[:4])
    if len(sel) < 3: return None
    A = np.vstack([t[sel], np.ones(len(sel))]).T
    sl, ic = np.linalg.lstsq(A, lnv[sel], rcond=None)[0]
    if sl >= 0: return None
    return (lx - ic) / sl, sl


def cross_stat(t, tv, se, x, nboot=60, seed=0):
    good = tv > 2 * se
    lnv = np.where(good, np.log(np.maximum(tv, 1e-300)), np.nan)
    ct = cross_time(t, lnv, x)
    if ct is None: return None
    rng = np.random.default_rng(seed); bs = []
    for _ in range(nboot):
        tvb = tv + se * rng.standard_normal(len(tv))
        lb = np.where(tvb > 2 * se, np.log(np.maximum(tvb, 1e-300)), np.nan)
        cb = cross_time(t, lb, x)
        if cb is not None: bs.append(cb[0])
    tse = np.std(bs) if len(bs) > 20 else float('nan')
    if not (t.min() <= ct[0] <= t.max()): return None
    return ct[0], tse


# ----------------------------------------------------------------------- analysis
def validate(hs=(2, 3, 4, 5, 6)):
    print('STEP 1 (MC vs exact eps).  ratio = TV_stat/(Es/2) at gate-times where exact Es = e^{-yh}.')
    print('  K,C1,C2: exact-pi split-sample; best = max over {K,C1,C2,S_j}; J = 3-d joint (K,C1,C2).  [MC, +-se]')
    for q in (2, 3, 4):
        for h in hs:
            n = 2 ** (h + 1) - 1
            c = curves(q, h); ex = exact_curve(q, n)
            if c is None or ex is None: continue
            Ts, Es = ex
            tex = c['tg'].astype(int); ok = tex < len(Es); Eg = Es[tex[ok]]
            bj = best_joint(c)
            for y in (0.5, 1.0):
                x = np.exp(-y * h)
                if not (Eg.min() < x < Eg.max()): continue
                j = np.where(Eg < x)[0][0]
                f = (np.log(Eg[j - 1]) - np.log(x)) / (np.log(Eg[j - 1]) - np.log(Eg[j]))
                parts = []
                for k in stat_names(c) + ['best']:
                    tv, se = (bj[0], bj[1]) if k == 'best' else c[k]
                    v = tv[j - 1] + f * (tv[j] - tv[j - 1]); s = np.hypot(se[j - 1], se[j]) / 1.4
                    parts.append(f'{k} {v/(x/2):.3f}+-{s/(x/2):.3f}')
                print(f'q={q} h={h} y={y} N={c["N"]}  ' + ' | '.join(parts))


def table(ys=(0.25, 0.5), hmax=13, cyfun=None):
    from count_tv import cy_ext
    rows = {}
    for q in (2, 3, 4):
        for y in ys:
            cy = cy_ext(q, [y, y - np.log(2) / 2])[0]
            print(f'--- q={q} y={y}: crossing TV_best = e^(-yh)/2.  c(y)={cy[0]:.3f}  c(y-.347)={cy[1]:.3f}')
            print('  h     N   tK(TVK=x)  t_best+-se  incr | TV/x:  K     C1    C2   best   J | best/K  P(cov>t)  P/TVbest  dln')
            prev = None; pr = None
            for h in range(2, hmax + 1):
                c = curves(q, h)
                if c is None: continue
                x = np.exp(-y * h) / 2
                tvb, seb, nm = best_joint(c)
                cs = cross_stat(c['t'], tvb, seb, x, seed=h * 100 + q)
                if cs is None: continue
                tc, tse = cs
                ck = cross_stat(c['t'], c['K'][0], c['K'][1], x, seed=h * 100 + q + 1)
                tK = ck[0] if ck else float('nan')
                rel = {}
                for k in ('K', 'C1', 'C2', 'J'):
                    if k in c: rel[k] = np.interp(tc, c['t'], c[k][0]) / x
                relb = np.interp(tc, c['t'], tvb) / x
                Pc = np.exp(np.interp(tc, c['t'], np.log(np.maximum(c['unc'], 1e-300))))
                ratio = Pc / x
                inc = tc - prev if prev is not None else float('nan')
                dl = np.log(ratio) - pr if pr is not None else float('nan')
                Jtxt = f'{rel["J"]:5.2f}' if 'J' in rel else '  -  '
                print(f'  {h:2d} {c["N"]:9d}  {tK:7.3f}  {tc:7.3f}+-{tse:5.3f} {inc:6.3f} | {rel["K"]:5.2f} {rel["C1"]:5.2f} {rel["C2"]:5.2f} {relb:5.2f} {Jtxt} |'
                      f' {np.interp(tc, c["t"], tvb)/np.interp(tc, c["t"], c["K"][0]):5.2f}  {Pc:.3e}  {ratio:7.3f} {dl:6.3f}')
                rows[(q, y, h)] = dict(tc=tc, tse=tse, ratio=ratio, tK=tK)
                prev = tc; pr = np.log(ratio)
    return rows


def summary(rows, ys=(0.25, 0.5)):
    from count_tv import cy_ext
    print('SUMMARY: secant slope of t_y(h) (TV_best) and of ln(P_cover/TV_best) per level, vs c(y), c(y-.347)')
    for q in (2, 3, 4):
        for y in ys:
            hs = sorted(h for (qq, yy, h) in rows if qq == q and yy == y)
            if len(hs) < 3: continue
            cy = cy_ext(q, [y, y - np.log(2) / 2])[0]
            for hA, hB in ((hs[0], hs[-1]), (hs[-3], hs[-1])):
                if hB - hA < 2: continue
                a, b = rows[(q, y, hB)], rows[(q, y, hA)]
                sl = (a['tc'] - b['tc']) / (hB - hA); se = np.hypot(a['tse'], b['tse']) / (hB - hA)
                dr = (np.log(a['ratio']) - np.log(b['ratio'])) / (hB - hA)
                print(f'  q={q} y={y} h {hA}-{hB}: slope={sl:.3f}+-{se:.3f}  c(y)={cy[0]:.3f}  c(y-.347)={cy[1]:.3f}  dln(ratio)/dh={dr:.3f}')


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'run':
        q, h, N, seed = map(int, sys.argv[2:6]); budget = float(sys.argv[6])
        W = parse_w(sys.argv[10]) if len(sys.argv) > 10 else None
        run(q, h, N, seed, budget, float(sys.argv[7]), float(sys.argv[8]), int(sys.argv[9]), W)
    elif cmd == 'analyze':
        validate()
        rows = table()
        summary(rows)
