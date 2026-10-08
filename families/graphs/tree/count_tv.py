#!/usr/bin/env python3
"""count_tv.py -- TV distance of the identity-leaf count K (and identity-site count K_all) between the
chain at time t and the stationary product measure pi, estimated by Monte Carlo (same chain as cover_mc.py:
start support {root}, gate = uniform edge, ring time t = gates/(n-1)).

Stores only histograms (hist[half, time, k]) and uncovered counts, never per-sample configurations.

CLI: python count_tv.py run q h N seed budget a_lo a_hi nt   (grid in ring time t/h from a_lo to a_hi, nt points)
     python count_tv.py analyze
TV_K is a lower bound on the TV of the full configuration law (K is a function of the configuration).
pi: Binomial(#leaves, 1/q^2) for K and Binomial(n, 1/q^2) for K_all, conditioned EXACTLY on non-empty support.
Estimator: split-sample (cross-fitted): A chosen on one half, P(A)-pi(A) measured on the other.
  'set'  : A = {k : P_hat(k) > pi(k)}     'thr': A = best one-sided tail {k>=k0} or {k<=k0}.
"""
import os, sys, time, glob
import numpy as np
from numba import njit

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results', 'count_tv'); os.makedirs(OUT, exist_ok=True)
EXACT = os.path.join(HERE, 'results', 'cutoff_test')


@njit(cache=False)
def seed_rng(s):
    np.random.seed(s)


@njit(cache=False)
def sim(h, w0, nsamp, tg, hK, hA, unc, st):
    """tg: increasing gate counts at which to record.  hK[2,nt,L+1], hA[2,nt,n+1], unc[nt] updated in place."""
    n = 2 ** (h + 1) - 1
    first_leaf = 2 ** h - 1
    L = n - first_leaf
    nt = tg.shape[0]
    gmax = tg[nt - 1]
    non = np.zeros(n, np.uint8)
    cov = np.zeros(n, np.uint8)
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
        c = 0            # covered leaves
        nl = 0           # non-identity leaves
        na = 1           # non-identity sites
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
                non[v] = nv; non[p] = np_
                na += (nv - ov) + (np_ - op)
                if v >= first_leaf:
                    nl += nv - ov
                    if nv == 1 and cov[v] == 0:
                        cov[v] = 1
                        c += 1
            while ti < nt and tg[ti] == g:
                hK[half, ti, L - nl] += 1
                hA[half, ti, n - na] += 1
                if c < L:
                    unc[ti] += 1
                ti += 1
    st[0] = x


def grid_gates(h, a_lo, a_hi, nt):
    n = 2 ** (h + 1) - 1
    t = np.linspace(a_lo * h, a_hi * h, nt)
    return np.unique(np.maximum(1, np.round(t * (n - 1)).astype(np.int64)))


def run(q, h, N, seed, budget, a_lo, a_hi, nt):
    w0 = (q * q - 1.0) / (q * q + 1.0)
    n = 2 ** (h + 1) - 1; L = 2 ** h
    tg = grid_gates(h, a_lo, a_hi, nt); nt = len(tg)
    st = np.array([(seed * 7919 + 13 * h + q + 1000003) * 0x9E3779B97F4A7C15 % (2**63) | 1], np.uint64)
    hK = np.zeros((2, nt, L + 1), np.int64); hA = np.zeros((2, nt, n + 1), np.int64); unc = np.zeros(nt, np.int64)
    chunk = int(max(2, min(200000, 3e8 // tg[-1]) // 2 * 2))
    t0 = time.time(); done = 0
    fn = os.path.join(OUT, f'q{q}_h{h}_s{seed}.npz')
    while done < N and time.time() - t0 < budget:
        k = min(chunk, N - done); k -= k % 2
        if k <= 0: break
        sim(h, w0, k, tg, hK, hA, unc, st); done += k
        np.savez(fn + '.tmp.npz', tg=tg, hK=hK, hA=hA, unc=unc, N=done)
        os.replace(fn + '.tmp.npz', fn)
        print(f'q={q} h={h} seed={seed} done={done}/{N} secs={time.time()-t0:.1f}', flush=True)
    print(f'FINISHED q={q} h={h} seed={seed} done={done} secs={time.time()-t0:.1f}', flush=True)


# ----------------------------------------------------------------------- analysis
def pi_laws(q, h):
    from scipy.stats import binom
    n = 2 ** (h + 1) - 1; L = 2 ** h; r = 1.0 / q ** 2
    # K = number of identity leaves (index k), K_all identity sites
    pK = binom.pmf(np.arange(L + 1), L, r)
    pK[L] = pK[L] * (1 - r ** (n - L))        # nonempty: leaves all id but some internal site non-id
    pK = pK / pK.sum()
    pA = binom.pmf(np.arange(n + 1), n, r); pA[n] = 0.0; pA = pA / pA.sum()
    return pK, pA


def load(q, h):
    fs = sorted(glob.glob(os.path.join(OUT, f'q{q}_h{h}_s*.npz')))
    fs = [f for f in fs if '.tmp' not in f]
    if not fs: return None
    tg = None; hK = hA = unc = None; N = 0
    for f in fs:
        d = np.load(f)
        if tg is None:
            tg = d['tg']; hK = d['hK'].copy(); hA = d['hA'].copy(); unc = d['unc'].copy()
        else:
            assert np.array_equal(tg, d['tg']); hK += d['hK']; hA += d['hA']; unc += d['unc']
        N += int(d['N'])
    return tg, hK, hA, unc, N


def _tv_dir(a, b, pi):
    """choose A on half a (counts), evaluate on half b.  returns (set_est, set_var, thr_est, thr_var)."""
    na, nb = a.sum(), b.sum()
    Pa, Pb = a / na, b / nb
    A = Pa > pi
    pA = Pb[A].sum()
    e1 = pA - pi[A].sum(); v1 = pA * (1 - pA) / nb
    # one-sided tails
    up = np.cumsum((Pa - pi)[::-1])[::-1]            # sum_{k'>=k}
    lo = np.cumsum(Pa - pi)                          # sum_{k'<=k}
    iu, il = np.argmax(up), np.argmax(lo)
    if up[iu] >= lo[il]:
        m = np.zeros(len(pi), bool); m[iu:] = True
    else:
        m = np.zeros(len(pi), bool); m[:il + 1] = True
    pB = Pb[m].sum()
    e2 = pB - pi[m].sum(); v2 = pB * (1 - pB) / nb
    return e1, v1, e2, v2


def tv_split(hist, pi):
    """hist[2,nt,K+1] -> arrays (nt,): set est, set se, thr est, thr se, naive hist TV."""
    nt = hist.shape[1]
    out = np.zeros((nt, 5))
    for i in range(nt):
        a, b = hist[0, i].astype(float), hist[1, i].astype(float)
        r1 = _tv_dir(a, b, pi); r2 = _tv_dir(b, a, pi)
        out[i, 0] = 0.5 * (r1[0] + r2[0]); out[i, 1] = 0.5 * np.sqrt(r1[1] + r2[1])
        out[i, 2] = 0.5 * (r1[2] + r2[2]); out[i, 3] = 0.5 * np.sqrt(r1[3] + r2[3])
        P = (a + b) / (a + b).sum(); out[i, 4] = 0.5 * np.abs(P - pi).sum()
    return out


def cross_time(t, lnv, x, se_ln=None):
    """t at which a (noisy, decreasing) ln-curve crosses ln x; linear regression on the nearest points
    with positive values.  returns (t, slope) or None."""
    ok = np.isfinite(lnv)
    if ok.sum() < 3: return None
    t, lnv = t[ok], lnv[ok]
    lx = np.log(x)
    j = np.argmin(np.abs(lnv - lx))
    sel = np.argsort(np.abs(lnv - lx))[:4]
    sel = np.sort(sel)
    if len(sel) < 3: return None
    A = np.vstack([t[sel], np.ones(len(sel))]).T
    sl, ic = np.linalg.lstsq(A, lnv[sel], rcond=None)[0]
    if sl >= 0: return None
    return (lx - ic) / sl, sl


def exact_curve(q, n):
    f = os.path.join(EXACT, f'curve_q{q}_n{n}_m0.npz')
    if not os.path.exists(f): return None
    d = np.load(f); return d['Ts'].astype(float), d['Es']


def cy_ext(q, ys, w=6):
    """c(y) from the Legendre transform of diag_path's L(theta), extended to y<0 (theta < s*)."""
    from scipy.interpolate import CubicSpline
    d = np.load(os.path.join(HERE, 'results', 'diag_path', f'L_q{q}_w{w}.npz'))
    th, L = d['th'], d['L']
    cs = CubicSpline(th, L)
    f = np.linspace(th[0], th[-1], 6000)
    y = f * cs(f, 1) - cs(f) - np.log(2); c = cs(f, 1)
    return np.interp(ys, y, c), y[0], y[-1]


def curves(q, h):
    r = load(q, h)
    if r is None: return None
    tg, hK, hA, unc, N = r
    n = 2 ** (h + 1) - 1
    pK, pA = pi_laws(q, h)
    t = tg / (n - 1)
    return dict(t=t, tg=tg, N=N, K=tv_split(hK, pK), A=tv_split(hA, pA), unc=unc / N, hK=hK)


def validate():
    print('VALIDATION  (MC leaf-count TV vs exact eps; Es = L1 = 2 TV).  ratio = TV_K / (Es/2) at times where Es = e^{-y h}')
    for q in (2, 3, 4):
        for h in (2, 3, 4):
            n = 2 ** (h + 1) - 1
            c = curves(q, h); ex = exact_curve(q, n)
            if c is None or ex is None: continue
            Ts, Es = ex
            tex = c['tg'].astype(int)
            ok = tex < len(Es)
            Eg = Es[tex[ok]]
            for y in (0.5, 1.0):
                x = np.exp(-y * h)
                if not (Eg.min() < x < Eg.max()): continue
                j = np.where(Eg < x)[0][0]
                # interpolate in gate time ln-linearly
                f = (np.log(Eg[j - 1]) - np.log(x)) / (np.log(Eg[j - 1]) - np.log(Eg[j]))
                res = []
                for key, nm in (('K', 'leaf'), ('A', 'all')):
                    for col, lab in ((0, 'set'), (2, 'thr')):
                        v0, v1 = c[key][j - 1, col], c[key][j, col]
                        s0, s1 = c[key][j - 1, col + 1], c[key][j, col + 1]
                        v = v0 + f * (v1 - v0); s = np.hypot(s0, s1) / 1.4
                        res.append(f'{nm}-{lab} {v/(x/2):.3f}+-{s/(x/2):.3f}')
                print(f'q={q} h={h} y={y} N={c["N"]}  ' + ' | '.join(res))


def table(ys=(0.25, 0.5, 0.75), hmax=11, key='K', col=2):
    rows = {}
    for q in (2, 3, 4):
        cyv = {y: cy_ext(q, [y, y - np.log(2) / 2])[0] for y in ys}
        for y in ys:
            print(f'--- q={q} y={y} (TV_K[{key},{"thr" if col==2 else "set"}] = e^(-yh)/2)   c(y)={cyv[y][0]:.3f}  c(y-ln2/2)={cyv[y][1]:.3f}')
            print('   h     N     t_y(h)/h  t_y +- se   incr   P(cover>t)  ratio=P/TV  d ln ratio')
            prev = None; pr = None
            for h in range(2, hmax + 1):
                c = curves(q, h)
                if c is None: continue
                n = 2 ** (h + 1) - 1
                tv = c[key][:, col]; se = c[key][:, col + 1]
                good = tv > 2 * se
                lnv = np.where(good, np.log(np.maximum(tv, 1e-300)), np.nan)
                x = np.exp(-y * h) / 2
                ct = cross_time(c['t'], lnv, x)
                if ct is None: continue
                tc, sl = ct
                rng = np.random.default_rng(h * 100 + q)
                bs = []
                for _ in range(60):
                    tvb = tv + se * rng.standard_normal(len(tv))
                    gb = tvb > 2 * se
                    lb = np.where(gb, np.log(np.maximum(tvb, 1e-300)), np.nan)
                    cb = cross_time(c['t'], lb, x)
                    if cb is not None: bs.append(cb[0])
                tse = np.std(bs) if len(bs) > 20 else float('nan')
                if not (c['t'].min() <= tc <= c['t'].max()): continue
                Pc = np.exp(np.interp(tc, c['t'], np.log(np.maximum(c['unc'], 1e-300))))
                ratio = Pc / x
                inc = tc - prev if prev is not None else float('nan')
                dl = np.log(ratio) - pr if pr is not None else float('nan')
                print(f'  {h:2d} {c["N"]:9d}  {tc/h:7.3f}  {tc:7.3f}+-{tse:5.3f} {inc:6.3f}   {Pc:.3e}   {ratio:7.3f}   {dl:6.3f}')
                rows[(q, y, h)] = (tc, tse, ratio)
                prev = tc; pr = np.log(ratio)
    return rows


def summary(rows, ys=(0.25, 0.5, 0.75)):
    print('SUMMARY: secant slope of t_y(h) (TV_K-based) over h in [hA,hB] vs c(y), c(y-ln2/2); and d ln(P_cover/TV)/dh over same range')
    for q in (2, 3, 4):
        for y in ys:
            hs = sorted(h for (qq, yy, h) in rows if qq == q and yy == y)
            if len(hs) < 3: continue
            cy = cy_ext(q, [y, y - np.log(2) / 2])[0]
            for hA, hB in ((hs[0], hs[-1]), (hs[-3], hs[-1])):
                if hB - hA < 2: continue
                a, b = rows[(q, y, hB)], rows[(q, y, hA)]
                sl = (a[0] - b[0]) / (hB - hA); se = np.hypot(a[1], b[1]) / (hB - hA)
                dr = (np.log(a[2]) - np.log(b[2])) / (hB - hA)
                print(f'  q={q} y={y} h {hA}-{hB}: slope={sl:.3f}+-{se:.3f}  c(y)={cy[0]:.3f}  c(y-.347)={cy[1]:.3f}  dln(ratio)/dh={dr:.3f}')


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'run':
        q, h, N, seed = map(int, sys.argv[2:6]); budget = float(sys.argv[6])
        run(q, h, N, seed, budget, float(sys.argv[7]), float(sys.argv[8]), int(sys.argv[9]))
    elif cmd == 'analyze':
        validate()
        rows = table()
        summary(rows)
