#!/usr/bin/env python3
"""
union_window.py -- A(union) model of walk_fpp.py with the single-path survival
S_k(t) taken from the WINDOW CHAIN of front_bath2.py (closure 'rho', off-spine
depth D, window w) instead of the bare birth-death walk:

    eps(t) ~ sum over leaves w of S_{d(v,w)}(t),
    S_k(t) = P(front started at v has not advanced k spine levels by t).

Time is in ring units (gates/(n-1)).  One propagation of the k_max-level killed
generator from the fresh window state gives every S_k at once: the level
only ever increases by one, so S_k = mass in levels < k, independent of k_max.

Outputs (gitignored): results/union_window/model_q{q}_w{w}_D{D}.npz  (t, S[k,t]),
                      results/union_window/part{1,2,3}_*.txt

CLI:  python union_window.py curves  q w kmax tmax     # build/cache S_k(t)
      python union_window.py part12  w [w ...]          # tables 1, 2 (n=7,15,31)
      python union_window.py part3   w                  # root h=5..9
"""
import os
import sys
import time
import numpy as np
from scipy.sparse.linalg import expm_multiply

import front_bath2 as FB
import walk_fpp as WF

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results', 'union_window')
EXACT = os.path.join(HERE, 'results', 'cutoff_test')
DT = 0.05
MU = {(2, 7): .3443, (2, 15): .333061, (2, 31): .337679,
      (3, 7): .5448, (3, 15): .551674, (3, 31): .552304,
      (4, 7): .6645, (4, 15): .671613, (4, 31): .671730}
LEAF_M = {2: {7: 6, 15: 14}, 3: {7: 3, 15: 7}, 4: {7: 3, 15: 7}}


# ------------------------------------------------------------ model curves
def curves(q, w, kmax, tmax, D=1, closure='rho', dt=DT):
    """S[k-1, i] = P(level < k at time i*dt), k = 1..kmax, from fresh window."""
    os.makedirs(OUT, exist_ok=True)
    fn = os.path.join(OUT, f'model_q{q}_w{w}_D{D}.npz')
    if os.path.exists(fn):
        d = np.load(fn)
        if d['S'].shape[0] >= kmax and d['t'][-1] >= tmax - 1e-9:
            return d['t'], d['S'][:kmax]
    G, windows, win_idx, nwin = FB.build_killed_generator(q, w, D, kmax, closure)
    edges, site_len = FB.site_edges(D)
    p = np.zeros(G.shape[0])
    p[win_idx[FB.fresh_window(w, site_len)]] = 1.0     # level 0
    GT = G.T.tocsc()
    nt = int(round(tmax / dt)) + 1
    t = np.arange(nt) * dt
    S = np.zeros((kmax, nt))

    def record(i, vec):
        lev = vec.reshape(kmax, nwin).sum(axis=1)       # mass per level
        S[:, i] = np.cumsum(lev)                         # S_k = mass in levels<k
    record(0, p)
    chunk = 100
    i = 0
    while i < nt - 1:
        m = min(chunk, nt - 1 - i)
        vals = expm_multiply(GT, p, start=0, stop=m * dt, num=m + 1)
        for j in range(1, m + 1):
            record(i + j, vals[j])
        p = vals[-1]
        i += m
    np.savez(fn, t=t, S=S, nwin=nwin)
    return t, S


# ------------------------------------------------------------ helpers
def eps_model(S, ds):
    return sum(S[k - 1] for k in ds)


def cross(t, e, lvl):
    """First time e <= lvl, log-interpolated (nan if never)."""
    idx = np.where(e <= lvl)[0]
    if len(idx) == 0:
        return np.nan
    i = idx[0]
    if i == 0:
        return t[0]
    l0, l1 = np.log(e[i - 1]), np.log(e[i])
    return t[i - 1] + (np.log(lvl) - l0) / (l1 - l0) * (t[i] - t[i - 1])


def rate_at(t, e, lvl, hw=0.3):
    """-d ln eps/dt at the crossing of lvl: slope of ln e vs t over +-hw (ring)."""
    tc = cross(t, e, lvl)
    if np.isnan(tc):
        return np.nan
    m = (t > tc - hw) & (t < tc + hw) & (e > 0)
    return -np.polyfit(t[m], np.log(e[m]), 1)[0]


def load_exact(q, n, m):
    d = np.load(os.path.join(EXACT, f'curve_q{q}_n{n}_m{m}.npz'))
    return d['Ts'] / (n - 1), d['Es']


def leaf_ds(n, v):
    return WF.leaf_distances(n, v)


def probe_ds(n, probe):
    return leaf_ds(n, 0) if probe == 'root' else leaf_ds(n, n - 1)


def probe_m(q, n, probe):
    return 0 if probe == 'root' else LEAF_M[q][n]


# ------------------------------------------------------------ parts 1,2
def part12(ws, qs=(2, 3, 4), ns=(7, 15, 31), kmax=6):
    os.makedirs(OUT, exist_ok=True)
    lines1, lines2 = [], []
    lines1.append('Part 1: T(eps)/(n-1), model (window A(union), D=1, closure rho) vs exact; '
                  '%err=100*(model-exact)/exact')
    lines1.append(f"{'q':>2} {'n':>3} {'probe':5} {'eps':>6} {'exact':>8} | " +
                  ' | '.join(f'w={w}: T  %err' for w in ws) + ' | bare: T  %err')
    lines2.append('Part 2: -d ln eps/dt / mu(q) at eps levels; E=exact, then model per w, '
                  'then bare A(union) (w=0)')
    lines2.append(f"{'q':>2} {'n':>3} {'probe':5} {'src':>6} " +
                  ' '.join(f'{l:>7}' for l in (0.5, 0.1, 1e-2, 1e-3)))
    summ = {}
    for q in qs:
        # bare birth-death A(union) curves for reference
        a, b = WF.ab(q)
        tb = np.arange(0, 60 + DT / 2, DT)
        Sb = np.array([WF.survival_to_k(a, b, k, tb) for k in range(1, kmax + 1)])
        Smods = {}
        for w in ws:
            t0 = time.time()
            Smods[w] = curves(q, w, kmax, 60.0)
            print(f'  built q={q} w={w} kmax={kmax} ({time.time()-t0:.0f}s)', flush=True)
        for n in ns:
            for probe in ('root', 'leaf'):
                if probe == 'leaf' and n not in LEAF_M[q]:
                    continue
                m = probe_m(q, n, probe)
                te, ee = load_exact(q, n, m)
                ds = probe_ds(n, probe)
                for lvl in (1e-3, 1e-4):
                    Te = cross(te, ee, lvl)
                    row = f'{q:>2} {n:>3} {probe:5} {lvl:6.0e} {Te:8.3f} |'
                    for w in ws:
                        tt, S = Smods[w]
                        Tm = cross(tt, eps_model(S, ds), lvl)
                        row += f' {Tm:7.3f} {100*(Tm-Te)/Te:+6.1f} |'
                        summ.setdefault((q, w, lvl), []).append(100 * (Tm - Te) / Te)
                    Tm = cross(tb, eps_model(Sb, ds), lvl)
                    row += f' {Tm:7.3f} {100*(Tm-Te)/Te:+6.1f}'
                    summ.setdefault((q, 0, lvl), []).append(100 * (Tm - Te) / Te)
                    lines1.append(row)
                mu = MU[(q, n)]
                lv = (0.5, 0.1, 1e-2, 1e-3)
                lines2.append(f'{q:>2} {n:>3} {probe:5} {"exact":>6} ' +
                              ' '.join(f'{rate_at(te, ee, l)/mu:7.3f}' for l in lv))
                for w in ws:
                    tt, S = Smods[w]
                    lines2.append(f'{q:>2} {n:>3} {probe:5} {"w="+str(w):>6} ' +
                                  ' '.join(f'{rate_at(tt, eps_model(S, ds), l)/mu:7.3f}' for l in lv))
                lines2.append(f'{q:>2} {n:>3} {probe:5} {"bare":>6} ' +
                              ' '.join(f'{rate_at(tb, eps_model(Sb, ds), l)/mu:7.3f}' for l in lv))
    lines1.append('')
    lines1.append('Mean %err over (n, probe) per q, w (w=0 = bare A(union)):')
    for lvl in (1e-3, 1e-4):
        for q in qs:
            lines1.append(f'  eps={lvl:.0e} q={q}: ' + '  '.join(
                f'w={w}:{np.mean(summ[(q, w, lvl)]):+.1f}%' for w in (0,) + tuple(ws)))
    txt = '\n'.join(lines1) + '\n\n' + '\n'.join(lines2) + '\n'
    tag = '_'.join(map(str, ws))
    open(os.path.join(OUT, f'part12_w{tag}.txt'), 'w').write(txt)
    print(txt)


# ------------------------------------------------------------ part 1b
def part1b(ws, qs=(2, 3, 4, 8), ns=(7, 11, 15, 23, 31), kmax=8):
    """Like walk_fpp.main()'s eps=1e-3 table: exact = q_sweep T_reach_0_001, leaf v=n-1,
    all (q,n,site) with data; mean %err per w, vs bare A(union)."""
    res = {}
    for q in qs:
        a, b = WF.ab(q)
        tb = np.arange(0, 60 + DT / 2, DT)
        Sb = np.array([WF.survival_to_k(a, b, k, tb) for k in range(1, kmax + 1)])
        for n in ns:
            for site, v in (('leaf', n - 1), ('root', 0)):
                rec = WF.load_exact(q, n, site)
                if rec is None:
                    continue
                Te = rec['T3'] / (n - 1)
                ds = leaf_ds(n, v)
                Tm = cross(tb, eps_model(Sb, ds), 1e-3)
                res.setdefault((q, 0), []).append(100 * (Tm - Te) / Te)
                for w in ws:
                    tt, S = curves(q, w, kmax, 60.0)
                    Tm = cross(tt, eps_model(S, ds), 1e-3)
                    res.setdefault((q, w), []).append(100 * (Tm - Te) / Te)
    lines = ['Part 1b: mean %err at eps=1e-3 vs q_sweep exact, all (n=7,11,15,23,31; leaf,root) with data',
             f"{'q':>2} {'N':>3} " + ' '.join(f'{"w="+str(w):>8}' for w in (0,) + tuple(ws))]
    for q in qs:
        lines.append(f'{q:>2} {len(res[(q,0)]):>3} ' +
                     ' '.join(f'{np.mean(res[(q,w)]):+8.1f}' for w in (0,) + tuple(ws)))
    txt = '\n'.join(lines) + '\n'
    open(os.path.join(OUT, 'part1b.txt'), 'w').write(txt)
    print(txt)


# ------------------------------------------------------------ part 3
def part3(w, qs=(2, 3, 4), hs=(4, 5, 6, 7, 8, 9)):
    kmax = max(hs)
    lines = [f'Part 3: root probe, model T/(n-1), D=1, w={w}, closure rho (model, no exact data beyond n=31)',
             f"{'q':>2} {'eps':>6} " + ' '.join(f'h={h:>2}      ' for h in hs)]
    for q in qs:
        t0 = time.time()
        tt, S = curves(q, w, kmax, 140.0)
        print(f'  built q={q} w={w} kmax={kmax} ({time.time()-t0:.0f}s)', flush=True)
        for lvl in (1e-3, 1e-4):
            Ts = [cross(tt, (2 ** h) * S[h - 1], lvl) for h in hs]
            incr = [np.nan] + [Ts[i] - Ts[i - 1] for i in range(1, len(hs))]
            lines.append(f'{q:>2} {lvl:6.0e} ' + ' '.join(f'{x:8.3f} ' for x in Ts))
            lines.append(f'{"":>2} {"incr":>6} ' + ' '.join(f'{x:8.3f} ' for x in incr))
    txt = '\n'.join(lines) + '\n'
    open(os.path.join(OUT, f'part3_w{w}_q{"".join(map(str, qs))}.txt'), 'w').write(txt)
    print(txt)


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'curves':
        q, w, kmax = map(int, sys.argv[2:5])
        tmax = float(sys.argv[5])
        t0 = time.time()
        curves(q, w, kmax, tmax)
        print('done', time.time() - t0)
    elif cmd == 'part12':
        part12([int(x) for x in sys.argv[2:]])
    elif cmd == 'part1b':
        part1b([int(x) for x in sys.argv[2:]])
    elif cmd == 'part3':
        part3(int(sys.argv[2]), qs=tuple(int(x) for x in sys.argv[3:]) or (2, 3, 4))
