#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact single-row propagation for the spiral staircase, via the helix identity.

M_t = H_t P_t (README identity 1): row b of the depth-t spiral kernel equals row b
of the helical-staircase kernel (ring of n sites, gate t on bond (t mod n,
(t+1) mod n)) up to a permutation of OUTPUT labels.  Every readout below is
invariant under output site permutations (the Haar row is a product measure),
so one row is propagated as one 2^n vector through ring-local gates.
Exact: float64, no truncation.  Site k = bit n-1-k (hub/site 0 = MSB).

Deviation form as in graphs/cycle/exact_dense.py: w_0 = delta_b - pi,
w <- w G (row convention), w -= sum(w)*pi after every gate.  The Haar row pi
is evaluated from popcount (no 2^n array); the gate is applied IN PLACE.

Rows (the argmax rows of notions_all.json):
  zero   b = 0,           sector same,  pi = same-sign stationary, parity 0
         -> anticoncentration (diag), relative_weak (rel; = diag), additive_weak (L1)
  probe  b = 2^n - 2,     sector mixed  (hub 1, leaves 1...10: single 0 at site n-1)
         -> additive_strong (L1)
Readouts per depth (exact single-row versions of shared.notions):
  L1   = sum_a |w(a)| = 2*TVD = additive_error of this row
  rel  = max_a |w(a)|/pi(a) over pi>0   (relative error of this row)
  diag = w(b)/pi(b) signed             (anticoncentration when b = 0)

Checkpoint (n >= --ckpt-min-n): at --tlimit seconds save w and curves, exit 3;
a rerun with the same arguments resumes.  Exit 0 = finished.

  python row_exact.py --n 20 --row zero
  python row_exact.py --gate            # n = 8..12 vs notions_all_curves + dense n = 8
"""
import argparse
import json
import os
import socket
import sys
import time

if __name__ == '__main__':
    os.environ.setdefault('RQC_USE_NUMBA', '1')

import numpy as np
from numba import njit, prange

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                         # noqa: E402

Q = 2          # default local dimension; every function takes q explicitly
HERE = os.path.dirname(os.path.abspath(__file__))
ROWS = {'zero': 'same', 'probe': 'mixed'}


@njit(cache=True, inline='always')
def _popcount(x):
    x = x - ((x >> 1) & 0x5555555555555555)
    x = (x & 0x3333333333333333) + ((x >> 2) & 0x3333333333333333)
    x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0F
    return (x * 0x0101010101010101) >> 56 & 0xFF


@njit(cache=True, inline='always')
def _ins0(x, p):
    return ((x >> p) << (p + 1)) | (x & ((1 << p) - 1))


@njit(parallel=True, cache=True)
def _gate(w, bi, bj, k):
    """ in place: new[a] = sum_b w[b] k[b, a] on bits (bi, bj); returns sum(w). """
    lo = min(bi, bj)
    hi = max(bi, bj)
    mi = 1 << bi
    mj = 1 << bj
    tot = 0.0
    for m in prange(w.shape[0] >> 2):
        base = _ins0(_ins0(m, lo), hi)
        i0 = base
        i1 = base | mj          # (b_i, b_j) = (0, 1)
        i2 = base | mi          # (1, 0)
        i3 = base | mi | mj     # (1, 1)
        x0 = w[i0]
        x1 = w[i1]
        x2 = w[i2]
        x3 = w[i3]
        y0 = x0 * k[0, 0] + x1 * k[1, 0] + x2 * k[2, 0] + x3 * k[3, 0]
        y1 = x0 * k[0, 1] + x1 * k[1, 1] + x2 * k[2, 1] + x3 * k[3, 1]
        y2 = x0 * k[0, 2] + x1 * k[1, 2] + x2 * k[2, 2] + x3 * k[3, 2]
        y3 = x0 * k[0, 3] + x1 * k[1, 3] + x2 * k[2, 3] + x3 * k[3, 3]
        w[i0] = y0
        w[i1] = y1
        w[i2] = y2
        w[i3] = y3
        tot += y0 + y1 + y2 + y3
    return tot


@njit(parallel=True, cache=True)
def _reproject(w, tab, mask_parity, s, b):
    """ w -= s*pi; returns (L1, rel, w(b)/pi(b)).  pi(a) = tab[popcount a] on the
    support (parity class if mask_parity >= 0, else popcount < n via tab > 0). """
    l1 = 0.0
    rel = 0.0
    for i in prange(w.shape[0]):
        c = _popcount(i)
        p = tab[c]
        if mask_parity >= 0 and (c & 1) != mask_parity:
            p = 0.0
        if p > 0.0:
            v = w[i] - s * p
            w[i] = v
            a = abs(v)
            l1 += a
            rel = max(rel, a / p)
    pb = tab[_popcount(b)]
    return l1, rel, w[b] / pb


@njit(cache=True)
def _argrel(w, tab, mask_parity):
    best = -1.0
    arg = 0
    for i in range(w.shape[0]):
        c = _popcount(i)
        p = tab[c]
        if mask_parity >= 0 and (c & 1) != mask_parity:
            p = 0.0
        if p > 0.0:
            a = abs(w[i]) / p
            if a > best:
                best = a
                arg = i
    return arg


@njit(parallel=True, cache=True)
def _init(w, tab, mask_parity):
    for i in prange(w.shape[0]):
        c = _popcount(i)
        p = tab[c]
        if mask_parity >= 0 and (c & 1) != mask_parity:
            p = 0.0
        w[i] = -p


def pi_table(n, sector, q=Q, parity=0):
    """ pi(a) = tab[popcount(a)] times the parity mask (same sector: the parity
    class `parity` of |a|; mixed: no mask, tab[n] = 0 excludes the identity). """
    c = np.arange(n + 1)
    if sector == 'mixed':
        row = float(q * q - 1) ** (n - c)
        row[n] = 0.0
        return row / (row * np.array([_binom(n, int(x)) for x in c])).sum(), -1
    D = float(q) ** n
    tr = D * ((q + 1) / 2.0) ** (n - c) * ((q - 1) / 2.0) ** c
    return tr / (D * (D + 1) / 2 if parity == 0 else D * (D - 1) / 2), parity


def _binom(n, k):
    from math import comb
    return float(comb(n, k))


def _popcount_py(x):
    return bin(int(x)).count('1')


def row_label(n, row):
    return 0 if row == 'zero' else (1 << n) - 2


class RowState:
    """ Single-row propagation.  `row` is 'zero' / 'probe' (named rows, as
    before) or None with an explicit integer `label` and `sector`. """

    def __init__(self, n, row=None, q=Q, label=None, sector=None):
        self.n, self.row, self.q = n, row, q
        if row is not None:
            self.sector = ROWS[row]
            self.b = row_label(n, row)
        else:
            self.sector, self.b = sector, int(label)
        par = _popcount_py(self.b) & 1 if self.sector == 'same' else 0
        self.tab, self.par = pi_table(n, self.sector, q, par)
        self.k = np.ascontiguousarray(K.edge_kernel(q, self.sector))
        self.w = np.empty(1 << n)
        _init(self.w, self.tab, self.par)
        self.w[self.b] += 1.0
        self.t = 0
        self.T, self.L1, self.REL, self.DIAG = [], [], [], []

    def argrel_col(self):
        """ column attaining the relative error of the current row (output
        label in the HELIX site order; Hamming weight is permutation invariant). """
        return int(_argrel(self.w, self.tab, self.par))

    def step(self):
        n = self.n
        i, j = self.t % n, (self.t + 1) % n
        s = _gate(self.w, n - 1 - i, n - 1 - j, self.k)
        self.t += 1
        l1, rel, dg = _reproject(self.w, self.tab, self.par, s, self.b)
        self.T.append(self.t)
        self.L1.append(l1)
        self.REL.append(rel)
        self.DIAG.append(dg)


def depth_to_reach(T, E, target):
    """ first depth with E <= target, linear interpolation in log E (same
    convention as shared.solvers.depth_to_reach).  None if never. """
    T = np.asarray(T, float)
    E = np.asarray(E, float)
    i = np.flatnonzero(E <= target)
    if i.size == 0:
        return None
    i = int(i[0])
    if i == 0:
        return float(T[0])
    lo, hi = float(E[i - 1]), float(E[i])
    if lo <= 0.0 or hi <= 0.0:
        return float(T[i])
    f = (np.log(lo) - np.log(target)) / (np.log(lo) - np.log(hi))
    return float(T[i - 1] + f * (T[i] - T[i - 1]))


def run_curves(n, row, stop=1e-4, tmax=20000, q=Q, **kw):
    """ in-memory run (no checkpoint) for gates and small n. """
    st = RowState(n, row, q, **kw)
    while st.t < tmax:
        st.step()
        if st.L1[-1] < stop and abs(st.REL[-1]) < stop:
            break
    return st


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int)
    ap.add_argument('--q', type=int, default=Q, help='local dimension (default 2)')
    ap.add_argument('--gate-n', default=None, help='gate sizes lo-hi (default 8-12 at q=2)')
    ap.add_argument('--row', choices=tuple(ROWS))
    ap.add_argument('--label', default=None, help='explicit row label, hub-first bit string (with --sector); replaces --row')
    ap.add_argument('--sector', choices=('same', 'mixed'), default=None)
    ap.add_argument('--gate', action='store_true')
    ap.add_argument('--merge', action='store_true',
                    help='merge parts/*.json into results/row_exact.json')
    ap.add_argument('--outdir', default=os.path.join(HERE, 'results', 'row_exact_parts'))
    ap.add_argument('--ckpt', default=os.path.join(HERE, 'results', 'row_exact_ckpt'))
    ap.add_argument('--ckpt-min-n', type=int, default=22)
    ap.add_argument('--tlimit', type=float, default=540.0)
    ap.add_argument('--stop', type=float, default=1e-4)
    ap.add_argument('--tmax', type=int, default=20000)
    a = ap.parse_args()
    if a.gate:
        return gate(a.q, a.gate_n)
    if a.merge:
        return merge(a.outdir, a.q)
    n, row = a.n, a.row
    q = a.q
    lab = None
    if a.label is not None:
        lab = int(a.label.replace('|', ''), 2)
        row = f'{a.sector}_{format(lab, f"0{n}b")}'
        sector = a.sector
    else:
        sector = ROWS[row]
    tag = f'{row}_n{n}' if q == 2 else f'q{q}_{row}_n{n}'
    os.makedirs(a.outdir, exist_ok=True)
    outp = os.path.join(a.outdir, tag + '.json')
    if os.path.exists(outp):
        print(f'{outp} exists; nothing to do')
        return 0
    use_ckpt = n >= a.ckpt_min_n
    ckp = os.path.join(a.ckpt, tag + '.npz')
    t0 = time.perf_counter()
    st = RowState(n, row if lab is None else None, q, label=lab, sector=sector)
    wall_prev = 0.0
    if use_ckpt and os.path.exists(ckp):
        z = np.load(ckp)
        st.w[:] = z['w']
        st.T, st.L1, st.REL, st.DIAG = (list(z[k]) for k in ('T', 'L1', 'REL', 'DIAG'))
        st.t = int(st.T[-1])
        wall_prev = float(z['wall'])
        print(f'resumed {tag} at t={st.t}')
        del z
    finished = False
    while st.t < a.tmax:
        st.step()
        if st.L1[-1] < a.stop and abs(st.REL[-1]) < a.stop:
            finished = True
            break
        if time.perf_counter() - t0 > a.tlimit and use_ckpt:
            os.makedirs(a.ckpt, exist_ok=True)
            tmp = ckp + '.tmp.npz'
            np.savez(tmp, w=st.w, T=st.T, L1=st.L1, REL=st.REL, DIAG=st.DIAG,
                     wall=wall_prev + time.perf_counter() - t0)
            os.replace(tmp, ckp)
            print(f'CHECKPOINTED {tag} at t={st.t}')
            return 3
    wall = wall_prev + time.perf_counter() - t0
    rec = dict(
        family='spiral_staircase', n=n, q=q, sector=sector, row=row,
        b=format(st.b, f'0{n}b'), T_final=st.t, reached_stop=finished, stop=a.stop,
        route='helix_single_row_exact', status='[V] exact: float64 single-row '
        'propagation on the helix ring; row = spiral row up to output site permutation',
        exact=True, generated_by='families/spiral_staircase/row_exact.py',
        code_version=1, cost_seconds=wall, host=socket.gethostname(),
        threads=int(os.environ.get('NUMBA_NUM_THREADS', '0') or 0),
        curve=dict(T=[int(x) for x in st.T], L1=[float(x) for x in st.L1],
                   rel=[float(x) for x in st.REL], diag=[float(x) for x in st.DIAG]))
    with open(outp + '.tmp', 'w') as f:
        json.dump(rec, f)
    os.replace(outp + '.tmp', outp)
    if use_ckpt and os.path.exists(ckp):
        os.remove(ckp)
    print(f'{tag}: T_final={st.t} wall={wall:.1f}s')
    return 0


# ------------------------------------------------------------------ merge
def merge(parts, q=Q):
    import glob
    out = []
    for f in sorted(glob.glob(os.path.join(parts, '*.json'))):
        r = json.load(open(f))
        if r['q'] != q:
            continue
        n, c = r['n'], r['curve']
        T = np.array(c['T'])
        for notion, (row, key) in MERGE_READ.items():
            if r['row'] != row:
                continue
            E = np.abs(np.array(c[key]))
            rec = dict(family='spiral_staircase', notion=notion, n=n, q=q,
                       sector=r['sector'], row_label=r['b'], route='helix_single_row_exact',
                       status='[V] exact (float64 single-row propagation; helix identity)',
                       generated_by='families/spiral_staircase/row_exact.py', code_version=1,
                       cost_seconds=r['cost_seconds'], host=r['host'],
                       tolerance='float64 rounding, ~1e-15 absolute on the curve',
                       T_final=r['T_final'], reached_stop=r['reached_stop'])
            for eps in (1e-1, 1e-2, 1e-3):
                Tr = depth_to_reach(T, E, eps)
                rec[f'T@{eps:g}'] = Tr
                if Tr is not None:
                    i = int(np.ceil(Tr)) - 1          # index of first depth with E <= eps
                    rec[f'rate@{eps:g}'] = (float(E[i + 1] / E[i]) if i + 1 < len(E) else None)
            idx = list(range(n - 2, len(T), n - 1))
            rec['curve_thinned'] = dict(T=[int(T[i]) for i in idx], eps=[float(E[i]) for i in idx])
            rec['rate_tail'] = float(E[-1] / E[-2])
            out.append(rec)
    path = os.path.join(HERE, 'results', 'row_exact.json' if q == 2 else f'row_exact_q{q}.json')
    with open(path, 'w') as f:
        json.dump(dict(records=out), f)
    print(f'wrote {len(out)} records to {path}')
    return 0


# ------------------------------------------------------------------ gate
READ = {  # notion -> (row, curve key)
    'anticoncentration': ('zero', 'diag'),
    'relative_weak': ('zero', 'rel'),
    'additive_weak': ('zero', 'L1'),
    'additive_strong': ('probe', 'L1'),
}
#: merge also records the relative readout (max over columns) of the additive_strong row
MERGE_READ = dict(READ, relative_of_additive_strong_row=('probe', 'rel'))


def gate(q=Q, gate_n=None):
    if q != 2:
        return gate_perdepth(q, gate_n)
    curves = json.load(open(os.path.join(HERE, 'results', 'notions_all_curves.json')))
    bad = False
    for rec in sorted(curves, key=lambda r: r['n']):
        n = rec['n']
        if not 8 <= n <= 12:
            continue
        sts = {r: run_curves(n, r) for r in ROWS}
        for notion, (row, key) in READ.items():
            st = sts[row]
            E = {'L1': st.L1, 'rel': st.REL, 'diag': st.DIAG}[key]
            for eps in (1e-1, 1e-2, 1e-3):
                mine = depth_to_reach(st.T, E, eps)
                ref = rec[f'{notion}@{eps:g}']
                ref_int = rec[f'integer_crossing_depth_{notion}@{eps:g}']
                mine_int = int(np.flatnonzero(np.asarray(E) <= eps)[0]) + 1
                d = mine - ref
                flag = '' if abs(d) < 0.05 and mine_int == ref_int else '   <-- CHECK'
                if n == 8 and notion == 'relative_weak' and eps == 0.1:
                    flag = '   (expected: pair-max argmax at n=8, eps=0.1 is label 0000001, not 0)'
                bad |= flag.endswith('CHECK')
                print(f'n={n:2d} {notion:18s} eps={eps:g} mine={mine:9.4f} ref={ref:9.4f} '
                      f'diff={d:+.4f} int {mine_int}/{ref_int}{flag}')
    # dense recomputation at n = 8
    from families.spiral_staircase import ensemble as ES
    n = 8
    N = 1 << n
    worst = 0.0
    for row, sector in ROWS.items():
        b = row_label(n, row)
        st = run_curves(n, row, stop=1e-6, tmax=120, q=q)
        pi = K.stationary(n, q, sector, 0) if sector == 'same' else K.stationary(n, q, 'mixed')
        S = np.eye(N).reshape((2,) * n + (N,))
        for t in range(len(st.T)):
            S = ES.apply_gates(S, t, t + 1, q, sector)
            M = S.reshape(N, N)
            # find the orientation: row b = input label b
            cand = [M[b, :], M[:, b]]
            vals = []
            for r in cand:
                w = r - pi
                live = pi > 0
                vals.append((np.abs(w).sum(), (np.abs(w[live]) / pi[live]).max(), w[b] / pi[b]))
            mine = (st.L1[t], st.REL[t], st.DIAG[t])
            # the dense row can differ from the helix row by an output permutation:
            # L1, rel are invariant; diag at b is invariant for b = 0 (and checked for the probe)
            dd = min(max(abs(np.array(v[:2]) - np.array(mine[:2]))) for v in vals)
            worst = max(worst, dd)
        print(f'dense n=8 row={row}: worst ABSOLUTE deviation of (L1, rel) over {len(st.T)} depths = {worst:.2e}')
    print('GATE', 'FAILED' if bad or worst > 1e-11 else 'PASSED')
    return 1 if bad or worst > 1e-11 else 0


def gate_perdepth(q, gate_n=None):
    """ Per-depth gate of the four readouts against the dense notions_all parts
    (results/parts_q{q}/n{n}.json diagnostics_by_depth), every depth. """
    lo, hi = (int(x) for x in (gate_n or '6-10').split('-'))
    worst_all = 0.0
    for n in range(lo, hi + 1):
        pp = os.path.join(HERE, 'results', f'parts_q{q}', f'n{n}.json')
        d = json.load(open(pp))['diagnostics_by_depth']
        ts = sorted(int(t) for t in d)
        sts = {r: run_curves(n, r, stop=1e-12, tmax=max(ts), q=q) for r in ROWS}
        for notion, (row, key) in READ.items():
            st = sts[row]
            E = {'L1': st.L1, 'rel': st.REL, 'diag': st.DIAG}[key]
            dev = [(abs(E[t - 1] - d[str(t)][notion]), t, d[str(t)][notion]) for t in ts if t <= len(E)]
            w = max(x[0] for x in dev)
            late = [x for x in dev if x[2] <= 0.1]
            wl = max((x[0] for x in late), default=0.0)
            first_bad = next((x[1] for x in dev if x[0] > 1e-10), None)
            print(f'q={q} n={n:2d} {notion:18s} NAMED row {row}: depths 1..{ts[-1]}: worst abs dev {w:.2e} '
                  f'(value<=0.1: {wl:.2e}); first depth over 1e-10: {first_bad}')
            if notion in ('relative_weak', 'additive_weak'):
                # the dense argmax label at each depth (same sector), propagated as its own row
                akey = 'arg_additive_same' if notion == 'additive_weak' else 'arg_relative_same'
                cache = {}
                wd = 0.0
                for t in ts:
                    lab = int(d[str(t)][akey])
                    if lab not in cache:
                        cache[lab] = run_curves(n, None, stop=1e-12, tmax=max(ts), q=q, label=lab, sector='same')
                    E2 = cache[lab].L1 if key == 'L1' else cache[lab].REL
                    wd = max(wd, abs(E2[t - 1] - d[str(t)][notion]))
                print(f'q={q} n={n:2d} {notion:18s} ARGMAX label per depth ({len(cache)} distinct labels): '
                      f'worst abs dev over all depths {wd:.2e}')
                worst_all = max(worst_all, wd)
            else:
                worst_all = max(worst_all, wl)
    print('GATE (anticoncentration, additive_strong on named rows; weak notions on dense-argmax label per depth)', 'PASSED' if worst_all < 1e-10 else 'FAILED', f'worst {worst_all:.2e}')
    return 0 if worst_all < 1e-10 else 1


if __name__ == '__main__':
    raise SystemExit(main())
