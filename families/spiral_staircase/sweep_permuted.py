#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The "sweep-permuted spiral": gates come in sweeps of n-1; each sweep applies one
Haar gate on every spoke (hub 0, leaf k) in a uniformly random order, drawn
independently per sweep.  At step r of a sweep the leaf is uniform among the
leaves not yet visited in that sweep.

Exact route ("exchangeable lumped chain").  The averaged depth-t kernel is
invariant under leaf relabeling, so for a row label invariant under a leaf
subgroup the averaged row stays exchangeable inside each class of leaves:
  (a) row 0, same sector.  State (h, x, y): hub bit, number of 1-bits among the
      visited leaves of the current sweep (x) and among the unvisited ones (y).
  (b) single-non-identity row, mixed sector: hub 1, marked leaf j = 0, others 1.
      State (h, marked bit, marked-visited flag, x, y), x, y = number of 1-bits
      (identity Paulis; complement of the spec's 0-counts) among the visited /
      unvisited UNMARKED leaves.
Readouts are exact from class masses (h, total ones over leaves) for (a) and
(h, marked bit, total ones over the other leaves) for (b), against the Haar row
class masses of permuted_avg.pi_class_mass.

CLI (q = 2):
    sweep_permuted.py gates            dense brute-force checks, n = 4, 5, 6 (laptop)
    sweep_permuted.py run N [budget]   lumped chains at size N (group computer for big N)
    sweep_permuted.py merge            results/sweep_permuted.json
Site k = bit n-1-k; the hub is site 0 (MSB).
"""
import glob
import itertools
import json
import os
import sys
import time

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
           'NUMBA_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np                                                  # noqa: E402
from numba import njit                                              # noqa: E402

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                                     # noqa: E402
from shared import notions as N                                     # noqa: E402
from families.spiral_staircase import permuted_avg as PA            # noqa: E402
from families.spiral_staircase import row_exact as RX               # noqa: E402

FAMILY = 'spiral_staircase'
ENSEMBLE = 'sweep_permuted_spiral'
Q = 2
GENERATED_BY = 'families/spiral_staircase/sweep_permuted.py'
CODE_VERSION = 1
HERE = os.path.dirname(os.path.abspath(__file__))
RESDIR = os.path.join(HERE, 'results')
PARTS = os.path.join(RESDIR, 'sweep_permuted_parts')
EPS = (1e-1, 1e-2, 1e-3)
ROUTE = 'exchangeable lumped chain'
NOTIONS = ('anticoncentration', 'additive_weak', 'relative_weak',
           'additive_strong', 'relative_strong')
SECTOR_OF = {'anticoncentration': 'same', 'additive_weak': 'same',
             'relative_weak': 'same', 'additive_strong': 'max(same,mixed)',
             'relative_strong': 'max(same,mixed)'}


# ============================================================ lumped chains
@njit(cache=True)
def _step_a(A, B, r, n, k):
    """ one gate of sweep position r (0-based) on state A[h, x, y] -> B. """
    B[:] = 0.0
    u = n - 1 - r
    for h in range(2):
        for x in range(r + 1):
            for y in range(u + 1):
                m = A[h, x, y]
                if m == 0.0:
                    continue
                p1 = y / u
                for b in range(2):
                    pb = p1 if b == 1 else 1.0 - p1
                    if pb == 0.0:
                        continue
                    w = m * pb
                    for hp in range(2):
                        for bp in range(2):
                            c = k[2 * h + b, 2 * hp + bp]
                            if c != 0.0:
                                B[hp, x + bp, y - b] += w * c


@njit(cache=True)
def _classes_a(B, n, out):
    """ out[(h*2)*n + s] = sum_{x+y=s} B[h, x, y] """
    out[:] = 0.0
    for h in range(2):
        for x in range(n):
            for y in range(n - x):
                out[h * 2 * n + x + y] += B[h, x, y]


@njit(cache=True)
def _collapse_a(B, A, n):
    """ end of sweep: visited class becomes the unvisited class. """
    A[:] = 0.0
    for h in range(2):
        for x in range(n):
            for y in range(n - x):
                A[h, 0, x + y] += B[h, x, y]


@njit(cache=True)
def _step_b(A, B, r, n, k):
    """ state A[h, mb, mv, x, y] -> B; x, y = ones among visited / unvisited
    unmarked leaves. """
    B[:] = 0.0
    u = n - 1 - r
    for h in range(2):
        for mb in range(2):
            for mv in range(2):
                vo = r - mv
                if vo < 0:
                    continue
                uo = n - 2 - vo
                for x in range(vo + 1):
                    for y in range(uo + 1):
                        m = A[h, mb, mv, x, y]
                        if m == 0.0:
                            continue
                        wo = m
                        if mv == 0:
                            wm = m / u
                            wo = m * (u - 1) / u
                            for hp in range(2):
                                for bp in range(2):
                                    c = k[2 * h + mb, 2 * hp + bp]
                                    if c != 0.0:
                                        B[hp, bp, 1, x, y] += wm * c
                        if wo == 0.0 or uo == 0:
                            continue
                        p1 = y / uo
                        for b in range(2):
                            pb = p1 if b == 1 else 1.0 - p1
                            if pb == 0.0:
                                continue
                            w = wo * pb
                            for hp in range(2):
                                for bp in range(2):
                                    c = k[2 * h + b, 2 * hp + bp]
                                    if c != 0.0:
                                        B[hp, mb, mv, x + bp, y - b] += w * c


@njit(cache=True)
def _classes_b(B, n, out):
    """ out[(h*2+mb)*n + s], s = ones among the other n-2 leaves. """
    out[:] = 0.0
    for h in range(2):
        for mb in range(2):
            for mv in range(2):
                for x in range(n - 1):
                    for y in range(n - 1 - x):
                        out[(h * 2 + mb) * n + x + y] += B[h, mb, mv, x, y]


@njit(cache=True)
def _collapse_b(B, A, n):
    A[:] = 0.0
    for h in range(2):
        for mb in range(2):
            for mv in range(2):
                for x in range(n - 1):
                    for y in range(n - 1 - x):
                        A[h, mb, 0, 0, x + y] += B[h, mb, mv, x, y]


def _readouts_one(C, Pi, live):
    D = C - Pi
    return float(np.abs(D).sum()), float((np.abs(D[live]) / Pi[live]).max())


def chain_a(n, depths, stop=1e-4, budget=1e18, t0=None, start='zero'):
    """ row (a) (start='zero': label 0).  start='hub0ones': label hub 0, all
    leaves 1 (same sector, parity (n-1) mod 2), the n=5 weak argmax.  Returns
    dict of per-depth arrays (L1, maxratio, anti). """
    t0 = t0 or time.time()
    k = np.ascontiguousarray(K.edge_kernel(Q, 'same'))
    par = 0 if start == 'zero' else (n - 1) & 1
    Pi = PA.pi_class_mass(n, 'same', par, False)
    live = Pi > 0
    A = np.zeros((2, n, n))
    if start == 'zero':
        A[0, 0, 0] = 1.0
    else:
        A[0, 0, n - 1] = 1.0
    B = np.zeros_like(A)
    C = np.zeros(4 * n)
    L1, MR, AN = [], [], []
    t, why = 0, 'tmax'
    while t < depths:
        for r in range(n - 1):
            _step_a(A, B, r, n, k)
            _classes_a(B, n, C)
            if r == n - 2:
                _collapse_a(B, A, n)
            else:
                A, B = B, A
            t += 1
            l1, mr = _readouts_one(C, Pi, live)
            L1.append(l1)
            MR.append(mr)
            AN.append(abs(C[0] / Pi[0] - 1.0) if Pi[0] > 0 else float('nan'))
        if max(L1[-1], MR[-1]) < stop and not abs(AN[-1]) >= stop:
            why = 'ok'
            break
        if time.time() - t0 > budget:
            why = 'budget'
            break
    return dict(L1=np.array(L1), MR=np.array(MR), AN=np.array(AN), stop=why)


def chain_b(n, depths, stop=1e-4, budget=1e18, t0=None):
    t0 = t0 or time.time()
    k = np.ascontiguousarray(K.edge_kernel(Q, 'mixed'))
    Pi = PA.pi_class_mass(n, 'mixed', 0, True)
    live = Pi > 0
    A = np.zeros((2, 2, 2, n, n))
    A[1, 0, 0, 0, n - 2] = 1.0
    B = np.zeros_like(A)
    C = np.zeros(4 * n)
    L1, MR = [], []
    t, why = 0, 'tmax'
    while t < depths:
        for r in range(n - 1):
            _step_b(A, B, r, n, k)
            _classes_b(B, n, C)
            if r == n - 2:
                _collapse_b(B, A, n)
            else:
                A, B = B, A
            t += 1
            l1, mr = _readouts_one(C, Pi, live)
            L1.append(l1)
            MR.append(mr)
        if max(L1[-1], MR[-1]) < stop:
            why = 'ok'
            break
        if time.time() - t0 > budget:
            why = 'budget'
            break
    return dict(L1=np.array(L1), MR=np.array(MR), stop=why)


# ======================================================================= gates
def gate_matrix(n, k, sector):
    L = 1 << n
    b = np.arange(L)
    bh = (b >> (n - 1)) & 1
    bl = (b >> (n - 1 - k)) & 1
    kern = K.edge_kernel(Q, sector)
    G = np.zeros((L, L))
    base = b & ~(1 << (n - 1)) & ~(1 << (n - 1 - k))
    for ah in range(2):
        for al in range(2):
            a = base | (ah << (n - 1)) | (al << (n - 1 - k))
            np.add.at(G, (b, a), kern[2 * bh + bl, 2 * ah + al])
    return G


def prefix_averages(n, sector):
    """ P[r] = average over ordered r-tuples of distinct leaves of the product
    G_{k1} G_{k2} ... G_{kr}; P[n-1] is the per-sweep kernel. """
    Gs = {k: gate_matrix(n, k, sector) for k in range(1, n)}
    L = 1 << n
    P = [np.eye(L)]
    for r in range(1, n):
        acc = np.zeros((L, L))
        cnt = 0
        for tup in itertools.permutations(range(1, n), r):
            M = Gs[tup[0]]
            for kk in tup[1:]:
                M = M @ Gs[kk]
            acc += M
            cnt += 1
        P.append(acc / cnt)
    return P


def dense_kernels(n, nsweeps):
    """ {t: {sector: averaged kernel}} for t = 1..nsweeps*(n-1), plus Msweep. """
    p = n - 1
    out, Msw = {}, {}
    for s in K.SECTORS:
        P = prefix_averages(n, s)
        Msw[s] = P[p]
        Pw = np.eye(1 << n)
        for sw in range(nsweeps):
            for r in range(1, p + 1):
                t = sw * p + r
                out.setdefault(t, {})[s] = Pw @ P[r]
            Pw = Pw @ P[p]
    return out, Msw


def pi_vec(n, sector, parity=0):
    tab, par = RX.pi_table(n, sector, Q, parity)
    pc = np.array([bin(a).count('1') for a in range(1 << n)])
    v = tab[pc].copy()
    if par >= 0:
        v[(pc & 1) != par] = 0.0
    return v


def dense_row_readouts(M, b, pi):
    row = M[b]
    live = pi > 0
    return (float(np.abs(row - pi).sum()),
            float((np.abs(row[live] - pi[live]) / pi[live]).max()),
            abs(float(row[0] / pi[0] - 1.0)))


def all_row_funcs(M, n, sector):
    """ L1 and max-ratio for every row of M against its Haar row. """
    L = 1 << n
    pc = np.array([bin(a).count('1') for a in range(L)])
    pis = {0: pi_vec(n, sector, 0), 1: pi_vec(n, sector, 1)} \
        if sector == 'same' else {0: pi_vec(n, sector, 0)}
    l1 = np.zeros(L)
    mr = np.zeros(L)
    for b in range(L):
        pi = pis[pc[b] & 1] if sector == 'same' else pis[0]
        live = pi > 0
        l1[b] = np.abs(M[b] - pi).sum()
        mr[b] = (np.abs(M[b][live] - pi[live]) / pi[live]).max()
    return l1, mr


def gates(ns=(4, 5, 6), nsweeps=4):
    out = {}
    ok = True
    for n in ns:
        p = n - 1
        t0 = time.time()
        Ks, Msw = dense_kernels(n, nsweeps)
        T = nsweeps * p
        lab_b = (1 << n) - 1 - (1 << (n - 2))          # hub 1, leaf 1 = 0
        piS, piM = pi_vec(n, 'same', 0), pi_vec(n, 'mixed', 0)
        da, db = [], []
        for t in range(1, T + 1):
            da.append(dense_row_readouts(Ks[t]['same'], 0, piS))
            db.append(dense_row_readouts(Ks[t]['mixed'], lab_b, piM))
        a = chain_a(n, T, stop=0.0)
        a2 = chain_a(n, T, stop=0.0, start='hub0ones')
        lab_a2 = (1 << (n - 1)) - 1
        pi2 = pi_vec(n, 'same', (n - 1) & 1)
        dev2 = 0.0
        for t in range(1, T + 1):
            d2 = dense_row_readouts(Ks[t]['same'], lab_a2, pi2)
            dev2 = max(dev2, abs(a2['L1'][t - 1] - d2[0]),
                       abs(a2['MR'][t - 1] - d2[1]))
        b = chain_b(n, T, stop=0.0)
        dev = 0.0
        for t in range(T):
            dev = max(dev, abs(a['L1'][t] - da[t][0]), abs(a['MR'][t] - da[t][1]),
                      abs(a['AN'][t] - da[t][2]), abs(b['L1'][t] - db[t][0]),
                      abs(b['MR'][t] - db[t][1]))
        rec = dict(n=n, depths=f'1..{T}', lumped_vs_dense_maxdev=dev,
                   lumped_vs_dense_maxdev_hub0ones=dev2)
        # row stochasticity and leaf-relabeling invariance of the dense kernel
        rec['stoch'] = max(float(abs(Ks[t][s].sum(axis=1) - 1).max())
                           for t in Ks for s in K.SECTORS)
        # S3: argmax rows
        s3 = dict(weak_L1_fail=[], weak_MR_fail=[], strong_L1_fail=[],
                  strong_MR_fail=[])
        marked_hubleaf = [(1 << n) - 1 - (1 << (n - 1 - j)) for j in range(1, n)]
        for t in range(1, T + 1):
            l1s, mrs = all_row_funcs(Ks[t]['same'], n, 'same')
            l1m, mrm = all_row_funcs(Ks[t]['mixed'], n, 'mixed')
            l1m[(1 << n) - 1] = -1.0
            mrm[(1 << n) - 1] = -1.0
            for key, vs, vm in (('L1', l1s, l1m), ('MR', mrs, mrm)):
                tol = 1e-12 * max(vs.max(), vm.max(), 1e-300) + 1e-14
                if vs[0] < vs.max() - tol:
                    s3[f'weak_{key}_fail'].append(
                        (t, int(vs.argmax()), float(vs.max() / vs[0])))
                strong = max(vs.max(), vm.max())
                mk = max(vm[marked_hubleaf].max(), -1)
                if mk < strong - tol:
                    a_s = 'same' if vs.max() >= vm.max() else 'mixed'
                    am = int(vs.argmax() if a_s == 'same' else vm.argmax())
                    s3[f'strong_{key}_fail'].append(
                        (t, a_s, am, float(strong / mk)))
        rec['S3'] = {k_: dict(n_fail_depths=len(v), first_fails=v[:6])
                     for k_, v in s3.items()}
        # A1 (forward vs reversed word), all nine notions
        a1 = None
        if n == 5:
            H = {s: K.haar_kernel(n, Q, s) for s in K.SECTORS}
            a1 = {}
            keys = None
            for t in range(1, T + 1):
                sw, r = divmod(t, p)
                Mf, Mr = {}, {}
                for s in K.SECTORS:
                    Pr = Ks[r if r else p][s] if sw == 0 else None
                    # prefix average alone
                    Pr = prefix_averages(n, s)[r] if r else np.eye(1 << n)
                    S = np.linalg.matrix_power(Msw[s], sw)
                    Mf[s] = S @ Pr
                    Mr[s] = Pr @ S
                of = N.notions_at_depth(Mf, n, Q, haar=H, period_kernels=Msw,
                                        sector_collapse_licensed=True)
                orv = N.notions_at_depth(Mr, n, Q, haar=H, period_kernels=Msw,
                                         sector_collapse_licensed=True)
                diffs = {}
                for kk, v in of.items():
                    if isinstance(v, (int, float, np.floating)) and kk in orv \
                            and not isinstance(v, bool):
                        if np.isfinite(float(v)):
                            diffs[kk] = abs(float(v) - float(orv[kk]))
                a1[t] = diffs
            rec['A1'] = {}
            allk = sorted({kk for d in a1.values() for kk in d})
            nine = [kk for kk in allk if kk in (
                'anticoncentration', 'additive_weak', 'relative_weak',
                'measurable_weak', 'additive_strong', 'relative_strong',
                'measurable_strong', 'spectral_gap_weak', 'spectral_gap_strong')]
            rec['A1']['notions_compared'] = nine
            rec['A1']['max_at_sweep_multiples'] = max(
                (a1[t][kk] for t in a1 if t % p == 0 for kk in nine), default=0.0)
            mid = {kk: max(a1[t][kk] for t in a1 if t % p) for kk in nine}
            rec['A1']['max_midsweep_by_notion'] = mid
            rec['A1']['max_midsweep'] = max(mid.values())
        rec['seconds'] = time.time() - t0
        out[str(n)] = rec
        ok = ok and dev < 1e-12 and dev2 < 1e-12
        print(n, json.dumps(rec, default=float), flush=True)
    res = dict(ok=bool(ok), tol=1e-12, by_n=out, status='[V]',
               route='dense per-sweep kernel = mean over all (n-1)! orders; '
                     'prefix kernels = mean over ordered prefixes')
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, 'gates.json'), 'w') as f:
        json.dump(res, f, default=float)
    print('GATES', 'PASSED' if ok else 'FAILED')
    return 0 if ok else 1


# ===================================================================== runs
def thin(arr, p):
    idx = list(range(p - 1, len(arr), p))
    return [i + 1 for i in idx], [float(arr[i]) for i in idx]


def run(n, budget=540.0):
    t0 = time.time()
    p = n - 1
    tmax_sweeps = 10 ** 9
    a = chain_a(n, tmax_sweeps, budget=budget, t0=t0)
    costA = time.time() - t0
    a2 = chain_a(n, tmax_sweeps, budget=budget, t0=t0, start='hub0ones')
    b = chain_b(n, tmax_sweeps, budget=budget, t0=t0)
    cost = time.time() - t0
    series = {'anticoncentration': a['AN'], 'additive_weak': a['L1'],
              'relative_weak': a['MR'], 'additive_strong': b['L1'],
              'relative_strong': b['MR']}
    rec = dict(family=FAMILY, ensemble=ENSEMBLE, n=n, q=Q, p=p, route=ROUTE,
               status='[V] exact: lumped exchangeable chain, float64',
               tolerance='float64 rounding ~1e-15 absolute',
               generated_by=GENERATED_BY, code_version=CODE_VERSION,
               cost_seconds=cost, cost_seconds_rowA=costA,
               host=os.uname().nodename, stop_a=a['stop'], stop_b=b['stop'],
               T_final_a=len(a['L1']), T_final_b=len(b['L1']))
    for k, E_ in series.items():
        T_ = np.arange(1, len(E_) + 1)
        for e in EPS:
            rec[f'{k}@{e:g}'] = RX.depth_to_reach(T_, E_, e)
        rec[f'late_rate_{k}'] = PA.late_rate(E_, p) if len(E_) > 2 * p else None
        tt, vv = thin(E_, p)
        rec[f'curve_thinned_{k}'] = dict(T=tt, value=vv)
    # alternative weak row: hub 0, all leaves 1 (weak argmax at n = 5)
    for nm, key in (('additive_weak_hub0ones', 'L1'),
                    ('relative_weak_hub0ones', 'MR')):
        E_ = a2[key]
        T_ = np.arange(1, len(E_) + 1)
        for e in EPS:
            rec[f'{nm}@{e:g}'] = RX.depth_to_reach(T_, E_, e)
    m_ = min(len(a2['L1']), len(a['L1']))
    rec['L1_hub0ones_over_row0_at_sweep_ends'] = [
        [i + 1, float(a2['L1'][i] / a['L1'][i])]
        for i in range(p - 1, m_, p) if a['L1'][i] > 1e-6][::max(1, m_ // p // 12)]
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, f'run_n{n}.json'), 'w') as f:
        json.dump(rec, f, default=float)
    print(f"n={n} cost={cost:.1f}s stop=({a['stop']},{b['stop']}) "
          f"T(add_strong@1e-2)={rec['additive_strong@0.01']} "
          f"T(add_weak@1e-2)={rec['additive_weak@0.01']}", flush=True)


# ===================================================================== merge
def _spiral_tables():
    sp_dense = {r['n']: r for r in json.load(open(os.path.join(
        RESDIR, 'notions_all_curves.json')))}
    sp_rows = {}
    for r in json.load(open(os.path.join(RESDIR, 'row_exact.json')))['records']:
        sp_rows[(r['n'], r['notion'])] = r.get('T@0.01')
    star = {r['n']: r for r in json.load(open(os.path.join(
        _ROOT, 'families/graphs/star/results/notions_all_curves.json')))}
    pj = json.load(open(os.path.join(RESDIR, 'permuted_avg.json')))
    pdense = {r['n']: r for r in pj['dense']}
    prows = {r['n']: r for r in pj['rows']}
    return sp_dense, sp_rows, star, pdense, prows


def merge():
    runs = {}
    for f in sorted(glob.glob(os.path.join(PARTS, 'run_n*.json'))):
        r = json.load(open(f))
        runs[r['n']] = r
    out = dict(family=FAMILY, ensemble=ENSEMBLE, q=Q, route=ROUTE,
               generated_by=GENERATED_BY, code_version=CODE_VERSION)
    gp = os.path.join(PARTS, 'gates.json')
    if os.path.exists(gp):
        out['gates'] = json.load(open(gp))
    summary, records = [], []
    for n in sorted(runs):
        r = runs[n]
        summary.append({k: v for k, v in r.items()
                        if not k.startswith('curve_thinned')})
        for k in NOTIONS:
            c = r[f'curve_thinned_{k}']
            for t, v in zip(c['T'], c['value']):
                records.append(dict(
                    family=FAMILY, ensemble=ENSEMBLE, sector=SECTOR_OF[k],
                    notion=k, n=n, q=Q, T=t, value=v, route=ROUTE,
                    generated_by=GENERATED_BY, code_version=CODE_VERSION,
                    status='[V]', tolerance=r['tolerance'],
                    cost_seconds=r['cost_seconds']))
    out['runs'] = summary
    out['records'] = records
    # comparison at eps = 1e-2
    sp_dense, sp_rows, star, pdense, prows = _spiral_tables()
    rowkey = {'additive_strong': 'additive_strong',
              'relative_strong': 'relative_of_additive_strong_row',
              'additive_weak': 'additive_weak',
              'anticoncentration': 'anticoncentration'}
    cmp_ = {}
    nmax = max(runs) if runs else None
    for n in sorted(set([8, 12, 16, 20, 24, 28, nmax]) - {None}):
        row = {}
        for k in ('additive_strong', 'relative_strong', 'additive_weak',
                  'anticoncentration'):
            sweep = runs[n].get(f'{k}@0.01') if n in runs else None
            spiral = (sp_dense[n].get(f'{k}@0.01') if n in sp_dense
                      else sp_rows.get((n, rowkey[k])))
            perm = (pdense[n].get(f'{k}@0.01') if n in pdense
                    else prows.get(n, {}).get(f'{k}@0.01'))
            st = star.get(n, {}).get(f'{k}@0.01')
            row[k] = dict(sweep_permuted=sweep, spiral=spiral,
                          one_order_permuted=perm, star=st)
        cmp_[str(n)] = row
    out['comparison_eps0.01'] = cmp_
    out['strong_additive_scaling_eps0.01'] = {
        str(n): dict(T=runs[n]['additive_strong@0.01'],
                     T_over_n=(runs[n]['additive_strong@0.01'] / n
                               if runs[n]['additive_strong@0.01'] else None),
                     T_over_nlnn=(runs[n]['additive_strong@0.01'] /
                                  (n * np.log(n))
                                  if runs[n]['additive_strong@0.01'] else None),
                     T_over_n2=(runs[n]['additive_strong@0.01'] / n ** 2
                                if runs[n]['additive_strong@0.01'] else None))
        for n in sorted(runs)}
    os.makedirs(RESDIR, exist_ok=True)
    with open(os.path.join(RESDIR, 'sweep_permuted.json'), 'w') as f:
        json.dump(out, f, default=float)
    print('wrote results/sweep_permuted.json', sorted(runs))


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'gates':
        raise SystemExit(gates())
    elif cmd == 'run':
        run(int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 540.0)
    elif cmd == 'merge':
        merge()
