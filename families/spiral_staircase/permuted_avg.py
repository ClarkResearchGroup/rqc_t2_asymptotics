#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The "permuted spiral": draw a uniformly random permutation sigma of the leaves
once (hub fixed), then sweep the spokes in the order sigma(1..n-1), repeating
that SAME order every period.  Each realization is a spiral; only the observer's
ignorance of the order differs.  Its depth-t kernel is the leaf-permutation
average

    Mbar_t(b, y) = (1/(n-1)!) sum_sigma M_t(sigma b, sigma y),

which depends only on the orbit of the pair (b, y) under simultaneous leaf
permutation: key (b_hub, y_hub, n00, n01, n10, n11), n_ab = #leaves k with
(b_k, y_k) = (a, b).  A1 (transposition invariance) holds exactly: the reversed
cyclic order is again an order, so the ensemble is closed under transposition.

Routes (every number is exact; no fit, no approximation):
  'orbit-averaged dense'  n <= 12: the spiral's dense kernel M_t (as
        notions_all.py builds it), orbit-averaged, fed to
        shared.notions.notions_at_depth (all nine notions).
  'lumped single rows'    n = 13..24: one exact row of the helix picture
        (row_exact.RowState), lumped by orbit class of the output label.
        The averaged row is constant on a class and the Haar row is a
        leaf-symmetric product measure, so with D_C = class mass of (row - pi),
            L1 = sum_C |D_C|,   max-ratio = max_C |D_C| / Pi_C        (EXACT).
        (a) row 0, same sector: classes (y_hub, #ones among leaves).
        (b) single-non-identity row, mixed sector, hub 1 / leaf j = 0 / other
            leaves 1: averaged row = (1/(n-1)) sum_{j'} (spiral row b_{j'}),
            classes (y_hub, y_{j'}, #ones among the other n-2 leaves); the
            class masses are averaged over j' BEFORE the readout.
        Hub and leaf positions in the helix output labelling follow the
        relabeling swaps of ensemble.helix_site_swaps.

CLI (run big sizes on the group computer, nice, <= 16 threads, 600 s/run):
    permuted_avg.py gates                  n = 4, 5 gates (local)
    permuted_avg.py dense N                orbit-averaged dense, one size
    permuted_avg.py rows N                 lumped rows (a) and (b), one size
    permuted_avg.py rowgate N              lumped rows vs dense Mbar, per depth
    permuted_avg.py merge                  results/permuted_avg.json
Site k = bit n-1-k; the hub is site 0 (MSB).  q = 2.
"""
import itertools
import json
import os
import sys
import time
from math import comb

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
os.environ.setdefault('RQC_USE_NUMBA', '1')

import numpy as np                                                  # noqa: E402
from numba import njit, prange                                      # noqa: E402

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
for _p in (_ROOT, os.path.join(_ROOT, 'tests')):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from shared import kernels as K                                     # noqa: E402
from shared import notions as N                                     # noqa: E402
from families.spiral_staircase import ensemble as E                 # noqa: E402
from families.spiral_staircase import notions_all as NA             # noqa: E402
from families.spiral_staircase import row_exact as RX               # noqa: E402

FAMILY = 'spiral_staircase'
ENSEMBLE = 'permuted_spiral'
Q = 2
GENERATED_BY = 'families/spiral_staircase/permuted_avg.py'
CODE_VERSION = 1
HERE = os.path.dirname(os.path.abspath(__file__))
RESDIR = os.path.join(HERE, 'results')
PARTS = os.path.join(RESDIR, 'permuted_avg_parts')
EPS = NA.EPS
DEPTH_KEYS = NA.DEPTH_KEYS
A1_STATUS = ('[D] holds exactly: reversing a cyclic leaf order gives another '
             'order, so the permuted-spiral ensemble is closed under '
             'transposition; also checked numerically at n=4,5 (gates)')
ROUTE_DENSE = 'orbit-averaged dense'
ROUTE_ROWS = 'lumped single rows'


# ============================================================ orbit machinery
_POP = {}


def _pop_table(m):
    if m not in _POP:
        t = np.zeros(1 << m, np.uint8)
        for i in range(m):
            t[1 << i:2 << i] = t[:1 << i] + 1
        _POP[m] = t
    return _POP[m]


class Orbits:
    """ orbit index of every pair (b, y) of 2^n labels under simultaneous leaf
    permutation; `average(M)` replaces M by its orbit mean. """

    def __init__(self, n):
        self.n = n
        m = n - 1
        L = 1 << n
        lm = (1 << m) - 1
        pc = _pop_table(m)
        b = np.arange(L)
        bh, bl = b >> m, b & lm
        yh, yl = bh, bl
        idx = np.empty((L, L), np.int32)
        for i in range(L):
            n11 = pc[bl[i] & yl]
            n10 = pc[bl[i] & ~yl & lm]
            n01 = pc[~bl[i] & yl & lm]
            idx[i] = (((bh[i]*2 + yh)*n + n01)*n + n10)*n + n11
        self.idx = idx
        self.nk = 4*n**3
        self.flat = idx.ravel()
        self.cnt = np.maximum(np.bincount(self.flat, minlength=self.nk), 1)

    def average(self, M):
        s = np.bincount(self.flat, weights=M.ravel(), minlength=self.nk)
        return (s/self.cnt)[self.idx]


def leaf_perm_labels(n, sigma):
    """ lab[b] = label of (sigma b): hub bit fixed, leaf k's bit moves to leaf
    sigma(k) (sigma a permutation of 1..n-1, given as a dict/list on sites). """
    L = 1 << n
    b = np.arange(L)
    out = b & (1 << (n - 1))
    for k in range(1, n):
        out = out | (((b >> (n - 1 - k)) & 1) << (n - 1 - sigma[k]))
    return out


def pair_key(n, b, y):
    """ orbit key (b_hub, y_hub, n00, n01, n10, n11) of the pair of labels. """
    m = n - 1
    lm = (1 << m) - 1
    bl, yl = b & lm, y & lm
    n11 = bin(bl & yl).count('1')
    n10 = bin(bl & ~yl & lm).count('1')
    n01 = bin(~bl & yl & lm).count('1')
    return dict(b_hub=b >> m, y_hub=y >> m, n00=m - n11 - n10 - n01,
                n01=n01, n10=n10, n11=n11)


def row_class(n, b):
    """ orbit class of a ROW label: (hub bit, number of leaf bits set). """
    m = n - 1
    return (b >> m, bin(b & ((1 << m) - 1)).count('1'))


def row_class_str(c):
    return f'hub={c[0]},leaf_ones={c[1]}'


# ------------------------------------------------- class capture in notions
_REP = {}
_CAP = []
_orig_detail = N._row_functionals_detail


def _rep_rows(n):
    if n not in _REP:
        _REP[n] = np.array([(bh << (n - 1)) | ((1 << wt) - 1)
                            for bh in (0, 1) for wt in range(n)])
    return _REP[n]


def _wrapped_detail(Kk, H, reference, rows=None):
    r = _orig_detail(Kk, H, reference, rows)
    n = int(round(np.log2(Kk.shape[0])))
    rep = _rep_rows(n)
    _CAP.append((np.asarray(r[0])[rep].copy(), np.asarray(r[1])[rep].copy()))
    return r


def notions_capture(kern, n, **kw):
    """ notions_at_depth + per-row-class TVD and pair values (class index
    bh*n + leaf weight, via a representative row; orbit invariance makes every
    row of a class equal -- checked in the gates). """
    del _CAP[:]
    N._row_functionals_detail = _wrapped_detail
    try:
        o = N.notions_at_depth(kern, n, Q, sector_collapse_licensed=True, **kw)
    finally:
        N._row_functionals_detail = _orig_detail
    for s, (tv, pr) in zip(list(kern), _CAP):
        o[f'cls_tvd_{s}'] = tv.tolist()
        o[f'cls_pair_{s}'] = pr.tolist()
    return o


def _keep(o):
    d = NA._keep(o)
    for k, v in o.items():
        if k.startswith('cls_'):
            d[k] = v
    return d


# ======================================================================= gates
def _spiral_kernels(n, t, per=None):
    return {s: NA._word_kernel(n, range(t), s) for s in K.SECTORS}


def gates(ns=(4, 5)):
    """ n = 4, 5: Mbar vs brute-force average over all (n-1)! permutations,
    row-stochasticity, commutation with leaf permutations, anticoncentration
    equal to the spiral's, class-constancy of the row functionals, and the
    reversed-word closure of the notions.  All depths 1..3(n-1). """
    out = {}
    for n in ns:
        p = n - 1
        orb = Orbits(n)
        sigmas = []
        for perm in itertools.permutations(range(1, n)):
            sigmas.append([0] + list(perm))
        labs = [leaf_perm_labels(n, s) for s in sigmas]
        H = {s: K.haar_kernel(n, Q, s) for s in K.SECTORS}
        w = dict(brute=0.0, stoch=0.0, commute=0.0, anti=0.0, clsconst=0.0,
                 rev_notions=0.0)
        perMb = None
        perMbR = None
        for t in range(1, 3*p + 1):
            Mt = _spiral_kernels(n, t)
            Mb = {s: orb.average(Mt[s]) for s in K.SECTORS}
            for s in K.SECTORS:
                bf = np.zeros_like(Mt[s])
                for lab in labs:
                    bf += Mt[s][np.ix_(lab, lab)]
                bf /= len(labs)
                w['brute'] = max(w['brute'], float(abs(bf - Mb[s]).max()))
                w['stoch'] = max(w['stoch'],
                                 float(abs(Mb[s].sum(axis=1) - 1).max()))
                for lab in labs:
                    w['commute'] = max(w['commute'], float(
                        abs(Mb[s][np.ix_(lab, lab)] - Mb[s]).max()))
            a_sp = Mt['same'][0, 0]/H['same'][0, 0] - 1
            a_pm = Mb['same'][0, 0]/H['same'][0, 0] - 1
            w['anti'] = max(w['anti'], abs(a_sp - a_pm))
            if t == p:
                perMb = {s: Mb[s].copy() for s in K.SECTORS}
            # reversed word, averaged
            Mr = {s: orb.average(NA._word_kernel(n, range(t - 1, -1, -1), s))
                  for s in K.SECTORS}
            o1 = N.notions_at_depth(Mb, n, Q, haar=H, sector_collapse_licensed=True)
            o2 = N.notions_at_depth(Mr, n, Q, haar=H, sector_collapse_licensed=True)
            w['rev_notions'] = max(w['rev_notions'], max(
                abs(float(o1[k]) - float(o2[k])) for k in DEPTH_KEYS))
            # class constancy of the row functionals
            for s in K.SECTORS:
                tv, pr, _c, _a, _t, _d = _orig_detail(Mb[s], H[s], None)
                for bh in (0, 1):
                    for wt in range(n):
                        rows = [b for b in range(1 << n)
                                if row_class(n, b) == (bh, wt)]
                        if s == 'mixed' and (bh, wt) == (1, n - 1):
                            continue
                        w['clsconst'] = max(w['clsconst'],
                                            float(np.ptp(tv[rows])),
                                            float(np.ptp(pr[rows])))
        # gap kernel: the averaged one-period kernel
        o = N.notions_at_depth(perMb, n, Q, haar=H, period_kernels=perMb,
                               sector_collapse_licensed=True)
        w['gap_weak_period'] = float(o['spectral_gap_weak'])
        w['gap_strong_period'] = float(o['spectral_gap_strong'])
        w['depths'] = f'1..{3*p}'
        w['n_perms'] = len(sigmas)
        out[str(n)] = w
        print(n, w, flush=True)
    ok = all(v['brute'] < 1e-13 and v['stoch'] < 1e-13 and v['commute'] < 1e-13
             and v['anti'] < 1e-13 and v['clsconst'] < 1e-13
             and v['rev_notions'] < 1e-10 for v in out.values())
    res = dict(ok=ok, tol=1e-13, by_n=out,
               route='Mbar by orbit mean vs brute-force mean over (n-1)! '
                     'leaf permutations', status='[V]')
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, 'gates.json'), 'w') as f:
        json.dump(NA.jsonable(res), f)
    print('GATES', 'PASSED' if ok else 'FAILED')
    return 0 if ok else 1


# ================================================================ dense curves
def _diag_at(n, k, o, curve_t):
    """ argmax orbit class, ties and runner-up ratio at a crossing depth. """
    d = {}
    top = {}
    if k in ('additive_weak', 'additive_strong', 'measurable_weak',
             'measurable_strong'):
        sec = 'same' if k.endswith('weak') else o['strong_sector_additive']
        ss = ['same', 'mixed'] if sec == 'tie' else [sec]
        d['sector'] = sec
        d['value_by_sector'] = {s: o[f'tvd_{s}'] for s in ('same', 'mixed')}
        d['argmax_class'] = {}
        for s in ss:
            lab = o[f'arg_additive_{s}']
            c = row_class(n, lab)
            d['argmax_class'][s] = row_class_str(c)
            d.setdefault('argmax_label', {})[s] = NA.bits(n, lab)
            d.setdefault('ties', {})[s] = o[f'ties_additive_{s}']
            v = list(curve_t[f'cls_tvd_{s}'])
            ci = c[0]*n + c[1]
            best = v[ci]
            if s == 'mixed':
                v[n + n - 1] = -1.0      # identity row, not a query row
            rest = [x for j, x in enumerate(v) if j != ci]
            j2 = int(np.argmax(rest))
            j2 = j2 + (1 if j2 >= ci else 0)
            d.setdefault('runner_up', {})[s] = dict(
                cls=row_class_str((j2//n, j2 % n)),
                ratio=(v[j2]/best if best > 0 else None))
    elif k in ('relative_weak', 'relative_strong'):
        sec = 'same' if k.endswith('weak') else o['strong_sector_relative']
        ss = ['same', 'mixed'] if sec == 'tie' else [sec]
        d['sector'] = sec
        d['value_by_sector'] = {s: o[f'relative_{s}'] for s in
                                ('same', 'mixed')}
        d['argmax_class'] = {}
        for s in ss:
            lab = o[f'arg_relative_{s}']
            col = o[f'arg_relative_col_{s}']
            c = row_class(n, lab)
            d['argmax_class'][s] = row_class_str(c)
            d.setdefault('argmax_pair_orbit', {})[s] = pair_key(n, lab, col)
            d.setdefault('argmax_label', {})[s] = NA.bits(n, lab)
            d.setdefault('argmax_col_label', {})[s] = NA.bits(n, col)
            d.setdefault('ties_row', {})[s] = o[f'ties_relative_{s}']
            d.setdefault('ties_col', {})[s] = o[f'ties_relative_col_{s}']
            v = list(curve_t[f'cls_pair_{s}'])
            ci = c[0]*n + c[1]
            best = v[ci]
            rest = [x for j, x in enumerate(v) if j != ci]
            j2 = int(np.argmax(rest))
            j2 = j2 + (1 if j2 >= ci else 0)
            d.setdefault('runner_up', {})[s] = dict(
                cls=row_class_str((j2//n, j2 % n)),
                ratio=(v[j2]/best if best > 0 else None))
    else:
        d['argmax_class'] = {'same': row_class_str((0, 0))}
        d['note'] = 'single entry Mbar(0,0)/H(0,0)-1 at label 0 (orbit of size 1)'
    return d


def dense(n, budget=540.0):
    t_start = time.time()
    p = n - 1
    L = 1 << n
    orb = Orbits(n)
    H = {s: K.haar_kernel(n, Q, s) for s in K.SECTORS}
    dense_all = n <= 10
    Tcap = int(4*(1.6*n*n + 20*n + 60))
    refine = {'complete': True}
    anti_diff = [0.0]

    def eval_at(S, t, per, check):
        kern, spir = {}, {}
        for s in K.SECTORS:
            M = NA.as_kernel(S[s])
            kern[s] = orb.average(M)
            if s == 'same':
                spir = M[0, 0]/H['same'][0, 0] - 1
        per = {s: kern[s].copy() for s in K.SECTORS} if per else None
        o = notions_capture(kern, n, haar=H, period_kernels=per, check=check)
        anti_diff[0] = max(anti_diff[0], abs(o['anticoncentration'] - spir))
        return _keep(o)

    def stream():
        S = {s: NA.ident(n) for s in K.SECTORS}
        done, curve, gaps = 0, {}, None
        step = 1 if dense_all else p
        for t in range(step, 10**9, step):
            if time.time() - t_start > budget:
                return curve, gaps, 'budget'
            if t > Tcap:
                return curve, gaps, 'Tcap'
            for s in K.SECTORS:
                S[s] = E.apply_gates(S[s], done, t, Q, s)
            done = t
            curve[t] = eval_at(S, t, t == p, dense_all or t <= 2*p)
            if t == p:
                gaps = {k: curve[t][k] for k in ('spectral_gap_weak',
                        'spectral_gap_strong', 'gap_by_sector')}
            thr = 1e-4 if dense_all else 1e-3
            if all(curve[t][k] < thr for k in DEPTH_KEYS):
                return curve, gaps, 'ok'
        return curve, gaps, 'exhausted'

    curve, gaps, why = stream()
    if not dense_all and why == 'ok':
        want = set()
        for k in DEPTH_KEYS:
            for e in EPS:
                _, a, b = NA.depth_to_reach(curve, k, e)
                if a is not None:
                    want.update(range(a + 1, b))
        want -= set(curve)
        S = {s: NA.ident(n) for s in K.SECTORS}
        done, ds = 0, sorted(want)
        for t in ds:
            if time.time() - t_start > budget + 40:
                refine['complete'] = False
                break
            for s in K.SECTORS:
                S[s] = E.apply_gates(S[s], done, t, Q, s)
            done = t
            curve[t] = eval_at(S, t, False, t == ds[-1] or t == ds[0])
    rec = {'family': FAMILY, 'ensemble': ENSEMBLE, 'n': n, 'q': Q, 'p': p,
           'route': ROUTE_DENSE, 'stop': why,
           'refine_complete': refine['complete'],
           'grid_step': 1 if dense_all else p, 'evaluated_depths': len(curve),
           'Tmax_evaluated': max(curve), 'Tcap': Tcap,
           'A1_licensed': True, 'A1_status': A1_STATUS,
           'anticoncentration_vs_spiral_maxabsdiff': anti_diff[0],
           'gap_note': 'gap notions are those of the averaged ONE-PERIOD '
                       'kernel Mbar_{n-1} (the same period_kernels argument '
                       'as notions_all.py, applied to Mbar)',
           'status': '[V] exact: orbit mean of the exact dense 2^n kernel',
           'generated_by': GENERATED_BY, 'code_version': CODE_VERSION}
    if gaps:
        rec.update(gaps)
    for k in DEPTH_KEYS:
        for e in EPS:
            T, a, b = NA.depth_to_reach(curve, k, e)
            rec[f'{k}@{e:g}'] = T
            if T is None:
                continue
            tc = min(t for t in curve if curve[t][k] <= e and t >= a)
            rec[f'integer_crossing_depth_{k}@{e:g}'] = tc
            rec[f'diag_{k}@{e:g}'] = _diag_at(n, k, curve[tc], curve[tc])
    ts = sorted(curve)
    rec['local_rate_p'] = {
        k: [[int(t), float((curve[t + p][k]/curve[t][k])**(1.0/p))]
            for t in ts if t + p in curve and curve[t][k] > 0
            and curve[t + p][k] > 0] for k in DEPTH_KEYS}
    cost = round(time.time() - t_start, 3)
    rec['cost_seconds'] = cost
    recs = []
    for t in ts:
        for k in DEPTH_KEYS:
            recs.append(dict(family=FAMILY, ensemble=ENSEMBLE,
                             sector=NA.SECTOR_OF[k], notion=k, n=n, q=Q, T=t,
                             value=curve[t][k]))
    for r in recs:
        r.update(route=ROUTE_DENSE, generated_by=GENERATED_BY,
                 code_version=CODE_VERSION, status='[V]',
                 tolerance='exact dense; kernel floor 64*2^n*eps_mach',
                 cost_seconds=cost)
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, f'dense_n{n}.json'), 'w') as f:
        json.dump(NA.jsonable({'curve_summary': rec, 'records': recs,
                               'depth_diagnostics': {str(t): curve[t]
                                                     for t in ts}}), f)
    print(f"n={n} stop={why} cost={cost}s "
          f"T(add_strong@1e-2)={rec.get('additive_strong@0.01')}", flush=True)


# ============================================================== lumped rows
@njit(parallel=True, cache=True)
def _class_sums(w, hubbit, jbit, n, out2, cs):
    nch = out2.shape[0]
    for c in prange(nch):
        for i in range(c*cs, (c + 1)*cs):
            x = i
            x = x - ((x >> 1) & 0x5555555555555555)
            x = (x & 0x3333333333333333) + ((x >> 2) & 0x3333333333333333)
            x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0F
            pc = (x * 0x0101010101010101) >> 56 & 0xFF
            yh = (i >> hubbit) & 1
            yj = 0
            if jbit >= 0:
                yj = (i >> jbit) & 1
            out2[c, (yh*2 + yj)*n + (pc - yh - yj)] += w[i]


def class_masses(w, n, hubbit, jbit):
    L = w.shape[0]
    cs = min(L, 1 << 16)
    out2 = np.zeros((L//cs, 4*n))
    _class_sums(w, hubbit, jbit, n, out2, cs)
    return out2.sum(axis=0)


def pi_class_mass(n, sector, parity, single):
    """ Pi_C of the Haar row, per class code (yh*2+yj)*n + m (see
    _class_sums).  single=False: classes (yh, ones among the n-1 leaves),
    yj = 0 always; single=True: (yh, yj, ones among the other n-2 leaves). """
    tab, par = RX.pi_table(n, sector, Q, parity)
    out = np.zeros(4*n)
    if not single:
        for yh in (0, 1):
            for m in range(n):
                pc = yh + m
                p = tab[pc]
                if par >= 0 and (pc & 1) != par:
                    p = 0.0
                out[yh*2*n + m] = comb(n - 1, m)*p
    else:
        for yh in (0, 1):
            for yj in (0, 1):
                for m in range(n - 1):
                    pc = yh + yj + m
                    p = tab[pc]
                    if par >= 0 and (pc & 1) != par:
                        p = 0.0
                    out[(yh*2 + yj)*n + m] = comb(n - 2, m)*p
    return out


def lumped_run(n, row, jleaf=None, stop=1e-4, tmax=20000):
    """ one exact row, lumped class-mass deviations per depth.
    row 'zero': label 0, same sector; row 'single': hub 1, leaf `jleaf` = 0,
    other leaves 1, mixed sector.  Returns (D[T, 4n], unlumped L1, REL, DIAG). """
    if row == 'zero':
        st = RX.RowState(n, 'zero', Q)
        single = False
    else:
        lab = (1 << n) - 1 - (1 << (n - 1 - jleaf))
        st = RX.RowState(n, None, Q, label=lab, sector='mixed')
        single = True
    pos = list(range(n))
    D = []
    while st.t < tmax:
        st.step()
        d = st.t
        if d >= 2:
            k = d - 1
            i, j = (k - 1) % n, k % n
            for s in range(n):
                if pos[s] == i:
                    pos[s] = j
                elif pos[s] == j:
                    pos[s] = i
        hubbit = n - 1 - pos[0]
        jbit = n - 1 - pos[jleaf] if single else -1
        D.append(class_masses(st.w, n, hubbit, jbit))
        if st.L1[-1] < stop and st.REL[-1] < stop:
            break
    return np.array(D), st


def readouts(D, Pi):
    """ lumped L1 and max-ratio per depth from class mass deviations D[T,C]. """
    live = Pi > 0
    l1 = np.abs(D).sum(axis=1)
    mr = (np.abs(D[:, live])/Pi[live]).max(axis=1)
    return l1, mr


def late_rate(E, p, thr=1e-3):
    """ per-gate geometric rate over the one period starting at the first depth
    with E <= thr (falls back to the last period of the series). """
    E = np.asarray(E)
    i = np.flatnonzero(E <= thr)
    i = int(i[0]) if i.size else len(E) - 1 - p
    i = min(i, len(E) - 1 - p)
    return float((E[i + p]/E[i])**(1.0/p)), int(i + 1), int(i + 1 + p)


def rows_for_n(n, t_start=None):
    t_start = time.time()
    p = n - 1
    res = {'n': n, 'q': Q, 'route': ROUTE_ROWS, 'family': FAMILY,
           'ensemble': ENSEMBLE}
    # ---- (a) row 0, same sector
    D0, st = lumped_run(n, 'zero')
    Pi0 = pi_class_mass(n, 'same', 0, False)
    l1, mr = readouts(D0, Pi0)
    T = np.arange(1, len(l1) + 1)
    res['rowA'] = dict(
        description='row 0, same sector; averaged row lumped by (y_hub, '
                    'leaf weight of y)',
        T_final=len(l1), L1=l1.tolist(), maxratio=mr.tolist(),
        diag=[float(x) for x in st.DIAG], unlumped_L1=[float(x) for x in st.L1],
        unlumped_rel=[float(x) for x in st.REL])
    costA = time.time() - t_start
    # ---- (b) single-non-identity rows, mixed, averaged over j'
    Pib = pi_class_mass(n, 'mixed', 0, True)
    Ds, Tf = [], []
    for j in range(1, n):
        D, stj = lumped_run(n, 'single', j)
        Ds.append(D)
        Tf.append(len(D))
    Tmin = min(Tf)
    Dbar = sum(D[:Tmin] for D in Ds)/(n - 1)
    l1b, mrb = readouts(Dbar, Pib)
    res['rowB'] = dict(
        description='hub 1, leaf j = 0, other leaves 1, mixed sector; '
                    'averaged row = mean over j\' of the spiral row b_j\' '
                    'lumped by (y_hub, y_j\', ones among other n-2 leaves)',
        T_final_each=Tf, T_valid=Tmin, L1=l1b.tolist(), maxratio=mrb.tolist())
    res['cost_seconds'] = time.time() - t_start
    res['cost_seconds_rowA'] = costA
    res['host'] = os.uname().nodename
    res['threads'] = int(os.environ.get('NUMBA_NUM_THREADS', '0') or 0)
    # ---- T(eps) and late rates
    for name, (E_, T_) in {
            'anticoncentration': (np.abs(res['rowA']['diag']), T),
            'additive_weak': (l1, T), 'relative_weak': (mr, T),
            'additive_strong': (l1b, np.arange(1, Tmin + 1)),
            'relative_strong': (mrb, np.arange(1, Tmin + 1))}.items():
        for e in EPS:
            res[f'{name}@{e:g}'] = RX.depth_to_reach(T_, E_, e)
        res[f'late_rate_{name}'] = late_rate(E_, p)
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, f'rows_n{n}.json'), 'w') as f:
        json.dump(NA.jsonable(res), f)
    print(f"n={n} rows done cost={res['cost_seconds']:.1f}s "
          f"T(add_strong@1e-2)={res['additive_strong@0.01']} "
          f"T(rel_strong@1e-2)={res['relative_strong@0.01']}", flush=True)


def rowgate(n, tmax=None):
    """ lumped route vs dense Mbar at EVERY depth (n <= 8 local): rows (a), (b)
    L1 and max-ratio; and the mean over j' of the unaveraged-class route. """
    p = n - 1
    tmax = tmax or 2*n*n
    orb = Orbits(n)
    H = {s: K.haar_kernel(n, Q, s) for s in K.SECTORS}
    D0, _ = lumped_run(n, 'zero', stop=0.0, tmax=tmax)
    Pi0 = pi_class_mass(n, 'same', 0, False)
    a1, a2 = readouts(D0, Pi0)
    Ds = [lumped_run(n, 'single', j, stop=0.0, tmax=tmax)[0]
          for j in range(1, n)]
    Pib = pi_class_mass(n, 'mixed', 0, True)
    b1, b2 = readouts(sum(Ds)/(n - 1), Pib)
    S = {s: NA.ident(n) for s in K.SECTORS}
    worst = 0.0
    lab_b = (1 << n) - 1 - 1            # hub 1, leaf n-1 = 0 (class rep)
    for t in range(1, tmax + 1):
        for s in K.SECTORS:
            S[s] = E.apply_gates(S[s], t - 1, t, Q, s)
        Mb = {s: orb.average(NA.as_kernel(S[s])) for s in K.SECTORS}
        ra = Mb['same'][0] - H['same'][0]
        rb = Mb['mixed'][lab_b] - H['mixed'][lab_b]
        live = H['same'][0] > 0
        liveb = H['mixed'][lab_b] > 0
        ref = (np.abs(ra).sum(), (np.abs(ra[live])/H['same'][0][live]).max(),
               np.abs(rb).sum(),
               (np.abs(rb[liveb])/H['mixed'][lab_b][liveb]).max())
        got = (a1[t - 1], a2[t - 1], b1[t - 1], b2[t - 1])
        worst = max(worst, max(abs(x - y) for x, y in zip(ref, got)))
    print(f'rowgate n={n} depths 1..{tmax}: worst abs dev lumped vs dense '
          f'Mbar = {worst:.2e}', flush=True)
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, f'rowgate_n{n}.json'), 'w') as f:
        json.dump(dict(n=n, depths=tmax, worst_abs_dev=worst,
                       ok=bool(worst < 1e-11)), f)
    return 0 if worst < 1e-11 else 1


# ===================================================================== merge
def merge():
    import glob
    dn, rn = {}, {}
    for f in sorted(glob.glob(os.path.join(PARTS, 'dense_n*.json'))):
        d = json.load(open(f))
        dn[d['curve_summary']['n']] = d
    for f in sorted(glob.glob(os.path.join(PARTS, 'rows_n*.json'))):
        r = json.load(open(f))
        rn[r['n']] = r
    out = dict(family=FAMILY, ensemble=ENSEMBLE, q=Q,
               generated_by=GENERATED_BY, code_version=CODE_VERSION,
               A1_licensed=True, A1_status=A1_STATUS)
    for g in ('gates', 'rowgate_n6', 'rowgate_n7', 'rowgate_n8'):
        p = os.path.join(PARTS, g + '.json')
        if os.path.exists(p):
            out[g] = json.load(open(p))
    out['dense'] = [dn[n]['curve_summary'] for n in sorted(dn)]
    out['records'] = [x for n in sorted(dn) for x in dn[n]['records']]
    rows = []
    for n in sorted(rn):
        r = rn[n]
        rec = {k: v for k, v in r.items() if k not in ('rowA', 'rowB')}
        rec.update(status='[V] exact: float64 single-row propagation, lumped '
                          'by orbit class; no approximation',
                   tolerance='float64 rounding ~1e-15 absolute',
                   T_valid_rowB=r['rowB']['T_valid'],
                   T_final_rowA=r['rowA']['T_final'])
        idx = list(range(n - 2, r['rowA']['T_final'], n - 1))
        rec['curve_thinned_rowA'] = dict(
            T=[i + 1 for i in idx], L1=[r['rowA']['L1'][i] for i in idx],
            maxratio=[r['rowA']['maxratio'][i] for i in idx])
        idx = list(range(n - 2, r['rowB']['T_valid'], n - 1))
        rec['curve_thinned_rowB'] = dict(
            T=[i + 1 for i in idx], L1=[r['rowB']['L1'][i] for i in idx],
            maxratio=[r['rowB']['maxratio'][i] for i in idx])
        rows.append(rec)
    out['rows'] = rows
    out['comparison_eps0.01'] = compare(dn, rn)
    with open(os.path.join(RESDIR, 'permuted_avg.json'), 'w') as f:
        json.dump(NA.jsonable(out), f)
    print('wrote results/permuted_avg.json', sorted(dn), sorted(rn))


def compare(dn, rn):
    """ T(eps = 1e-2) for permuted / plain spiral / random star, strong
    additive, strong relative, weak additive, anticoncentration. """
    sp_dense = {r['n']: r for r in json.load(open(os.path.join(
        RESDIR, 'notions_all_curves.json')))}
    sp_rows = {}
    for r in json.load(open(os.path.join(RESDIR, 'row_exact.json')))['records']:
        sp_rows[(r['n'], r['notion'])] = r['T@0.01']
    star = {r['n']: r for r in json.load(open(os.path.join(
        _ROOT, 'families/graphs/star/results/notions_all_curves.json')))}
    notions = ['additive_strong', 'relative_strong', 'additive_weak',
               'anticoncentration']
    rowkey = {'additive_strong': 'additive_strong',
              'relative_strong': 'relative_of_additive_strong_row',
              'additive_weak': 'additive_weak',
              'anticoncentration': 'anticoncentration'}
    tab = {}
    for n in (8, 12, 16, 20, 24):
        row = {}
        for k in notions:
            perm = (dn[n]['curve_summary'].get(f'{k}@0.01') if n in dn
                    else rn.get(n, {}).get(f'{k}@0.01'))
            spiral = (sp_dense[n].get(f'{k}@0.01') if n in sp_dense
                      else sp_rows.get((n, rowkey[k])))
            st = star.get(n, {}).get(f'{k}@0.01')
            row[k] = dict(permuted=perm, spiral=spiral, star=st)
        if n in dn:
            # dense route also has the lumped rows only for n >= 9 (gate)
            pass
        tab[str(n)] = row
    return tab


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'gates':
        raise SystemExit(gates())
    elif cmd == 'dense':
        dense(int(sys.argv[2]))
    elif cmd == 'rows':
        rows_for_n(int(sys.argv[2]))
    elif cmd == 'rowgate':
        raise SystemExit(rowgate(int(sys.argv[2])))
    elif cmd == 'merge':
        merge()
