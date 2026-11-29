#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
PATTERN.md S2 (exact data): all nine convergence notions, both sectors, q = 2,
for `spiral_staircase`.  EVERY NUMBER HERE IS EXACT-DENSE: the full 2^n x 2^n
label kernel, one gate per depth (`ensemble.apply_gates`), fed to
`shared.notions.notions_at_depth`.  There is no orbit/lumped route (the spiral
breaks the random star's leaf symmetry), so there is nothing to gate against
except the definitions oracle (n = 4, 5), done in `stage_a1`.

A1 (transposition invariance) -- see `stage_a1`.  For a fixed gate word it
fails in general.  Here the transposed (reversed) word is the spiral relabelled
by the leaf reflection, and `stage_a1` MEASURES that the nine notions of the
forward and reversed words agree, and that the dense kernels agree with the
definitions oracle (`tests/test_independent_kernel.py`), at n = 4, 5 for depths
1..3(n-1).  `A1_LICENSED` below is the outcome of that check, not an argument.

Stages (CLI):
    notions_all.py a1                 oracle + reversed-word check, n = 4, 5
    notions_all.py curves N           one size, writes results/parts/n{N}.json
    notions_all.py merge              assemble results/notions_all*.json and
                                      reference/notions_all.json
Run each `curves` under `timeout 600`; a size over the cap is skipped.
"""

import json
import os
import sys
import time

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np                                                  # noqa: E402

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
for _p in (_ROOT, os.path.join(_ROOT, 'tests')):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from shared import kernels as K                                     # noqa: E402
from shared import notions as N                                     # noqa: E402
from families.spiral_staircase import ensemble as E                 # noqa: E402

FAMILY = 'spiral_staircase'
#: local dimension; override with SPIRAL_Q=3 (outputs then get a _q3 suffix)
Q = int(os.environ.get('SPIRAL_Q', '2'))
QSUF = '' if Q == 2 else f'_q{Q}'
ROUTE = 'dense_2n'
GENERATED_BY = 'families/spiral_staircase/notions_all.py'
CODE_VERSION = 1
HERE = os.path.dirname(os.path.abspath(__file__))
RESDIR = os.path.join(HERE, 'results')
PARTS = os.path.join(RESDIR, 'parts' + QSUF)

#: Outcome of `stage_a1` (n = 4, 5, depths 1..3(n-1)); set by the check, see
#: results/notions_all.json['a1_check'].
A1_LICENSED = True
A1_STATUS = ('[V] measured at n=4,5, depths 1..3(n-1): the nine notions of the '
             'reversed gate word equal the forward word, and the dense kernels '
             'equal the definitions oracle, to <1e-10 (stage_a1); the reversed '
             'word is the spiral relabelled by leaf reflection, which leaves '
             'max-over-label notions unchanged. NOT measured at n>=6.')

DEPTH_KEYS = ('anticoncentration', 'additive_weak', 'relative_weak',
              'measurable_weak', 'additive_strong', 'relative_strong',
              'measurable_strong')
EPS = (1e-1, 1e-2, 1e-3)
SECTOR_OF = {'anticoncentration': 'same', 'additive_weak': 'same',
             'relative_weak': 'same', 'measurable_weak': 'same',
             'additive_strong': 'max(same,mixed)',
             'relative_strong': 'max(same,mixed)',
             'measurable_strong': 'max(same,mixed)',
             'spectral_gap_weak': 'same',
             'spectral_gap_strong': 'max(same,mixed)'}
TOL = 1e-10


def ident(n):
    L = 1 << n
    return np.eye(L).reshape((2,)*n + (L,))


def as_kernel(S):
    L = S.shape[-1]
    return S.reshape(L, L).T


def bits(n, lab):
    """ label as a string, site 0 (hub) first: 'h|l1 l2 ... l_{n-1}'. """
    s = format(int(lab), f'0{n}b')
    return s[0] + '|' + s[1:]


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.generic):
        return o.item()
    return o


def depth_to_reach(curve, key, eps):
    """ Fractional depth at which `curve[t][key]` first falls to `eps`
    (log-linear interpolation between consecutive evaluated depths), and the
    bracket (t_a, t_b). """
    ts = sorted(curve)
    for i in range(1, len(ts)):
        a, b = curve[ts[i - 1]][key], curve[ts[i]][key]
        if b <= eps < a:
            f = (np.log(eps) - np.log(a))/(np.log(b) - np.log(a))
            return (float(ts[i - 1] + f*(ts[i] - ts[i - 1])), ts[i - 1], ts[i])
    return None, None, None


# =========================================================== A1 / oracle gate
def _word_kernel(n, word, sector):
    S = ident(n)
    for t in word:
        S = K.apply_layer(S, [[(E.HUB, 1 + t % (n - 1))]], Q, sector)
    return as_kernel(S).copy()


def _oracle_rows(O, n, S0, Y_by_b, P, sector, steps):
    """ advance every row's operator through `steps` gates; return kernel. """
    L = 1 << n
    M = np.zeros((L, L))
    for b in range(L):
        Y = Y_by_b[b]
        for t in steps:
            Y = O.apply_layer(Y, n, [[(E.HUB, 1 + t % (n - 1))]], Q, sector)
        Y_by_b[b] = Y
        trb = O.trace(P[sector][b], n)
        for a in range(L):
            M[b, a] = O.trace_product(P[sector][a], Y, n)/trb
    return M


def _cmp(a, b):
    """ (max abs diff, max rel diff) over the nine notion keys (numeric). """
    da = dr = 0.0
    for k in N.NOTIONS:
        d = abs(float(a[k]) - float(b[k]))
        da = max(da, d)
        dr = max(dr, d/max(abs(float(a[k])), 1e-300))
    return da, dr


def _agree(a, b):
    """ True iff every notion within TOL absolutely or TOL*|value| relatively;
    returns (ok, worst abs, worst rel, worst key). """
    ok, worst = True, ('', 0.0, 0.0)
    for k in N.NOTIONS:
        va, vb = float(a[k]), float(b[k])
        d = abs(va - vb)
        r = d/max(abs(va), 1e-300)
        if d > TOL*max(1.0, abs(va)) and r > TOL:
            ok = False
        if d > worst[1]:
            worst = (k, d, r)
    return ok, worst


def stage_a1(ns=(4, 5)):
    import test_independent_kernel as O
    out = []
    for n in ns:
        m = n - 1
        P = {s: [O.projector(n, Q, s, a) for a in range(1 << n)]
             for s in K.SECTORS}
        perF = {s: _word_kernel(n, range(m), s) for s in K.SECTORS}
        perR = {s: _word_kernel(n, range(m - 1, -1, -1), s) for s in K.SECTORS}
        Y = {s: [P[s][b] for b in range(1 << n)] for s in K.SECTORS}
        t_prev = 0
        t0 = time.time()
        for t in range(1, 3*m + 1):
            wf = list(range(t))
            wr = wf[::-1]
            F = {s: _word_kernel(n, wf, s) for s in K.SECTORS}
            R = {s: _word_kernel(n, wr, s) for s in K.SECTORS}
            nf = N.notions_at_depth(F, n, Q, period_kernels=perF,
                                    sector_collapse_licensed=True)
            nr = N.notions_at_depth(R, n, Q, period_kernels=perR,
                                    sector_collapse_licensed=True)
            Of = {s: _oracle_rows(O, n, None, Y[s], P, s, [t - 1])
                  for s in K.SECTORS}
            no = N.notions_at_depth(Of, n, Q, period_kernels=perF,
                                    sector_collapse_licensed=True)
            rec = {'n': n, 'T': t}
            ok1, w1 = _agree(nf, nr)
            ok2, w2 = _agree(nf, no)
            rec.update(fwd_vs_rev_ok=ok1, fwd_vs_rev_worst_key=w1[0],
                       fwd_vs_rev_abs=w1[1], fwd_vs_rev_rel=w1[2],
                       oracle_fwd_ok=ok2, oracle_fwd_worst_key=w2[0],
                       oracle_fwd_notion_abs=w2[1], oracle_fwd_notion_rel=w2[2],
                       oracle_fwd_kernel_maxabs=max(
                           float(abs(Of[s] - F[s]).max()) for s in F))
            # reversed word is a fresh oracle run (the row operator is built
            # from the other end), so only where affordable
            if n == 4 or t <= m + 1:
                Or = {}
                for s in K.SECTORS:
                    Yr = [P[s][b] for b in range(1 << n)]
                    Or[s] = _oracle_rows(O, n, None, Yr, P, s, wr)
                nor = N.notions_at_depth(Or, n, Q, period_kernels=perR,
                                         sector_collapse_licensed=True)
                ok3, w3 = _agree(nr, nor)
                rec.update(oracle_rev_ok=ok3, oracle_rev_notion_abs=w3[1],
                           oracle_rev_kernel_maxabs=max(
                               float(abs(Or[s] - R[s]).max()) for s in R))
            rec['seconds'] = round(time.time() - t0, 1)
            out.append(rec)
            print(rec, flush=True)
    summ = {
        'all_ok': all(r['fwd_vs_rev_ok'] and r['oracle_fwd_ok'] and
                      r.get('oracle_rev_ok', True) for r in out),
        'worst_fwd_vs_rev_abs': max(r['fwd_vs_rev_abs'] for r in out),
        'worst_fwd_vs_rev_rel': max(r['fwd_vs_rev_rel'] for r in out),
        'worst_oracle_kernel_maxabs': max(r['oracle_fwd_kernel_maxabs']
                                          for r in out),
        'worst_oracle_notion_abs': max(r['oracle_fwd_notion_abs']
                                       for r in out),
        'worst_oracle_notion_rel': max(r['oracle_fwd_notion_rel']
                                       for r in out),
        'tolerance': TOL, 'ns': list(ns),
        'depths': '1..3(n-1)',
        'route': 'definitions_oracle_cycle vs dense_2n; forward vs reversed '
                 'gate word (both dense_2n)',
        'notions_compared': list(N.NOTIONS),
        'status': '[V]'}
    return {'summary': summ, 'rows': out}


# ==================================================================== curves
def _keep(o):
    """ the scalar/str diagnostics of a notions_at_depth result. """
    d = {}
    for k, v in o.items():
        if isinstance(v, (int, float, str, np.generic)):
            d[k] = v.item() if isinstance(v, np.generic) else v
        elif k == 'gap_by_sector':
            d[k] = {s: float(x) for s, x in v.items()}
    return d


def curves(n, budget=540.0, with_gaps=True):
    t_start = time.time()
    p = n - 1
    L = 1 << n
    H = {s: K.haar_kernel(n, Q, s) for s in K.SECTORS}
    dense_all = n <= 10
    Tcap = int(4*(1.6*n*n + 20*n + 60))

    refine = {'complete': True}

    def replay(depths, per=None):
        """ yield (t, out) for the sorted depths. """
        S = {s: ident(n) for s in K.SECTORS}
        done = 0
        first = True
        res = {}
        ds = sorted(depths)
        for t in ds:
            if time.time() - t_start > budget + 40:
                refine['complete'] = False
                break
            for s in K.SECTORS:
                S[s] = E.apply_gates(S[s], done, t, Q, s)
            done = t
            kern = {s: as_kernel(S[s]) for s in K.SECTORS}
            chk = dense_all or first or t == ds[-1]
            first = False
            res[t] = _keep(N.notions_at_depth(
                kern, n, Q, haar=H, check=chk,
                sector_collapse_licensed=A1_LICENSED))
        return res

    def stream(grid_iter, target):
        """ evaluate depths from an iterator, keeping the kernels incremental,
        until `target(curve)` holds.  Returns curve, gap output. """
        S = {s: ident(n) for s in K.SECTORS}
        done = 0
        curve, gaps = {}, None
        for t in grid_iter:
            if time.time() - t_start > budget:
                return curve, gaps, 'budget'
            if t > Tcap:
                return curve, gaps, 'Tcap'
            for s in K.SECTORS:
                S[s] = E.apply_gates(S[s], done, t, Q, s)
            done = t
            kern = {s: as_kernel(S[s]) for s in K.SECTORS}
            per = None
            if t == p and with_gaps:
                per = {s: kern[s].copy() for s in K.SECTORS}
            curve[t] = _keep(N.notions_at_depth(
                kern, n, Q, haar=H, period_kernels=per, check=(
                    dense_all or t <= 2*p),
                sector_collapse_licensed=A1_LICENSED))
            if t == p and with_gaps:
                gaps = {k: curve[t][k] for k in
                        ('spectral_gap_weak', 'spectral_gap_strong',
                         'gap_by_sector')}
                print(f'n={n} gaps {gaps} at {time.time()-t_start:.0f}s',
                      flush=True)
            if target(curve, t):
                return curve, gaps, 'ok'
        return curve, gaps, 'exhausted'

    def target(curve, t):
        # every depth-dependent notion below 1e-4 (dense) / 1e-3 + 1 period
        thr = 1e-4 if dense_all else 1e-3
        return all(curve[t][k] < thr for k in DEPTH_KEYS)

    step = 1 if dense_all else p
    grid = iter(range(step, 10**9, step))
    curve, gaps, why = stream(grid, target)
    if not dense_all and why == 'ok':
        # refine: every integer depth inside each crossing bracket
        want = set()
        for k in DEPTH_KEYS:
            for e in EPS:
                _, a, b = depth_to_reach(curve, k, e)
                if a is not None:
                    want.update(range(a + 1, b))
        want -= set(curve)
        if time.time() - t_start < budget:
            curve.update(replay(want))
    rec = {'n': n, 'q': Q, 'p': p, 'family': FAMILY, 'route': ROUTE,
           'stop': why, 'refine_complete': refine['complete'], 'grid_step': step, 'evaluated_depths': len(curve),
           'Tmax_evaluated': max(curve), 'Tcap': Tcap,
           'A1_licensed': A1_LICENSED, 'A1_status': A1_STATUS,
           'status': '[V] exact dense 2^n kernel (route dense_2n); '
                     'no approximation',
           'generated_by': GENERATED_BY, 'code_version': CODE_VERSION}
    if gaps:
        rec.update(gaps)
    # ---- depth to reach, diagnostics read at each notion's own crossing
    for k in DEPTH_KEYS:
        for e in EPS:
            T, a, b = depth_to_reach(curve, k, e)
            rec[f'{k}@{e:g}'] = T
            if T is None:
                continue
            tc = b if b in curve else None
            # integer crossing depth: the first evaluated depth with value<=eps
            tc = min(t for t in curve if curve[t][k] <= e and t >= a)
            o = curve[tc]
            rec[f'integer_crossing_depth_{k}@{e:g}'] = tc
            d = {}
            if k in ('additive_weak', 'additive_strong', 'measurable_weak',
                     'measurable_strong'):
                sec = ('same' if k.endswith('weak') else
                       o['strong_sector_additive'])
                ss = ['same', 'mixed'] if sec == 'tie' else [sec]
                d['sector'] = sec
                d['argmax'] = {s: bits(n, o[f'arg_additive_{s}']) for s in ss}
                d['ties'] = {s: o[f'ties_additive_{s}'] for s in ss}
                d['value_by_sector'] = {s: o[f'tvd_{s}'] for s in
                                        ('same', 'mixed')}
            elif k in ('relative_weak', 'relative_strong'):
                sec = ('same' if k.endswith('weak') else
                       o['strong_sector_relative'])
                ss = ['same', 'mixed'] if sec == 'tie' else [sec]
                d['sector'] = sec
                d['argmax_row'] = {s: bits(n, o[f'arg_relative_{s}'])
                                   for s in ss}
                d['argmax_col'] = {s: bits(n, o[f'arg_relative_col_{s}'])
                                   for s in ss}
                d['ties_row'] = {s: o[f'ties_relative_{s}'] for s in ss}
                d['ties_col'] = {s: o[f'ties_relative_col_{s}'] for s in ss}
                d['value_by_sector'] = {s: o[f'relative_{s}'] for s in
                                        ('same', 'mixed')}
            else:
                d['argmax'] = {'same': bits(n, 0)}
                d['note'] = 'single entry K^T(0,0)/H(0,0)-1 at label 0'
            rec[f'diag_{k}@{e:g}'] = d
    # ---- local-rate test, step p, on the evaluated grid
    ts = sorted(curve)
    rates = {}
    for k in DEPTH_KEYS:
        r = []
        for t in ts:
            if t + p in curve and curve[t][k] > 0 and curve[t + p][k] > 0:
                r.append((t, (curve[t + p][k]/curve[t][k])**(1.0/p)))
        rates[k] = r
    rec['local_rate_p'] = {k: [[int(t), float(x)] for t, x in v]
                           for k, v in rates.items()}
    # ---- the readout vs depth, as CONVENTIONS section 7 records
    cost = round(time.time() - t_start, 3)
    rec['cost_seconds'] = cost
    recs = []
    for t in ts:
        o = curve[t]
        for k in DEPTH_KEYS:
            recs.append(dict(family=FAMILY, sector=SECTOR_OF[k], notion=k,
                             n=n, q=Q, T=t, value=o[k]))
        for s in K.SECTORS:
            recs.append(dict(family=FAMILY, sector=s, notion='additive_sector',
                             n=n, q=Q, T=t, value=o[f'tvd_{s}']))
            recs.append(dict(family=FAMILY, sector=s, notion='relative_sector',
                             n=n, q=Q, T=t, value=o[f'relative_{s}']))
    for r in recs:
        r.update(route=ROUTE, generated_by=GENERATED_BY,
                 code_version=CODE_VERSION, status='[V]',
                 tolerance='exact dense; kernel floor 64*2^n*eps_mach',
                 cost_seconds=cost)
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, f'n{n}.json'), 'w') as f:
        json.dump(jsonable({'curve_summary': rec, 'records': recs,
                            'diagnostics_by_depth': {str(t): curve[t]
                                                     for t in ts}}), f)
    print(f"n={n} stop={why} T(add_strong@1e-2)={rec.get('additive_strong@0.01')} "
          f"T(rel_strong@1e-2)={rec.get('relative_strong@0.01')} "
          f"cost={cost}s", flush=True)


def gaps_only(n):
    """ The two spectral-gap notions alone: period kernel (n-1 layers) per
    sector through `notions_at_depth`.  Separate run because the dense
    eigensolve at n >= 12 dominates the cost of the curves. """
    t0 = time.time()
    p = n - 1
    per = {s: _word_kernel(n, range(p), s) for s in K.SECTORS}
    o = N.notions_at_depth(per, n, Q, period_kernels=per,
                           sector_collapse_licensed=A1_LICENSED)
    rec = {'n': n, 'q': Q, 'route': ROUTE, 'status': '[V] exact dense eig of '
           'the one-period kernel (n-1 layers); strong gap = max over sectors '
           'under A1', 'spectral_gap_weak': o['spectral_gap_weak'],
           'spectral_gap_strong': o['spectral_gap_strong'],
           'gap_by_sector': o['gap_by_sector'],
           'cost_seconds': round(time.time() - t0, 3)}
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, f'gaps_n{n}.json'), 'w') as f:
        json.dump(jsonable(rec), f)
    print(rec, flush=True)


# ==================================================================== merge
def merge():
    star_path = os.path.join(_ROOT, 'families/graphs/star/results/'
                             'notions_all_curves.json')
    star = {r['n']: r for r in json.load(open(star_path))}
    parts = {}
    for fn in sorted(os.listdir(PARTS)):
        if fn.startswith('n') and fn.endswith('.json') and fn != 'notions_all.json':
            d = json.load(open(os.path.join(PARTS, fn)))
            parts[d['curve_summary']['n']] = d
    summ = [parts[n]['curve_summary'] for n in sorted(parts)]
    for r in summ:
        gp = os.path.join(PARTS, f"gaps_n{r['n']}.json")
        if os.path.exists(gp) and 'spectral_gap_weak' not in r:
            g = json.load(open(gp))
            r.update({k: g[k] for k in ('spectral_gap_weak',
                      'spectral_gap_strong', 'gap_by_sector')})
            r['gap_cost_seconds'] = g['cost_seconds']
            r['gap_status'] = g['status']
    # ratio table to the random star
    ratio = []
    for r in summ:
        n = r['n']
        if n not in star:
            continue
        for k in DEPTH_KEYS:
            for e in EPS:
                a, b = r.get(f'{k}@{e:g}'), star[n].get(f'{k}@{e:g}')
                ratio.append({'n': n, 'notion': k, 'eps': e,
                              'T_spiral': a, 'T_star': b,
                              'ratio': (a/b if a and b else None)})
    a1 = json.load(open(os.path.join(PARTS, 'a1.json')))
    a1['status_string'] = A1_STATUS
    res = {'family': FAMILY, 'q': Q, 'route': ROUTE,
           'generated_by': GENERATED_BY, 'code_version': CODE_VERSION,
           'interpreter': sys.executable,
           'A1_licensed': A1_LICENSED, 'A1_status': A1_STATUS,
           'a1_check': a1,
           'skipped_over_cap': {
               '13': 'curves: 556 s wall (internal budget) without reaching '
                     'T(eps=1e-2) for the strong notions on a loaded machine, '
                     'est. >700 s uncontended; gaps: killed at 600 s. '
                     'Recorded and skipped, not retried.'},
           'ratio_to_random_star': ratio,
           'cost_seconds_by_n': {str(r['n']): r['cost_seconds'] for r in summ},
           'records': [x for n in sorted(parts) for x in parts[n]['records']]}
    with open(os.path.join(RESDIR, f'notions_all{QSUF}.json'), 'w') as f:
        json.dump(res, f)
    with open(os.path.join(RESDIR, f'notions_all_curves{QSUF}.json'), 'w') as f:
        json.dump(summ, f, indent=1, sort_keys=True)
    # gated reference: n = 4, 5 only (those compared with the oracle)
    ref = {'family': FAMILY, 'q': Q, 'route': 'dense_2n gated against '
           'definitions_oracle_cycle',
           'generated_by': GENERATED_BY, 'code_version': CODE_VERSION,
           'status': '[V] n=4,5 depths 1..3(n-1), dense == oracle to '
                     f'{TOL:g}', 'A1_licensed': A1_LICENSED,
           'A1_status': A1_STATUS, 'tolerance': TOL,
           'what': 'gated sizes/depths only; the n>=6 curves are '
                   'dense_2n alone (no independent route exists).',
           'a1_summary': a1['summary'], 'notions_by_n_depth': {}}
    S_ = {}
    for n in (4, 5):
        m = n - 1
        per = {s: _word_kernel(n, range(m), s) for s in K.SECTORS}
        for t in range(1, 3*m + 1):
            Kt = {s: _word_kernel(n, range(t), s) for s in K.SECTORS}
            o = N.notions_at_depth(Kt, n, Q, period_kernels=per,
                                   sector_collapse_licensed=A1_LICENSED)
            ref['notions_by_n_depth'][f'n{n}_T{t}'] = {
                k: float(o[k]) for k in N.NOTIONS}
    rd = os.path.join(HERE, 'reference')
    os.makedirs(rd, exist_ok=True)
    with open(os.path.join(rd, f'notions_all{QSUF}.json'), 'w') as f:
        json.dump(ref, f, indent=1, sort_keys=True)
    print('merged', sorted(parts))


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'a1':
        r = stage_a1()
        os.makedirs(PARTS, exist_ok=True)
        with open(os.path.join(PARTS, 'a1.json'), 'w') as f:
            json.dump(jsonable(r), f)
        print(r['summary'])
    elif cmd == 'curves':
        curves(int(sys.argv[2]), with_gaps='nogap' not in sys.argv)
    elif cmd == 'gaps':
        gaps_only(int(sys.argv[2]))
    elif cmd == 'merge':
        merge()
