#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Full max over ALL 2n rows for the star, split into row-block tasks for the
campus cluster.  No new method: every row is `phase1.row_curve` (stab_orbit_chain,
exact), unchanged; this file only splits the rows over tasks and merges.

NOTIONS / SECTORS
  strong  : sector 'mixed', Tmax = 2n^2+30n+200, as `strong_reach.py`
            -> relative_strong, additive_strong (= measurable_strong)
            -> results/strong_reach/n{N}_full_q2.json   (same format as strong_reach.py)
  weak    : sector 'same',  Tmax = 20n+40, as `phase1.py`
            -> relative_weak, additive_weak (= measurable_weak), anticoncentration
            -> results/weak_reach/n{N}_full_q2.json     (one phase1.json-style record)
  Both: max_over = 'full', h_set = 'all'.  No time cap is applied (phase1.row_curve
  has none; `cap.capped` lives only in phase1.main).

USAGE
  job:   cluster_reach.py task  {strong|weak} N H0 H1 [q]     rows h in [H0,H1), both cb
         -> results/cluster_blocks/{kind}_n{N}_h{H0}-{H1}_q{q}.npz (+ .json meta)
  merge: cluster_reach.py merge {strong|weak} N [q]           needs blocks covering 0..N-1
  plan:  cluster_reach.py plan  {strong|weak} N TARGET_SECONDS  prints H0 H1 blocks
         (cost model: sum over rows 2(h+1)(n-h) * Tmax; 5e7 state-updates/s)
Per block we keep, at each depth, the top-2 of pair and of tvd over its rows (value,
label) and the top-1 of diag; the merge takes the global top-2 from the union, which
is exactly what `phase1.family_curve` computes (tie order may differ among exact ties).
"""
import glob
import json
import os
import resource
import socket
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.star import phase1                            # noqa: E402
from families.graphs.star import additive_strong as AS             # noqa: E402
from families.graphs.star import strong_reach as SR                # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
EPS = (1e-1, 1e-2, 1e-3)
RATE = 5e7


def setup(kind, n):
    if kind == 'strong':
        return 'mixed', int(2.0*n*n + 30*n + 200)
    return 'same', int(np.ceil(20*n)) + 40


def h_cost(kind, n, h):
    return 2*2*(h + 1)*(n - h)*setup(kind, n)[1]/RATE


def plan(kind, n, target):
    blocks, h0, acc = [], 0, 0.0
    for h in range(n):
        c = h_cost(kind, n, h)
        if acc + c > target and h > h0:
            blocks.append((h0, h)); h0, acc = h, 0.0
        acc += c
    blocks.append((h0, n))
    return blocks


def block_path(kind, n, h0, h1, q):
    d = os.path.join(HERE, 'results', 'cluster_blocks')
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, f'{kind}_n{n}_h{h0}-{h1}_q{q}')


def task(kind, n, h0, h1, q):
    t0 = time.time()
    sector, Tmax = setup(kind, n)
    depths = range(1, Tmax + 1)
    labels, P, D, V = [], [], [], []
    for cb in (0, 1):
        for h in range(h0, h1):
            r = phase1.row_curve(n, q, sector, cb, h, depths)
            ts = list(depths)
            P.append([r[t][0] for t in ts]); D.append([r[t][1] for t in ts])
            V.append([r[t][2] for t in ts]); labels.append(cb*n + h)
    P, D, V = np.array(P), np.array(D), np.array(V)
    labels = np.array(labels)

    def top2(A):
        o = np.argsort(-A, axis=0, kind='stable')
        i1 = o[0]; i2 = o[1] if A.shape[0] > 1 else o[0]
        cols = np.arange(A.shape[1])
        return (A[i1, cols], labels[i1], A[i2, cols] if A.shape[0] > 1 else
                np.full(A.shape[1], -np.inf), labels[i2] if A.shape[0] > 1
                else np.full(A.shape[1], -1))
    out = {}
    for name, A in (('pair', P), ('tvd', V)):
        v1, l1, v2, l2 = top2(A)
        out.update({f'{name}_v1': v1, f'{name}_l1': l1,
                    f'{name}_v2': v2, f'{name}_l2': l2})
    i = np.argmax(D, axis=0); cols = np.arange(D.shape[1])
    out.update(diag_v1=D[i, cols], diag_l1=labels[i])
    if h0 == 0:                                  # row (cb=0, h=0)
        out['anticonc'] = D[0]
    meta = dict(kind=kind, n=n, q=q, h0=h0, h1=h1, sector=sector, Tmax=Tmax,
                route='stab_orbit_chain', label='exact',
                generated_by='families/graphs/star/cluster_reach.py',
                seconds=round(time.time() - t0, 2), host=socket.gethostname(),
                maxrss_MB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6
                if sys.platform == 'darwin' else
                resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e3,
                slurm_job=os.environ.get('SLURM_JOB_ID'),
                slurm_cpus=os.environ.get('SLURM_CPUS_PER_TASK'))
    p = block_path(kind, n, h0, h1, q)
    np.savez(p + '.npz', **out)
    json.dump(meta, open(p + '.json', 'w'), indent=1)
    print(json.dumps(meta))


def load_blocks(kind, n, q):
    metas = []
    for f in sorted(glob.glob(os.path.join(
            HERE, 'results', 'cluster_blocks', f'{kind}_n{n}_h*_q{q}.json'))):
        metas.append(json.load(open(f)))
    metas.sort(key=lambda m: m['h0'])
    cover = [h for m in metas for h in range(m['h0'], m['h1'])]
    assert cover == list(range(n)), f'blocks do not tile 0..{n-1}: {cover[:5]}..'
    data = [np.load(block_path(kind, n, m['h0'], m['h1'], q) + '.npz')
            for m in metas]
    return metas, data


def global_top2(data, name):
    V = np.concatenate([np.stack([d[f'{name}_v1'], d[f'{name}_v2']]) for d in data])
    L = np.concatenate([np.stack([d[f'{name}_l1'], d[f'{name}_l2']]) for d in data])
    o = np.argsort(-V, axis=0, kind='stable')
    c = np.arange(V.shape[1])
    return V[o[0], c], L[o[0], c], V[o[1], c], L[o[1], c]


def lab(n, l):
    return [int(l)//n, int(l) % n]


def merge(kind, n, q):
    metas, data = load_blocks(kind, n, q)
    sector, Tmax = setup(kind, n)
    assert all(m['Tmax'] == Tmax for m in metas)
    depths = range(1, Tmax + 1)
    pv, pl, pv2, pl2 = global_top2(data, 'pair')
    tv, tl, tv2, tl2 = global_top2(data, 'tvd')
    dv = np.max([d['diag_v1'] for d in data], axis=0)
    prov = dict(route='stab_orbit_chain', label='exact',
                max_over='full', h_set='all', sector=sector, n=n, q=q, Tmax=Tmax,
                generated_by='families/graphs/star/cluster_reach.py',
                mode='full',
                seconds=round(sum(m['seconds'] for m in metas), 2),
                seconds_note='sum of per-task wall seconds (CPU-time total); '
                             'longest task %.1f s' % max(m['seconds'] for m in metas),
                n_tasks=len(metas), hosts=sorted({m['host'] for m in metas}),
                maxrss_MB_max=max(m['maxrss_MB'] for m in metas))
    pair = {t: pv[t-1] for t in depths}
    add = {t: 2.0*tv[t-1] for t in depths}
    at = lambda t, a, b: (b[t-1]/a[t-1]) if a[t-1] > 0 else None   # noqa: E731
    rec = dict(prov)
    if kind == 'strong':
        Q, p, home = AS._row(n, q, 1, n - 2)
        lam1 = float(AS._top_spectrum(Q, p, k=3)[1])
        rec['lam1_bstar'] = lam1
        for e in EPS:
            Tr = phase1.depth_to_reach({t: {'v': pair[t]} for t in depths}, 'v', e)
            Ta = phase1.depth_to_reach({t: {'v': add[t]} for t in depths}, 'v', e)
            rec[f'relative_strong@{e:g}'] = Tr
            rec[f'additive_strong@{e:g}'] = Ta
            if Tr is not None:
                rec[f'rel_pred@{e:g}'] = float(SR.rel_pred(n, q, e))
                rec[f'rel_ratio@{e:g}'] = Tr/rec[f'rel_pred@{e:g}']
            if Ta is not None:
                f = AS.T_form(n, q, e, lam1=lam1)
                rec[f'add_form@{e:g}'] = f
                rec[f'add_form_over_exact@{e:g}'] = f/Ta
            for T, tag, L1, a, b in ((Tr, 'relative', pl, pv, pv2),
                                     (Ta, 'additive', tl, tv, tv2)):
                if T is None:
                    continue
                tk = int(round(T))
                rec[f'argmax_{tag}@{e:g}'] = lab(n, L1[tk-1])
                rec[f'runner_up_ratio_{tag}@{e:g}'] = at(tk, a, b)
    else:
        anti = data[0]['anticonc']
        rec['h_values'] = list(range(n))
        curves = {t: {'relative_weak': pair[t], 'additive_weak': add[t],
                      'anticoncentration': float(anti[t-1])} for t in depths}
        for e in EPS:
            for key in ('relative_weak', 'anticoncentration', 'additive_weak'):
                rec[f'{key}@{e:g}'] = phase1.depth_to_reach(curves, key, e)
            for key, tag, L1, a, b, L2 in (
                    ('relative_weak', 'pair', pl, pv, pv2, pl2),
                    ('additive_weak', 'additive', tl, tv, tv2, tl2)):
                tr = rec[f'{key}@{e:g}']
                if tr is None:
                    continue
                tk = int(round(tr))
                rec[f'argmax_{tag}@{e:g}'] = lab(n, L1[tk-1])
                rec[f'runner_up_{tag}@{e:g}'] = lab(n, L2[tk-1])
                rec[f'runner_up_ratio_{tag}@{e:g}'] = at(tk, a, b)
                rec[f'read_at_depth_{tag}@{e:g}'] = tk
        tref = rec['relative_weak@0.01']
        if tref is not None:
            tk = int(round(tref))
            rec['argmax_pair'] = lab(n, pl[tk-1])
            rec['collapse_ratio'] = float(pv[tk-1]/dv[tk-1]) if dv[tk-1] > 0 else None
    sub = 'strong_reach' if kind == 'strong' else 'weak_reach'
    d = os.environ.get('CR_OUT') or os.path.join(HERE, 'results', sub)
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, f'n{n}_full_q{q}.json')
    json.dump(rec, open(path, 'w'), indent=1, sort_keys=True, default=float)
    print('->', path)
    print(json.dumps({k: v for k, v in rec.items() if '@' in k and
                      not k.startswith(('argmax', 'runner', 'add_form', 'rel_pred'))},
                     default=float))


if __name__ == '__main__':
    a = sys.argv
    if a[1] == 'task':
        task(a[2], int(a[3]), int(a[4]), int(a[5]), int(a[6]) if len(a) > 6 else 2)
    elif a[1] == 'merge':
        merge(a[2], int(a[3]), int(a[4]) if len(a) > 4 else 2)
    elif a[1] == 'plan':
        for b in plan(a[2], int(a[3]), float(a[4])):
            print(*b)
    else:
        raise SystemExit(__doc__)
