#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
PATTERN S3 for spiral_staircase: which label attains each max-over-labels notion.

Every row is propagated EXACTLY as a single row in the helix picture
(row_exact.RowState), so all 2^n labels are available far beyond the dense
reach.  Per row, per depth: L1 (= 2 TVD, additive error of the row) and REL
(max over columns of |w|/pi, relative error of the row), in sector 'same'
(weak notions and one of the strong maxes) and 'mixed' (the other).  Notions:

    relative_weak    = max over same-sector rows of REL
    additive_weak    = max over same-sector rows of L1   (= measurable_weak up to a monotone map)
    additive_strong  = max over both sectors, rows of L1 (= measurable_strong)
    relative_strong  = max over both sectors, rows of REL (a max over (row, column) pairs)
    anticoncentration: single entry, label 0 (no max)

For each notion and eps the WINNER is read at t* = first integer depth where the
max curve is <= eps: winner = argmax row at t*; TIES = rows within 1e-9
(relative) of the max; RUNNER-UP RATIO = best value among non-tied rows / max.
`period_winners` lists the winners at the n-1 depths t*..t*+n-2 (the schedule
has period n-1).  Column of a relative winner: Hamming weight and string of the
argmax column at t*, mapped from the helix output order back to the spiral
output order by undoing the site swaps of `ensemble.helix_site_swaps`.

Row sets (CLI `rows`):
    all        every label, both sectors (mixed minus the all-ones identity)   exact max
    contender  Hamming weight <= 2, weight >= n-2, plus --extra labels, plus
               --nrand random mid-weight labels (sanity).  The leaf rotations of
               these labels are already members (rotation acts on leaves, weight
               <= 2 and >= n-2 sets are rotation-closed), so listing them
               separately would add nothing.                                    max over the contender set only

    python labels_s3.py rows --q 3 --n 10 --set all --workers 16
    python labels_s3.py analyze --q 3 --n 10 --set all
    python labels_s3.py merge
"""
import argparse
import glob
import json
import multiprocessing as mp
import os
import sys
import time

os.environ.setdefault('NUMBA_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('RQC_USE_NUMBA', '1')

import numpy as np                                                  # noqa: E402

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.spiral_staircase import row_exact as R                # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
PARTS = os.path.join(HERE, 'results', 'labels_s3_parts')
EPS = (1e-1, 1e-2, 1e-3)
TIE = 1e-9
NOTIONS = {  # notion -> (sectors, curve)
    'relative_weak': (('same',), 'REL'),
    'additive_weak': (('same',), 'L1'),
    'additive_strong': (('same', 'mixed'), 'L1'),
    'relative_strong': (('same', 'mixed'), 'REL'),
}


def bits(n, lab):
    s = format(int(lab), f'0{n}b')
    return s[0] + '|' + s[1:]


def hw(x):
    return bin(int(x)).count('1')


def cls(n, lab, sector, extra):
    if lab in extra:
        return 'extra'
    w = hw(lab)
    return f'w{w}' if (w <= 2 or w >= n - 2) else 'rand'


# ------------------------------------------------------------------ rows
def row_list(n, kind, extra=(), nrand=0, seed=1):
    N = 1 << n
    if kind == 'all':
        labs = set(range(N))
    else:
        labs = {l for l in range(N) if hw(l) <= 2 or hw(l) >= n - 2} if n <= 22 else None
        for x in extra:
            x = int(x)
            hub, leaves = x >> (n - 1), x & ((1 << (n - 1)) - 1)
            for r in range(n - 1):
                rot = ((leaves << r) | (leaves >> (n - 1 - r))) & ((1 << (n - 1)) - 1)
                labs.add((hub << (n - 1)) | rot)
        rng = np.random.default_rng(seed)
        while nrand > 0:
            l = int(rng.integers(N))
            if 3 <= hw(l) <= n - 3 and l not in labs:
                labs.add(l)
                nrand -= 1
    out = [('same', l) for l in sorted(labs)]
    out += [('mixed', l) for l in sorted(labs) if l != N - 1]
    return out


def _work(args):
    q, n, items, stop, tmax = args
    res = []
    for sector, lab in items:
        st = R.RowState(n, None, q, label=lab, sector=sector)
        while st.t < tmax:
            st.step()
            if st.L1[-1] < stop and st.REL[-1] < stop:
                break
        res.append((sector, lab, np.array(st.L1), np.array(st.REL)))
    return res


def run_rows(q, n, kind, workers, tlimit, extra, nrand, chunk, stop=1e-4, tmax=6000):
    d = os.path.join(PARTS, f'q{q}_n{n}_{kind}')
    os.makedirs(d, exist_ok=True)
    rows = row_list(n, kind, extra, nrand)
    if chunk <= 0:
        chunk = max(1, min(256, len(rows) // (4 * workers) or 1))
    chunks = [rows[i:i + chunk] for i in range(0, len(rows), chunk)]
    todo = [i for i in range(len(chunks)) if not os.path.exists(os.path.join(d, f'c{i}.npz'))]
    print(f'q={q} n={n} {kind}: {len(rows)} rows, {len(chunks)} chunks, {len(todo)} to do', flush=True)
    t0 = time.perf_counter()
    pool = mp.Pool(workers)
    pend = {}
    it = iter(todo)
    submitting = True
    done_n = 0
    while True:
        while submitting and len(pend) < 2 * workers:
            if time.perf_counter() - t0 > tlimit:
                submitting = False
                break
            try:
                i = next(it)
            except StopIteration:
                submitting = False
                break
            pend[i] = pool.apply_async(_work, ((q, n, chunks[i], stop, tmax),))
        if not pend:
            break
        for i in list(pend):
            if pend[i].ready():
                res = pend.pop(i).get()
                lens = np.array([len(r[2]) for r in res])
                np.savez(os.path.join(d, f'c{i}.npz'),
                         sector=np.array([0 if r[0] == 'same' else 1 for r in res], np.int8),
                         label=np.array([r[1] for r in res], np.int64), lens=lens,
                         L1=np.concatenate([r[2] for r in res]),
                         REL=np.concatenate([r[3] for r in res]))
                done_n += 1
        time.sleep(0.05)
    pool.close()
    pool.join()
    left = [i for i in range(len(chunks)) if not os.path.exists(os.path.join(d, f'c{i}.npz'))]
    print(f'wall {time.perf_counter() - t0:.0f}s; chunks left {len(left)}', flush=True)
    return 3 if left else 0


# ------------------------------------------------------------------ analysis
def load(q, n, kind, tcap=1500):
    """ curves of every row as (rows x tcap) matrices, each row padded with its
    last value.  Depths beyond tcap are dropped (memory: the uncapped matrix is
    rows x 6000 doubles and was OOM-killed at n = 16). """
    d = os.path.join(PARTS, f'q{q}_n{n}_{kind}')
    files = sorted(glob.glob(os.path.join(d, 'c*.npz')))
    S, Lb = [], []
    meta = []
    for f in files:
        z = np.load(f)
        S += ['same' if x == 0 else 'mixed' for x in z['sector']]
        Lb += [int(x) for x in z['label']]
        meta.append(f)
    nrows = len(S)
    V1 = np.empty((nrows, tcap))
    VR = np.empty((nrows, tcap))
    r = 0
    longest = 0
    for f in meta:
        z = np.load(f)
        off = np.concatenate([[0], np.cumsum(z['lens'])])
        for k in range(len(z['lens'])):
            a, b = off[k], off[k + 1]
            m = min(b - a, tcap)
            longest = max(longest, int(b - a))
            for M, key in ((V1, 'L1'), (VR, 'REL')):
                M[r, :m] = z[key][a:a + m]
                M[r, m:] = M[r, m - 1]
            r += 1
    return np.array(S), np.array(Lb), {'L1': V1, 'REL': VR}, longest


def helix_to_spiral_col(n, a, t):
    """ helix-order output label `a` at depth t -> spiral order: undo the site
    swaps (k-1,k), k = 1..t-1 mod n (applied in order spiral -> helix). """
    bitsv = [(a >> (n - 1 - s)) & 1 for s in range(n)]
    for i, j in reversed([((k - 1) % n, k % n) for k in range(1, t)]):
        bitsv[i], bitsv[j] = bitsv[j], bitsv[i]
    return sum(b << (n - 1 - s) for s, b in enumerate(bitsv))


def winner_col(q, n, sector, lab, t):
    st = R.RowState(n, None, q, label=lab, sector=sector)
    for _ in range(t):
        st.step()
    a = st.argrel_col()
    # same-sector label parity / mixed: report the column in spiral order
    s = helix_to_spiral_col(n, a, t)
    return dict(col_weight=hw(s), col=bits(n, s), col_helix=bits(n, a),
                row_weight=hw(lab), col_equals_row=(s == lab))


def analyze(q, n, kind, extra=(), cols=True, tcap=1500):
    S, Lb, V, longest = load(q, n, kind, tcap)
    Tm = V['L1'].shape[1]
    cl = np.array([cls(n, int(l), s, set(int(x) for x in extra)) for s, l in zip(S, Lb)])
    out = dict(q=q, n=n, rowset=kind, nrows=int(len(S)), Tmax=Tm, longest_row_depth=longest, tcap=tcap,
               status=('[V] exact max over all labels (single-row helix propagation, float64)'
                       if kind == 'all' else
                       '[V] exact rows, max over the CONTENDER SET only (not the full max)'))
    for notion, (secs, key) in NOTIONS.items():
        m = np.isin(S, secs)
        idx = np.flatnonzero(m)
        W = V[key][idx]                       # rows x T
        M = W.max(axis=0)
        rec = {}
        for eps in EPS:
            ok = np.flatnonzero(M <= eps)
            if ok.size == 0:
                rec[f'{eps:g}'] = None
                continue
            ts = int(ok[0])                    # index; depth = ts + 1
            col = W[:, ts]
            top = col.max()
            tied = np.flatnonzero(col >= top * (1 - TIE))
            rest = np.setdiff1d(np.arange(len(col)), tied)
            ru = float(col[rest].max() / top) if rest.size else None
            win = idx[int(tied[0])]
            by_cls = {c: float(col[cl[idx] == c].max() / top) for c in sorted(set(cl[idx]))}
            pw = []
            for k in range(ts, min(ts + n - 1, Tm)):
                c2 = W[:, k]
                tw = np.flatnonzero(c2 >= c2.max() * (1 - TIE))
                pw.append(dict(T=k + 1, winner=f'{S[idx[tw[0]]]}:{bits(n, Lb[idx[tw[0]]])}',
                               ties=int(len(tw))))
            r = dict(T_star=ts + 1, value=float(top), winner_sector=str(S[win]),
                     winner=bits(n, Lb[win]), winner_hw=hw(Lb[win]), winner_class=str(cl[win]),
                     ties=int(len(tied)),
                     tied_sample=[f'{S[idx[i]]}:{bits(n, Lb[idx[i]])}' for i in tied[:6]],
                     runner_up_ratio=ru, best_by_class_ratio=by_cls, period_winners=pw)
            if key == 'REL' and cols and eps == 1e-3:
                r['column'] = winner_col(q, n, str(S[win]), int(Lb[win]), ts + 1)
            rec[f'{eps:g}'] = r
        out[notion] = rec
    # anticoncentration: diag at label 0, same sector (single entry)
    return out


# ------------------------------------------------------------------ merge
def merge():
    res = []
    for f in sorted(glob.glob(os.path.join(PARTS, '*_analysis.json'))):
        res.append(json.load(open(f)))
    path = os.path.join(HERE, 'results', 'labels_s3.json')
    json.dump(dict(family='spiral_staircase', generated_by='families/spiral_staircase/labels_s3.py',
                   code_version=1, route='helix_single_row_exact (every row exact)',
                   records=res), open(path, 'w'), indent=1)
    print('wrote', path, len(res))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=('rows', 'analyze', 'merge'))
    ap.add_argument('--q', type=int, default=3)
    ap.add_argument('--n', type=int)
    ap.add_argument('--set', default='all', dest='kind', choices=('all', 'contender'))
    ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--tlimit', type=float, default=500.0)
    ap.add_argument('--extra', default='', help='comma-separated label bit strings (hub first, no |)')
    ap.add_argument('--nrand', type=int, default=0)
    ap.add_argument('--chunk', type=int, default=0)
    a = ap.parse_args()
    extra = [int(x.replace('|', ''), 2) for x in a.extra.split(',') if x]
    if a.cmd == 'rows':
        return run_rows(a.q, a.n, a.kind, a.workers, a.tlimit, extra, a.nrand, a.chunk)
    if a.cmd == 'analyze':
        r = analyze(a.q, a.n, a.kind, extra)
        p = os.path.join(PARTS, f'q{a.q}_n{a.n}_{a.kind}_analysis.json')
        json.dump(r, open(p, 'w'), indent=1)
        for nt in NOTIONS:
            for e in EPS:
                x = r[nt][f'{e:g}']
                if x:
                    print(f"{nt:16s} eps={e:g} T*={x['T_star']:4d} win={x['winner_sector']}:{x['winner']} "
                          f"ties={x['ties']} runner={x['runner_up_ratio']}")
        return 0
    return merge()


if __name__ == '__main__':
    raise SystemExit(main())
