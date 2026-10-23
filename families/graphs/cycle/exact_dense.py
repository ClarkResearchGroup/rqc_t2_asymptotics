#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact dense 2^n single-row propagation for graphs/{cycle,path,prism,hypercube}, built for
long cluster runs (multithreaded, checkpointed).  One invocation = one
(family, n, sector, row).  Exact: no truncation, no Krylov, float64.

Same route as hypercube/exact_addstrong.py and path/exact_addstrong_check.py
(w_0 = delta_b - pi, w_{t+1} = layer(w_t), w -= sum(w)*pi each step), but the
layer is applied with shared.kernels_numba's parallel rank-2 kernel on two
preallocated buffers and the per-depth readouts are fused numba reductions.

Per-depth readouts of the one propagated row (all exact functionals of w_T):
  L1    sum_a |w_T(a)| over live a         (= 2 TVD; additive / measurable)
  rel   max_a |w_T(a)| / pi(a) over live a (single-row relative error)
  diag  |w_T(b)| / pi(b)                   (anticoncentration when b = 0, same)

Rows:  probe  b=(1<<n)-2 (cycle, prism, hypercube; the earlier fixed probe)
       end / middle  single-zero label at site 0 / n//2 (path)
       zero   b = 0 (anticoncentration, relative_weak; same sector)

Checkpoint: w and the curves are saved to --ckpt every --ckpt-every seconds
(only if n >= --ckpt-min-n) and on exit at --tlimit; a re-run with the same
arguments resumes.  Exit code 3 = checkpointed, needs another run.
"""

import argparse
import json
import os
import socket
import sys
import time

if __name__ == '__main__':
    # must be set before shared.kernels is imported
    os.environ.setdefault('RQC_USE_NUMBA', '1')
    os.environ.setdefault('RQC_NUMBA_THREADS',
                          os.environ.get('NUMBA_NUM_THREADS', '1'))

import numpy as np
from numba import njit, prange

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                         # noqa: E402
from shared import kernels_numba as KN                  # noqa: E402
from shared import registry as R                        # noqa: E402
from shared import solvers as SV                        # noqa: E402

Q = 2


@njit(parallel=True, cache=True)
def _total(w):
    s = 0.0
    for i in prange(w.shape[0]):
        s += w[i]
    return s


@njit(parallel=True, cache=True)
def _reproject(w, pi, s):
    l1 = 0.0
    rel = 0.0
    for i in prange(w.shape[0]):
        p = pi[i]
        if p > 0.0:
            v = w[i] - s * p
            w[i] = v
            a = abs(v)
            l1 += a
            rel = max(rel, a / p)
    return l1, rel


@njit(parallel=True, cache=True)
def _init(w, pi):
    for i in prange(w.shape[0]):
        w[i] = -pi[i]


def single_zero_label(n, site):
    return (1 << n) - 1 - (1 << (n - 1 - site))


def pick_row(n, sector, row):
    if row == 'probe':
        return (1 << n) - 2
    if row == 'end':
        return single_zero_label(n, 0)
    if row == 'middle':
        return single_zero_label(n, n // 2)
    if row == 'zero':
        return 0
    raise ValueError(row)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--family', required=True, choices=('cycle', 'path', 'prism', 'hypercube'))
    ap.add_argument('--n', type=int, required=True)
    ap.add_argument('--sector', required=True, choices=('same', 'mixed'))
    ap.add_argument('--row', required=True,
                    choices=('probe', 'end', 'middle', 'zero'))
    ap.add_argument('--outdir', default=os.path.join(
        _ROOT, 'results', 'exact_weekend_2026-10-16'))
    ap.add_argument('--ckpt', default='/scratch/dbelkin2/rqc_ckpt')
    ap.add_argument('--ckpt-min-n', type=int, default=22)
    ap.add_argument('--ckpt-every', type=float, default=1500.0)
    ap.add_argument('--tlimit', type=float, default=13200.0,
                    help='checkpoint and exit(3) after this many seconds')
    ap.add_argument('--stop-l1', type=float, default=1e-4)
    ap.add_argument('--stop-rel', type=float, default=3e-4,
                    help='for row=zero: stop when rel and diag are below this')
    ap.add_argument('--also-rel', type=float, default=None,
                    help='other rows: also require rel < this before stopping')
    ap.add_argument('--tmax', type=int, default=20000)
    a = ap.parse_args()
    n, sector, q = a.n, a.sector, Q
    tag = f'{a.family}_{a.row}_{sector}_n{n}'
    os.makedirs(a.outdir, exist_ok=True)
    outp = os.path.join(a.outdir, tag + '.json')
    if os.path.exists(outp):
        print(f'{outp} exists; nothing to do')
        return 0
    use_ckpt = n >= a.ckpt_min_n
    ckp = os.path.join(a.ckpt, tag + '.npz')

    t_start = time.perf_counter()
    cell = R.translate(a.family)
    mod = R.load(cell)
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    spec = mod.layers(n)
    assert SV.spec_sites(spec, kind) == n
    assert kind == 'layer'

    b = pick_row(n, sector, a.row)
    if sector == 'same':
        pi = K.stationary(n, q, 'same', bin(b).count('1') & 1)
    else:
        pi = K.stationary(n, q, 'mixed')
        if pi[b] <= 0:
            b = (1 << n) - 1
    assert pi[b] > 0, f'row b={b} not live'
    N = 1 << n
    shape = (2,) * n
    par = int(os.environ.get('RQC_NUMBA_THREADS', '1')) > 1

    w = np.empty(N)
    buf = np.empty(N)
    T, L1, REL, DIAG = [], [], [], []
    wall_prev = 0.0
    if use_ckpt and os.path.exists(ckp):
        z = np.load(ckp)
        w[:] = z['w']
        T, L1, REL, DIAG = (list(z[k]) for k in ('T', 'L1', 'REL', 'DIAG'))
        wall_prev = float(z['wall'])
        assert int(z['b']) == b
        print(f'resumed {tag} at t={int(T[-1])} wall_prev={wall_prev:.0f}s')
        del z
    else:
        _init(w, pi)
        w[b] += 1.0

    def save():
        os.makedirs(a.ckpt, exist_ok=True)
        tmp = ckp + '.tmp.npz'
        np.savez(tmp, w=w, T=T, L1=L1, REL=REL, DIAG=DIAG, b=b,
                 wall=wall_prev + time.perf_counter() - t_start)
        os.replace(tmp, ckp)

    is_zero = a.row == 'zero'
    t = int(T[-1]) if T else 0
    t_last_ck = time.perf_counter()
    finished = False
    while t < a.tmax:
        t += 1
        out = buf.reshape(shape)
        KN.apply_layer_numba(w.reshape(shape), spec, q, sector, out=out,
                             parallel=par)
        w, buf = buf, w
        s = _total(w)
        l1, rel = _reproject(w, pi, s)
        T.append(t)
        L1.append(l1)
        REL.append(rel)
        DIAG.append(abs(w[b]) / pi[b])
        if is_zero:
            if rel < a.stop_rel and DIAG[-1] < a.stop_rel:
                finished = True
                break
        elif l1 < a.stop_l1 and (a.also_rel is None or rel < a.also_rel):
            finished = True
            break
        now = time.perf_counter()
        if use_ckpt and now - t_last_ck > a.ckpt_every:
            save()
            t_last_ck = now
        if now - t_start > a.tlimit:
            if use_ckpt:
                save()
                print(f'CHECKPOINTED {tag} at t={t}')
                return 3
    wall = wall_prev + time.perf_counter() - t_start
    T = np.array(T, float)
    L1 = np.array(L1)
    REL = np.array(REL)
    DIAG = np.array(DIAG)

    def reach(E, tg):
        return SV.depth_to_reach(T, E, tg) if E[-1] < tg else None

    rec = dict(
        family=a.family, n=n, sector=sector, row=a.row, b=format(b, f'0{n}b'),
        notions=('anticoncentration (diag), relative_weak (rel), additive/'
                 'measurable_strong or _weak (L1) of this single row'),
        route='dense_2n_deviation_numba_parallel', exact=True,
        exact_label='exact dense 2^n propagation of one row; no truncation',
        dtype='float64', q=q, threads=int(os.environ.get('RQC_NUMBA_THREADS', '1')),
        # F-hc-2: ru_maxrss is bytes on Darwin, KiB on Linux (both -> MiB)
        wall_s=wall, peak_mem_MB=__import__('resource').getrusage(
            __import__('resource').RUSAGE_SELF).ru_maxrss
        / (1048576.0 if sys.platform == 'darwin' else 1024.0),
        host=socket.gethostname(), slurm_job=os.environ.get('SLURM_JOB_ID'),
        reached_stop=finished, T_final=int(T[-1]),
        # F-hc-2: the stop settings this run used (which of the two stop rules
        # applied is set by row: 'zero' uses stop_rel; others stop_l1/also_rel)
        stop_l1=a.stop_l1, stop_rel=a.stop_rel, also_rel=a.also_rel,
        tmax=a.tmax,
        eps_unit='L1 = sum_a|w_T(a)| = 2*TVD; rel = max_a |w_T|/pi; '
                 'diag = |w_T(b)|/pi(b)',
        T_reach_L1={str(tg): reach(L1, tg) for tg in (1e-1, 1e-2, 1e-3)},
        T_reach_rel={str(tg): reach(REL, tg) for tg in (1e-1, 1e-2, 1e-3)},
        T_reach_diag={str(tg): reach(DIAG, tg) for tg in (1e-1, 1e-2, 1e-3)},
        T_reach_0_001=reach(L1, 1e-3),
        eps_final=float(L1[-1]),
        curve=dict(T=T.astype(int).tolist(), L1=L1.tolist(),
                   rel=REL.tolist(), diag=DIAG.tolist()))
    with open(outp + '.tmp', 'w') as f:
        json.dump(rec, f)
    os.replace(outp + '.tmp', outp)
    if use_ckpt and os.path.exists(ckp):
        os.remove(ckp)
    print(f'{tag}: T_reach_L1(1e-3)={rec["T_reach_0_001"]} '
          f'wall={wall:.1f}s mem={rec["peak_mem_MB"]:.0f}MB host={rec["host"]}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
