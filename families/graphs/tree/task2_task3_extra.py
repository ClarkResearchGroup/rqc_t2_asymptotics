#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Task 2 (same-sign all-zero-row readouts, n=11..31 q=2 + n=7,11,15,23,31
q=3,4) and task 3 (relative_strong beyond n=10, lumped single_zero-row
orbit-max relative readout at the argmax site) for `graphs/tree`.

Reuses families/graphs/tree/shape_lumped.py directly (same primitives as
notions_run.py's lumped_extra_curve, extended with: late-depth decay rate,
and identification of the argmax orbit -- is it the query's own orbit or a
different one).  Writes two checkpointed JSON files under results/notions/;
safe to run alongside notions_run.py's own background job since it only
reads shape_lumped_merged.json and writes new output files.
"""
import json
import os
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                                     # noqa: E402
from families.graphs.tree import shape_lumped as SL                 # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.join(HERE, 'results', 'notions')
os.makedirs(OUTDIR, exist_ok=True)
RUN_CAP_S = 560.0
EPS_LIST = (1e-1, 1e-2, 1e-3)


def _log_interp(depths, vals, eps):
    d = np.asarray(depths, float)
    v = np.abs(np.asarray(vals, float))
    below = v <= eps
    idx = np.flatnonzero(below)
    if idx.size == 0:
        return None
    i = int(idx[0])
    if i == 0:
        return float(d[0])
    lo, hi = v[i - 1], v[i]
    if lo <= 0.0 or hi <= 0.0 or lo <= hi:
        return float(d[i])
    f = (np.log(lo) - np.log(eps))/(np.log(lo) - np.log(hi))
    return float(d[i - 1] + f*(d[i] - d[i - 1]))


def _decay_rate(Ts, vals, tail_frac=0.3):
    """ Late-depth exponential decay rate: fit ln|v| ~ -rate*T over the
    last tail_frac of the (non-zero, finite) trace by least squares. """
    v = np.asarray(vals, float)
    T = np.asarray(Ts, float)
    mask = v > 0
    v, T = v[mask], T[mask]
    if v.size < 5:
        return None
    k = max(5, int(len(v)*tail_frac))
    lv, lt = np.log(v[-k:]), T[-k:]
    A = np.vstack([lt, np.ones_like(lt)]).T
    slope, _ = np.linalg.lstsq(A, lv, rcond=None)[0]
    return float(-slope)


# ---------------------------------------------------------- task 2 driver
def same_sign_curve(n, sector, d=2, q=2, tmax=None, stop=1e-9, budget=None):
    """ query='all_zero' lumped propagation; three same-sign readouts
    (additive_weak, anticoncentration, relative_weak) tracked per depth,
    PLUS late-depth decay rate and the argmax orbit for relative_weak
    (its own query orbit, or a different one). """
    F = SL.build(n, sector, None, d=d, q=q, cap=SL.SHAPE_CAP, verbose=False,
                query='all_zero')
    SL.alloc_buffers(F, np.float64)
    kern = K.edge_kernel(q, sector)
    pim = SL.pi_mass(F, np.float64)
    qidx = SL.index_of(F, F.query_mask)
    pi_q = float(pim[qidx])
    live = pim > 0
    u = np.empty_like(pim)
    np.multiply(pim, -1.0, out=u)
    u[qidx] += 1.0
    out = np.empty_like(u)
    scale = 1.0/(n - 1)
    if tmax is None:
        tmax = int(8.0*n*n + 200)
    ratio = np.empty_like(pim)
    Ts = [0]
    add_e = [float(np.abs(u).sum())]
    anti = [float(u[qidx])/pi_q]
    np.divide(np.abs(u), pim, out=ratio, where=live)
    ratio[~live] = -1.0
    rel = [float(ratio.max())]
    argmax_flat = [int(np.argmax(ratio))]
    t0 = time.perf_counter()
    T = 0
    timed_out = False
    while T < tmax:
        T += 1
        SL.apply_layer(F, u, out, kern)
        out *= scale
        u, out = out, u
        Ts.append(T)
        add_e.append(float(np.abs(u).sum()))
        anti.append(float(u[qidx])/pi_q)
        np.divide(np.abs(u), pim, out=ratio, where=live)
        ratio[~live] = -1.0
        rel.append(float(ratio.max()))
        argmax_flat.append(int(np.argmax(ratio)))
        if add_e[-1] < stop and abs(anti[-1]) < stop and rel[-1] < stop:
            break
        if budget is not None and (time.perf_counter() - t0) > budget:
            timed_out = True
            break
    wall = time.perf_counter() - t0
    # argmax orbit at the depth where relative_weak crosses 1e-3 (or, absent
    # a crossing, at the final depth) -- is it the query's own all-zero
    # orbit, or a different orbit?
    Tr3 = _log_interp(Ts, rel, 1e-3)
    probe_i = (len(Ts) - 1 if Tr3 is None
              else min(range(len(Ts)), key=lambda i: abs(Ts[i] - Tr3)))
    argmax_unravel = np.unravel_index(argmax_flat[probe_i], ratio.shape)
    is_query_orbit = bool(tuple(int(x) for x in argmax_unravel) == qidx)
    return dict(
        n=n, sector=sector, q=q, d=d, route='shape_lumped_exact_extra',
        query='all_zero', T_final=T, timed_out=timed_out, wall_s=wall,
        crossing={
            'additive_weak': {str(e): _log_interp(Ts, add_e, e) for e in EPS_LIST},
            'anticoncentration': {str(e): _log_interp(Ts, anti, e) for e in EPS_LIST},
            'relative_weak': {str(e): _log_interp(Ts, rel, e) for e in EPS_LIST},
        },
        decay_rate={
            'additive_weak': _decay_rate(Ts, add_e),
            'anticoncentration': _decay_rate(Ts, np.abs(anti)),
            'relative_weak': _decay_rate(Ts, rel),
        },
        relative_weak_argmax_is_query_orbit=is_query_orbit,
        eps_final=dict(additive_weak=add_e[-1], anticoncentration=anti[-1],
                       relative_weak=rel[-1]))


def run_task2(out_path):
    results = []
    if os.path.exists(out_path):
        with open(out_path) as f:
            results = json.load(f)
    done = {(r['n'], r['q']) for r in results}

    points = [(n, 2) for n in range(11, 32)]
    points += [(n, q) for n in (7, 11, 15, 23, 31) for q in (3, 4)]

    for n, q in points:
        if (n, q) in done:
            continue
        try:
            r = same_sign_curve(n, 'same', q=q, budget=RUN_CAP_S)
            results.append(r)
            print(f'[task2] n={n:2d} q={q}: add_weak@1e-3='
                  f'{r["crossing"]["additive_weak"]["0.001"]} '
                  f'anti@1e-3={r["crossing"]["anticoncentration"]["0.001"]} '
                  f'rel@1e-3={r["crossing"]["relative_weak"]["0.001"]} '
                  f'decay(add)={r["decay_rate"]["additive_weak"]} '
                  f'argmax_is_query_orbit='
                  f'{r["relative_weak_argmax_is_query_orbit"]} '
                  f'wall={r["wall_s"]:.1f}s timed_out={r["timed_out"]}',
                  flush=True)
        except Exception as ex:
            results.append({'n': n, 'q': q, 'error': f'{type(ex).__name__}: {ex}'})
            print(f'[task2] n={n} q={q} FAILED: {ex}', flush=True)
        with open(out_path, 'w') as f:
            json.dump(results, f, indent=1, sort_keys=True)
    print(f'[task2] DONE -> {out_path}', flush=True)


# ---------------------------------------------------------- task 3 driver
def relative_strong_lumped_curve(n, sector, marked, d=2, q=2, tmax=None,
                                 stop=1e-9, budget=None):
    """ query='single_zero' at site `marked` (the argmax_site from
    shape_lumped_merged.json), with the orbit-max relative readout
    max_o |mass(o)/pi_mass(o) - 1| tracked per depth on top of the plain
    additive curve shape_lumped.curve already provides. """
    F = SL.build(n, sector, marked, d=d, q=q, cap=SL.SHAPE_CAP, verbose=False,
                query='single_zero')
    SL.alloc_buffers(F, np.float64)
    kern = K.edge_kernel(q, sector)
    pim = SL.pi_mass(F, np.float64)
    qidx = SL.index_of(F, F.query_mask)
    live = pim > 0
    u = np.empty_like(pim)
    np.multiply(pim, -1.0, out=u)
    u[qidx] += 1.0
    out = np.empty_like(u)
    scale = 1.0/(n - 1)
    if tmax is None:
        tmax = int(8.0*n*n + 300)
    ratio = np.empty_like(pim)
    Ts = [0]
    add_e = [float(np.abs(u).sum())]
    np.divide(np.abs(u), pim, out=ratio, where=live)
    ratio[~live] = -1.0
    rel = [float(ratio.max())]
    argmax_flat = [int(np.argmax(ratio))]
    t0 = time.perf_counter()
    T = 0
    timed_out = False
    while T < tmax:
        T += 1
        SL.apply_layer(F, u, out, kern)
        out *= scale
        u, out = out, u
        Ts.append(T)
        add_e.append(float(np.abs(u).sum()))
        np.divide(np.abs(u), pim, out=ratio, where=live)
        ratio[~live] = -1.0
        rel.append(float(ratio.max()))
        argmax_flat.append(int(np.argmax(ratio)))
        if add_e[-1] < stop and rel[-1] < stop:
            break
        if budget is not None and (time.perf_counter() - t0) > budget:
            timed_out = True
            break
    wall = time.perf_counter() - t0
    Tr3 = _log_interp(Ts, rel, 1e-3)
    probe_i = (len(Ts) - 1 if Tr3 is None
              else min(range(len(Ts)), key=lambda i: abs(Ts[i] - Tr3)))
    argmax_unravel = tuple(int(x) for x in
                           np.unravel_index(argmax_flat[probe_i], ratio.shape))
    is_query_own_row_orbit = bool(argmax_unravel == qidx)
    all_zero_orbit = SL.index_of(F, 0)
    is_all_zero_orbit = bool(argmax_unravel == all_zero_orbit)
    return dict(
        n=n, sector=sector, marked=marked, q=q, d=d,
        route='shape_lumped_exact_extra', query='single_zero',
        T_final=T, timed_out=timed_out, wall_s=wall,
        crossing={
            'additive_strong': {str(e): _log_interp(Ts, add_e, e) for e in EPS_LIST},
            'relative_strong_orbit_max': {str(e): _log_interp(Ts, rel, e)
                                          for e in EPS_LIST},
        },
        decay_rate={'relative_strong_orbit_max': _decay_rate(Ts, rel)},
        argmax_orbit_is_query_row_orbit=is_query_own_row_orbit,
        argmax_orbit_is_all_zero=is_all_zero_orbit,
        eps_final=dict(additive_strong=add_e[-1],
                       relative_strong_orbit_max=rel[-1]))


def run_task3(out_path):
    merged_path = os.path.join(HERE, 'results', 'shape_lumped_merged.json')
    with open(merged_path) as f:
        merged = json.load(f)
    argmax_by_n = {r['n']: r for r in merged['rows']
                  if r['sector'] == 'mixed' and 11 <= r['n'] <= 24}

    results = []
    if os.path.exists(out_path):
        with open(out_path) as f:
            results = json.load(f)
    done = {r['n'] for r in results}

    for n in sorted(argmax_by_n):
        if n in done:
            continue
        site = argmax_by_n[n]['argmax_site']
        role = argmax_by_n[n]['argmax_role']
        depth = argmax_by_n[n]['argmax_depth']
        try:
            r = relative_strong_lumped_curve(n, 'mixed', site, q=2,
                                             budget=RUN_CAP_S)
            r['argmax_site_role'] = role
            r['argmax_site_depth'] = depth
            results.append(r)
            print(f'[task3] n={n:2d} site={site} role={role} depth={depth}: '
                  f'rel_orbit_max@1e-3='
                  f'{r["crossing"]["relative_strong_orbit_max"]["0.001"]} '
                  f'decay={r["decay_rate"]["relative_strong_orbit_max"]} '
                  f'argmax_is_all_zero={r["argmax_orbit_is_all_zero"]} '
                  f'argmax_is_query_row_orbit='
                  f'{r["argmax_orbit_is_query_row_orbit"]} '
                  f'wall={r["wall_s"]:.1f}s timed_out={r["timed_out"]}',
                  flush=True)
        except Exception as ex:
            results.append({'n': n, 'site': site, 'error':
                            f'{type(ex).__name__}: {ex}'})
            print(f'[task3] n={n} FAILED: {ex}', flush=True)
        with open(out_path, 'w') as f:
            json.dump(results, f, indent=1, sort_keys=True)
    print(f'[task3] DONE -> {out_path}', flush=True)


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'both'
    if which in ('2', 'both'):
        run_task2(os.path.join(OUTDIR, 'task2_same_sign_extra.json'))
    if which in ('3', 'both'):
        run_task3(os.path.join(OUTDIR, 'task3_relative_strong_extra.json'))
