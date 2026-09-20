#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cutoff_test.py -- test the "ln A1 = mu x (cutoff time)" conjecture
(working_notes.md, 2026-09-20 night entry): for a weight-1 probe at v,
eps(t) ~ 1 until a cutoff t_cut(v,n,q) (support-covering time, modelled by
walk_fpp's Model B / smoothing's branching-random-walk), then
eps(t) ~= C * exp(-mu_n (t - t_cut)), C = O(1) independent of n,v. Equivalent
form: t_delay := ln A1(v)/mu_n should equal t_cut + ln(C)/mu_n, so that
T(eps) = t_cut + [ln(1/eps) + ln C]/mu_n for every (n,v,q).

This script:
  (1) drives shape_lumped.curve()-equivalent propagation directly (so we can
      read off MANY eps-crossings, not just the single T_reach_0_001 that
      shape_lumped.curve()/run_shape.py store), with disk checkpointing so
      that an expensive case (n=31, deep leaf probe) can be advanced across
      several separate sub-600s processes instead of one long run;
  (2) reads exact ln A1(v), m_n from reference/amplitude.json /
      results/mn_exact, results/mn_arity (mu_n from the stored Lanczos
      lam_ritz where available, else from this script's own curve tail
      slope);
  (3) reads exact T_reach(1e-3) from the cached results/q_sweep/*.json for
      n=31 (too expensive to rerun the deep-leaf case beyond ~T=200-300 in
      this environment's per-run cap; see cutoff_test_notes.md);
  (4) compares to walk_fpp's Model B quantiles (t_0.5, t_0.1 -- NOT t_0.001,
      since Model B's own tail rate is not mu_n, per walk_fpp_tight.md);
  (5) writes results/cutoff_test/*.json (per-case curve dumps + a final
      summary.json) and prints tables for cutoff_test_tight.md.

CLI:
  python cutoff_test.py run   --n N --marked M --q Q [--budget 560] [--stop 1e-4] [--tmax 4000]
      Advance (or start) one (n, marked, q) curve by up to --budget seconds
      of wall time; checkpoints to results/cutoff_test/curve_q{q}_n{n}_m{marked}.npz.
      Prints DONE or CONTINUE plus current (T, eps).
  python cutoff_test.py analyze
      Loads every checkpoint + the cached exact references, prints the
      report tables, and writes results/cutoff_test/summary.json.

HARD RULES followed: every invocation of `run` is capped at --budget seconds
(default 560s, always < 600s) inside the process itself (wall clock checked
between layers) in addition to the caller wrapping every call in a bash
timeout; no existing file is edited; all new state lives under
results/cutoff_test/; nothing is committed by this script.
"""
import argparse
import glob
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from families.graphs.tree import shape_lumped as SL          # noqa: E402
from families.graphs.tree import walk_fpp as WF               # noqa: E402

OUT = os.path.join(HERE, 'results', 'cutoff_test')
os.makedirs(OUT, exist_ok=True)
QSWEEP = os.path.join(HERE, 'results', 'q_sweep')


# --------------------------------------------------------------- tree utils

def first_max_depth_vertex(n, d=2):
    """ 'leaf' probe convention used throughout mn_exact_tight.md: the first
    (lowest-index) vertex at the tree's maximum depth. """
    edges, children, parent = SL.build_tree(n, d)
    depth = {0: 0}
    order = [0]
    for u in order:
        for c in children[u]:
            depth[c] = depth[u] + 1
            order.append(c)
    maxd = max(depth.values())
    cands = [u for u in range(n) if depth[u] == maxd]
    return min(cands)


# --------------------------------------------------------- curve checkpoint

def ckpt_path(q, n, marked):
    return os.path.join(OUT, f'curve_q{q}_n{n}_m{marked}.npz')


def run_chunk(n, marked, q, d=2, stop=1e-4, tmax=4000, budget=560.0,
              verbose=True):
    """ Advance the (n, marked, q) mixed-sector single_zero curve by up to
    `budget` wall-seconds, checkpointing (u, T, Ts, Es) to disk so a later
    call resumes exactly where this one left off. Returns (done, T, eps). """
    path = ckpt_path(q, n, marked)
    t0 = time.perf_counter()
    if os.path.exists(path):
        z = np.load(path, allow_pickle=True)
        u = z['u']; out = np.empty_like(u)
        Ts = list(z['Ts']); Es = list(z['Es']); T = int(z['T'])
        F = SL.build(n, 'mixed', marked, d=d, q=q, verbose=False,
                      query='single_zero')
        dt = np.float64
        SL.alloc_buffers(F, dt)
        kern = SL.edge_kernel(q, 'mixed')
        if verbose:
            print(f'  resumed q{q} n{n} m{marked} at T={T} eps={Es[-1]:.3e}',
                  flush=True)
    else:
        F = SL.build(n, 'mixed', marked, d=d, q=q, verbose=False,
                      query='single_zero')
        dt = np.float64
        SL.alloc_buffers(F, dt)
        kern = SL.edge_kernel(q, 'mixed')
        pim = SL.pi_mass(F, dt)
        u = np.empty_like(pim)
        np.multiply(pim, -1.0, out=u)
        u[SL.index_of(F, F.query_mask)] += 1.0
        out = np.empty_like(u)
        Ts = [0]; Es = [float(np.abs(u).sum())]
        T = 0
        if verbose:
            print(f'  fresh q{q} n{n} m{marked} dim={F.dim} eps0={Es[0]:.4f}',
                  flush=True)
    scale = dt = np.dtype(np.float64).type(1.0 / (n - 1))
    done = False
    while T < tmax:
        if time.perf_counter() - t0 > budget:
            break
        T += 1
        SL.apply_layer(F, u, out, kern)
        out *= scale
        u, out = out, u
        e = float(np.abs(u).sum())
        Ts.append(T); Es.append(e)
        if e < stop:
            done = True
            break
    else:
        done = True  # hit tmax
    np.savez(path, u=u, T=T, Ts=np.array(Ts), Es=np.array(Es))
    wall = time.perf_counter() - t0
    if verbose:
        print(f'  q{q} n{n} m{marked}: T={T} eps={Es[-1]:.3e} wall={wall:.1f}s '
              f'{"DONE" if done else "CONTINUE"}', flush=True)
    return done, T, Es[-1]


# -------------------------------------------------------------- extraction

def crossing(Ts, Es, x):
    """ Log-interpolated first T with Es(T) <= x (Es assumed to start above x
    and be eventually decreasing/noisy-monotone near the crossing); returns
    None if the curve never reaches x. """
    Ts = np.asarray(Ts, float); Es = np.asarray(Es, float)
    idx = np.flatnonzero(Es <= x)
    if idx.size == 0:
        return None
    i = int(idx[0])
    if i == 0:
        return float(Ts[0])
    t0_, t1_ = Ts[i - 1], Ts[i]
    y0, y1 = Es[i - 1], Es[i]
    if y0 <= 0 or y1 <= 0 or y0 == y1:
        return float(t1_)
    frac = (math.log(x) - math.log(y0)) / (math.log(y1) - math.log(y0))
    return float(t0_ + frac * (t1_ - t0_))


def local_slope(Ts, Es, x):
    """ -d ln(eps)/dT bracketing the x-crossing (finite difference), in
    per-LAYER units; caller converts to per-ring-time by *(n-1). """
    Ts = np.asarray(Ts, float); Es = np.asarray(Es, float)
    idx = np.flatnonzero(Es <= x)
    if idx.size == 0 or idx[0] == 0:
        return None
    i = int(idx[0])
    lo = max(i - 2, 0); hi = min(i + 2, len(Ts) - 1)
    if Es[lo] <= 0 or Es[hi] <= 0 or hi == lo:
        return None
    return -(math.log(Es[hi]) - math.log(Es[lo])) / (Ts[hi] - Ts[lo])


def load_curve_ckpt(q, n, marked):
    path = ckpt_path(q, n, marked)
    if not os.path.exists(path):
        return None
    z = np.load(path, allow_pickle=True)
    return list(z['Ts']), list(z['Es']), int(z['T'])


def load_qsweep(q, n, site):
    """ Cached (T_reach_0.001, T_final, eps_final) from the existing q_sweep
    jsons -- used ONLY for n=31 leaf, where regenerating the curve past the
    plateau is too expensive under the 600s/run cap (cutoff_test_notes.md). """
    fn = os.path.join(QSWEEP, f'q{q}_n{n}_mixed_{site}.json')
    if not os.path.exists(fn):
        return None
    r = json.load(open(fn))
    return r


AMPLITUDE = json.load(open(os.path.join(HERE, 'reference', 'amplitude.json')))


def amp_row(q, n):
    for r in AMPLITUDE['rows']:
        if r['q'] == q and r['n'] == n:
            return r
    return None


_ALLV_CACHE = {}


def allv(n):
    if n not in _ALLV_CACHE:
        p = os.path.join(HERE, 'results', 'mn_exact', f'allv_n{n}.json')
        _ALLV_CACHE[n] = json.load(open(p)) if os.path.exists(p) else {}
    return _ALLV_CACHE[n]


def route_a_qgen(n, q):
    """ mn_arity's route_a_q{q}_n{n}.json (q=3,4 at d=2), which also stores
    the exact lam1 -- more direct than reconstructing mu_n from a curve
    tail. """
    p = os.path.join(HERE, 'results', 'mn_arity', f'route_a_q{q}_n{n}.json')
    return json.load(open(p)) if os.path.exists(p) else None


def a1_lookup(q, n, marked):
    """ Exact A1(v) for probe site `marked`, from whatever route has it:
    allv_n{n}.json (route A, every orbit rep, n=11,15,23,24 q=2 only),
    route_a_q{3,4}_n{7,15}.json (root/leaf, q=3,4), or reference/amplitude.json
    (root/leaf only, q=2,3, n=7,15,23,24,31). Returns None if unavailable. """
    if q == 2 and n in (11, 15, 23, 24):
        d = allv(n)
        v = d.get(str(marked))
        if v is not None:
            return v['A1']
    leaf = first_max_depth_vertex(n)
    if marked in (0, leaf):
        site = 'root' if marked == 0 else 'leaf'
        if q in (3, 4):
            r = route_a_qgen(n, q)
            if r is not None:
                return r.get(f'A1_{site}')
        row = amp_row(q, n)
        if row is not None:
            v = row.get(f'A1_{site}')
            if v is not None:
                return v
    return None


def lam_from_lanczos(n, which, q=2, d=2):
    """ Exact lam_ritz (=lambda1) from the stored Lanczos jsons, when present
    (n=23,24,31 for q=2; mn_arity's d2_q{q} naming for q=3,4, n=31). """
    cands = []
    if q == 2:
        cands = [f'results/mn_exact/lanczos_n{n}_{which}.json']
    else:
        cands = [f'results/mn_arity/lanczos_d{d}_q{q}_n{n}_{which}.json']
    for c in cands:
        p = os.path.join(HERE, c)
        if os.path.exists(p):
            r = json.load(open(p))
            return r.get('lam_ritz', r.get('lam_rayleigh'))
    return None


# ---------------------------------------------------------------- driver

def cmd_run(args):
    done, T, eps = run_chunk(args.n, args.marked, args.q, stop=args.stop,
                              tmax=args.tmax, budget=args.budget)
    print('RESULT', 'DONE' if done else 'CONTINUE', 'T=', T, 'eps=', eps)


def site_label(n, m):
    if m == 0:
        return 'root'
    if m == first_max_depth_vertex(n):
        return 'leaf'
    return f'mid{m}'


def cmd_analyze(args):
    cases = []
    for path in sorted(glob.glob(os.path.join(OUT, 'curve_q*_n*_m*.npz'))):
        base = os.path.basename(path)[:-4]
        _, qs, ns, ms = base.split('_')
        q = int(qs[1:]); n = int(ns[1:]); m = int(ms[1:])
        Ts, Es, T = load_curve_ckpt(q, n, m)
        cases.append((q, n, m, Ts, Es, T))

    xs = [0.5, 0.1, 1e-2, 1e-3, 1e-4]

    # mu_n is a property of the (n, q) transfer operator, NOT of the probe
    # site -- so pool one estimate per (q, n): prefer the exact lam_ritz
    # (root, else leaf) from the stored Lanczos jsons, else average this
    # script's own tail-slope estimate over every probe curve computed for
    # that (q, n).
    by_qn = {}
    for (q, n, m, Ts, Es, Tfinal) in cases:
        by_qn.setdefault((q, n), []).append((m, Ts, Es, Tfinal))

    mu_of = {}
    for (q, n), lst in by_qn.items():
        lam = lam_from_lanczos(n, 'root', q=q) or lam_from_lanczos(n, 'leaf', q=q)
        if lam is None and q in (3, 4):
            ra = route_a_qgen(n, q)
            lam = ra.get('lam1') if ra else None
        if lam is not None:
            mu_of[(q, n)] = ((n - 1) * (1 - lam), 'lam_exact')
            continue
        slopes = []
        for (m, Ts, Es, Tfinal) in lst:
            Es_arr = np.asarray(Es)
            deep = np.flatnonzero(Es_arr < max(Es_arr[-1] * 3, 1e-6))
            if len(deep) > 5:
                i0, i1 = deep[0], deep[-1]
                if Es_arr[i0] > 0 and Es_arr[i1] > 0 and Ts[i1] != Ts[i0]:
                    slopes.append(-(math.log(Es_arr[i1]) - math.log(Es_arr[i0]))
                                  / (Ts[i1] - Ts[i0]) * (n - 1))
        mu_of[(q, n)] = (float(np.mean(slopes)) if slopes else None, 'own_tail_avg')

    report = []
    for (q, n, m, Ts, Es, Tfinal) in cases:
        site = site_label(n, m)
        A1 = a1_lookup(q, n, m)
        mu_n, mu_src = mu_of.get((q, n), (None, None))

        crossings = {}
        for x in xs:
            Tc = crossing(Ts, Es, x)
            tc = Tc / (n - 1) if Tc is not None else None
            slope_layer = local_slope(Ts, Es, x)
            slope_ring = slope_layer * (n - 1) if slope_layer is not None else None
            crossings[x] = dict(T=Tc, t=tc, slope=slope_ring)

        t_delay = (math.log(A1) / mu_n) if (A1 and mu_n) else None

        report.append(dict(q=q, n=n, marked=m, site=site, A1=A1, mu_n=mu_n,
                            mu_src=mu_src, t_delay=t_delay,
                            T_final_reached=Tfinal, eps_final_reached=Es[-1],
                            crossings=crossings))

    # also fold in the n=31-leaf cached q_sweep numbers as a synthetic case:
    # the deep-leaf curve at n=31 costs ~1.3-2s/LAYER (dim 29e6) and the
    # plateau alone needs O(700-1000) layers before any exponential decay is
    # visible (measured: T=300 in 475s still has eps=1.57, barely below the
    # eps0=2 start) -- i.e. this ONE (q,n,v) case would need several
    # thousand wall-seconds even chunked across many <600s runs, so under
    # the "regenerate if needed and cheap" instruction it is the one case
    # left un-regenerated; only what results/q_sweep/*.json already cached
    # (T_reach(1e-3) exact, T at eps=1e-4 by exact log-interpolation, per
    # walk_fpp.exact_T4_raw) is used, and x=0.5/0.1/0.01 are left blank.
    for (n, site) in [(31, 'leaf')]:
        rec = WF.load_exact(2, n, site)
        if rec is not None:
            T4 = WF.exact_T4_raw(rec)
            A1 = a1_lookup(2, n, first_max_depth_vertex(n))
            lam = lam_from_lanczos(n, site, q=2)
            mu_n = (n - 1) * (1 - lam) if lam else None
            t_delay = (math.log(A1) / mu_n) if (A1 and mu_n) else None
            report.append(dict(q=2, n=n, marked=first_max_depth_vertex(n),
                                site=site, A1=A1, mu_n=mu_n, mu_src='lam_ritz',
                                t_delay=t_delay,
                                T_final_reached=None, eps_final_reached=None,
                                crossings={1e-3: dict(T=rec['T3'], t=rec['T3']/(n-1), slope=None),
                                           1e-4: dict(T=T4, t=(T4/(n-1) if T4 else None), slope=None)},
                                source='cached q_sweep (curve regen infeasible under 600s/run cap)'))

    with open(os.path.join(OUT, 'summary.json'), 'w') as f:
        json.dump(report, f, indent=1, default=str)

    print(f'{"q":>2} {"n":>3} {"site":5} {"A1":>10} {"mu_n":>7} {"t_delay":>8} '
          + ' '.join(f'{"t_"+str(x):>9}' for x in xs))
    for r in report:
        cvals = ' '.join(
            (f'{r["crossings"].get(x, {}).get("t"):9.2f}'
             if r["crossings"].get(x, {}).get("t") is not None else f'{"--":>9}')
            for x in xs)
        A1s = f'{r["A1"]:.3g}' if r['A1'] else '--'
        mus = f'{r["mu_n"]:.4f}' if r['mu_n'] else '--'
        tds = f'{r["t_delay"]:.2f}' if r['t_delay'] else '--'
        print(f'{r["q"]:>2} {r["n"]:>3} {r["site"]:5} {A1s:>10} {mus:>7} {tds:>8} {cvals}')

    # per-x offset t_x - t_delay - ln(1/x)/mu  (should be a q,n,v-independent
    # constant -ln(C)/mu if the conjecture holds)
    print('\noffsets  t_x - t_delay - ln(1/x)/mu_n  (want: constant across n,v,q)')
    print(f'{"q":>2} {"n":>3} {"site":5} ' + ' '.join(f'{"off_"+str(x):>9}' for x in xs))
    for r in report:
        if r['t_delay'] is None or r['mu_n'] is None:
            continue
        offs = []
        for x in xs:
            tc = r['crossings'].get(x, {}).get('t')
            if tc is None:
                offs.append(f'{"--":>9}')
            else:
                off = tc - r['t_delay'] - math.log(1.0 / x) / r['mu_n']
                offs.append(f'{off:9.3f}')
        print(f'{r["q"]:>2} {r["n"]:>3} {r["site"]:5} ' + ' '.join(offs))

    # model comparison (t_0.5, t_0.1 only, per walk_fpp_tight.md)
    print('\nmodel (Model B, r=3) vs exact: t_0.5, t_0.1, and t_delay - t_0.5^model')
    for r in report:
        q, n, site = r['q'], r['n'], r['site']
        v = 0 if site == 'root' else first_max_depth_vertex(n)
        try:
            if site == 'root':
                m05 = WF.modelB_root(q, n, r=3, eps=0.5)
                m01 = WF.modelB_root(q, n, r=3, eps=0.1)
            else:
                m05 = WF.modelB_leaf(q, n, v, r=3, eps=0.5)
                m01 = WF.modelB_leaf(q, n, v, r=3, eps=0.1)
        except Exception as e:
            m05 = m01 = None
        e05 = r['crossings'].get(0.5, {}).get('t')
        e01 = r['crossings'].get(0.1, {}).get('t')
        td = r['t_delay']
        diff = (td - m05) if (td is not None and m05 is not None) else None
        print(f'q={q} n={n} {site:5}: model t_0.5={m05} exact t_0.5={e05} '
              f'model t_0.1={m01} exact t_0.1={e01} t_delay-t0.5^model={diff}')


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('run')
    r.add_argument('--n', type=int, required=True)
    r.add_argument('--marked', type=int, required=True)
    r.add_argument('--q', type=int, required=True)
    r.add_argument('--stop', type=float, default=1e-4)
    r.add_argument('--tmax', type=int, default=4000)
    r.add_argument('--budget', type=float, default=560.0)
    r.set_defaults(func=cmd_run)
    a = sub.add_parser('analyze')
    a.set_defaults(func=cmd_analyze)
    args = ap.parse_args()
    args.func(args)


if __name__ == '__main__':
    main()
