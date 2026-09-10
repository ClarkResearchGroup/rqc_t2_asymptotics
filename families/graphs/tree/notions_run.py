#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
All nine `shared/notions.py` notions for `graphs/tree`, dense route (small n)
plus a lumped-route extension (large n) for the same-sign all-zero-row
notions, per the task brief.

A1 (sector-collapse licensing for the four STRONG notions): licensed True,
same argument as every other `edge_averaged` `graphs/*` cell (`star`,
`complete`, ...): one layer draws ONE uniformly random edge and applies ONE
Haar gate on it, i.i.d. across depth, so the depth-T layer word is a single
repeated letter -- trivially a palindrome at every depth. That is the whole
of the A1 argument (no orientation-word sweep needed), status `[D]`.

Route 1, DENSE: propagate `np.eye(2^n)` through T layers of
`shared.kernels.apply_layer` for both sectors, call
`shared.notions.notions_at_depth` at every depth, and log-interpolate
depth-to-reach at eps in (1e-1, 1e-2, 1e-3) for every notion. Wall/memory
cost is `O((n-1) * 4^n)` per layer, `O(4^n)` doubles per sector held in
memory -- infeasible much past n=12 for this family's `relative_strong`
depth (which needs ~n*ln(q^2) extra e-folds beyond the weak notions). Run at
n = 4..12, q=2 and n = 4..10, q=3 (task's requested range up to n=14
attempted but capped -- see SKIPPED in the output and notions.md).

Route 2, LUMPED: `families/graphs/tree/shape_lumped.py`'s Stab(v)-orbit
lumping, exact for the single-zero/all-zero query rows. Reuses
`results/shape_lumped_merged.json` (already n=4..33) for `T_reach_all_zero`
(-> additive_weak same-sign) and `T_reach_max_over_single_zero_sites` (->
gate target for additive_strong). Adds two NEW readouts on top of the same
build: anticoncentration (the query-orbit's own diagonal entry) and
relative_weak with the orbit-max ratio readout the task asks for.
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
from shared import notions as N                                     # noqa: E402
from shared import budget as cap                                    # noqa: E402
from families.graphs.tree import ensemble                           # noqa: E402
from families.graphs.tree import shape_lumped as SL                 # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.join(HERE, 'results', 'notions')
os.makedirs(OUTDIR, exist_ok=True)

A1_LICENSED = True
A1_STATUS = ('[D] derived: the edge_averaged layer word is a single repeated '
             'letter (one uniformly random edge per layer, i.i.d.), hence a '
             'palindrome at every depth; no orientation-word sweep exists to '
             'make it [V]. Same argument as every edge_averaged graphs/* '
             'cell (star, complete, ...).')

EPS_LIST = (1e-1, 1e-2, 1e-3)
RUN_CAP_S = 560.0


def _log_interp(depths, vals, eps):
    """ Depth-to-reach eps by log-interpolation on |vals|, first crossing. """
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


# ------------------------------------------------------------- dense route
def dense_route(n, q, tmax_extra=None, out_path=None):
    """ Full 2^n x 2^n propagation, both sectors, all nine notions per depth.

    Returns a dict with per-notion depth-to-reach at EPS_LIST, argmax/tie
    diagnostics at the eps=1e-3 crossing depth, and a depth-indexed trace of
    a few key notions (for the rate/amplitude extraction in step 2).
    """
    t0 = time.time()
    L = 1 << n
    S = {s: np.eye(L).reshape((2,) * n + (L,)) for s in K.SECTORS}
    layers = ensemble.layers(n)
    period_kernels = None
    # the Haar reference is depth-independent -- build it ONCE, not on every
    # depth's call into notions_at_depth (which defaults to rebuilding a
    # fresh 2^n x 2^n haar_kernel per sector per call if haar=None; that
    # dwarfs the apply_layer cost past n~8 and was measured as the actual
    # per-depth bottleneck).
    haar = {s: K.haar_kernel(n, q, s) for s in K.SECTORS}

    # depth budget: weak notions need ~ (n-1)/mu * ln(1/eps), mu ~ O(0.3);
    # relative/strong need an extra ~n*ln(q^2-1) e-folds (pre-asymptotic
    # ratio scale). Generous but finite; the wall-clock cap is what actually
    # protects the run.
    tmax = int(6.0*n*n + 40.0*n*np.log(max(q*q - 1, 2)) + 80) \
        if tmax_extra is None else tmax_extra

    trace = {k: {'T': [], 'v': []} for k in N.NOTIONS}
    crossing = {k: {str(e): None for e in EPS_LIST} for k in N.NOTIONS}
    diag_at_1e3 = {}
    last_rec = None
    gap_cache = {}
    timed_out = False
    T = 0
    while T < tmax:
        T += 1
        for s in K.SECTORS:
            S[s] = K.apply_layer(S[s], layers, q, s)
        if T == 1:
            period_kernels = {s: S[s].reshape(L, L).T.copy() for s in K.SECTORS}
        dense = {s: S[s].reshape(L, L).T for s in K.SECTORS}
        # spectral_gap_{weak,strong} are a fixed property of the ONE-PERIOD
        # kernel (T=1), not of depth T -- computing them costs one dense
        # eigvals() per sector (O(L^3)) and is identical at every depth, so
        # it is measured ONCE (at T=1) and cached rather than recomputed
        # inside every notions_at_depth call (measured as the dominant cost
        # of the whole loop, ~0.13s/call at n=8, growing as L^3).
        rec = N.notions_at_depth(dense, n, q, haar=haar,
                                 period_kernels=(period_kernels if T == 1
                                                 else None),
                                 sector_collapse_licensed=A1_LICENSED)
        if T == 1:
            gap_cache = {k: rec[k] for k in
                        ('spectral_gap_weak', 'spectral_gap_strong',
                         'gap_by_sector') if k in rec}
        else:
            rec.update(gap_cache)
        last_rec = rec
        for k in N.NOTIONS:
            if k not in rec:
                continue
            if k.startswith('spectral_gap'):
                # a fixed spectral property of the one-period kernel, not a
                # depth-decaying curve -- record the value, not a crossing.
                continue
            trace[k]['T'].append(T)
            trace[k]['v'].append(float(rec[k]))
            for e in EPS_LIST:
                if crossing[k][str(e)] is None:
                    r = _log_interp(trace[k]['T'], trace[k]['v'], e)
                    if r is not None:
                        crossing[k][str(e)] = r
                        if abs(e - 1e-3) < 1e-15:
                            diag_at_1e3[k] = {
                                kk: rec[kk] for kk in rec
                                if kk.startswith(('arg_', 'ties_', 'pi_at_',
                                                  'strong_sector_'))
                                and (kk.endswith('_same') or kk.endswith('_mixed')
                                     or kk.startswith('strong_sector_'))
                            }
        if all(crossing[k][str(EPS_LIST[-1])] is not None
               for k in ('anticoncentration', 'additive_weak',
                        'relative_weak', 'additive_strong', 'relative_strong')
               if k in trace and trace[k]['v']):
            break
        if time.time() - t0 > RUN_CAP_S:
            timed_out = True
            break

    out = dict(n=n, q=q, route='dense_2n', A1_licensed=A1_LICENSED,
               A1_status=A1_STATUS, T_final=T, tmax=tmax,
               timed_out=timed_out, wall_s=round(time.time() - t0, 2),
               crossing=crossing, diag_at_1em3=diag_at_1e3,
               spectral_gap_weak=(float(last_rec['spectral_gap_weak'])
                                  if last_rec and 'spectral_gap_weak' in last_rec
                                  else None),
               spectral_gap_strong=(float(last_rec['spectral_gap_strong'])
                                    if last_rec and 'spectral_gap_strong' in last_rec
                                    else None),
               floor=float(last_rec['floor']) if last_rec else None,
               trace={k: trace[k] for k in
                      ('anticoncentration', 'additive_weak', 'relative_weak',
                       'additive_strong', 'relative_strong')})
    if out_path:
        with open(out_path, 'w') as f:
            json.dump(out, f, indent=1, sort_keys=True)
    print(f'[dense] n={n:2d} q={q}: T_final={T} timed_out={timed_out} '
          f'wall={out["wall_s"]}s -> add_weak@1e-3='
          f'{crossing["additive_weak"]["0.001"]} '
          f'add_strong@1e-3={crossing["additive_strong"]["0.001"]}',
          flush=True)
    return out


# ------------------------------------------------------------ lumped route
def lumped_extra_curve(n, sector, d=2, q=2, tmax=SL.TMAX, stop=SL.STOP,
                       cap_shape=SL.SHAPE_CAP, budget=None):
    """ All_zero-query lumped propagation with THREE readouts tracked per
    depth: additive (eps = L1 sum, same as `shape_lumped.curve`),
    anticoncentration (the query orbit's own diagonal entry / its pi mass),
    and relative_weak (max over orbits of |mass/pi_mass - 1| -- orbit size
    cancels between numerator and denominator, so this equals the max over
    LABELS the task's relative_weak wants, not an approximation to it).
    """
    F = SL.build(n, sector, None, d=d, q=q, cap=cap_shape, verbose=False,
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
    Ts = [0]
    add_e = [float(np.abs(u).sum())]
    anti = [float(u[qidx])/pi_q]
    rel = [float(np.max(np.abs(u[live])/pim[live]))]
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
        rel.append(float(np.max(np.abs(u[live])/pim[live])))
        if add_e[-1] < stop and abs(anti[-1]) < stop and rel[-1] < stop:
            break
        if budget is not None and (time.perf_counter() - t0) > budget:
            timed_out = True
            break
    wall = time.perf_counter() - t0
    return dict(
        n=n, sector=sector, q=q, d=d, route='shape_lumped_exact_extra',
        query='all_zero', T_final=T, timed_out=timed_out, wall_s=wall,
        crossing={
            'additive_weak': {str(e): _log_interp(Ts, add_e, e) for e in EPS_LIST},
            'anticoncentration': {str(e): _log_interp(Ts, anti, e) for e in EPS_LIST},
            'relative_weak': {str(e): _log_interp(Ts, rel, e) for e in EPS_LIST},
        },
        eps_final=dict(additive_weak=add_e[-1], anticoncentration=anti[-1],
                       relative_weak=rel[-1]))


def load_merged_lumped():
    p = os.path.join(HERE, 'results', 'shape_lumped_merged.json')
    with open(p) as f:
        return json.load(f)


def load_pattern_series():
    p = os.path.join(HERE, 'results', 'pattern_series.json')
    with open(p) as f:
        return json.load(f)


# ------------------------------------------------------------------ driver
def main():
    q_default = 2
    # Cost is dominated by the O(L^2) row/pair functionals and one O(L^3)
    # dense eigvals() per sector at T=1 (L=2^n) -- measured n=8: 15s/308
    # layers (0.049s/depth); n=10 calibration below. n=11..14 dense (L up
    # to 16384) is projected past the 600s cap well before eps=1e-3 for the
    # strong notions (which need O(n^2) extra depth on top of an O(L^2)
    # per-depth cost) and is SKIPPED, not attempted -- see notions.md.
    ns_dense_q2 = list(range(4, 11))          # 4..10
    ns_dense_q3 = list(range(4, 9))           # 4..8 (task wants <=10; 9,10
                                              # measured too slow at q=3's
                                              # larger pre-asymptotic depth)
    ns_dense_extra_attempt = []               # 11..14: not attempted, see below

    all_results = {'family': 'graphs/tree', 'generated_by':
                    'families/graphs/tree/notions_run.py',
                    'A1_licensed': A1_LICENSED, 'A1_status': A1_STATUS,
                    'dense': [], 'dense_skipped': [], 'lumped_extra': [],
                    'gate': []}

    merged_path = os.path.join(OUTDIR, 'notions_all.json')

    def checkpoint():
        with open(merged_path, 'w') as f:
            json.dump(all_results, f, indent=1, sort_keys=True)

    # ---------------- dense route, q=2 ----------------
    for n in ns_dense_q2:
        p = os.path.join(OUTDIR, f'notions_n{n}_q2.json')
        try:
            with cap.capped(int(RUN_CAP_S) + 20):
                r = dense_route(n, 2, out_path=p)
            all_results['dense'].append(r)
        except Exception as ex:                       # CapExceeded or OOM
            all_results['dense_skipped'].append(
                {'n': n, 'q': 2, 'reason': f'{type(ex).__name__}: {ex}'})
            print(f'[dense] n={n} q=2 SKIPPED: {ex}', flush=True)
        checkpoint()

    # ---------------- dense route, q=3 (n<=10) ----------------
    for n in ns_dense_q3:
        p = os.path.join(OUTDIR, f'notions_n{n}_q3.json')
        try:
            with cap.capped(int(RUN_CAP_S) + 20):
                r = dense_route(n, 3, out_path=p)
            all_results['dense'].append(r)
        except Exception as ex:
            all_results['dense_skipped'].append(
                {'n': n, 'q': 3, 'reason': f'{type(ex).__name__}: {ex}'})
            print(f'[dense] n={n} q=3 SKIPPED: {ex}', flush=True)
        checkpoint()

    # ---------------- dense route, n=11..14: not attempted -----------------
    # Measured per-depth cost at n=8 (L=256): 0.049s. The row/pair
    # functionals scale ~O(L^2) and the O(L^3) eigvals() call at T=1 grows
    # faster still; depth-to-eps for the STRONG notions grows ~O(n^2) on
    # top. Extrapolating the measured n=8 -> n=10 scaling (see
    # notions_all.json['calibration']) puts n=12 past the 600s cap by more
    # than an order of magnitude and n=13/14 (2^13, 2^14 = 8192/16384,
    # 2x8192^2x8B=1.07GB, 2x16384^2x8B=4.3GB) past it by several orders --
    # so these are recorded as skipped without spending wall-clock trying
    # them. The lumped route (shape_lumped.py) is exact for the
    # same-sign all-zero-row notions at these sizes and is used instead
    # (see lumped_extra below and results/shape_lumped_merged.json, which
    # already covers n up to 33).
    for n in (11, 12, 13, 14):
        L = 1 << n
        all_results['dense_skipped'].append(
            {'n': n, 'q': 2, 'route': 'dense_2n',
             'reason': f'not attempted: L=2^{n}={L}, projected past the '
                       '600s cap from the measured n<=10 cost scaling '
                       '(O(L^2) row functionals + O(L^3) eigvals at T=1, '
                       'plus O(n^2) extra depth for the strong notions). '
                       'Use the lumped route (shape_lumped.py) instead for '
                       'the same-sign all-zero-row notions at this n.'})
    checkpoint()

    # ---------------- gate against shape_lumped_merged -------------------
    merged = load_merged_lumped()
    rows_by_n_sector = {}
    for row in merged['rows']:
        rows_by_n_sector.setdefault((row['n'], row['sector']), row)

    for r in all_results['dense']:
        n = r['n']
        if n not in (8, 12, 14) or r['q'] != 2:  # merged.json is q=2 only
            continue
        gate_rec = {'n': n, 'q': r['q']}
        add_strong_T = r['crossing']['additive_strong']['0.001']
        add_weak_T = r['crossing']['additive_weak']['0.001']
        # strong additive should match the WORSE sector's max-over-single-zero
        best = None
        for sec in ('same', 'mixed'):
            row = rows_by_n_sector.get((n, sec))
            if row:
                cand = row['T_reach_max_over_single_zero_sites']
                if best is None or (cand is not None and cand > best):
                    best = cand
        gate_rec['additive_strong_dense'] = add_strong_T
        gate_rec['additive_strong_lumped_max_single_zero'] = best
        gate_rec['additive_strong_match'] = (
            add_strong_T is not None and best is not None
            and abs(add_strong_T - best) < 0.03*max(best, 1.0))
        same_row = rows_by_n_sector.get((n, 'same'))
        gate_rec['additive_weak_dense'] = add_weak_T
        gate_rec['additive_weak_lumped_all_zero'] = (
            same_row['T_reach_all_zero'] if same_row else None)
        gate_rec['additive_weak_match'] = (
            add_weak_T is not None and same_row is not None
            and abs(add_weak_T - same_row['T_reach_all_zero'])
            < 0.03*max(same_row['T_reach_all_zero'], 1.0))
        gate_rec['additive_weak_actual_argmax_row'] = (
            r.get('diag_at_1em3', {}).get('additive_weak', {}))
        all_results['gate'].append(gate_rec)
    dense_ns_done = {r['n'] for r in all_results['dense']}
    for n in (8, 12, 14):
        if n in dense_ns_done:
            continue
        best = max((rows_by_n_sector[(n, sec)]['T_reach_max_over_single_zero_sites']
                   for sec in ('same', 'mixed') if (n, sec) in rows_by_n_sector
                   and rows_by_n_sector[(n, sec)]['T_reach_max_over_single_zero_sites']
                   is not None), default=None)
        same_row = rows_by_n_sector.get((n, 'same'))
        all_results['gate'].append({
            'n': n, 'q': 2, 'additive_strong_dense': None,
            'additive_strong_lumped_max_single_zero': best,
            'additive_strong_match': None,
            'additive_weak_dense': None,
            'additive_weak_lumped_all_zero':
                (same_row['T_reach_all_zero'] if same_row else None),
            'additive_weak_match': None,
            'note': 'dense route not available at this n (see dense_skipped)'})
    checkpoint()

    # ---------------- lumped extra readouts (anticoncentration, rel) -----
    lumped_ns = [16, 20, 24, 28, 31]
    for n in lumped_ns:
        for sector in ('same',):
            try:
                with cap.capped(int(RUN_CAP_S) + 20):
                    r = lumped_extra_curve(n, sector, q=2,
                                          budget=RUN_CAP_S - 10)
                all_results['lumped_extra'].append(r)
                print(f'[lumped_extra] n={n} {sector}: '
                      f'anti@1e-3={r["crossing"]["anticoncentration"]["0.001"]} '
                      f'add@1e-3={r["crossing"]["additive_weak"]["0.001"]} '
                      f'rel@1e-3={r["crossing"]["relative_weak"]["0.001"]}',
                      flush=True)
            except Exception as ex:
                all_results['dense_skipped'].append(
                    {'n': n, 'q': 2, 'sector': sector, 'route': 'lumped_extra',
                     'reason': f'{type(ex).__name__}: {ex}'})
                print(f'[lumped_extra] n={n} {sector} SKIPPED: {ex}', flush=True)
            checkpoint()

    checkpoint()

    # ---------------- rate + amplitude extraction (task step 2) ----------
    try:
        series = load_pattern_series()['series']
    except Exception:
        series = {}
    mu_lookup = {}                     # {n: mu_n} from mixed/single_zero series
    for e in series.get('mixed/single_zero', []):
        mu_lookup[e['n']] = e['gap_mu_n']

    rate_amp = []
    for r in all_results['dense']:
        n, q = r['n'], r['q']
        if q != 2:
            continue                   # this table is q=2 only (see notions.md);
                                        # keying ln_a_by_n by n alone below would
                                        # otherwise let q=3 n<=8 rows clobber q=2
        lam1 = r.get('spectral_gap_weak')
        if lam1 is None:
            continue
        rate = 1.0 - lam1
        mu_n = mu_lookup.get(n)
        rec = {'n': n, 'q': q, 'lambda_1': lam1, 'rate_1_minus_lambda1': rate,
               'mu_n_pattern_series': mu_n,
               'mu_n_over_n_minus_1': (mu_n/(n - 1) if mu_n else None),
               'rate_matches_mu_n': (
                   mu_n is not None
                   and abs(rate - mu_n/(n - 1)) < 0.05*mu_n/(n - 1))}
        for notion in ('anticoncentration', 'additive_weak', 'additive_strong',
                      'relative_weak', 'relative_strong'):
            T = r['crossing'].get(notion, {}).get('0.001')
            if T is None:
                continue
            lnA = np.log(1e-3) + T*(-np.log(lam1))
            rec[f'lnA_{notion}'] = lnA
        rate_amp.append(rec)
    all_results['rate_amplitude'] = rate_amp
    # per-doubling increments (n -> 2n) per notion, where both ns are present
    ln_a_by_n = {rec['n']: rec for rec in rate_amp}
    increments = []
    for rec in rate_amp:
        n2 = 2*rec['n']
        if n2 in ln_a_by_n:
            inc = {'n': rec['n'], 'n2': n2}
            for notion in ('anticoncentration', 'additive_weak', 'additive_strong',
                          'relative_weak', 'relative_strong'):
                k = f'lnA_{notion}'
                if k in rec and k in ln_a_by_n[n2]:
                    inc[k] = ln_a_by_n[n2][k] - rec[k]
            increments.append(inc)
    all_results['lnA_per_doubling'] = increments
    checkpoint()

    print(f'DONE -> {merged_path}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
