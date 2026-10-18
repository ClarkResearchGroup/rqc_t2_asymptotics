#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Weekend driver (2026-10-16): one task = one lumped propagation, one JSON out.
Every JSON records n, sector, route, dtype, wall, peak RSS, host, and an
exact/lower-bound label.  Results go to results/weekend/ (skipped if present).

  weekend_run.py strong  N SECTOR SITE   additive_strong/measurable_strong: single-zero row at SITE (f64)
  weekend_run.py allzero N               same-sign all-zero row: additive_weak (= measurable_weak),
                                          anticoncentration, relative_weak, all in one propagation (f64)
  weekend_run.py relstrong N SITE        mixed-sector relative_strong orbit-max readout, single-zero row at SITE

Exactness: all are exact Stab(v)-orbit-lumped propagations in float64 (mass-drift
and stationarity guards on).  `allzero` equals the full max over query rows only
as the same-sign all-zero row (earlier work: argmax for n >= 16).  `relstrong`
is exact for the named query row; taking SITE = additive_strong argmax is the
inherited assumption of notions.md section 5.
"""
import json, os, resource, socket, sys, time
import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)
from shared import kernels as K                              # noqa: E402
from families.graphs.tree import shape_lumped as SL          # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results', 'weekend')
EPS_LIST = (1e-1, 1e-2, 1e-3)


def peak_gb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r/1e9 if sys.platform == 'darwin' else r/1e6


def stamp(rec, label, t0):
    rec.update(host=socket.gethostname(), peak_rss_gb=peak_gb(), label=label,
               task_wall_s=time.perf_counter() - t0, finished=time.strftime('%Y-%m-%d %H:%M:%S %Z'))
    return rec


def log_interp(Ts, vals, eps):
    d = np.asarray(Ts, float); v = np.abs(np.asarray(vals, float))
    idx = np.flatnonzero(v <= eps)
    if idx.size == 0:
        return None
    i = int(idx[0])
    if i == 0:
        return float(d[0])
    lo, hi = v[i-1], v[i]
    if lo <= 0.0 or hi <= 0.0 or lo <= hi:
        return float(d[i])
    f = (np.log(lo) - np.log(eps))/(np.log(lo) - np.log(hi))
    return float(d[i-1] + f*(d[i] - d[i-1]))


def allzero(n, sector='same', q=2, d=2, tmax=SL.TMAX, stop=SL.STOP):
    F = SL.build(n, sector, None, d=d, q=q, cap=SL.SHAPE_CAP, verbose=True, query='all_zero')
    SL.alloc_buffers(F, np.float64)
    kern = K.edge_kernel(q, sector)
    pim = SL.pi_mass(F, np.float64)
    qidx = SL.index_of(F, F.query_mask)
    pi_q = float(pim[qidx])
    inv = np.zeros_like(pim); live = pim > 0
    inv[live] = 1.0/pim[live]
    del live
    u = -pim.copy() if False else np.multiply(pim, -1.0)
    del pim
    u[qidx] += 1.0
    out = np.empty_like(u); tmp = np.empty_like(u)
    scale = 1.0/(n - 1)
    np.abs(u, out=tmp)
    Ts = [0]; add_e = [float(tmp.sum())]; anti = [float(u[qidx])/pi_q]
    np.multiply(tmp, inv, out=tmp); rel = [float(tmp.max())]
    t0 = time.perf_counter(); last = t0; T = 0
    while T < tmax:
        T += 1
        SL.apply_layer(F, u, out, kern); out *= scale; u, out = out, u
        np.abs(u, out=tmp); add_e.append(float(tmp.sum())); anti.append(float(u[qidx])/pi_q)
        np.multiply(tmp, inv, out=tmp); rel.append(float(tmp.max())); Ts.append(T)
        if time.perf_counter() - last > 120:
            last = time.perf_counter()
            print(f'    allzero n={n} {sector} T={T} add={add_e[-1]:.2e} anti={anti[-1]:.2e} rel={rel[-1]:.2e} '
                  f'({last-t0:.0f}s)', flush=True)
        if add_e[-1] < stop and abs(anti[-1]) < stop and rel[-1] < stop:
            break
    wall = time.perf_counter() - t0
    return dict(n=n, sector=sector, q=q, d=d, route='shape_lumped_exact', dtype='float64',
                query='all_zero', dim=F.dim, T_final=T, wall_s=wall,
                crossing={'additive_weak': {str(e): log_interp(Ts, add_e, e) for e in EPS_LIST},
                          'anticoncentration': {str(e): log_interp(Ts, anti, e) for e in EPS_LIST},
                          'relative_weak': {str(e): log_interp(Ts, rel, e) for e in EPS_LIST}},
                eps_final=dict(additive_weak=add_e[-1], anticoncentration=anti[-1], relative_weak=rel[-1]),
                note='measurable_weak = additive_weak (shared/notions.py)')


def main(argv):
    kind = argv[0]; t0 = time.perf_counter()
    os.makedirs(OUT, exist_ok=True)
    if kind == 'strong':
        n, sector, site = int(argv[1]), argv[2], int(argv[3])
        path = os.path.join(OUT, f'strong_n{n}_{sector}_site{site}.json')
        if os.path.exists(path): print('exists', path); return
        r = SL.curve(n, sector, site, dtype=np.float64, verbose=True, report_every=300)
        r['task'] = 'strong'
        label = 'exact (float64, lumped) for this single-zero query row; notion value = max over site orbits'
    elif kind == 'allzero':
        n = int(argv[1]); sector = argv[2] if len(argv) > 2 else 'same'
        path = os.path.join(OUT, f'allzero_n{n}_{sector}.json')
        if os.path.exists(path): print('exists', path); return
        r = allzero(n, sector); r['task'] = 'allzero'
        label = 'exact (float64, lumped) for the all-zero query row; equals the notion max under the n>=16 all-zero-argmax finding'
    elif kind == 'relstrong':
        n, site = int(argv[1]), int(argv[2])
        path = os.path.join(OUT, f'relstrong_n{n}_mixed_site{site}.json')
        if os.path.exists(path): print('exists', path); return
        from families.graphs.tree import task2_task3_extra as X
        r = X.relative_strong_lumped_curve(n, 'mixed', site, q=2, stop=1e-5)
        r['dtype'] = 'float64'; r['task'] = 'relstrong'
        label = 'exact (float64, lumped) for this query row; notion value assumes additive_strong argmax site is also the relative_strong argmax'
    else:
        raise SystemExit(__doc__)
    stamp(r, label, t0)
    json.dump(r, open(path + '.tmp', 'w'), indent=1); os.replace(path + '.tmp', path)
    print('[done]', path, flush=True)


if __name__ == '__main__':
    main(sys.argv[1:])
