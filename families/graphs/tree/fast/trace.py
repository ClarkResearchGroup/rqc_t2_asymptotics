#!/usr/bin/env python3
"""
trace.py -- convergence trace: grow a cost truncation in steps of x sqrt(2) states, solve
each prefix (warm-started Davidson), print one JSON line per checkpoint with the CPU time
spent so far (process_time).  Optionally saves the final eigenvector of the root sector in
root_local_mc.py's snapshot format (for E_pi|f1| and a_R).
Usage: python trace.py geo q tmax [key=value ...]   (Explorer options: mode, E0, full, ...;
       plus n0, nmax, snap=path)
"""
import sys, os, time, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import engine as E, solve as S


def save_snapshot(ex, n, y, fn):
    keys, pairs = ex.keys_pairs(n)
    a = ex.arrays()
    order = a['order'][:n]
    k = np.stack([(keys >> 32) >> 1, keys & 0xFFFFFFFF, (keys >> 32) & 1], 1)
    np.savez_compressed(fn, keys=k, y=y, rho=a['rho'][order], npart=a['npart'][order],
                        dmax=a['lev'][order], pairs=pairs, q=ex.q)


def run(geo, q, tmax, n0=2000, nmax=10**9, fac=math.sqrt(2), snap=None, out=sys.stdout,
        two_phase=0, **kw):
    t0 = time.process_time()
    if two_phase:
        kw['cost_floor'] = 1e-7
    ex = E.Explorer(q, geo, **kw)
    y, N = None, n0
    if two_phase:
        # phase 1: exactly the forced region (floor costs only), then reprice by amplitude
        n = ex.grow(10**8, tau_max=1e-4)
        r, y = S.solve(ex, n)
        ex.reprice(y)
        N = max(N, 2 * n)
    while True:
        tb = time.process_time()
        n = ex.grow(int(N))
        r, y = S.solve(ex, n, v0=y)
        a = ex.arrays()
        r.update(geo=geo, q=q, opts=kw, cpu=round(time.process_time() - t0, 2),
                 seen=len(ex.st['cost']), tau=float(a['cost'][a['order'][n - 1]]))
        r['lev'] = S.lev_breakdown(ex, n, y)
        print(json.dumps(r), file=out, flush=True)
        dt = time.process_time() - tb
        if n < int(N) or N * fac > nmax or time.process_time() - t0 + 2.2 * dt > tmax:
            break
        N *= fac
    if snap:
        save_snapshot(ex, n, y, snap)
    return ex, y


if __name__ == '__main__':
    geo, q, tmax = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    kw = {}
    for a in sys.argv[4:]:
        k, v = a.split('=')
        kw[k] = v if k == 'snap' else (int(v) if k in ('full', 'mode', 'n0', 'nmax', 'lmax', 'pmax', 'full2', 'fullp', 'two_phase') else float(v))
    run(geo, q, tmax, **kw)
