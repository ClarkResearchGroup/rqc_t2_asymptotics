#!/usr/bin/env python3
"""
leaf_local_run.py -- production driver for leaf_local.py (Dijkstra growth, checkpoints
whenever the orbit count has grown by >= 1.4x).  Writes results/leaf_local/<tag>.json.

usage: leaf_local_run.py q Lr|inf Lfull k [target] [tmax]
  Lr = inf: canopy tree (nu2, omega_inf);  Lr = d+1: complete tree, cherry-top depth d.
  k modes are computed; the followed mode is the lowest (target omitted) or the one
  nearest the target eigenvalue.
"""
import sys, os, json, time, signal
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import leaf_local as LL

signal.alarm(600)
q = float(sys.argv[1])
Lr = None if sys.argv[2] == 'inf' else int(sys.argv[2])
Lfull, k = int(sys.argv[3]), int(sys.argv[4])
target = float(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[5] != '-' else None
tmax = float(sys.argv[6]) if len(sys.argv) > 6 else 540
tag = f"run_q{q:g}_L{sys.argv[2]}_f{Lfull}"
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'leaf_local', tag + '.json')

t0 = time.time()
ex = LL.Explorer(q, Lr, Lfull=Lfull)
hist, last, dt = [], 0, 0.0
for tau in np.arange(1.0, 80.0, 0.5):
    tb = time.time()
    n = ex.grow(tau)
    if n < 1.4 * last:
        continue
    last = n
    r = LL.solve(ex, k=k)
    mi = LL.pick_mode(r, target)
    for m in r['modes']:
        m.pop('mass_by_level', None); m.pop('mass_by_npart', None)
    r.update(tau=float(tau), t=round(time.time() - t0, 2), seen=len(ex.reps), mode=mi)
    hist.append(r)
    m = r['modes'][mi]
    print(json.dumps(dict(tau=float(tau), n=n, t=r['t'], lam=[x['lam'] for x in r['modes']],
                          omega=[x['omega'] for x in r['modes']], mode=mi, resid=m['resid'])),
          flush=True)
    json.dump(dict(q=q, Lr=Lr, Lfull=Lfull, k=k, target=target, params=LL.params(q),
                   history=hist), open(out, 'w'))
    dt = time.time() - tb
    if time.time() - t0 + 4 * dt > tmax:
        break
print('done', round(time.time() - t0, 1), 's', flush=True)
