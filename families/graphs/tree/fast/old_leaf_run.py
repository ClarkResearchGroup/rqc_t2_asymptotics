#!/usr/bin/env python3
"""old_leaf_run.py -- timing reference: leaf_local.py in its documented production setting
(leaf_local_run.py: Lfull = 3, checkpoints at x1.4 orbit growth), printing one JSON line per
checkpoint with wall time t.  Usage: python old_leaf_run.py q tmax"""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import leaf_local as LL
q, tmax = float(sys.argv[1]), float(sys.argv[2])
t0 = time.time()
ex = LL.Explorer(q, None, Lfull=3)
last = 0
for tau in np.arange(1.0, 80.0, 0.5):
    tb = time.time()
    n = ex.grow(tau)
    if n < 1.4 * last:
        continue
    last = n
    r = LL.solve(ex, k=1)
    m = r['modes'][0]
    print(json.dumps(dict(n=n, t=round(time.time() - t0, 2), lam=m['lam'], omega=m['omega'],
                          resid=m['resid'])), flush=True)
    if time.time() - t0 + 4 * (time.time() - tb) > tmax:
        break
