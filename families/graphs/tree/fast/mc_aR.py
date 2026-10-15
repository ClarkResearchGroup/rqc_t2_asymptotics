#!/usr/bin/env python3
"""
mc_aR.py -- E_pi|f1| and a_R = |f1(0)| E_pi|f1| for the root mode.  Builds the root-sector
truncation with engine.py (mode 1, full 0), saves a snapshot in root_local_mc.py's format and
runs its Monte Carlo (product measure, exact evaluation of G from the lumped expansion,
control variates G and G^2).  Truncation drift is measured by repeating the MC at two
truncations with common random numbers (same seed).
Usage: python mc_aR.py q E0 n_small n_big Nsamples [seed]
"""
import sys, os, json, time, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import numpy as np
import engine as E, solve as S, trace as T
import root_local_mc as MC

q, E0, n1, n2, Ns = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(float(sys.argv[5]))
seed = int(sys.argv[6]) if len(sys.argv) > 6 else 0
ex = E.Explorer(q, 'root', mode=1, E0=E0, full=0)
y = None
for n in (n1, n2):
    t0 = time.process_time()
    ex.grow(n)
    r, y = S.solve(ex, ex.n, v0=y)
    fn = os.path.join(HERE, 'results', f'snap_root_q{q:g}_{ex.n}.npz')
    T.save_snapshot(ex, ex.n, y, fn)
    snap = dict(np.load(fn)); snap['q'] = float(snap['q'])
    m = MC.mc(snap, Ns, None, seed, tmax=1e9)
    m.update(q=q, n=ex.n, lam=r['lam'], w=r['f0sq'], wc=r['f0csq'],
             aR=math.sqrt(r['f0sq']) * m['E_abs'], cpu=round(time.process_time() - t0, 1))
    print(json.dumps(m), flush=True)
