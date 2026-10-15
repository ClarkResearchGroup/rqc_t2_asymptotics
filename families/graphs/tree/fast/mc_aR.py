#!/usr/bin/env python3
"""
mc_aR.py -- E_pi|f1| and a_R = |f1(0)| E_pi|f1| for the root mode.  Builds the root-sector
truncation with engine.py (mode 1, no forced region), saves a snapshot in root_local_mc.py's
format and runs its Monte Carlo (product measure, exact evaluation of G from the lumped
expansion, control variates G and G^2), keeping orbits with all members at depth <= Dmc
(the dropped L2 mass m moves E|G| by at most sqrt(m)).  Truncation drift: the same MC at a
second, larger truncation with the same seed (common random numbers) and fewer samples.
Usage: python mc_aR.py q E0 n_main Ns n_big Ns_big [Dmc] [seed]
"""
import sys, os, json, time, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import numpy as np
import engine as E, solve as S, trace as T
import root_local_mc as MC

a = sys.argv[1:]
q, E0, n1, N1, n2, N2 = float(a[0]), float(a[1]), int(a[2]), int(float(a[3])), int(a[4]), int(float(a[5]))
Dmc = int(a[6]) if len(a) > 6 else 7
seed = int(a[7]) if len(a) > 7 else 0
ex = E.Explorer(q, 'root', mode=1, E0=E0, full=0)
y = None
for n, Ns in ((n1, N1), (n2, N2)):
    t0 = time.time()
    ex.grow(n)
    r, y = S.solve(ex, ex.n, v0=y)
    fn = os.path.join(HERE, 'results', f'snap_root_q{q:g}_{ex.n}.npz')
    T.save_snapshot(ex, ex.n, y, fn)
    snap = dict(np.load(fn)); snap['q'] = float(snap['q'])
    m = MC.mc(snap, Ns, Dmc, seed, tmax=1e9)
    m.update(q=q, n=ex.n, lam=r['lam'], w=r['f0sq'], wc=r['f0csq'], resid=r['resid'],
             aR=math.sqrt(r['f0sq']) * m['E_abs'], wall=round(time.time() - t0, 1))
    print(json.dumps(m), flush=True)
