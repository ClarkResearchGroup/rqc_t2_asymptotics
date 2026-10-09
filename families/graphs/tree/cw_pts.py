#!/usr/bin/env python3
"""cw_pts.py q w tag th1 th2 ... -> results/cw/P_q{q}_w{w}_{tag}.npz  (L at listed thetas; single thread)"""
import os, sys, time
import numpy as np
from cw_fast import Fast
q, w, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; ths = [float(x) for x in sys.argv[4:]]
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'cw')
t0 = time.time(); m = Fast(q, w); print('built', m.n, time.time() - t0, flush=True)
L = []
for x in ths:
    t1 = time.time(); L.append(np.log(m.rho(x))); print(f'th={x:.5f} L={L[-1]:.10f} {time.time()-t1:.1f}s', flush=True)
    np.savez(os.path.join(D, f'P_q{q}_w{w}_{tag}.npz'), th=np.array(ths[:len(L)]), L=np.array(L))
