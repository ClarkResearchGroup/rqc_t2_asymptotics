"""Check engine.py against leaf_local.py / root_local.py: same states, same eigenvalue, same f0."""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
import engine as E, solve as S
import leaf_local as LL, root_local as RL

def ref_root(q, tau):
    ex = RL.RootExplorer(q, None, sector='sub2', Dfull=3); ex.grow(tau)
    r, V = RL.solve(ex, k=1, with_S=False)
    return r['n'], r['modes'][0]['lam'], r['modes'][0]['w'], ex

def ref_canopy(q, tau):
    ex = LL.Explorer(q, None, Lfull=3); ex.grow(tau)
    r = LL.solve(ex, k=1)
    return r['n'], r['modes'][0]['lam'], r['modes'][0]['omega'], ex

for q in [2.0, 3.0]:
    for geo, ref, tau in [('root', ref_root, 6.0), ('canopy', ref_canopy, 5.0)]:
        t0 = time.process_time(); n0, l0, w0, rex = ref(q, tau); t1 = time.process_time()
        ex = E.Explorer(q, geo, full=3)
        ex.grow(10**9, tau_max=tau); t2 = time.process_time()
        r, y = S.solve(ex)
        print(geo, q, 'ref n=%d lam=%.12f f0^2=%.10f (%.1fs)' % (n0, l0, w0, t1 - t0),
              '| fast n=%d lam=%.12f f0^2=%.10f (%.2fs) seen %d vs %d' % (r['N'], r['lam'], r['f0sq'], t2 - t1, len(ex.st['cost']), len(rex.reps)))
