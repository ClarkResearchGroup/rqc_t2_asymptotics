import sys, time
sys.path.insert(0, '.')
from core import *
q = float(sys.argv[1]); tau = float(sys.argv[2]); N = int(float(sys.argv[3])); Dmc = int(sys.argv[4])
ex = Lumped(q, 'root', 'hop', 3)
ex.grow(tau)
lam, w, y, order = ex.solve()
print('orbits', len(order), 'lam', lam, 'w', w, 'norm2', float(y @ y), flush=True)
t0 = time.time()
E_abs, se, raw, dropped = mc_abs_G(ex, y, order, N=N, Dmc=Dmc)
print(f'q={q} N={N} Dmc={Dmc} E|G|={E_abs:.5f} se={se:.5f} raw={raw:.5f} dropped={dropped:.2e} aR={math.sqrt(w)*E_abs:.5f} t={time.time()-t0:.0f}s', flush=True)
