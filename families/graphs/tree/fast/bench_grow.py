"""Per-state cost of engine growth vs size (no solves)."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import engine as E
geo, q = sys.argv[1], float(sys.argv[2])
kw = dict(mode=1, E0=float(sys.argv[3]), full=int(sys.argv[4]))
ex = E.Explorer(q, geo, **kw)
ex.grow(2000)
last_n, t = ex.n, time.process_time()
for N in [25000, 50000, 100000, 200000, 400000, 800000, 1600000]:
    ex.grow(N)
    t2 = time.process_time()
    print(N, 'us/state %.1f' % (1e6 * (t2 - t) / (ex.n - last_n)), 'seen/final %.2f' % (len(ex.st['cost']) / ex.n),
          'codes', len(ex.st['mult']), flush=True)
    last_n, t = ex.n, t2
