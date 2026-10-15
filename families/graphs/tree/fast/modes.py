"""Compare truncation orders at equal state counts: python modes.py geo q Nmax spec..."""
import sys, os, time, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import engine as E, solve as S
geo, q, Nmax = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
for spec in sys.argv[4:]:
    kw = dict(eval('dict(' + spec + ')'))
    t0 = time.process_time()
    ex = E.Explorer(q, geo, **kw)
    y, N = None, 4000
    while N <= Nmax:
        n = ex.grow(int(N))
        r, y = S.solve(ex, n, v0=y)
        print(json.dumps(dict(spec=spec, N=n, cpu=round(time.process_time() - t0, 1), lam=r['lam'], pt2=r['pt2'],
                              f0sq=r['f0sq'], f0csq=r['f0csq'], resid=r['resid'])), flush=True)
        if n < int(N): break
        N *= 2
