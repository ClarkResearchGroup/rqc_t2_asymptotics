import sys, time, json
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, engine as E, solve as S
geo, q, E0, full = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
ex = E.Explorer(q, geo, full=full, mode=1, E0=E0)
y = None
res = {}
for N in [125000, 250000, 500000, 1000000, 2000000]:
    n = ex.grow(N)
    r, y = S.solve(ex, n, v0=y)
    a = ex.arrays(); order = a['order'][:n]
    lev = a['lev'][order]; npt = a['npart'][order]; cst = a['cost'][order]
    g = np.sqrt(a['rho'][order]) * ex.x ** npt
    c = y * g
    tab = {}
    for L in np.unique(lev):
        for k in np.unique(npt[lev == L]):
            m = (lev == L) & (npt == k)
            tab[(int(L), int(k))] = float(c[m].sum())
    res[n] = tab
    print(json.dumps(dict(N=n, tau=float(cst.max()), lam=r['lam'], pt2=r['pt2'], f0sq=r['f0sq'], f0csq=r['f0csq'], cpu=time.process_time())), flush=True)
ns = sorted(res)
keys = sorted(set(k for t in res.values() for k in t))
print('level npart  ' + '  '.join('%9d' % n for n in ns))
for L in sorted(set(k[0] for k in keys)):
    row = [sum(v for kk, v in res[n].items() if kk[0] == L) for n in ns]
    print('L=%2d all   ' % L + '  '.join('%9.6f' % v for v in row))
for k in sorted(set(k[1] for k in keys)):
    row = [sum(v for kk, v in res[n].items() if kk[1] == k) for n in ns]
    print('np=%2d      ' % k + '  '.join('%9.6f' % v for v in row))
