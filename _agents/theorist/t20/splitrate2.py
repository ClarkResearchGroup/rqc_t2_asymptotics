"""Redo the rate at FULL precision (no round-trip through printed digits) and
with the three-parameter form -ln(split) = n L - a ln n - ln C.
Question: does L/ln q go to 1, or does it sit ~2% high?"""
import sys, pathlib, time
import mpmath as mp
from math import log
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from splitting import weight_chain_exact, block_top

mp.mp.dps = 120
NS = list(range(16, 65, 8))
for q in (2, 3, 5):
    S = {}
    for n in NS:
        t0 = time.time()
        W = weight_chain_exact(n, q)
        S[n] = abs(block_top(W, n, 0, dps=120) - block_top(W, n, 1, dps=120))
        print(f'  q={q} n={n} split={mp.nstr(S[n],10)}  ({time.time()-t0:.1f}s)',
              flush=True)
    y = {n: -mp.log(S[n]) for n in NS}
    print(f'q={q}  ln q = {log(q):.6f}')
    # three-parameter fit on sliding triples: y = nL - a ln n - lnC
    for i in range(len(NS) - 2):
        ns = NS[i:i+3]
        A = mp.matrix([[mp.mpf(n), -mp.log(n), mp.mpf(-1)] for n in ns])
        b = mp.matrix([y[n] for n in ns])
        L, a, lnC = mp.lu_solve(A, b)
        print(f'   triple {ns}:  L/ln q = {float(L)/log(q):.6f}   a = {float(a):.3f}')
    # local-rate + 1/n Richardson (my original scheme), full precision
    loc = [(0.5*(NS[i]+NS[i+1]), (y[NS[i+1]]-y[NS[i]])/(NS[i+1]-NS[i]))
           for i in range(len(NS)-1)]
    ex = [( (loc[i+1][1]/loc[i+1][0]**0 ) , ) for i in range(0)]
    out = []
    for i in range(len(loc)-1):
        (n1, r1), (n2, r2) = loc[i], loc[i+1]
        A = (r2*(1/mp.mpf(n1)) - r1*(1/mp.mpf(n2)))/((1/mp.mpf(n1)) - (1/mp.mpf(n2)))
        out.append(float(A)/log(q))
    print('   local-rate 1/n extrapolant, L/ln q:',
          ' '.join(f'{v:.6f}' for v in out))
