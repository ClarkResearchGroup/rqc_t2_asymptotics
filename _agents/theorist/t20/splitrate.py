"""Is the splitting C n^a q^-n ?  Richardson the LOCAL rate in 1/n."""
import numpy as np
from math import log
D = {  # q -> [(n, split)] from splitting.py, exact-arithmetic eigensolve
 2: [(16,1.482e-2),(24,3.410e-4),(32,3.958e-6),(40,3.428e-8),(48,2.510e-10)],
 3: [(16,6.905e-4),(24,8.096e-7),(32,4.721e-10),(40,1.955e-13),(48,6.604e-17)],
 5: [(16,8.279e-6),(24,3.188e-10),(32,5.102e-15),(40,5.176e-20),(48,3.976e-25)],
}
for q, rows in D.items():
    n = np.array([r[0] for r in rows], float); d = np.log([r[1] for r in rows])
    nb = 0.5*(n[1:] + n[:-1]); loc = -(d[1:] - d[:-1])/(n[1:] - n[:-1])
    # r(n) = A - a/n  ->  A from consecutive pairs
    A = [(loc[i+1]*(1/nb[i]) - loc[i]*(1/nb[i+1]))/((1/nb[i]) - (1/nb[i+1]))
         for i in range(len(loc)-1)]
    a = [(loc[i+1]-loc[i])/((1/nb[i]) - (1/nb[i+1])) for i in range(len(loc)-1)]
    print(f'q={q}  ln q = {log(q):.5f}')
    print(f'   local rates  : {" ".join("%.5f"%x for x in loc)}')
    print(f'   1/n-extrap A : {" ".join("%.5f"%x for x in A)}   '
          f'-> last {A[-1]:.5f}  ({A[-1]/log(q):.4f} x ln q)')
    print(f'   implied a    : {" ".join("%.3f"%x for x in a)}  (still drifting)')
