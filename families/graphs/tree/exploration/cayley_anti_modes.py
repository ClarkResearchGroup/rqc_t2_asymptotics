#!/usr/bin/env python3
"""Exact mode expansion of the Aut-symmetric sector: anti(T)=sum_k w_k lam_k^T,
w_k = psi_k(o0)^2/pi(o0), from sparse eigsh of the symmetrised lumped chain.
usage: cayley_anti_modes.py d n K [q]   -> results/cayley_anti/modes_d{d}_n{n}_q{q}.json
Needs a single-root-shape factorisation (no expansion): n=4..23 Cayley, n<=~21 binary."""
import os, sys, json, time
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
import cayley_anti_lib as C
from cayley_anti_lib import SL, HERE
d, n, K = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
q = int(sys.argv[4]) if len(sys.argv) > 4 else 2
F = SL.build(n, 'same', None, d=d, q=q, cap=10**9, query='all_zero')
assert F.dims == (1, F.dim) or (len(F.dims) == 2 and F.dims[0] == 1), F.dims
kern = C.edge_kernel(q, 'same')
pim = SL.pi_mass(F).ravel()
# transfer matrix in mass coordinates, from internal_op of the root shape
root = F.shape_roots[0]
M, ne = SL.internal_op(root, F.children, F.iso, F.shapes, kern)
P = (M / (n - 1)).tocsr()
live = np.flatnonzero(pim > 0)
o0 = SL.index_of(F, F.query_mask)[1]
P = P[live][:, live]; pim = pim[live]; o0 = int(np.searchsorted(live, o0))
res = abs(pim @ P - pim).max() / pim.max()
assert res < 1e-10, res
Dh = np.sqrt(pim)
S = sp.diags(Dh) @ P @ sp.diags(1 / Dh)
S = (S + S.T) / 2
t0 = time.time()
if S.shape[0] < 3000:
    w, V = np.linalg.eigh(S.toarray()); order = np.argsort(-w)[:K + 1]; w = w[order]; V = V[:, order]
else:
    w, V = sla.eigsh(S, k=K + 1, which='LA', tol=1e-12); order = np.argsort(-w); w = w[order]; V = V[:, order]
modes = []
for k in range(1, len(w)):
    wk = float(V[o0, k]**2 / pim[o0])
    modes.append(dict(lam=float(w[k]), gap=float((n - 1)*(1 - w[k])), w=wk))
tot = sum(m['w'] for m in modes)
print(f"d={d} n={n} dim={S.shape[0]} lam0={w[0]:.12f} sum w={tot:.4f} ({time.time()-t0:.0f}s)")
for m in modes[:min(K, 25)]:
    print('  gap=%.4f w=%.4f' % (m['gap'], m['w']))
json.dump(dict(d=d, n=n, q=q, modes=modes), open(os.path.join(HERE, 'results', 'cayley_anti', f'modes_d{d}_n{n}_q{q}.json'), 'w'))
