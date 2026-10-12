#!/usr/bin/env python3
"""muq_run.py: E1 = mu_n from ttn_dmrg.run_one, no MC.  usage: muq_run.py q n chi [tol] [sweeps]
Appends one JSON line to results/guess_var/ttn.jsonl."""
import os, sys, json, time
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[v] = '1'
import ttn_dmrg as T
q = float(sys.argv[1]); n = int(sys.argv[2]); chi = int(sys.argv[3])
tol = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-12
sweeps = int(sys.argv[5]) if len(sys.argv) > 5 else 6
_fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results/guess_var/ttn.jsonl')
if os.path.exists(_fn):
    for _l in open(_fn):
        _d = json.loads(_l)
        if (_d['q'], _d['n'], _d['chi']) == (q, n, chi):
            print('already done', q, n, chi); sys.exit(0)
t0 = time.time()
res, tt = T.run_one(n, q, chi, sweeps=sweeps, mc=0, verbose=False, tol=tol, cap=600.0)
out = dict(q=q, n=n, chi=chi, tol=tol, E_S=res['E_S'][0], E_A=res['E_A'][0], hist=res['E_hist'],
           status=res['status'], wall=time.time()-t0)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results/guess_var/ttn.jsonl'), 'a') as f:
    f.write(json.dumps(out) + '\n')
print(json.dumps(out))
