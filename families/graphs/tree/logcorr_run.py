#!/usr/bin/env python3
"""logcorr_run.py -- wrappers that send count_tv2 / cover_mc output to results/logcorr/.
  python logcorr_run.py tv q h N seed budget a_lo a_hi nt      (count_tv2.run, DEFW weights 4,0;4,16;8,64)
  python logcorr_run.py cover q h N seed budget                (cover_mc.run, G samples)
"""
import os, sys
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1')
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
OUT = os.path.join(HERE, 'results', 'logcorr', os.environ.get('LOGCORR_SUB', '')); os.makedirs(OUT, exist_ok=True)
if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'tv':
        import count_tv2 as C
        C.OUT = OUT
        q, h, N, seed = map(int, sys.argv[2:6])
        C.run(q, h, N, seed, float(sys.argv[6]), float(sys.argv[7]), float(sys.argv[8]), int(sys.argv[9]), [(4, 0), (4, 16), (8, 64)])
    else:
        import cover_mc as M
        M.OUT = OUT
        q, h, N, seed = map(int, sys.argv[2:6])
        M.run(q, h, N, seed, float(sys.argv[6]), chunk=int(sys.argv[7]) if len(sys.argv) > 7 else 500)
