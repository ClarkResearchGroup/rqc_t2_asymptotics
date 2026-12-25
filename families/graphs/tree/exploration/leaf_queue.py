#!/usr/bin/env python3
"""leaf_queue.py -- sequential job queue for leaf_mc.py (run as one worker; start two in parallel at most).
usage: python leaf_queue.py A|B"""
import os, sys, subprocess, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import leaf_theory as LT
HERE = os.path.dirname(os.path.abspath(__file__))
PY = '/opt/miniconda3/envs/rqc-t2/bin/python'
T6 = {2: (33.8, 46.8), 3: (24.9, 32.4), 4: (22.4, 28.5)}      # pilot h=6: t_best(y=.25), t_cover(y=.5)
BUD = {4: 40, 5: 60, 6: 200, 7: 240, 8: 360, 9: 600, 10: 600, 11: 600}
NCAP = {4: 4_000_000, 5: 3_000_000}
JOBS = {'A': [(2, h) for h in (4, 5, 6, 7, 8, 9, 10)] + [(3, h) for h in (4, 5, 6, 7)],
        'C': [(4, 11), (2, 11)],
        'B': [(4, h) for h in (4, 5, 6, 7, 8, 9, 10)] + [(3, h) for h in (8, 9, 10)]}


def params(q, h):
    G = LT.Law(q)
    lo = 0.88 * (T6[q][0] + (h - 6) * 0.9 * G.leaf_corr(0.25)[0])
    hi = 1.08 * (T6[q][1] + (h - 6) * G.leaf_corr(0.5)[0])
    return lo / h, hi / h


if __name__ == '__main__':
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1')
    for q, h in JOBS[sys.argv[1]]:
        a, b = params(q, h)
        log = os.path.join(HERE, 'results', 'leaf_path', 'logs', f'run_q{q}_h{h}.log')
        cmd = [PY, 'leaf_mc.py', 'run', str(q), str(h), str(NCAP.get(h, 10**9)), '9', str(BUD[h]), f'{a:.4f}', f'{b:.4f}', '50']
        print(time.strftime('%H:%M:%S'), ' '.join(cmd), flush=True)
        with open(log, 'w') as f:
            subprocess.run(cmd, cwd=HERE, env=env, stdout=f, stderr=subprocess.STDOUT)
    print('QUEUE DONE', flush=True)
