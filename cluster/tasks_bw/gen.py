#!/usr/bin/env python3
"""Generate task files for the brickwork exact push. Run from repo root with the rqc-t2 python."""
import math, sys
sys.path.insert(0, '.')
from families.brickwork import exact_push as X
R = 'families/brickwork/exact_results'
cmdp = '$PY families/brickwork/exact_push.py'
def lam(cell, n):
    return math.sqrt(X.ens_of(cell).predicted_period_lam1(n, 2))
def Tdepth(cell, n, sector):
    A = 100.0*n if sector == 'same' else 2.0*4.0**n
    T = max(60, math.ceil(math.log(A/1e-7)/math.log(1/lam(cell, n))) + 4)
    return T | 1                       # odd
def c_cost(n): return 0.0003*4**((n - 16)/2)
tasks, est = [], []
for n in range(18, 27, 2):
    ncls = len(X.class_reps_reflected(n, 'same', False, True))
    for cell in ('open', 'periodic'):
        for sector in ('same', 'mixed'):
            T = Tdepth(cell, n, sector)
            per = 1800.0/(T*c_cost(n))
            nch = max(1, math.ceil(ncls/per))
            for k in range(nch):
                out = f'{R}/main/dc_{cell}_n{n}_{sector}_c{k}.npz'
                tasks.append(f'[ -f {out} ] || {cmdp} dense_classes cell={cell} n={n} '
                             f'sector={sector} chunk={k} nchunks={nch} T={T} out={out}')
                est.append(ncls/nch*T*c_cost(n))
open('cluster/tasks_bw/main.txt', 'w').write('\n'.join(tasks) + '\n')
print(len(tasks), 'class tasks; est task-hours', sum(est)/3600, 'max task min', max(est)/60)
for n in range(18, 27, 2):
    print(n, [(cell, sec, Tdepth(cell, n, sec)) for cell in ('open', 'periodic') for sec in ('same', 'mixed')])
# singles
st = []
for cell in ('open', 'periodic'):
    for n in range(24, 33):
        if cell == 'periodic' and n % 2: continue
        labels = 'dom,0' if n <= 30 else '0'
        # put label 0 first: engine column 0 is the anticoncentration label
        labels = '0,dom' if n <= 30 else '0'
        out = f'{R}/main/single_{cell}_n{n}.json'
        st.append(f'[ -f {out} ] || {cmdp} dense_single cell={cell} n={n} labels={labels} T_cap=250 eps_stop=5e-4 out={out}')
open('cluster/tasks_bw/single.txt', 'w').write('\n'.join(st) + '\n')
print(len(st), 'single tasks')
