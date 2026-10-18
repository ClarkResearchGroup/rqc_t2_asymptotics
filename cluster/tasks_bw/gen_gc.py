#!/usr/bin/env python3
"""Task list for the compressed route on the group computer. Run from repo root (rqc-t2 python)."""
import math, sys
sys.path.insert(0, '.')
from families.brickwork import exact_push as X
R = 'families/brickwork/exact_results/compressed'
CMD = '$PY families/brickwork/compressed_run.py'
def lam(cell, n): return math.sqrt(X.ens_of(cell).predicted_period_lam1(n, 2))
def Tdepth(cell, n, sector):
    A = 100.0*n if sector == 'same' else 2.0*4.0**n
    return (max(60, math.ceil(math.log(A/1e-6)/math.log(1/lam(cell, n))) + 4)) | 1
def reps(m, per): return (2**m/(2*m) if per else 2**(m-1))
# (cell, sector) -> max n in the main plan; extras at the end if time remains
PLAN = {('open', 'same'): 36, ('open', 'mixed'): 34, ('periodic', 'same'): 40, ('periodic', 'mixed'): 40}
EXTRA = {('periodic', 'same'): 42, ('open', 'mixed'): 36}
def tasks_for(cell, sector, n):
    m = n//2; T = Tdepth(cell, n, sector)
    h = reps(m, cell == 'periodic')*T*8e-4*2**(m-16)*m/16/3600
    nch = max(1, math.ceil(h*2))
    return [f'[ -f {R}/cc_{cell}_n{n}_{sector}_c{k}.npz ] || {CMD} classes cell={cell} n={n} sector={sector} '
            f'chunk={k} nchunks={nch} T={T} cols=32 out={R}/cc_{cell}_n{n}_{sector}_c{k}.npz' for k in range(nch)], h
def single(cell, n):
    lab = '0,dom'
    return (f'[ -f {R}/single_{cell}_n{n}.json ] || {CMD} single cell={cell} n={n} labels={lab} T_cap=250 '
            f'eps_stop=5e-4 out={R}/single_{cell}_n{n}.json')
lines, tot = [], 0.0
for n in (44, 48):                                   # cheap singles first
    for cell in ('open', 'periodic'): lines.append(single(cell, n))
for n in range(18, 42, 2):
    for (cell, sector), nmax in PLAN.items():
        if n <= nmax:
            t, h = tasks_for(cell, sector, n); lines += t; tot += h
for n in (52, 56):
    for cell in ('open', 'periodic'): lines.append(single(cell, n))
extra = []
for (cell, sector), nmax in EXTRA.items():
    for n in range(nmax - 0, nmax + 1, 2):
        t, h = tasks_for(cell, sector, n); extra += t; tot += h
lines += extra
for cell in ('open', 'periodic'): lines.append(single(cell, 60))
open('cluster/tasks_bw/gc_tasks.txt', 'w').write('\n'.join(lines) + '\n')
print(len(lines), 'tasks; class work (laptop-8-thread hours, incl extras):', round(tot, 1))
