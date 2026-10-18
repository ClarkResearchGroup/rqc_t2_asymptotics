#!/usr/bin/env python3
"""Generate weekend task lists (run with the rqc-t2 env on the laptop):
   weekend/gc_tasks.jsonl (group computer, priority order) and weekend/cc_tasks.txt (campus, one command per line).
Cost model: wall ~ 6e-8 s * dim * T_final (contended, float64); mem ~ 45 B * dim (measured ~34 B/state strong,
allzero ~60 B/state)."""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..'))
from families.graphs.tree import run_shape as R

C = 6e-8
def tfin(n, sector): return (800 + 25*(n-32)) if sector == 'same' else (1500 + 40*(n-32))
def strong(n, sector, rep, dim):
    return dict(name=f'strong_n{n}_{sector}_site{rep}', kind='strong', n=n, sector=sector, dim=dim,
                wall=C*dim*tfin(n, sector)*(1 if n > 0 else 1), mem=45e-9*dim*1.0 + 0.5,
                out=f'strong_n{n}_{sector}_site{rep}.json', args=['strong', str(n), sector, str(rep)])
def allz(n, dim):
    return dict(name=f'allzero_n{n}', kind='allzero', n=n, dim=dim, wall=C*1.6*dim*tfin(n, 'same'),
                mem=60e-9*dim + 0.5, out=f'allzero_n{n}_same.json', args=['allzero', str(n), 'same'])
def rel(n, site, dim):
    T = int(1.9*(2370 + 270*(n-24)))   # to stop=1e-5 (rel 1e-3 crossing ~2370 at n=24, ~+270/n)
    return dict(name=f'relstrong_n{n}_site{site}', kind='relstrong', n=n, dim=dim, wall=C*1.5*dim*T,
                mem=80e-9*dim + 0.5, out=f'relstrong_n{n}_mixed_site{site}.json', args=['relstrong', str(n), str(site)])

merged = json.load(open(os.path.join(os.path.dirname(__file__), '..', 'results', 'shape_lumped_merged.json')))
arg_site = {r['n']: r['argmax_site'] for r in merged['rows'] if r['sector'] == 'mixed' and r['complete']}
arg_site[32] = arg_site[33] = 31          # leaf, deepest, f32 partial data (checked after f64 run)

CAMPUS_STRONG_SKIP = {23}                 # n=32 same site 23 (260M) too long for 4 h
cc, gc_main, gc_alz, gc_rel, gc_34 = [], [], [], [], []
for n in (32, 33, 34):
    for g in R.site_orbits(n):
        rep, dim = g[0], R.dim_of(n, g[0])
        for sector in ('mixed', 'same'):
            t = strong(n, sector, rep, dim)
            if n == 32 and sector == 'same' and rep not in CAMPUS_STRONG_SKIP:
                cc.append(t)
            else:
                (gc_34 if n == 34 else gc_main).append(t)
for n in (32, 33):
    cc.append(allz(n, R.dim_of(n, None)))
for n in (34, 35, 36, 37):
    gc_alz.append(allz(n, R.dim_of(n, None)))
for n in range(25, 30):
    cc.append(rel(n, arg_site[n], R.dim_of(n, arg_site[n])))
for n in range(30, 34):
    gc_rel.append(rel(n, arg_site[n], R.dim_of(n, arg_site[n])))
gc_main.sort(key=lambda t: -t['wall'])
gc_34.sort(key=lambda t: -t['wall'])
order = gc_main + gc_alz + gc_rel + gc_34
with open(os.path.join(os.path.dirname(__file__), 'gc_tasks.jsonl'), 'w') as f:
    for t in order: f.write(json.dumps(t) + '\n')
cc.sort(key=lambda t: -t['wall'])
with open(os.path.join(os.path.dirname(__file__), 'cc_tasks.txt'), 'w') as f:
    for t in cc: f.write('$PY families/graphs/tree/weekend_run.py ' + ' '.join(t['args']) + '\n')
json.dump(cc, open(os.path.join(os.path.dirname(__file__), 'cc_tasks_meta.json'), 'w'), indent=0)
for name, L in (('gc', order), ('cc', cc)):
    print(name, len(L), 'tasks, CPU-h', sum(t['wall'] for t in L)/3600, 'max wall h', max(t['wall'] for t in L)/3600,
          'max mem GB', max(t['mem'] for t in L))
for t in cc: print(' cc', t['name'], round(t['wall']/3600, 2), 'h', round(t['mem'], 1), 'GB')
