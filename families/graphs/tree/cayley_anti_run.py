#!/usr/bin/env python3
"""Driver: exact Aut-lumped anticoncentration crossings.
usage: cayley_anti_run.py d q n1 n2 ...   (d=3 Cayley, d=2 binary)
Writes results/cayley_anti/anti_d{d}_n{n}_q{q}.json."""
import os, sys, json, time
os.environ.setdefault('OMP_NUM_THREADS', '1')
from cayley_anti_lib import anti_curve, crossing, HERE
EPS = (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6)
d, q = int(sys.argv[1]), int(sys.argv[2])
os.makedirs(os.path.join(HERE, 'results', 'cayley_anti'), exist_ok=True)
for n in map(int, sys.argv[3:]):
    t0 = time.time()
    r = anti_curve(n, d, q=q, stop=1e-6, budget=500.0, verbose=False)
    r['crossing'] = {str(e): crossing(r['anti'], e) for e in EPS}
    r['eps_final'] = r['anti'][-1]
    fn = os.path.join(HERE, 'results', 'cayley_anti', f'anti_d{d}_n{n}_q{q}.json')
    json.dump(r, open(fn, 'w'))
    print(f"d={d} n={n} q={q} dim={r['dim']} T_final={r['T_final']} timed_out={r['timed_out']} "
          f"wall={r['wall_s']:.0f}s " + ' '.join(f"{e:g}:{r['crossing'][str(e)]}" for e in EPS), flush=True)
