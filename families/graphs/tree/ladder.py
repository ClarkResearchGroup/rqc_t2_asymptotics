#!/usr/bin/env python3
"""CLI for ttn_qsolve.ladder_readout:
  python ladder.py --n 31 --q 4 --chi 24 --E_target ... --state 1=path 0.5=path ...
Writes results/ttn_qgauge/ladder_q{q}_n{n}_chi{chi}{tag}.json."""
import argparse, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ttn_qsolve import ladder_readout, RESULTS_DIR

ap = argparse.ArgumentParser()
ap.add_argument('--n', type=int); ap.add_argument('--q', type=int); ap.add_argument('--chi', type=int)
ap.add_argument('--E_target', type=float); ap.add_argument('--state', nargs='+')
ap.add_argument('--nsamp', type=int, default=100000); ap.add_argument('--z_alpha', type=float, default=None)
ap.add_argument('--s_alpha', type=float, default=None); ap.add_argument('--win', type=float, default=8.0)
ap.add_argument('--tag', default='')
a = ap.parse_args()
states = {float(s.split('=')[0]): s.split('=')[1] for s in a.state}
o = ladder_readout(a.n, a.q, a.chi, states, a.E_target, nsamp=a.nsamp, z_alpha=a.z_alpha,
                   s_alpha=a.s_alpha, win=a.win)
fn = os.path.join(RESULTS_DIR, f'ladder_q{a.q}_n{a.n}_chi{a.chi}{a.tag}.json')
json.dump(o, open(fn, 'w'), indent=1, default=str)
print(json.dumps({k: v for k, v in o.items() if k not in ('lnh', 'src')}, default=str))
