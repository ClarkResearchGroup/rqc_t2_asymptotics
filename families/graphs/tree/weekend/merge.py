#!/usr/bin/env python3
"""Summarise results/weekend/*.json (after fetching from gc and/or campus into the same dir).
   python weekend/merge.py  -> table on stdout + results/weekend_merged.json"""
import glob, json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..'))
from families.graphs.tree import run_shape as R
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
rows = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(D, 'weekend', '*.json')))]
out = dict(strong=[], allzero=[], relstrong=[])
by = {}
for r in rows:
    if r.get('task') == 'strong': by.setdefault((r['n'], r['sector']), []).append(r)
    elif r.get('task') == 'allzero': out['allzero'].append(r)
    elif r.get('task') == 'relstrong': out['relstrong'].append(r)
print('additive_strong = measurable_strong (max over site orbits, single-zero rows, float64, exact)')
for (n, sec), L in sorted(by.items()):
    need = len(R.site_orbits(n)); best = max(L, key=lambda r: r['T_reach_0_001'])
    comp = len(L) == need
    print(f'n={n} {sec}: {len(L)}/{need} orbits, max T_reach(1e-3)={best["T_reach_0_001"]:.3f} at site {best["marked"]} '
          f'({"COMPLETE exact" if comp else "PARTIAL lower bound"})')
    out['strong'].append(dict(n=n, sector=sec, n_done=len(L), n_orbits=need, complete=comp,
                              T_reach_max=best['T_reach_0_001'], argmax_site=best['marked'],
                              per_site={r['marked']: r['T_reach_0_001'] for r in L},
                              label='exact' if comp else 'lower bound'))
for r in sorted(out['allzero'], key=lambda r: r['n']):
    c = r['crossing']; print(f'allzero n={r["n"]}: ' + ' '.join(f'{k}={v["0.001"]:.2f}' for k, v in c.items()) + ' (exact, same sector)')
for r in sorted(out['relstrong'], key=lambda r: r['n']):
    print(f'relstrong n={r["n"]} site {r["marked"]}: {r["crossing"]["relative_strong_orbit_max"]["0.001"]:.2f} (exact at this row; site = additive argmax assumption)')
json.dump(out, open(os.path.join(D, 'weekend_merged.json'), 'w'), indent=1)
