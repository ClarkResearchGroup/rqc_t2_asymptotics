#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact (no eigen-truncation, no rank-2 model) `additive_strong` depth-to-reach
for `graphs/path`, n = 4, 6, 8, 10, 12, 14 -- a direct check of the closed-form
rank-2 model in `results/path__additive_strong__mixed__formula.json` beyond
the n <= 10 range that model's own docstring already gates against a measured
curve (`argmax_valid_to_T`: "the measured curve argmax agrees from the
handover depth to the roundoff floor at n <= 10").

WHY THIS EXISTS.  The cross-family figure (`figures/rank_r_addstrong_cayley.py`,
`figures/lightcone_vs_measured.py`) shows `graphs/path` only through that
closed form.  This script propagates the deviation row exactly, layer by
layer (`shared.solvers.exact_l1_curve`, the same reference every rank-k number
in the repo is gated against -- see `families/graphs/hypercube/exact_addstrong.py`,
whose pattern this mirrors), and reads off `T_reach(eps=1e-3)` the same way
the model does, so the two numbers are comparable without a second convention
in between.

QUERY ROW.  `mixed_form.amp_relative_strong`'s own docstring identifies the
`additive_strong` argmax orbit as the single-zero label at an END of the
chain -- `0 1...1` and its reflection `1...1 0` -- so that is the row this
script propagates. `shared.kernels.apply_layer`'s bit convention has site `i`
at bit `n-1-i` (`mixed_form.label_lr`: `bits[:, i] = (label >> (n-1-i)) & 1`),
so site 0 is the MSB and site n-1 is the LSB.  As a check that this really is
the extremal site and not an artefact of which end got picked, this script
ALSO propagates the single-zero label at the MIDDLE site (`n // 2`) and
reports both; `T_reach` for the headline row is `max` over the two per
`(n, sector)`, and the two are expected to coincide up to floating-point
noise (end >= middle, strictly, once n is large enough to tell them apart)
because the model's own argmax says the end wins.

COST.  `O(T_reach * n * 2^n)` per (site, sector); n=14 is the largest this
script attempts (`2^14` doubles is 128 KiB, propagated for ~O(n^2) layers --
seconds, not minutes).  n=16+ is `graphs/hypercube/exact_addstrong.py`'s
business for `graphs/path`, not this file's (that script already runs a
generic dense check on `graphs/cycle`; it does not touch `graphs/path`,
because `graphs/path`'s own argmax is a family fact, and a fixed cross-family
probe like that script's `b = (1<<n) - 2` would answer a different question
here -- see PATTERN.md's note, echoed in that script's docstring, that the
argmax is family code, not a generic route).
"""

import json
import os
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                         # noqa: E402
from shared import registry as R                        # noqa: E402
from shared import solvers as SV                        # noqa: E402

Q = 2
EPS = 1e-3
STOP = 1e-4                       # propagate until eps(T) < STOP (< EPS)
TMAX = 8192
NS = (4, 6, 8, 10, 12, 14)
HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')


def probe_row(b, n):
    return format(b, f'0{n}b')


def single_zero_label(n, site):
    """ `b` with every bit 1 except `site`'s, which is 0 -- the label
    `mixed_form.py` calls the single-zero label.  Site `i` is bit `n-1-i`
    (see module docstring). """
    return (1 << n) - 1 - (1 << (n - 1 - site))


def exact_row(cell, n, sector, site, site_name, q=Q):
    """ One `(family, n, sector, site)`: exact deviation propagation. """
    mod = R.load(cell)
    kind = SV.LAYER_KIND[mod.LAYER_RULE]
    spec = mod.layers(n)
    got_n = SV.spec_sites(spec, kind)
    assert got_n == n, f'{cell}: layers({n}) names {got_n} sites, not {n}'
    matvec, steps = SV.layer_matvec(spec, kind, n, q, sector)
    assert steps == 1, f'{cell}: expected one layer per call, got {steps}'

    b = single_zero_label(n, site)
    if sector == 'same':
        pi = K.stationary(n, q, 'same', int(bin(b).count('1')) & 1)
    else:
        pi = K.stationary(n, q, 'mixed')
        if pi[b] <= 0:
            b = (1 << n) - 1
    assert pi[b] > 0, f'{cell} n={n} {sector}: query row b={b} is not live'

    t0 = time.perf_counter()
    T, E = SV.exact_l1_curve(matvec, pi, b, TMAX, stop=STOP)
    wall = time.perf_counter() - t0

    reached = float(E[-1]) < EPS
    T_reach = SV.depth_to_reach(T, E, EPS) if reached else None

    sparse = {}
    for i in range(0, len(T), 10):
        sparse[str(int(T[i]))] = float(E[i])
    cross = np.flatnonzero(E <= EPS)
    if cross.size:
        i = int(cross[0])
        for j in (i - 1, i):
            if 0 <= j < len(T):
                sparse[str(int(T[j]))] = float(E[j])

    return dict(
        family=R.folder(cell), n=n, sector=sector, site=site_name,
        b=probe_row(b, n), T_reach_0_001=T_reach,
        eps_curve=dict(sorted(sparse.items(), key=lambda kv: int(kv[0]))),
        eps_final=float(E[-1]), T_final=int(T[-1]), reached_eps=reached,
        route='dense_2n_deviation', wall_s=wall)


def model_T_reach(ns):
    """ Closed-form rank-2 model's `T_reach(1e-3)`, mixed sector,
    `additive_strong`, at the same `n` this script propagates -- computed
    directly with `deliverables.rows` so the comparison is not limited to
    the `n` already on disk in
    `results/path__additive_strong__mixed__formula.json`. """
    import deliverables as D
    recs = D.rows(ns=ns, qs=(2,))
    out = {}
    for r in recs:
        if r['notion'] == 'additive_strong' and r.get('sector') == 'mixed':
            out[r['n']] = r['T_reach_0.001']
    return out


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, nargs='+',
                    help='run only these sizes (default: NS) and write '
                         'exact_addstrong_check_n<...>.json under --outdir '
                         'instead of the standard file')
    ap.add_argument('--outdir', help='required with --n')
    a = ap.parse_args()
    if (a.n is None) != (a.outdir is None):
        ap.error('--n and --outdir go together')
    ns = tuple(a.n) if a.n else NS
    results_dir = os.path.abspath(a.outdir) if a.outdir else RESULTS_DIR
    out_name = ('exact_addstrong_check.json' if not a.n else
                'exact_addstrong_check_n' + '_'.join(map(str, ns)) + '.json')
    sys.path.insert(0, HERE)
    os.makedirs(results_dir, exist_ok=True)
    cell = R.translate('path')

    rows = []
    for n in ns:
        for sector in ('same', 'mixed'):
            for site, name in ((0, 'end'), (n // 2, 'middle')):
                row = exact_row(cell, n, sector, site, name)
                rows.append(row)
                print(f'path n={n:3d} {sector:5s} {name:6s} '
                      f'T_reach(1e-3)={row["T_reach_0_001"]} '
                      f'wall={row["wall_s"]:.3f}s')

    model = model_T_reach(ns)
    comparison = []
    for n in ns:
        for sector in ('same', 'mixed'):
            end = next(r for r in rows
                      if r['n'] == n and r['sector'] == sector
                      and r['site'] == 'end')
            mid = next(r for r in rows
                      if r['n'] == n and r['sector'] == sector
                      and r['site'] == 'middle')
            headline = None
            if end['T_reach_0_001'] is not None or mid['T_reach_0_001'] is not None:
                headline = max(x for x in
                               (end['T_reach_0_001'], mid['T_reach_0_001'])
                               if x is not None)
            rec = dict(n=n, sector=sector,
                      T_reach_end=end['T_reach_0_001'],
                      T_reach_middle=mid['T_reach_0_001'],
                      T_reach_max=headline)
            if sector == 'mixed' and n in model:
                rec['T_reach_model'] = model[n]
                if headline is not None and model[n]:
                    rec['rel_diff'] = (headline - model[n])/model[n]
            comparison.append(rec)
            if sector == 'mixed':
                mstr = (f"model={model.get(n)} "
                       f"rel_diff={rec.get('rel_diff')}")
                print(f'  n={n:3d} exact_max={headline}  {mstr}')

    out = dict(
        generated_by='families/graphs/path/exact_addstrong_check.py',
        q=Q, eps=EPS, route='dense_2n_deviation',
        eps_unit='sum_a |w_T(a)| = 2*TVD (same convention as '
                 'families/graphs/lps/rank_r_sweep_local.py and '
                 'families/graphs/path/deliverables.py)',
        query_row='single-zero label at the chain END (site 0), the '
                  'additive_strong argmax orbit per mixed_form.py; the '
                  'single-zero label at the MIDDLE site (n // 2) is also '
                  'propagated as a check and the headline T_reach is the '
                  'max of the two',
        notion='additive_strong', ns=list(ns),
        comparison_to_closed_form_model=comparison,
        rows=rows)
    p = os.path.join(results_dir, out_name)
    with open(p, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'wrote {p}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
