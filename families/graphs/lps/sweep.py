#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Sweep query labels `b` over Aut(X^{5,3})-orbits with large stabiliser, testing
whether highly symmetric labels dominate additive_strong / relative_weak.

Owned by this script only; does not import or modify `lumped.py`, `orbits.py`
or `autgroup.py` -- it imports from them.  Writes one JSON per (b, sector) to
`results/sweep_b<hex>_<sector>.json`, plus `results/sweep_summary.json`.

BUDGET.  Hard wall-clock cap of 40 minutes for this whole script's compute;
`_BUDGET_SECONDS` below reserves a buffer for the summary/analysis pass.  Each
candidate `b` is processed in priority order (largest |Stab(b)| first, i.e.
cheapest orbit count first); once the running wall time would blow the
budget, remaining candidates are skipped and recorded as such in the summary
rather than silently dropped.

COST MODEL (calibrated against the existing b=0 run, `results/lumped_b0_*.
json`): orbit-finding (`canonical_labels` 'relax') costs ~50s per DISTINCT
stabiliser subgroup, roughly independent of |Stab| (it is dominated by a
handful of relax sweeps over the full 2^24-label array). Chain build cost
scales with the resulting n_orbits (measured ~1us/orbit at the mixed sector's
density, b=0: 18685 orbits -> 18.4s). Because M depends on the GROUP, not on
`b` itself (`build_lumped_chain`'s `b` argument only feeds `pi_mass`), any two
labels sharing an IDENTICAL stabiliser subgroup (e.g. b=0 and the all-ones
label, both stabilised by the whole of Aut; or a single-one and single-zero
label at the same site, both stabilised by that site's point-stabiliser)
share one orbit-finding pass and one chain build per sector -- `_ChainCache`
below implements that reuse.
"""

import argparse
import json
import os
import time

import numpy as np

from shared.kernels import haar_row
from shared.orbits import build_lumped_chain, canonical_labels, stabilizer
from families.graphs.lps import autgroup
from families.graphs.lps import ensemble as lps_ensemble
from families.graphs.lps.lumped import _forbidden_orbit_mask

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')
P, R, Q = 5, 3, 2
N = 24
T_SWEEP = 400
AUT_ORDER = 1152
R_REF = 0.046297  # quoted plateau rate, for the amplitude estimate A_b

_BUDGET_SECONDS = 30 * 60  # of the 40-minute hard wall, reserve 10 for
                            # analysis/report; checked before each new (b) job


# ------------------------------------------------------------------ timing
class Budget:
    def __init__(self, seconds):
        self.t0 = time.time()
        self.seconds = seconds

    def elapsed(self):
        return time.time() - self.t0

    def remaining(self):
        return self.seconds - self.elapsed()

    def over(self):
        return self.remaining() <= 0


# ------------------------------------------------------------- bipartition
def bipartition_labels(n, edges):
    """ The two colour-class labels of a bipartite graph's 2-colouring (all
    ones on one class, all zeros on the other), by BFS. Raises if the graph
    is not bipartite. """
    adj = [[] for _ in range(n)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    color = [-1] * n
    color[0] = 0
    stack = [0]
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if color[v] == -1:
                color[v] = 1 - color[u]
                stack.append(v)
            elif color[v] == color[u]:
                raise ValueError('graph is not bipartite')
    labelA = 0
    for i in range(n):
        if color[i] == 0:
            labelA |= 1 << (n - 1 - i)
    labelB = ((1 << n) - 1) ^ labelA
    return labelA, labelB


# ------------------------------------------------------------------ caching
class ChainCache:
    """ Reuses orbit-finding + chain-build across labels that share an
    IDENTICAL Stab(b) subgroup (see module docstring). """

    def __init__(self, n, edges, aut_gens, budget):
        self.n = n
        self.edges = edges
        self.aut_gens = aut_gens
        self.budget = budget
        self._orbits = {}   # stab_key -> (reps, counts, orbit_of, stab, wall)
        self._chains = {}   # (stab_key, sector) -> (chain, wall)

    @staticmethod
    def _key(stab):
        return frozenset(tuple(int(x) for x in row) for row in stab)

    def stab_for(self, b):
        return stabilizer(self.aut_gens, self.n, int(b))

    def orbits_for(self, stab):
        key = self._key(stab)
        if key not in self._orbits:
            t0 = time.time()
            canon, reps, counts, orbit_of = canonical_labels(
                self.n, list(stab), strategy='relax')
            wall = time.time() - t0
            self._orbits[key] = (reps, counts, orbit_of, stab, wall)
        return key, self._orbits[key]

    def chain_for(self, key, sector, b):
        ck = (key, sector)
        if ck not in self._chains:
            reps, counts, orbit_of, stab, _ = self._orbits[key]
            t0 = time.time()
            chain = build_lumped_chain(self.n, self.edges, stab, Q, sector,
                                        int(b))
            wall = time.time() - t0
            self._chains[ck] = (chain, wall)
        else:
            chain, _ = self._chains[ck]
            # rebuild only pi_mass for the new b (M is b-independent) --
            # cheap, no need to cache separately per b.
            pi_row = haar_row(self.n, Q, sector, int(b))
            pi_mass = chain.counts.astype(float) * pi_row[
                chain.reps.astype(np.int64)]
            chain = chain.__class__(**{**chain.__dict__, 'b': int(b),
                                        'pi_mass': pi_mass})
            wall = 0.0
        return chain, wall


# --------------------------------------------------------------- propagate
def propagate(chain, b, sector, T):
    n_orbits = chain.reps.shape[0]
    b_orbit = int(chain.orbit_of[int(b)])
    pi_mass = chain.pi_mass
    forbidden = _forbidden_orbit_mask(chain, sector, int(b))
    d = np.zeros(n_orbits)
    d[b_orbit] = 1.0
    d -= pi_mass
    sup_all = pi_mass > 0.0

    depths, tvd_l, pair_l, entry_l, leak_l = [], [], [], [], []
    for t in range(1, T + 1):
        d = d @ chain.M
        m_now = d + pi_mass
        tvd = float(np.maximum(d, 0.0).sum())
        ratio = np.zeros(n_orbits)
        ratio[sup_all] = np.abs(d[sup_all] / pi_mass[sup_all])
        pair = float(ratio.max()) if sup_all.any() else 0.0
        entry = float((d[b_orbit] + pi_mass[b_orbit]) / chain.counts[b_orbit])
        depths.append(t)
        tvd_l.append(tvd)
        pair_l.append(pair)
        entry_l.append(entry)
        leak_l.append(float(np.abs(m_now[forbidden]).sum()))
    return dict(depths=depths, tvd=tvd_l, pair_max=pair_l, entry_at_b=entry_l,
                max_A7_leak=float(np.max(leak_l)) if leak_l else 0.0)


# -------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--budget', type=float, default=_BUDGET_SECONDS)
    ap.add_argument('--tmax', type=int, default=T_SWEEP)
    ap.add_argument('--max-orbits-set', type=int, default=25)
    args = ap.parse_args()

    budget = Budget(args.budget)
    os.makedirs(RESULTS_DIR, exist_ok=True)

    edges = lps_ensemble.edges(P, R)
    n = lps_ensemble.n_qubits(P, R)
    assert (n, len(edges)) == (24, 72), (n, len(edges))
    aut_gens = autgroup.automorphism_generators(P, R)

    # ---- step 1: enumerate all Aut-orbits of labels
    print('step 1: enumerating Aut-orbits of all 2^24 labels ...')
    t0 = time.time()
    canon, reps, counts, orbit_of = canonical_labels(n, aut_gens,
                                                       strategy='relax')
    t_enum = time.time() - t0
    n_orbits_total = len(reps)
    print(f'  {n_orbits_total} Aut-orbits ({t_enum:.1f}s)')

    stab_order_of_rep = (AUT_ORDER // counts).astype(np.int64)
    weight_of_rep = np.array([bin(int(x)).count('1') for x in reps],
                              dtype=np.int64)

    # ---- step 2: select reps with |Stab| >= 48 (orbit size <= 24)
    mask = counts <= 24
    idx = np.where(mask)[0]
    order = idx[np.argsort(counts[idx])]  # ascending count = descending stab
    n_large_stab = len(order)
    print(f'step 2: {n_large_stab} orbits have |Stab| >= 48')

    truncated = n_large_stab > args.max_orbits_set
    top_idx = order[:args.max_orbits_set]

    all_ones = (1 << n) - 1
    single_one = 1 << (n - 1)          # site 0 set to 1
    single_zero = all_ones ^ single_one  # site 0 set to 0, else all ones
    labelA, labelB = bipartition_labels(n, edges)

    named = dict(b0=0, all_ones=all_ones, bipartition_A=labelA,
                 bipartition_B=labelB, single_one=single_one,
                 single_zero=single_zero)

    # candidates: value -> {'source': ..., 'sector_restriction': set or None}
    candidates = {}
    for r in top_idx:
        candidates[int(reps[r])] = dict(source='top_stab_orbit_rep',
                                         weight=int(weight_of_rep[r]),
                                         orbit_size=int(counts[r]),
                                         stab_order_aut=int(stab_order_of_rep[r]))
    for name, val in named.items():
        val = int(val)
        w = bin(val).count('1')
        sectors = ('same',) if name == 'all_ones' else ('same', 'mixed')
        if val in candidates:
            candidates[val]['also_named'] = name
            candidates[val]['sectors'] = sectors
        else:
            candidates[val] = dict(source=f'named:{name}', weight=w,
                                    orbit_size=None, stab_order_aut=None,
                                    sectors=sectors)
    for v, d in candidates.items():
        d.setdefault('sectors', ('same', 'mixed'))

    print(f'selected {len(candidates)} candidate labels '
          f'({"truncated to top " + str(args.max_orbits_set) if truncated else "no truncation needed"} '
          f'+ named)')

    # priority: true |Stab(b)| descending (cheap orbit-finding proxy), b=0
    # forced first (it is free -- reused, no compute below), single-one/zero
    # forced last (known ~350k-orbit case, most expensive per Stab=48 slot)
    cache = ChainCache(n, edges, aut_gens, budget)

    def priority(v):
        if v == 0:
            return (-1, 0)
        if v in (single_one, single_zero):
            return (2, v)
        d = candidates[v]
        proxy = d['stab_order_aut'] if d['stab_order_aut'] is not None else 48
        return (0 if proxy and proxy > 48 else 1, -proxy, v)

    order_vals = sorted(candidates.keys(), key=priority)

    summary_rows = []
    skipped = []
    written_files = []

    for b in order_vals:
        d = candidates[b]
        sectors = d['sectors']
        label_hex = f'{b:06x}'
        tag = d.get('also_named', d['source'])

        if budget.over() and b not in (0,):
            skipped.append(dict(b=b, b_hex=label_hex, tag=tag,
                                 reason='wall-clock budget exhausted'))
            continue

        stab = cache.stab_for(b)
        stab_order = int(stab.shape[0])
        try:
            key, (orb_reps, orb_counts, orb_of, _stab2, orbits_wall) = \
                cache.orbits_for(stab)
        except Exception as e:
            skipped.append(dict(b=b, b_hex=label_hex, tag=tag,
                                 reason=f'orbit-finding failed: {e}'))
            continue
        n_orb = len(orb_reps)

        for sector in sectors:
            if budget.over():
                skipped.append(dict(b=b, b_hex=label_hex, tag=tag,
                                     sector=sector,
                                     reason='wall-clock budget exhausted'))
                continue
            t_before = budget.elapsed()
            chain, build_wall = cache.chain_for(key, sector, b)
            prop_t0 = time.time()
            curves = propagate(chain, b, sector, args.tmax)
            prop_wall = time.time() - prop_t0

            rec = dict(b=b, b_hex=label_hex, tag=tag, weight=int(d['weight']),
                       n=n, sector=sector, stab_order=stab_order,
                       n_orbits=n_orb, aut_order=AUT_ORDER,
                       T=args.tmax, walls=dict(orbits_wall=orbits_wall,
                                                build_wall=build_wall,
                                                prop_wall=prop_wall),
                       depths=curves['depths'], tvd=curves['tvd'],
                       pair_max=curves['pair_max'],
                       entry_at_b=curves['entry_at_b'],
                       max_A7_leak=curves['max_A7_leak'],
                       generated_by='families/graphs/lps/sweep.py')
            path = os.path.join(RESULTS_DIR, f'sweep_b{label_hex}_{sector}.json')
            with open(path, 'w') as f:
                json.dump(rec, f, indent=1)
            written_files.append(path)
            tvd = curves['tvd']
            tvd_100 = tvd[99] if len(tvd) > 99 else None
            tvd_200 = tvd[199] if len(tvd) > 199 else None
            tvd_300 = tvd[299] if len(tvd) > 299 else None
            tvd_400 = tvd[-1]
            rate_200_400 = None
            if len(tvd) >= 400 and tvd_200 and tvd_200 > 0 and tvd_400 > 0:
                rate_200_400 = float(-np.log(tvd_400 / tvd_200) / 200.0)
            A_b_300 = (float(tvd_300 * np.exp(R_REF * 300))
                       if tvd_300 and tvd_300 > 0 else None)
            summary_rows.append(dict(
                b=b, b_hex=label_hex, tag=tag, weight=int(d['weight']),
                sector=sector, stab_order=stab_order, n_orbits=n_orb,
                tvd_100=tvd_100, tvd_200=tvd_200, tvd_400=tvd_400,
                pair_max_100=curves['pair_max'][99] if len(curves['pair_max']) > 99 else None,
                pair_max_400=curves['pair_max'][-1],
                local_rate_200_400=rate_200_400, A_b_300=A_b_300,
            ))
            print(f'  b={label_hex} ({tag}) sector={sector}: '
                  f'stab={stab_order} n_orbits={n_orb} '
                  f'orbits={orbits_wall:.1f}s build={build_wall:.1f}s '
                  f'prop={prop_wall:.1f}s  tvd(400)={curves["tvd"][-1]:.4e} '
                  f'[elapsed {budget.elapsed():.0f}s]')

    # ---------------------------------------------------------- analysis
    by_sector = {}
    for row in summary_rows:
        by_sector.setdefault(row['sector'], []).append(row)

    rankings = {}
    for sector, rows in by_sector.items():
        by_400 = sorted(rows, key=lambda r: -r['tvd_400'])
        by_100 = sorted(rows, key=lambda r: -(r['tvd_100'] or -1))
        by_pair_400 = sorted(rows, key=lambda r: -r['pair_max_400'])
        top400 = by_400[0]['b_hex'] if by_400 else None
        top100 = by_100[0]['b_hex'] if by_100 else None
        rankings[sector] = dict(
            top_tvd_400=[dict(b_hex=r['b_hex'], tag=r['tag'],
                               tvd_400=r['tvd_400']) for r in by_400[:8]],
            top_tvd_100=[dict(b_hex=r['b_hex'], tag=r['tag'],
                               tvd_100=r['tvd_100']) for r in by_100[:8]],
            top_pair_max_400=[dict(b_hex=r['b_hex'], tag=r['tag'],
                                    pair_max_400=r['pair_max_400'])
                               for r in by_pair_400[:8]],
            top_b_same_at_T100_and_T400=(top100 == top400),
        )
    rates = [r['local_rate_200_400'] for r in summary_rows
             if r['local_rate_200_400'] is not None]
    rate_outliers = [dict(b_hex=r['b_hex'], sector=r['sector'],
                           tag=r['tag'], local_rate_200_400=r['local_rate_200_400'])
                      for r in summary_rows
                      if r['local_rate_200_400'] is not None
                      and abs(r['local_rate_200_400'] - R_REF) > 1e-3]

    b0_dominates_pair_max_mixed = None
    if 'mixed' in rankings and rankings['mixed']['top_pair_max_400']:
        b0_dominates_pair_max_mixed = (
            rankings['mixed']['top_pair_max_400'][0]['tag'] == 'named:b0'
            or rankings['mixed']['top_pair_max_400'][0]['b_hex'] == '000000')

    analysis = dict(rows=summary_rows, skipped=skipped,
                     n_orbits_total_aut=n_orbits_total,
                     n_candidates_with_large_stab=n_large_stab,
                     candidates_truncated=bool(truncated),
                     max_orbits_set=args.max_orbits_set,
                     rankings=rankings,
                     r_ref=R_REF,
                     rate_outliers_gt_1em3=rate_outliers,
                     b0_dominates_relative_weak_pair_max_mixed=
                         b0_dominates_pair_max_mixed,
                     wall_elapsed_total=budget.elapsed())

    with open(os.path.join(RESULTS_DIR, 'sweep_summary.json'), 'w') as f:
        json.dump(analysis, f, indent=1)

    print(f'\ndone. {len(summary_rows)} (b,sector) rows, '
          f'{len(skipped)} skipped, total elapsed {budget.elapsed():.0f}s')
    return analysis


if __name__ == '__main__':
    main()
