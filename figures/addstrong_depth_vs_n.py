"""additive_strong depth per site T/n to reach eps = 1e-3 vs n <= 64, q = 2.
Depth T = number of gates (one random edge per layer).

Exact only, read from stored files, no new numerics:
  * cycle, path: dense 2^n propagation, stored crossing at eps, max over
    sectors (path: also over the 'end' and 'middle' rows).  n <= 18 / 16 from
    the earlier files, n up to 26 from results/exact_weekend_2026-10-16 (via
    exact_weekend.py), cycle to n = 32 and path to n = 30 (end row only) from
    families/graphs/{cycle,path}/results/exact_dense (computed on a cluster).  The probe row is certified as the argmax only to
    n = 16, so points at n > 16 are exact AT THAT SINGLE ROW (translucent
    halo), not certified maxima.
  * hypercube: dense 2^n propagation, stored eps(T) curves thresholded at eps,
    max over the stored sectors.
  * random_regular (d=3): dense max over sites and sectors, mean +- SEM over
    8 seeds (summary_maxsite.json, n <= 16; n >= 18 there is rank 8).
  * tree: Stab(v)-orbit lumping, max over ALL site orbits, exact, n = 4..34
    (shape_lumped_merged.json to 31, tree/weekend to 34).
  * star: stab_orbit_chain (exact reduced chain, true max over all labels):
    additive_strong.json, extended to n = 256 by results/strong_reach.
  * complete: exact symmetry-reduced curves (phase1.json for n <= 64,
    additive_strong.json above).

Not shown: prism (exact to n = 26 is in exact_weekend.py), cayley, clique_path (by choice); lps (one n);
perfect_matching, brickwork (parallel layers, not one edge per layer).

    python figures/addstrong_depth_vs_n.py
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import figstyle as FS
import exact_weekend as W
from shared.solvers import depth_to_reach

EPS = 1e-3
NMAX = 256
G = f'{ROOT}/families/graphs'


def T_of(row):
    ec = sorted((int(k), float(v)) for k, v in row['eps_curve'].items())
    return depth_to_reach(np.array([t for t, _ in ec], float),
                          np.array([e for _, e in ec]), EPS)


def dense(fam, fname, d=None):
    """{n: [T]}, max over the stored sectors."""
    doc = json.load(open(f'{G}/{fam}/results/{fname}'))
    best = {}
    for r in doc['rows'] if isinstance(doc, dict) else doc:
        if (d is not None and r.get('d') != d) or not r.get('eps_curve'):
            continue
        k = (r['n'], r.get('seed'))
        best[k] = max(best.get(k, 0.0), T_of(r))
    out = {}
    for (n, _), T in best.items():
        out.setdefault(n, []).append(T)
    return out


def star():
    doc = json.load(open(f'{G}/star/results/additive_strong.json'))
    out = {r['n']: [r[f'meas@{EPS}']] for r in doc['G_recorded']
           if r.get('q') == 2 and r.get(f'meas@{EPS}') is not None}
    out.update({n: [T] for n, T in W.star_strong().items()})
    return out


def complete():
    """n <= 64 from phase1.json (max over sectors of `depth_to_0.01_additive`),
    n >= 128 from additive_strong.json; the two agree at n = 64."""
    out = {}
    for r in json.load(open(f'{G}/complete/reference/phase1.json'))['curves']:
        if r['q'] == 2:
            out[r['n']] = [max(out.get(r['n'], [0.0])[0],
                               r[f'depth_to_{EPS}_additive'])]
    doc = json.load(open(f'{G}/complete/reference/additive_strong.json'))
    grp = next(g for g in doc['depth_law'] if g['q'] == 2)
    for r in grp['rows']:
        out.setdefault(r['n'], [e['T_exact'] for e in r['eps_rows']
                                if abs(e['eps'] - EPS) < 1e-12 * EPS])
    return out


def random_regular():
    doc = json.load(open(f'{G}/random_regular/results/summary_maxsite.json'))
    out = {}
    for k, r in doc['by_n'].items():
        n = int(k)
        if n <= 16:
            out[n] = (r['mean_T_over_n'] * n, r['sem'] * n)
    return out


def tree():
    return {n: [T] for n, T in W.tree_strong().items()}


FAMILIES = [
    ('path',           {n: [T] for n, T in W.path_strong().items()},  'o'),
    ('cycle',          {n: [T] for n, T in W.cycle_strong().items()}, 's'),
    ('tree',           tree(),                                        'X'),
    ('star',           star(),                                        '*'),
    ('random regular (d=3)', random_regular(),                        'v'),
    ('hypercube',      dense('hypercube', 'exact_addstrong.json'),   '^'),
    ('complete',       complete(),                                    'h'),
]
COLORS = ['#1f4e79', '#c00000', '#b8860b', '#e08214', '#8e44ad',
          '#00838f', '#7f7f7f']


def main():
    fig, ax = plt.subplots(figsize=(7.5, 5.2))
    record = {}
    for (name, data, mk), c in zip(FAMILIES, COLORS):
        ns = [n for n in sorted(data) if n <= NMAX]
        m = np.array([data[n][0] if isinstance(data[n], tuple)
                      else np.mean(data[n]) for n in ns]) / ns
        se = np.array([data[n][1] if isinstance(data[n], tuple) else 0.0
                       for n in ns]) / ns
        ax.errorbar(ns, m, yerr=se if se.any() else None, marker=mk, ms=6,
                    lw=FS.LW, color=c, capsize=2, label=name)
        if name in ('path', 'cycle'):
            rown = [i for i, n in enumerate(ns) if W.is_row_only(n)]
            ax.plot(np.array(ns)[rown], m[rown], 'o', ms=12, mec='none',
                    color=c, alpha=FS.HALO_ALPHA, zorder=1)
        record[name] = [dict(n=n, T_over_n=float(t), sem=float(s),
                             row_only=bool(name in ('path', 'cycle')
                                           and W.is_row_only(n)))
                        for n, t, s in zip(ns, m, se)]
    # linear axes: the O(n)-class families (path, cycle, tree) are the point; star and
    # complete rise slowly (K ln n) and continue past n = 70 off the right edge (data kept in the JSON)
    ax.set_xlim(0, 70)
    ax.set_xticks(range(0, 71, 10))
    FS.grid(ax)
    ax.set_xlabel('$n$   (star and complete continue, rising slowly like $\\ln n$, off axis)')
    ax.set_ylabel('depth $T/n$ (gates per site)')
    ax.set_title(r'additive_strong, $\varepsilon=10^{-3}$, $q=2$, exact (float64)',
                 fontsize=10)
    h, l = ax.get_legend_handles_labels()
    h.append(FS.big_key('path, cycle $n>16$: exact at one row,\nargmax certified only to $n=16$'))
    ax.legend(handles=h, fontsize=8.5, loc='center right')
    fig.tight_layout()
    os.makedirs(HERE, exist_ok=True)
    fig.savefig(f'{HERE}/addstrong_depth_vs_n.png', dpi=160)
    json.dump(dict(eps=EPS, q=2, unit='gates per site', data=record),
              open(f'{HERE}/addstrong_depth_vs_n.json', 'w'), indent=1)
    for k, v in record.items():
        print(f'{k:22s}', ' '.join(f"{r['n']}:{r['T_over_n']:.1f}" for r in v))


if __name__ == '__main__':
    main()
