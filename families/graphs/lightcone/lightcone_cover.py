#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Lightcone / epidemic cover-time Monte Carlo across graph families.

Quantitative form of the lightcone argument: under `edge_averaged` layers,
each layer fires one uniformly random edge; information from a site spreads
only along fired edges, in causal (time) order.  This is exactly the
first-passage / SI-epidemic process on the graph with i.i.d.-uniform edge
arrivals: at each layer, draw one edge; if exactly one endpoint is infected,
the other becomes infected at that layer.

Three statistics, all in units of LAYERS (which for every family here is one
gate, per each family's `LAYER_RULE = 'edge_averaged'` docstring: one layer is
one gate, so layers/n IS gates-per-site with no extra factor):

  (a) worst-site mean cover time:      max_s E[C(s)] / n
  (b) typical-site mean cover time:    mean_s E[C(s)] / n   (mean over the
      sampled source set, not literally every site for large n)
  (c) all-pairs causal time:           max_{s,j} E[T(s,j)] / n

C(s) is the (per-sample) cover time from source s: the layer at which every
site has been infected, i.e. max_j T(s,j) for that sample.  T(s,j) is the
first-passage time from s to j.

NOTE (a) vs (c).  E[max_j T(s,j)] >= max_j E[T(s,j)] by Jensen (the max and
the expectation do not commute), so (a) and (c) are genuinely different
statistics computed from the SAME simulation: (a) averages the per-sample
max, (c) maxes the per-target average.  Both are reported; do not conflate
them despite the shared source-averaged origin.

Vectorized Monte Carlo: batch dimension = (#source sites tested) x (#samples
per source), simulated in lockstep so one Python-level layer loop drives all
of them together via numpy.
"""

import itertools
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

RESULTS_DIR = os.path.join(HERE, 'results')
os.makedirs(RESULTS_DIR, exist_ok=True)

N_SAMPLES = 2000
SEED = 12345
TIME_BUDGET_S = 260.0  # soft wall-clock cap for the whole sweep
_START = time.time()


def elapsed():
    return time.time() - _START


def budget_left():
    return TIME_BUDGET_S - elapsed()


# ---------------------------------------------------------------------------
# tree(d=2): incomplete binary(-ish) tree, ported inline per the caller's
# instruction not to import families/graphs/tree (being written concurrently
# by another agent).  Root 0; each parent gets min(d, remaining) consecutive
# children in BFS order.
# ---------------------------------------------------------------------------
def tree_edges(n, d=2):
    edges = []
    queue = [0]
    next_id = 1
    while queue and next_id < n:
        p = queue.pop(0)
        remaining = n - next_id
        nchild = min(d, remaining)
        for _ in range(nchild):
            edges.append((p, next_id))
            queue.append(next_id)
            next_id += 1
    return edges


# ---------------------------------------------------------------------------
# Simulation core
# ---------------------------------------------------------------------------
def simulate_infection_times(edges, n, sources, n_samples, rng, max_layers):
    """ For each source in `sources`, run `n_samples` independent epidemic
    processes in parallel (batched across sources*samples).  Returns an
    int array `times` of shape (len(sources), n_samples, n): layer at which
    site j became infected in that sample, started from that source
    (0 for the source itself).  Entries still -1 at the end (process did not
    finish within max_layers) are reported as max_layers (a saturating
    censored value) and a warning is printed -- should not happen if
    max_layers is chosen generously.
    """
    eu = np.array([e[0] for e in edges], dtype=np.int64)
    ev = np.array([e[1] for e in edges], dtype=np.int64)
    E = len(eu)
    K = len(sources)
    B = K * n_samples  # batch size

    infected = np.zeros((B, n), dtype=bool)
    times = np.full((B, n), -1, dtype=np.int32)
    src_idx = np.repeat(np.array(sources, dtype=np.int64), n_samples)
    infected[np.arange(B), src_idx] = True
    times[np.arange(B), src_idx] = 0

    active = np.ones(B, dtype=bool)  # samples not yet fully covered
    layer = 0
    while active.any() and layer < max_layers:
        layer += 1
        act_idx = np.nonzero(active)[0]
        m = act_idx.size
        edge_pick = rng.integers(0, E, size=m)
        u = eu[edge_pick]
        v = ev[edge_pick]
        inf_u = infected[act_idx, u]
        inf_v = infected[act_idx, v]
        newly_v = inf_u & ~inf_v
        newly_u = inf_v & ~inf_u
        rows_v = act_idx[newly_v]
        cols_v = v[newly_v]
        rows_u = act_idx[newly_u]
        cols_u = u[newly_u]
        infected[rows_v, cols_v] = True
        times[rows_v, cols_v] = layer
        infected[rows_u, cols_u] = True
        times[rows_u, cols_u] = layer
        active[act_idx] = ~infected[act_idx].all(axis=1)

    if active.any():
        unfinished = int(active.sum())
        print(f'    WARNING: {unfinished}/{B} samples did not fully cover '
              f'within max_layers={max_layers}; censoring at max_layers',
              file=sys.stderr)
        times[times < 0] = max_layers

    return times.reshape(K, n_samples, n)


def cover_stats(edges, n, sources, n_samples, rng, max_layers):
    """ Returns dict with worst/typical site cover-time mean+SEM (per source,
    then combined) and the all-pairs causal time (max over sources of the
    per-target mean, maxed over targets). """
    times = simulate_infection_times(edges, n, sources, n_samples, rng,
                                      max_layers)  # (K, S, n)
    K = len(sources)
    per_source_cover_mean = np.zeros(K)
    per_source_cover_sem = np.zeros(K)
    per_source_maxmean_causal = np.zeros(K)
    for k in range(K):
        C = times[k].max(axis=1).astype(float)  # (S,) per-sample cover time
        per_source_cover_mean[k] = C.mean()
        per_source_cover_sem[k] = C.std(ddof=1) / np.sqrt(len(C))
        target_mean = times[k].mean(axis=0).astype(float)  # (n,)
        per_source_maxmean_causal[k] = target_mean.max()

    worst_k = int(np.argmax(per_source_cover_mean))
    return {
        'sources': list(sources),
        'worst_site_source_index': worst_k,
        'cover_mean_per_source': per_source_cover_mean.tolist(),
        'cover_sem_per_source': per_source_cover_sem.tolist(),
        'worst_site_cover_mean': float(per_source_cover_mean[worst_k]),
        'worst_site_cover_sem': float(per_source_cover_sem[worst_k]),
        'typical_site_cover_mean': float(per_source_cover_mean.mean()),
        'typical_site_cover_sem': float(
            np.sqrt((per_source_cover_sem ** 2).sum()) / K),
        'all_pairs_causal_time': float(per_source_maxmean_causal.max()),
    }


# Families for which "worst == typical by symmetry" (test only source 0) is
# actually licensed: genuinely vertex-transitive graphs.  random_regular is
# NOT in this list -- a random d-regular instance generically has trivial
# automorphism group (see families/graphs/random_regular/README.md, "Non-
# vertex-transitivity"); it was wrongly included here before F-lc-1.
VERTEX_TRANSITIVE_ALLOWLIST = ('cycle', 'hypercube', 'complete', 'prism',
                               'cayley')

# random_regular: test EVERY site (it is not vertex-transitive), but shrink
# samples/site to keep the total batch size (K * samples_per_source) bounded.
RR_SAMPLES_PER_SITE = 200

#: `random_regular_d4`/`random_regular_d5`: same non-vertex-transitive,
#: all-sources rule as `random_regular` (d=3), just a different fixed
#: degree -- kept in one tuple so every `family in (...)` check below only
#: needs one membership test, not three repeated literals.
RANDOM_REGULAR_FAMILIES = ('random_regular', 'random_regular_d4',
                          'random_regular_d5')

# tree: exhaustive (every site) up to this n; beyond it, root + all leaves +
# one internal node per depth level, budgeted the same way.
TREE_EXHAUSTIVE_N_MAX = 64
TREE_TOTAL_SAMPLE_BUDGET = 20000  # K * samples_per_source, approx


def _degrees(edges, n):
    deg = np.zeros(n, dtype=np.int64)
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    return deg


def _tree_structure(n, edges):
    """ children/depth for the BFS tree built by tree_edges(); returns
    (children: list[list[int]], depth: list[int]). """
    children = [[] for _ in range(n)]
    for p, c in edges:
        children[p].append(c)
    depth = [0] * n
    queue = [0]
    while queue:
        p = queue.pop(0)
        for c in children[p]:
            depth[c] = depth[p] + 1
            queue.append(c)
    return children, depth


def tree_sites(n, edges):
    """ F-lc-1: exhaustive over all n sites for n <= TREE_EXHAUSTIVE_N_MAX;
    beyond that, root + every leaf + one internal node per depth level
    (still covers the extremes a tree's asymmetry can produce, at bounded
    cost). """
    if n <= TREE_EXHAUSTIVE_N_MAX:
        return list(range(n))
    children, depth = _tree_structure(n, edges)
    leaves = [v for v in range(n) if not children[v]]
    sources = {0}
    sources.update(leaves)
    seen_depths = set()
    for v in range(n):
        if children[v] and depth[v] not in seen_depths:
            sources.add(v)
            seen_depths.add(depth[v])
    return sorted(sources)


def pick_sources(family, n, edges):
    """ Which source sites to test.  Vertex-transitive families need only
    one (worst == typical by symmetry) -- checked, not assumed.  Others are
    tested exhaustively (random_regular, tree up to n<=64) or over a set
    that covers the plausible extremes (star, tree beyond n=64). """
    if family in VERTEX_TRANSITIVE_ALLOWLIST:
        deg = _degrees(edges, n)
        assert np.all(deg == deg[0]), (
            f'{family} at n={n}: claimed vertex-transitive but degrees are '
            f'not all equal ({sorted(set(deg.tolist()))}) -- remove it from '
            f'VERTEX_TRANSITIVE_ALLOWLIST and test all sites instead')
        return [0]
    if family == 'star':
        # hub = 0, a leaf = 1
        return [0, 1]
    if family == 'tree':
        return tree_sites(n, edges)
    if family in RANDOM_REGULAR_FAMILIES:
        # NOT vertex-transitive in general (F-lc-1) -- test every site.
        return list(range(n))
    return [0]


def samples_per_source(family, n_sources):
    """ Per-source sample count, shrunk for families where pick_sources now
    returns many sources, to keep total batch size (and wall time) bounded.
    Vertex-transitive/star families (n_sources small, fixed) are unaffected. """
    if family in RANDOM_REGULAR_FAMILIES:
        return RR_SAMPLES_PER_SITE
    if family == 'tree' and n_sources > 2:
        return max(100, TREE_TOTAL_SAMPLE_BUDGET // max(n_sources, 1))
    return N_SAMPLES


def max_layers_for(family, n):
    """ Generous, family-shaped cap on layers so the epidemic almost never
    censors.  Sparse tree/cycle-like families need ~O(n^2 * E/n) = O(n*E)
    layers in the worst case (waiting for a specific frontier edge to fire
    among E candidates); dense families (complete, star, cayley, hypercube)
    cover in ~O(E log n). """
    if (family in ('cycle', 'tree', 'prism', 'clique_path')
            or family in RANDOM_REGULAR_FAMILIES):
        return int(60 * n * n)
    if family == 'star':
        return int(200 * n)
    if family == 'hypercube':
        return int(80 * n * n)
    if family in ('complete', 'cayley'):
        return int(120 * n * n)
    return int(100 * n * n)


# ---------------------------------------------------------------------------
# Family edge builders
# ---------------------------------------------------------------------------
def edges_cycle(n):
    from families.graphs.cycle import ensemble as m
    return m.edges(n)


def edges_prism(n):
    from families.graphs.prism import ensemble as m
    return m.edges(n)


def edges_hypercube(n):
    from families.graphs.hypercube import ensemble as m
    return m.edges(n)


def edges_star(n):
    from families.graphs.star import ensemble as m
    return m.edges(n)


def edges_complete(n):
    from families.graphs.complete import ensemble as m
    return m.edges(n)


def edges_tree(n):
    return tree_edges(n, d=2)


def edges_random_regular(n, seed, d=3):
    from families.graphs.random_regular import ensemble as m
    return m.edges(n, d=d, seed=seed)


#: `family` -> fixed degree, for the three `RANDOM_REGULAR_FAMILIES` keys.
RANDOM_REGULAR_DEGREE = {'random_regular': 3, 'random_regular_d4': 4,
                         'random_regular_d5': 5}


def edges_cayley(n):
    from families.graphs.cayley import ensemble as m
    return m.edges(n, instance='sym_tc')


def edges_clique_path(m, k):
    from families.graphs.clique_path import ensemble as cp
    return cp.edges(m * k, m=m, k=k)


#: `graphs/clique_path` instance grid: every `(m,k)` in `ensemble.routes()`
#: (`n = m*k <= 49`), plus two larger SQUARE instances used for the MC only
#: (no exact route reaches `n=64,100` -- `lumped.py`'s reach stops at the
#: `routes()` table, this Monte Carlo has no such ceiling).  Not a plain `n`
#: grid like every other family here: two entries can share one `n` (`(2,4)`
#: and `(4,2)` both give `n=8`), so `run_family`'s `clique_path` branch below
#: iterates this list of `(m,k)` pairs directly rather than resolving `m,k`
#: from a scalar `n`.
CLIQUE_PATH_INSTANCES = [(2, 2), (3, 3), (4, 4), (5, 5), (6, 6), (7, 7),
                         (2, 4), (4, 2), (3, 5), (5, 3), (2, 8), (8, 2),
                         (8, 8), (10, 10)]


def clique_path_sources(m, k):
    """ One site in an END clique and one in a MIDDLE clique.  The family is
    NOT vertex-transitive (clique_path's `ensemble.py` module docstring:
    end-clique sites have degree `2k-1`, interior-clique sites `3k-1`), but
    it has `S_k^m` symmetry (`ensemble.sk_generators`: independently permute
    the `k` sites within each clique), so sites WITHIN one clique are
    equivalent and one representative per clique-POSITION suffices -- the
    same reasoning `lumped.py`'s `additive_strong` battery uses for its
    'single-zero end'/'single-zero mid' labels.  `m<=2` has no middle clique
    (only two cliques, symmetric by the path's own reflection -- same case
    `lumped.run_battery` special-cases), so only the end site is tested. """
    end = 0
    if m <= 2:
        return [end]
    mid = ((m - 1) // 2) * k
    return [end, mid]


# ---------------------------------------------------------------------------
# Sweep driver
# ---------------------------------------------------------------------------
def run_family(family, n_grid, rng, log):
    out = []
    for n in n_grid:
        if budget_left() < 8:
            log(f'  [{family}] budget exhausted, stopping at n={n}')
            break
        t0 = time.time()
        try:
            if family in RANDOM_REGULAR_FAMILIES:
                # average over seeds 0..3
                rr_d = RANDOM_REGULAR_DEGREE[family]
                seed_rows = []
                for seed in range(4):
                    edges = edges_random_regular(n, seed, d=rr_d)
                    sources = pick_sources(family, n, edges)
                    n_samp = samples_per_source(family, len(sources))
                    stats = cover_stats(edges, n, sources, n_samp, rng,
                                         max_layers_for(family, n))
                    stats['seed'] = seed
                    seed_rows.append(stats)
                worst = np.mean([r['worst_site_cover_mean'] for r in seed_rows])
                worst_sem = np.sqrt(np.mean(
                    [r['worst_site_cover_sem'] ** 2 for r in seed_rows]))
                typical = np.mean([r['typical_site_cover_mean'] for r in seed_rows])
                typical_sem = np.sqrt(np.mean(
                    [r['typical_site_cover_sem'] ** 2 for r in seed_rows]))
                causal = np.mean([r['all_pairs_causal_time'] for r in seed_rows])
                row = {
                    'n': n,
                    'worst_site_cover_mean': float(worst),
                    'worst_site_cover_sem': float(worst_sem),
                    'typical_site_cover_mean': float(typical),
                    'typical_site_cover_sem': float(typical_sem),
                    'all_pairs_causal_time': float(causal),
                    'seed_rows': seed_rows,
                    'n_sources_tested': len(seed_rows[0]['sources']),
                    'n_samples_per_source': n_samp,
                }
            elif family == 'clique_path':
                # `n_grid` entries are `(m, k)` PAIRS for this family, not a
                # scalar `n` (`CLIQUE_PATH_INSTANCES`'s docstring: two
                # instances can share one `n`, e.g. (2,4)/(4,2) both n=8) --
                # `n` here shadows the outer loop variable with that tuple.
                m, k = n
                qn = m * k
                edges = edges_clique_path(m, k)
                sources = clique_path_sources(m, k)
                n_samp = samples_per_source(family, len(sources))
                stats = cover_stats(edges, qn, sources, n_samp, rng,
                                     max_layers_for(family, qn))
                row = {'n': qn, 'm': m, 'k': k, **stats}
                row['n_samples_per_source'] = n_samp
            else:
                if family == 'cycle':
                    edges = edges_cycle(n)
                elif family == 'prism':
                    edges = edges_prism(n)
                elif family == 'hypercube':
                    edges = edges_hypercube(n)
                elif family == 'star':
                    edges = edges_star(n)
                elif family == 'complete':
                    edges = edges_complete(n)
                elif family == 'tree':
                    edges = edges_tree(n)
                elif family == 'cayley':
                    edges = edges_cayley(n)
                else:
                    raise ValueError(family)
                sources = pick_sources(family, n, edges)
                n_samp = samples_per_source(family, len(sources))
                stats = cover_stats(edges, n, sources, n_samp, rng,
                                     max_layers_for(family, n))
                row = {'n': n, **stats}
                row['n_samples_per_source'] = n_samp
        except Exception as exc:
            log(f'  [{family}] n={n} FAILED: {exc}')
            continue
        dt = time.time() - t0
        row['wall_s'] = dt
        out.append(row)
        qn = row['n']  # for clique_path this differs from the loop's `n`
                       # (an (m,k) tuple); every other family has qn == n.
        n_tag = f'(m,k)=({row["m"]},{row["k"]}) n={qn}' if 'm' in row else f'n={qn}'
        log(f'  [{family}] {n_tag}: worst/n={row["worst_site_cover_mean"]/qn:.3f} '
            f'typical/n={row["typical_site_cover_mean"]/qn:.3f} '
            f'causal/n={row["all_pairs_causal_time"]/qn:.3f}  ({dt:.2f}s)')
    return out


def main():
    rng = np.random.default_rng(SEED)
    log_lines = []

    def log(msg):
        print(msg)
        log_lines.append(msg)

    # n grids per family: step-2 from 6..64 as specified, extended to 128
    # (in step-8 increments past 64, to control point count) for the
    # families the task allows to go further.
    base_grid = list(range(6, 65, 2))
    extended_grid = base_grid + list(range(72, 129, 8))

    grids = {
        'cycle': extended_grid,
        'prism': [n for n in extended_grid if n % 2 == 0 and n >= 6],
        'hypercube': [4, 8, 16, 32, 64],
        'star': extended_grid,
        'complete': extended_grid,
        'tree': extended_grid,
        'random_regular': extended_grid,
        # d=4/d=5 degree-vs-expansion-class test (base_grid = n=6..64, per
        # the task spec -- not extended to 128 like d=3's random_regular,
        # since the comparison only needs to match the exact-route range).
        'random_regular_d4': base_grid,
        'random_regular_d5': base_grid,
        'cayley': [6, 24],
        'clique_path': CLIQUE_PATH_INSTANCES,
    }

    #: an optional CLI arg names ONE family to (re-)run, merging its rows
    #: into the existing results file rather than re-running the whole
    #: sweep -- used to add `clique_path` without disturbing the other
    #: families' already-recorded rows or consuming their share of the
    #: shared `rng` stream (each run starts `rng` fresh at `SEED`, same as
    #: a full sweep would for the first family run).
    only = sys.argv[1] if len(sys.argv) > 1 else None
    out_path = os.path.join(RESULTS_DIR, 'lightcone_cover.json')
    if only is not None:
        if only not in grids:
            raise SystemExit(f'unknown family {only!r}; choices: '
                              f'{sorted(grids)}')
        log(f'=== {only} ===  (single-family run, budget left: '
            f'{budget_left():.0f}s)')
        rows = run_family(only, grids[only], rng, log)
        existing = {}
        if os.path.exists(out_path):
            with open(out_path) as f:
                existing = json.load(f)
        existing.setdefault('results', {})[only] = rows
        existing['generated_by'] = 'families/graphs/lightcone/lightcone_cover.py'
        existing['n_samples'] = N_SAMPLES
        existing['seed'] = SEED
        existing.setdefault('log', [])
        existing['log'] = existing.get('log', []) + log_lines
        with open(out_path, 'w') as f:
            json.dump(existing, f, indent=1)
        log(f'wrote {out_path} (merged {only} only, total wall '
            f'{elapsed():.1f}s)')
        return

    results = {}
    for family, grid in grids.items():
        log(f'=== {family} ===  (budget left: {budget_left():.0f}s)')
        results[family] = run_family(family, grid, rng, log)
        if budget_left() < 5:
            log('GLOBAL budget exhausted; stopping sweep early')
            break

    out = {
        'generated_by': 'families/graphs/lightcone/lightcone_cover.py',
        'n_samples': N_SAMPLES,
        'seed': SEED,
        'wall_s_total': elapsed(),
        'log': log_lines,
        'results': results,
    }
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=1)
    log(f'wrote {out_path}  (total wall {elapsed():.1f}s)')


if __name__ == '__main__':
    main()
