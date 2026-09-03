"""Depth to reach `additive_strong` at `eps = 1e-3` versus `n`, one figure.

Two kinds of series share one pair of axes:

* RANK-`r` ROUTE (Cayley graphs `hypercube`, `cycle`, `lps`): read off every
  file this repo can find at the time this script runs matching either
  `families/rank_r_sweep_n*.json` (the shared driver) or
  `families/graphs/lps/results/rank_r_sweep_n*__*.json` (a local copy of it
  that LPS runs with `k=8`, so rank 8 -- this figure's `RANK` -- is that
  file's TOP rank; a `T_reach_by_r` with no keys above `'8'` there is that
  file working as intended, not a truncated run).  `*__probe.json` files are
  sizing-only and carry no solves, so they are skipped from both globs.
  Rows are deduped by `(family, n, sector)`, the local LPS file winning any
  triple both sources cover (see `find_sweep_files`).  For a `(family, n)`
  pair, `additive_strong` at rank `r = RANK` is `max` over the `same`/`mixed`
  sectors of `row['T_reach_by_r'][str(RANK)]` -- the WORSE sector, because
  `additive_strong` is a max-over-sectors notion and a rank cut that is legal
  in one sector says nothing about the other.  A point is drawn OPEN if
  `RANK` is in `illegal_ranks` for either sector read (the cut split a
  degenerate eigenspace in at least one of them: see `path_rank_r.py`'s
  docstring for what that means), filled otherwise.

* EXACT reference series (`path`, `complete`, optionally `star`): read
  straight off each family's own cached exact/closed-form results, no rank
  truncation.  Drawn as thin dashed lines, clearly labelled "exact" so
  nothing here is mistaken for the same approximation as the Cayley points.

RUN REPEATEDLY.  The rank-`r` sweep this script reads is being produced by a
concurrent process; this script never writes anything under `families/`, and
is safe to re-run at any point -- it plots whatever `rank_r_sweep_n*.json`
files exist right now and prints which families/`n` it found (and which it
did not), rather than failing on a partial sweep.

    python figures/rank_r_addstrong_cayley.py
"""
import glob
import json
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import figstyle as FS

ROOT = '/Users/danielbelkin/vibecoding/rqc_t2_asymptotics'
EPS = 1e-3

#: rank kept for the truncated route.  Top-level constant, not a magic 8.
RANK = 8

#: how the random_regular series' vertical bars are drawn: 'sem' (standard
#: error of the mean over seeds, std/sqrt(k) with ddof=1, no bar when k=1 --
#: the default) or 'minmax' (the old min-max-over-seeds range). Either way
#: the min-max range is kept in the companion JSON for the record.
BAR_MODE = 'sem'

#: `(cell-family-name-as-written-in-rank_r_sweep-rows, plot label)`.  The
#: sweep's `rec['family']` is the folder under `families/`, e.g.
#: `graphs/hypercube` -- see `shared/registry.py:folder`.
#: `hypercube`/`cycle`/`prism` read off a single query label
#: (`b=(1<<n)-2`, the weight-1 Pauli row), not a max over labels, but
#: `families/graphs/argmax_check.py` (`results/argmax_check.json`) verified
#: for these vertex-transitive families that the single-zero label IS the
#: mixed-sector argmax and mixed dominates same, so this route already gives
#: the true additive_strong -- no `[single-zero row]` tag needed. `lps`
#: was never tagged -- its route maxes over the 28 symmetric labels.
CAYLEY = [
    ('graphs/hypercube', 'hypercube'),
    ('graphs/cycle', 'cycle'),
    ('graphs/lps', 'lps'),
    ('graphs/prism', 'prism'),
]

#: family-keyed palette (not eps-keyed: this figure's colour carries WHICH
#: FAMILY, same departure from `figstyle`'s eps convention that
#: `path_rank_r.py` takes for its colour = n).  `figstyle.SERIES` supplies
#: the first three so the two figures agree where they can; the rest are
#: added here because this figure draws more series than `figstyle` was
#: written for.
PALETTE = FS.SERIES + ['#2e7d32', '#e08214', '#8e44ad', '#00838f',
                       '#b2182b', '#4393c3', '#6a3d9a']


def find_sweep_files():
    """ `[(path, priority)]`, higher `priority` wins a dedupe tie.

    Two producers write this shape of file: the shared driver at
    `families/rank_r_sweep_n*.json`, and a local copy of it that LPS runs
    from `families/graphs/lps/results/rank_r_sweep_n*__<family>.json` with
    `k=8` (so rank 8, this figure's `RANK`, is that file's TOP rank -- a
    `T_reach_by_r` with no keys above `'8'` is that file working as intended,
    not a truncated run). Both are globbed; `__probe.json` files are
    sizing-only and skipped from both. Where the same `(family, n, sector)`
    triple appears in both, the LOCAL file wins -- it is the one actually
    producing today's LPS points -- so it gets the higher priority.
    """
    shared = sorted(glob.glob(f'{ROOT}/families/rank_r_sweep_n*.json'))
    local = sorted(glob.glob(
        f'{ROOT}/families/graphs/lps/results/rank_r_sweep_n*__*.json'))
    out = [(f, 0) for f in shared if not f.endswith('__probe.json')]
    out += [(f, 1) for f in local if not f.endswith('__probe.json')]
    return out


def load_rank_r_points(family_folder):
    """ `[(n, T_reach, is_open), ...]` for one Cayley family, one per `n`
    found across every non-probe sweep file, worst sector at `RANK`.

    Dedupe key is `(family, n, sector)`: a row is skipped if a
    higher-or-equal priority source (see `find_sweep_files`) already
    supplied that exact triple, so a shared-driver row for a triple the
    local LPS file also covers never gets blended with or overwritten by a
    lower-priority duplicate, and a genuine re-run at the same priority keeps
    whichever was seen first rather than double-counting.
    """
    best_source = {}   # (family, n, sector) -> priority of the row kept
    by_n = {}           # n -> {'T': worst-sector T, 'open': bool, 'sectors': set}
    for path, prio in sorted(find_sweep_files(), key=lambda x: -x[1]):
        with open(path) as f:
            doc = json.load(f)
        for row in doc.get('rows', []):
            if row.get('family') != family_folder:
                continue
            if not row.get('reachable', False):
                continue
            n = row.get('n')
            sector = row.get('sector')
            key = (family_folder, n, sector)
            if key in best_source:
                continue          # already have this triple from a >= priority source
            T_by_r = row.get('T_reach_by_r', {})
            Tr = T_by_r.get(str(RANK))
            if Tr is None:
                continue
            best_source[key] = prio
            illegal = RANK in row.get('illegal_ranks', [])
            rec = by_n.setdefault(n, {'T': None, 'open': False, 'sectors': set()})
            if rec['T'] is None or Tr > rec['T']:
                rec['T'] = Tr
            rec['open'] = rec['open'] or illegal
            rec['sectors'].add(sector)
    # a point drawn from only ONE sector (e.g. hypercube n=4, whose
    # same-sector solve failed and only mixed exists) is also OPEN: it is
    # not the max-over-sectors value additive_strong actually needs, only
    # the one sector that happened to solve.
    for rec in by_n.values():
        if rec['sectors'] != {'same', 'mixed'}:
            rec['open'] = True
    return sorted((n, rec['T'], rec['open']) for n, rec in by_n.items()
                 if rec['T'] is not None)


def load_path_closed_form():
    """ `path__additive_strong__mixed__formula.json` is a CLOSED-FORM rank-2
    eigen-model (`route` = "rank-2 l1 amplitude ... (mixed_form); sector
    max", `status` = `[D]`): exact `lambda_1` feeding a closed-form
    amplitude, gated against propagated data only at `n <= 10`
    (`argmax_valid_from_T`). Not itself propagated/dense data at the larger
    `n` this figure plots -- see `load_path_dense_exact` for that. """
    p = f'{ROOT}/families/graphs/path/results/path__additive_strong__mixed__formula.json'
    rows = json.load(open(p))
    out = []
    for r in rows:
        if r.get('q') != 2 or r.get('sector') != 'mixed':
            continue
        T = r.get('T_reach_0.001')
        if T is None:
            continue
        out.append((r['n'], T))
    return sorted(set(out))


def load_path_dense_exact():
    """ Guarded: as of this run, `additive.json` carries no propagated
    mixed-sector `additive_strong` series -- its only list-valued field with
    exact/propagated rows is `exact_same`, and those rows carry `notion ==
    "additive_weak"`, `sector == "same"`, a different quantity, not a second
    sector of this one. Scans every list-valued field for rows matching
    `notion == "additive_strong"`, `sector == "mixed"`,
    `route == "dense_2n_deviation_row"` so a propagated series added later
    is picked up with no edit here. """
    p = f'{ROOT}/families/graphs/path/results/additive.json'
    doc = json.load(open(p))
    out = []
    for val in doc.values():
        if not isinstance(val, list):
            continue
        for row in val:
            if not isinstance(row, dict):
                continue
            if (row.get('notion') == 'additive_strong'
                    and row.get('sector') == 'mixed'
                    and row.get('route') == 'dense_2n_deviation_row'):
                T = row.get('T_reach_0.001')
                if T is not None:
                    out.append((row['n'], T))
    return sorted(set(out))


def load_complete_exact():
    """ `complete/reference/additive_strong.json` carries no `route` field
    and its own `form` field spells out a closed-form depth law (`K(q) ln(n)
    + O1(q,eps) + ln(1/eps)/theta_1(q)`, tagged `[D]`/`[F]`) -- this is a
    fitted/derived formula, not propagated data, so despite the field name
    `T_exact` this series is CLOSED-FORM and labelled that way. """
    p = f'{ROOT}/families/graphs/complete/reference/additive_strong.json'
    doc = json.load(open(p))
    out = []
    for grp in doc['depth_law']:
        if grp.get('q') != 2:
            continue
        for row in grp['rows']:
            for er in row['eps_rows']:
                if abs(er['eps'] - EPS) < 1e-12:
                    out.append((row['n'], er['T_exact']))
    return sorted(set(out))


def load_star_exact():
    """ `star/results/additive_strong.json` declares `route ==
    "stab_orbit_chain"` -- an actual reduced/propagated computation, not a
    depth-law formula string -- and `G_recorded` rows carry `meas@0.001`,
    the MEASURED depth at `eps=1e-3`, `q=2`, distinct from `form@0.001`
    (this family's own asymptotic form). `meas@0.001` is therefore kept
    labelled EXACT. """
    p = f'{ROOT}/families/graphs/star/results/additive_strong.json'
    if not os.path.exists(p):
        return []
    doc = json.load(open(p))
    out = []
    for row in doc.get('G_recorded', []):
        if row.get('q') != 2:
            continue
        T = row.get('meas@0.001')
        if T is None:
            continue
        out.append((row['n'], T))
    return sorted(set(out))


def _load_dense_exact_by_family(path):
    """ Guarded loader shared by the Cayley "exact (dense)" series
    (hypercube, cycle, prism, cayley). Wired so a point appears as soon as
    its source file lands, with no further edit. The rows live under a
    top-level `"rows"` key (not a bare top-level list) and the depth field
    is spelled `T_reach_0_001` (underscore, not the dotted `T_reach_0.001`
    used elsewhere in this repo -- confirmed by inspecting an actual row).

    Returns `[(n, T, is_open), ...]`. `additive_strong` at one `n` needs
    `max` over BOTH sectors; a point built from only one sector (e.g.
    `cayley` n=24, whose `mixed` solve is still running as of this run and
    whose file says so via `n24_status`) is not that max, only the sector
    that happened to finish -- such a point is marked OPEN rather than
    silently plotted as if it were the max, same treatment as the rank-`r`
    route's single-sector points. """
    if not os.path.exists(path):
        return []
    doc = json.load(open(path))
    rows = doc['rows'] if isinstance(doc, dict) else doc
    by_n = {}
    for r in rows:
        T = r.get('T_reach_0_001', r.get('T_reach_0.001'))
        if T is None:
            continue
        n = r['n']
        sector = r.get('sector')
        rec = by_n.setdefault(n, {'T': None, 'sectors': set()})
        rec['T'] = T if rec['T'] is None else max(rec['T'], T)
        rec['sectors'].add(sector)
    return sorted((n, rec['T'], rec['sectors'] != {'same', 'mixed'})
                 for n, rec in by_n.items())


def load_hypercube_dense_exact():
    return _load_dense_exact_by_family(
        f'{ROOT}/families/graphs/hypercube/results/exact_addstrong.json')


def load_cycle_dense_exact():
    return _load_dense_exact_by_family(
        f'{ROOT}/families/graphs/cycle/results/exact_addstrong_check.json')


def load_prism_dense_exact():
    return _load_dense_exact_by_family(
        f'{ROOT}/families/graphs/prism/results/exact_addstrong.json')


def load_cayley_dense_exact():
    return _load_dense_exact_by_family(
        f'{ROOT}/families/graphs/cayley/results/exact_addstrong.json')


RANDOM_REGULAR_D = 3

RANDOM_REGULAR_EXACT_PATH = (
    f'{ROOT}/families/graphs/random_regular/results/exact_addstrong.json')
RANDOM_REGULAR_FAMILY = 'graphs/random_regular'


def load_random_regular_dense_exact(d=RANDOM_REGULAR_D):
    """ Guarded. `families/graphs/random_regular/results/exact_addstrong.json`,
    rows carrying `family, n, d, seed, sector, T_reach_0_001`. `d` is fixed
    to `RANDOM_REGULAR_D` (this figure's series is one fixed degree, not a
    family swept over `d`). Per `(n, seed)`, `additive_strong` is `max` over
    sectors (same convention as every other series here); per `n`, the
    figure plots the MEAN over seeds with a vertical bar across seeds (see
    `BAR_MODE`: standard error of the mean by default, min-max kept
    alongside it always in the returned tuple and the companion JSON), so a
    single random instance is never mistaken for the family's typical
    behaviour. Returns `[(n, mean_T, lo_T, hi_T, sem_T, n_seeds), ...]`;
    `sem_T` is `None` when only one seed contributed. """
    if not os.path.exists(RANDOM_REGULAR_EXACT_PATH):
        return []
    doc = json.load(open(RANDOM_REGULAR_EXACT_PATH))
    rows = doc['rows'] if isinstance(doc, dict) else doc
    by_ns = {}   # (n, seed) -> max T over sectors
    for r in rows:
        if r.get('d') != d:
            continue
        T = r.get('T_reach_0_001', r.get('T_reach_0.001'))
        if T is None:
            continue
        key = (r['n'], r.get('seed'))
        by_ns[key] = T if key not in by_ns else max(by_ns[key], T)
    by_n = {}
    for (n, seed), T in by_ns.items():
        by_n.setdefault(n, []).append(T)
    return sorted((n, float(np.mean(Ts)), float(min(Ts)), float(max(Ts)),
                  (float(np.std(Ts, ddof=1) / np.sqrt(len(Ts)))
                   if len(Ts) > 1 else None), len(Ts))
                 for n, Ts in by_n.items())


def load_random_regular_rank_r_points(family_folder=RANDOM_REGULAR_FAMILY):
    """ Guarded, seed-aware sibling of `load_rank_r_points`.

    Primary source: `families/graphs/random_regular/results/rank8_n<n>_
    seed<s>.json`, one file per `(n, seed)`, each a `rank_r_sweep_local`
    doc (`{'rows': [...]}` with per-sector rows carrying `T_reach_by_r`,
    `legal_ranks`/`illegal_ranks`, and top-level `n`/`seed`). Fallback (old
    location, kept for compatibility): `find_sweep_files`'s
    `rank_r_sweep_n*__*.json` glob, filtered to rows whose `family` is
    `family_folder` (this was the original -- and so far always-empty --
    source before the local-file glob was added).

    Rows may carry a `seed` field and several seeds per `n`, unlike the
    other Cayley families' rank-r files. Dedup key is therefore
    `(family, n, sector, seed)`. Per `(n, seed)`: worst-sector `T` at
    `RANK`, OPEN if `RANK` is illegal in a sector or a sector is missing --
    same rule as `load_rank_r_points`. Per `n`: MEAN over seeds with a
    vertical bar across seeds (see `BAR_MODE`; min-max kept alongside the
    SEM always); a point is additionally OPEN if only ONE seed contributed
    at that `n` (the spread itself is then undefined, so "open" is the only
    honest marker, and `sem_T` is `None`). Returns
    `[(n, mean_T, lo_T, hi_T, sem_T, n_seeds, is_open), ...]`. """
    local_glob = sorted(glob.glob(
        f'{ROOT}/families/graphs/random_regular/results/rank8_n*_seed*.json'))
    sources = [(f, 2) for f in local_glob]
    sources += sorted(find_sweep_files(), key=lambda x: -x[1])
    best_source = {}
    by_ns = {}   # (n, seed) -> {'T':..,'open':bool,'sectors':set()}
    for path, prio in sources:
        with open(path) as f:
            doc = json.load(f)
        doc_seed = doc.get('seed')
        for row in doc.get('rows', []):
            if row.get('family') != family_folder:
                continue
            if not row.get('reachable', False):
                continue
            n = row.get('n')
            sector = row.get('sector')
            seed = row.get('seed')
            key = (family_folder, n, sector, seed)
            if key in best_source:
                continue
            T_by_r = row.get('T_reach_by_r', {})
            Tr = T_by_r.get(str(RANK))
            if Tr is None:
                continue
            best_source[key] = prio
            illegal = RANK in row.get('illegal_ranks', [])
            rec = by_ns.setdefault((n, seed),
                                   {'T': None, 'open': False, 'sectors': set()})
            if rec['T'] is None or Tr > rec['T']:
                rec['T'] = Tr
            rec['open'] = rec['open'] or illegal
            rec['sectors'].add(sector)
    for rec in by_ns.values():
        if rec['sectors'] != {'same', 'mixed'}:
            rec['open'] = True
    by_n = {}
    for (n, seed), rec in by_ns.items():
        if rec['T'] is None:
            continue
        by_n.setdefault(n, []).append(rec)
    out = []
    for n, recs in sorted(by_n.items()):
        Ts = [r['T'] for r in recs]
        open_ = (len(recs) == 1) or any(r['open'] for r in recs)
        sem = float(np.std(Ts, ddof=1) / np.sqrt(len(Ts))) if len(Ts) > 1 else None
        out.append((n, float(np.mean(Ts)), float(min(Ts)), float(max(Ts)),
                    sem, len(recs), open_))
    return out


RANDOM_REGULAR_EXACT_MAXSITE_PATH = (
    f'{ROOT}/families/graphs/random_regular/results/'
    'exact_addstrong_maxsite.json')


def load_random_regular_dense_exact_maxsite(d=RANDOM_REGULAR_D):
    """ Guarded, max-over-sites sibling of `load_random_regular_dense_exact`.

    `families/graphs/random_regular/results/exact_addstrong_maxsite.json`
    (route `dense_2n_maxsite`, written by `exact_addstrong.py`'s
    `maxsite_row`/`_save_maxsite`), a flat `{'rows': [...]}` list, one row
    per `(n, seed, sector)`, each carrying `n, d, seed, sector,
    T_reach_max_over_sites` where `T_reach_max_over_sites` is ALREADY the
    max over sites (the argmax found by exhaustive per-site
    `depth_to_reach`) for that `(n, seed, sector)` -- unlike the fixed-site
    file this reruns, this one needs no per-site max here, only a
    max-over-sectors. `d` is fixed to `RANDOM_REGULAR_D`. Per `(n, seed)`,
    `additive_strong` is `max` over sectors (same convention as every other
    series here); per `n`, the figure plots the MEAN over seeds with a
    vertical bar across seeds (see `BAR_MODE`; min-max kept alongside the
    SEM always). Returns `[(n, mean_T, lo_T, hi_T, sem_T, n_seeds), ...]`,
    `[]` if the file does not exist yet. """
    if not os.path.exists(RANDOM_REGULAR_EXACT_MAXSITE_PATH):
        return []
    doc = json.load(open(RANDOM_REGULAR_EXACT_MAXSITE_PATH))
    rows = doc['rows'] if isinstance(doc, dict) else doc
    by_ns = {}   # (n, seed) -> max T over sectors
    for r in rows:
        if r.get('d') != d:
            continue
        T = r.get('T_reach_max_over_sites')
        if T is None:
            continue
        key = (r['n'], r.get('seed'))
        by_ns[key] = T if key not in by_ns else max(by_ns[key], T)
    by_n = {}
    for (n, seed), T in by_ns.items():
        by_n.setdefault(n, []).append(T)
    return sorted((n, float(np.mean(Ts)), float(min(Ts)), float(max(Ts)),
                  (float(np.std(Ts, ddof=1) / np.sqrt(len(Ts)))
                   if len(Ts) > 1 else None), len(Ts))
                 for n, Ts in by_n.items())


def load_random_regular_dense_exact_maxsite_d(d):
    """ `d != 3` sibling of `load_random_regular_dense_exact_maxsite`: `d=3`
    lives in the shared `exact_addstrong_maxsite.json` (owned by another
    agent, per this driver's own docstring); `d=4`/`d=5` were exact-run
    into a SEPARATE aggregate file, `results/summary_maxsite_d<d>.json`
    (`families/graphs/random_regular/run_seeds.py --merge --d <d>`), whose
    schema is already `by_n[str(n)] = {k, mean_T_over_n, sem, min, max}`
    (max over sectors and sites already folded in, per-seed, by
    `families/graphs/random_regular/exact_addstrong.py`'s maxsite route) --
    no raw per-row aggregation needed here, just unit conversion back to
    absolute `T` (multiplying by `n`) so this returns the SAME shape as
    `load_random_regular_dense_exact_maxsite`,
    `[(n, mean_T, lo_T, hi_T, sem_T, n_seeds), ...]`, and the caller's
    `Ts = means / ns` divides it right back out. `[]` if the file does not
    exist yet. """
    path = (f'{ROOT}/families/graphs/random_regular/results/'
           f'summary_maxsite_d{d}.json')
    if not os.path.exists(path):
        return []
    doc = json.load(open(path))
    out = []
    for n_str, row in doc.get('by_n', {}).items():
        n = int(n_str)
        mean_t = row['mean_T_over_n'] * n
        lo_t = row['min'] * n
        hi_t = row['max'] * n
        sem_t = row['sem'] * n if row.get('sem') else None
        out.append((n, mean_t, lo_t, hi_t, sem_t, row['k']))
    return sorted(out)


def load_random_regular_rank_r_points_maxsite(family_folder=RANDOM_REGULAR_FAMILY):
    """ Guarded, site-selected sibling of `load_random_regular_rank_r_points`.

    Source: `families/graphs/random_regular/results/rank8_maxsite_n<n>_
    seed<s>.json`, written by `rank8_maxsite.py`. This is NOT a
    `rank_r_sweep_local`-shaped doc (no `T_reach_by_r`/`illegal_ranks`/
    `reachable`/flat `rows` list) -- it is a single rank-`K_PAIRS` (== this
    figure's `RANK`, both `8`) solve, one file per `(n, seed)`, top-level
    `n`/`seed` and a `rows` DICT keyed by sector (`'same'`/`'mixed'`), each
    sector's row carrying `T_reach_argmax_site` (`shared.solvers.
    depth_to_reach_model` evaluated exactly at the amplitude-proxy argmax
    site -- see the module docstring's SAFETY paragraph). Per `(n, seed)`,
    `additive_strong` is `max` over the two sectors' `T_reach_argmax_site`
    (OPEN if a sector's row or its `T_reach_argmax_site` is missing, since
    the sector-max is not trustworthy without both); per `n`, MEAN over
    seeds with a vertical bar across seeds (see `BAR_MODE`; OPEN if only
    one seed contributed, min-max kept alongside the SEM always). Returns
    `[(n, mean_T, lo_T, hi_T, sem_T, n_seeds, is_open), ...]`, `[]` if no
    matching files exist yet. """
    local_glob = sorted(glob.glob(
        f'{ROOT}/families/graphs/random_regular/results/'
        'rank8_maxsite_n*_seed*.json'))
    if not local_glob:
        return []
    by_ns = {}   # (n, seed) -> {'T':.., 'open':bool}
    for path in local_glob:
        with open(path) as f:
            doc = json.load(f)
        n = doc.get('n')
        seed = doc.get('seed')
        rows = doc.get('rows', {})
        Ts = []
        missing = False
        for sector in ('same', 'mixed'):
            row = rows.get(sector)
            T = row.get('T_reach_argmax_site') if row else None
            if T is None:
                missing = True
                continue
            Ts.append(T)
        if not Ts:
            continue
        rec = by_ns.setdefault((n, seed), {'T': None, 'open': False})
        Tmax = max(Ts)
        if rec['T'] is None or Tmax > rec['T']:
            rec['T'] = Tmax
        rec['open'] = rec['open'] or missing
    by_n = {}
    for (n, seed), rec in by_ns.items():
        if rec['T'] is None:
            continue
        by_n.setdefault(n, []).append(rec)
    out = []
    for n, recs in sorted(by_n.items()):
        Ts = [r['T'] for r in recs]
        open_ = (len(recs) == 1) or any(r['open'] for r in recs)
        sem = float(np.std(Ts, ddof=1) / np.sqrt(len(Ts))) if len(Ts) > 1 else None
        out.append((n, float(np.mean(Ts)), float(min(Ts)), float(max(Ts)),
                    sem, len(recs), open_))
    return out


TREE_EXACT_MAXSITE_PATH = (
    f'{ROOT}/families/graphs/tree/results/exact_addstrong_maxsite.json')
TREE_D = 2


def load_tree_dense_exact_maxsite(d=TREE_D):
    """ `graphs/tree`'s max-over-sites exact series -- same schema as
    `load_random_regular_dense_exact_maxsite` (`exact_addstrong_maxsite.json`,
    rows carrying `n, d, sector, T_reach_max_over_sites`) but NO SEED AXIS:
    `graphs/tree` names one canonical deterministic graph at each `n`
    (`ensemble.py`'s BFS-fill construction), unlike `random_regular`'s
    seeded draws, so there is nothing to average over seeds and this loader
    returns plain 3-tuples `(n, T, is_open)` -- the same shape
    `_load_dense_exact_by_family` returns for `hypercube`/`cycle`/`prism`/
    `cayley` -- rather than the mean/lo/hi/sem/n_seeds 6-tuple the
    random_regular loader needs. `additive_strong` at one `n` is `max` over
    sectors; a point is OPEN if only one sector's row is present. Guarded:
    `[]` until `exact_addstrong.py`'s output exists. """
    if not os.path.exists(TREE_EXACT_MAXSITE_PATH):
        return []
    doc = json.load(open(TREE_EXACT_MAXSITE_PATH))
    rows = doc['rows'] if isinstance(doc, dict) else doc
    by_n = {}
    for r in rows:
        if r.get('d') != d:
            continue
        T = r.get('T_reach_max_over_sites')
        if T is None:
            continue
        n = r['n']
        sector = r.get('sector')
        rec = by_n.setdefault(n, {'T': None, 'sectors': set()})
        rec['T'] = T if rec['T'] is None else max(rec['T'], T)
        rec['sectors'].add(sector)
    return sorted((n, rec['T'], rec['sectors'] != {'same', 'mixed'})
                 for n, rec in by_n.items())


def load_tree_rank_r_points_maxsite():
    """ `graphs/tree`'s site-selected rank-8 series -- same schema as
    `load_random_regular_rank_r_points_maxsite` (`rank8_maxsite_n<n>.json`,
    written by `families/graphs/tree/rank8_maxsite.py`, top-level `n` and a
    `rows` dict keyed by sector, each row carrying `T_reach_argmax_site`)
    but NO SEED AXIS (module docstring above) -- one file per `n`, not per
    `(n, seed)`, and this loader returns plain 3-tuples `(n, T, is_open)`
    instead of a seed-averaged 6-tuple. `additive_strong` at one `n` is
    `max` over the two sectors' `T_reach_argmax_site`; OPEN if a sector's
    row or its `T_reach_argmax_site` is missing. Guarded: `[]` until
    `rank8_maxsite.py`'s output exists. """
    local_glob = sorted(glob.glob(
        f'{ROOT}/families/graphs/tree/results/rank8_maxsite_n*.json'))
    out = []
    for path in local_glob:
        with open(path) as f:
            doc = json.load(f)
        n = doc.get('n')
        rows = doc.get('rows', {})
        Ts = []
        missing = False
        for sector in ('same', 'mixed'):
            row = rows.get(sector)
            T = row.get('T_reach_argmax_site') if row else None
            if T is None:
                missing = True
                continue
            Ts.append(T)
        if not Ts:
            continue
        out.append((n, max(Ts), missing))
    return sorted(out)


def _rr_yerr(Ts, Ts_lo, Ts_hi, Ts_sem, ks):
    """ Vertical-bar half-widths for a random_regular series, per
    `BAR_MODE`. `Ts`, `Ts_lo`, `Ts_hi` are already gates-per-site (divided
    by `n`); `Ts_sem` is the SEM in the SAME already-divided units, `None`
    entries (single-seed points) becoming a zero-length bar either way.
    'minmax' reproduces the original min-max-over-seeds bar; 'sem' is
    std/sqrt(k) with ddof=1, no visible bar when `k == 1`. """
    if BAR_MODE == 'minmax':
        return np.vstack([Ts - Ts_lo, Ts_hi - Ts])
    sem = np.array([0.0 if (s is None or k <= 1) else s
                    for s, k in zip(Ts_sem, ks)])
    return sem


def _rr_annotate_k(ax, ns, Ts, ks):
    """ Tiny "k=<seed count>" label next to each random_regular point. """
    for x, y, k in zip(ns, Ts, ks):
        ax.annotate(f'k={int(k)}', (x, y), xytext=(3, 3),
                    textcoords='offset points', fontsize=5, alpha=.7,
                    zorder=4)


CLIQUE_PATH_EXACT_PATH = (
    f'{ROOT}/families/graphs/clique_path/results/additive_strong_battery.json')


def load_clique_path_exact():
    """ `graphs/clique_path`'s exact-lumped series (`lumped.py`'s
    `run_battery`/`_append_rows`, `results/additive_strong_battery.json`).
    `additive_strong` at one `(m,k)` instance is `max` over the SECTOR
    (same/mixed) of the max over the two label candidates that were actually
    computed, `b=0` and single-zero at an END clique (`label in {'b=0',
    'single-zero end'}` -- the interior-clique 'single-zero mid' rows are
    never the argmax per `working_notes.md`'s argmax check, and are excluded
    here rather than folded into the max). Multiple `(m,k)` share one `n`
    (e.g. `(2,4)` and `(4,2)` both give `n=8`) -- unlike every other series
    in this figure -- so this loader keys by `(m,k)`, not `n`, and returns
    `[(m, k, n, T, is_square), ...]`; a row missing `T_reach` (not yet
    converged) drops that `(m,k)` entirely rather than plotting a `None`. """
    if not os.path.exists(CLIQUE_PATH_EXACT_PATH):
        return []
    rows = json.load(open(CLIQUE_PATH_EXACT_PATH))
    by_mk = {}
    for r in rows:
        if r.get('label') not in ('b=0', 'single-zero end'):
            continue
        T = r.get('T_reach')
        if T is None:
            continue
        key = (r['m'], r['k'])
        rec = by_mk.setdefault(key, {'n': r['n'], 'T': None})
        rec['T'] = T if rec['T'] is None else max(rec['T'], T)
    out = []
    for (m, k), rec in sorted(by_mk.items()):
        out.append((m, k, rec['n'], rec['T'], m == k))
    return out


def main():
    found = {}

    fig, ax = plt.subplots(figsize=(11, 6.5))
    ci = 0

    for family_folder, label in CAYLEY:
        pts = load_rank_r_points(family_folder)
        found[f'rank {RANK}: {label}'] = len(pts)
        if not pts:
            continue
        c = PALETTE[ci % len(PALETTE)]
        ci += 1
        ns = np.array([p[0] for p in pts])
        Ts = np.array([p[1] for p in pts]) / ns
        openm = np.array([p[2] for p in pts])
        ax.plot(ns, Ts, color=c, lw=FS.LW, zorder=2)
        ax.plot(ns[~openm], Ts[~openm], color=c, marker='o', ls='none',
                ms=FS.MS / 2, zorder=3, label=f'rank {RANK}: {label}')
        if openm.any():
            ax.plot(ns[openm], Ts[openm], color=c, marker='o', ls='none',
                    ms=FS.MS / 2, mfc='none', mew=1.1, zorder=3)
        # if EVERY point for this family is open, the filled-marker legend
        # entry above never actually got drawn -- add it via a proxy so the
        # family is still in the legend once.
        if openm.all():
            ax.plot([], [], color=c, marker='o', ls='-', lw=FS.LW,
                    ms=FS.MS / 2, label=f'rank {RANK}: {label}')

    # `tree` (d=TREE_D)'s site-selected rank-8 series -- NO seed axis
    # (`load_tree_rank_r_points_maxsite`'s docstring), so this is plotted
    # exactly like the CAYLEY-loop families above (plain (n, T, is_open)
    # 3-tuples, no bars) rather than random_regular's seed-averaged block
    # below. Guarded -- no points until `rank8_maxsite_n*.json` files exist.
    tree_maxsite_label = f'rank {RANK}: tree $d={TREE_D}$, max over sites'
    tree_maxsite_pts = load_tree_rank_r_points_maxsite()
    found[tree_maxsite_label] = len(tree_maxsite_pts)
    if tree_maxsite_pts:
        c = PALETTE[ci % len(PALETTE)]
        ci += 1
        ns = np.array([p[0] for p in tree_maxsite_pts])
        Ts = np.array([p[1] for p in tree_maxsite_pts]) / ns
        openm = np.array([p[2] for p in tree_maxsite_pts])
        ax.plot(ns, Ts, color=c, lw=FS.LW, zorder=2)
        ax.plot(ns[~openm], Ts[~openm], color=c, marker='o', ls='none',
                ms=FS.MS / 2, zorder=3, label=tree_maxsite_label)
        if openm.any():
            ax.plot(ns[openm], Ts[openm], color=c, marker='o', ls='none',
                    ms=FS.MS / 2, mfc='none', mew=1.1, zorder=3,
                    label=f'{tree_maxsite_label} (single sector)')
        if openm.all():
            ax.plot([], [], color=c, marker='o', ls='-', lw=FS.LW,
                    ms=FS.MS / 2, label=tree_maxsite_label)

    # `clique_path (m,k)`: exact-lumped route, `additive_strong` = max over
    # sectors of the max over the label candidates that were computed (`b=0`,
    # single-zero end) -- `load_clique_path_exact`'s docstring. Multiple
    # `(m,k)` instances share one `n` (e.g. (2,4)/(4,2) both n=8), so unlike
    # every other series here this one keys by `(m,k)` and plots ALL of them
    # at their shared `n` (no per-n reduction), distinguishing SQUARE
    # instances (m==k) from ASPECT-RATIO instances (m!=k) by marker fill --
    # filled square, open square -- rather than by convergence status: every
    # point here is already a max over both sectors (unlike the "open =
    # single sector only" convention elsewhere in this figure).
    cp_label = 'clique_path (m,k): exact lumped, max over sectors'
    cp_pts = load_clique_path_exact()
    found[cp_label] = len(cp_pts)
    if cp_pts:
        c = PALETTE[ci % len(PALETTE)]
        ci += 1
        ms_ = np.array([p[0] for p in cp_pts])
        ks_ = np.array([p[1] for p in cp_pts])
        ns = np.array([p[2] for p in cp_pts])
        Ts = np.array([p[3] for p in cp_pts]) / ns
        sq = np.array([p[4] for p in cp_pts])
        if sq.any():
            ax.plot(ns[sq], Ts[sq], color=c, marker='s', ls='none',
                    ms=3.6, mfc=c, mec=c, zorder=2, label=cp_label)
        if (~sq).any():
            ax.plot(ns[~sq], Ts[~sq], color=c, marker='s', ls='none',
                    ms=3.6, mfc='none', mec=c, mew=1.0, zorder=2,
                    label=f'{cp_label} (aspect-ratio instance, open square)')
        for x, y, mm, kk in zip(ns, Ts, ms_, ks_):
            ax.annotate(f'({mm},{kk})', (x, y), xytext=(3, -6),
                        textcoords='offset points', fontsize=4.5, alpha=.65,
                        zorder=4)

    # `random_regular` (d=RANDOM_REGULAR_D) is seed-averaged, unlike the
    # other Cayley families above: MEAN over seeds per n, MIN-MAX bar across
    # seeds, OPEN marker where only one seed contributed (see
    # `load_random_regular_rank_r_points`).  Guarded -- no points until its
    # local rank-8 sweep files exist.
    rr_rank_pts = load_random_regular_rank_r_points()
    found[f'rank {RANK}: random_regular'] = len(rr_rank_pts)
    if rr_rank_pts:
        c = PALETTE[ci % len(PALETTE)]
        ci += 1
        ns = np.array([p[0] for p in rr_rank_pts])
        means = np.array([p[1] for p in rr_rank_pts])
        los = np.array([p[2] for p in rr_rank_pts])
        his = np.array([p[3] for p in rr_rank_pts])
        sems = np.array([p[4] for p in rr_rank_pts], dtype=object)
        ks = np.array([p[5] for p in rr_rank_pts])
        openm = np.array([p[6] for p in rr_rank_pts])
        Ts = means / ns
        Ts_lo = los / ns
        Ts_hi = his / ns
        Ts_sem = np.array([None if s is None else s / n
                           for s, n in zip(sems, ns)], dtype=object)
        yerr = _rr_yerr(Ts, Ts_lo, Ts_hi, Ts_sem, ks)
        ax.errorbar(ns, Ts, yerr=yerr, color=c, lw=FS.LW, zorder=2,
                    fmt='none', capsize=2.5, elinewidth=1.0)
        _rr_annotate_k(ax, ns, Ts, ks)
        if (~openm).any():
            ax.plot(ns[~openm], Ts[~openm], color=c, marker='o', ls='none',
                    ms=FS.MS / 2, zorder=3, label=f'rank {RANK}: random_regular '
                    f'$d={RANDOM_REGULAR_D}$ [single-zero row]')
        if openm.any():
            ax.plot(ns[openm], Ts[openm], color=c, marker='o', ls='none',
                    ms=FS.MS / 2, mfc='none', mew=1.1, zorder=3,
                    label=f'rank {RANK}: random_regular $d={RANDOM_REGULAR_D}$ '
                    '[single-zero row] (single seed)')

    # site-selected (max-over-sites) sibling of the block above -- guarded,
    # no points until `rank8_maxsite_n*_seed*.json` files exist.
    rr_maxsite_label = f'rank {RANK}: random_regular $d={RANDOM_REGULAR_D}$, max over sites'
    rr_maxsite_pts = load_random_regular_rank_r_points_maxsite()
    found[rr_maxsite_label] = len(rr_maxsite_pts)
    if rr_maxsite_pts:
        c = PALETTE[ci % len(PALETTE)]
        ci += 1
        ns = np.array([p[0] for p in rr_maxsite_pts])
        means = np.array([p[1] for p in rr_maxsite_pts])
        los = np.array([p[2] for p in rr_maxsite_pts])
        his = np.array([p[3] for p in rr_maxsite_pts])
        sems = np.array([p[4] for p in rr_maxsite_pts], dtype=object)
        ks = np.array([p[5] for p in rr_maxsite_pts])
        openm = np.array([p[6] for p in rr_maxsite_pts])
        Ts = means / ns
        Ts_lo = los / ns
        Ts_hi = his / ns
        Ts_sem = np.array([None if s is None else s / n
                           for s, n in zip(sems, ns)], dtype=object)
        yerr = _rr_yerr(Ts, Ts_lo, Ts_hi, Ts_sem, ks)
        ax.errorbar(ns, Ts, yerr=yerr, color=c, lw=FS.LW, zorder=2,
                    fmt='none', capsize=2.5, elinewidth=1.0)
        _rr_annotate_k(ax, ns, Ts, ks)
        if (~openm).any():
            ax.plot(ns[~openm], Ts[~openm], color=c, marker='s', ls='none',
                    ms=FS.MS / 2, zorder=3, label=rr_maxsite_label)
        if openm.any():
            ax.plot(ns[openm], Ts[openm], color=c, marker='s', ls='none',
                    ms=FS.MS / 2, mfc='none', mew=1.1, zorder=3,
                    label=f'{rr_maxsite_label} (single seed)')

    # `(label, points, kind)`.  `kind` is `'closed-form'` (a fitted/derived
    # formula, not propagated data -- thin dashed line, small unfilled-style
    # dot) or `'exact'` (propagated/measured/dense data -- solid line, big
    # FILLED marker), per family and file as established in each loader's
    # docstring above.  `path: exact (dense)`, `hypercube: exact (dense)`
    # and `cycle: exact (dense)` are only added when their source file
    # exists -- none of the three exist as of this run.
    #: `hypercube`/`cycle`/`prism`/`cayley` exact-dense labels read
    #: `T_reach_0_001` off the single query label `b=(1<<n)-2`, not a max
    #: over labels -- but `families/graphs/argmax_check.py`
    #: (`results/argmax_check.json`) verified for these vertex-transitive
    #: families that the single-zero label IS the mixed-sector argmax and
    #: mixed dominates same, so this is already additive_strong: no
    #: `[single-zero row]` tag. `path`/`complete`/`star` were never tagged --
    #: their routes already max over labels (path/complete: closed-form
    #: sector max; star: `stab_orbit_chain` propagated route).
    series_specs = [
        ('path: closed-form rank-2 model', load_path_closed_form(),
         'closed-form'),
        ('path: exact (dense)', load_path_dense_exact(), 'exact'),
        ('complete: closed-form', load_complete_exact(), 'closed-form'),
        ('star: exact', load_star_exact(), 'exact'),
        ('hypercube: exact (dense)',
         load_hypercube_dense_exact(), 'exact'),
        ('cycle: exact (dense)',
         load_cycle_dense_exact(), 'exact'),
        ('prism: exact (dense)',
         load_prism_dense_exact(), 'exact'),
        ('cayley: exact (dense)',
         load_cayley_dense_exact(), 'exact'),
        (f'tree $d={TREE_D}$: exact, max over sites',
         load_tree_dense_exact_maxsite(), 'exact'),
    ]
    #: distinct MARKER per 'exact' series (colour is already distinct via
    #: PALETTE cycling below) -- default 's' for any exact series not named
    #: here.
    EXACT_MARKERS = {
        'star: exact': 's',
        'hypercube: exact (dense)': '^',
        'cycle: exact (dense)': 'v',
        'prism: exact (dense)': 'D',
        'cayley: exact (dense)': 'P',
        'path: exact (dense)': 'X',
    }
    anchor_pt = None
    for label, raw_pts, kind in series_specs:
        # closed-form loaders return `(n, T)`; the "exact (dense)" loaders
        # return `(n, T, is_open)` -- a point built from only one sector
        # (see `_load_dense_exact_by_family`).  Normalise to 3-tuples here
        # so the rest of this loop is one code path.
        pts = [(p[0], p[1], p[2] if len(p) > 2 else False) for p in raw_pts]
        found[label] = len(pts)
        if not pts:
            continue
        c = PALETTE[ci % len(PALETTE)]
        ci += 1
        ns = np.array([p[0] for p in pts])
        Ts = np.array([p[1] for p in pts]) / ns
        openm = np.array([p[2] for p in pts])
        if kind == 'closed-form':
            ax.plot(ns, Ts, color=c, ls='--', lw=1.1, alpha=.85, zorder=1,
                    marker='.', ms=3, label=label)
        else:
            mk = EXACT_MARKERS.get(label, 's')
            ax.plot(ns, Ts, color=c, ls='-', lw=1.3, alpha=.9, zorder=1)
            if (~openm).any():
                ax.plot(ns[~openm], Ts[~openm], color=c, marker=mk,
                        ls='none', ms=3.3, mfc=c, mec=c, zorder=2,
                        label=label)
            if openm.any():
                ax.plot(ns[openm], Ts[openm], color=c, marker=mk,
                        ls='none', ms=3.3, mfc='none', mec=c, mew=1.0,
                        zorder=2, label=f'{label} (same only)')
        if label == 'path: closed-form rank-2 model':
            # anchor the slope guides at n=16 (not the largest n) so they
            # stay inside the now-restricted axis window -- a point at
            # n=64 would put the guide lines' visible span mostly off-plot.
            at16 = [(n, T) for n, T in zip(ns, Ts) if n == 16]
            if at16:
                anchor_pt = at16[0]

    # `random_regular d=RANDOM_REGULAR_D`: exact (dense), seed-averaged --
    # MEAN over seeds per n with a MIN-MAX bar, same convention as its
    # rank-8 sibling above.  Guarded -- no points until its exact-dense file
    # exists.
    rr_exact_pts = load_random_regular_dense_exact()
    rr_exact_label = (f'random_regular $d={RANDOM_REGULAR_D}$: exact (dense) '
                      '[single-zero row]')
    found[rr_exact_label] = len(rr_exact_pts)
    if rr_exact_pts:
        # NOT `PALETTE[ci % len(PALETTE)]`: by this point `ci` has wrapped
        # past `len(PALETTE)` (12 series plotted, 10-colour palette) and
        # would land back on PALETTE[1] = '#c00000', the same red already
        # used by `cycle`'s rank-8 series above. Hardcoded to a colour not
        # used by any other series in this figure instead.
        c = '#d81b60'
        ci += 1
        ns = np.array([p[0] for p in rr_exact_pts])
        means = np.array([p[1] for p in rr_exact_pts])
        los = np.array([p[2] for p in rr_exact_pts])
        his = np.array([p[3] for p in rr_exact_pts])
        sems = np.array([p[4] for p in rr_exact_pts], dtype=object)
        ks = np.array([p[5] for p in rr_exact_pts])
        Ts = means / ns
        Ts_lo = los / ns
        Ts_hi = his / ns
        Ts_sem = np.array([None if s is None else s / n
                           for s, n in zip(sems, ns)], dtype=object)
        yerr = _rr_yerr(Ts, Ts_lo, Ts_hi, Ts_sem, ks)
        ax.errorbar(ns, Ts, yerr=yerr, color=c, ls='-', lw=1.3, alpha=.9,
                    marker='h', ms=3.3, mfc=c, mec=c, capsize=2.5,
                    elinewidth=1.0, zorder=2, label=rr_exact_label)
        _rr_annotate_k(ax, ns, Ts, ks)

    # site-selected (max-over-sites) sibling of the block above -- guarded,
    # no points until `exact_addstrong_maxsite.json` exists.
    rr_exact_maxsite_label = (
        f'random_regular $d={RANDOM_REGULAR_D}$: exact, max over sites')
    rr_exact_maxsite_pts = load_random_regular_dense_exact_maxsite()
    found[rr_exact_maxsite_label] = len(rr_exact_maxsite_pts)
    if rr_exact_maxsite_pts:
        c = '#00695c'
        ci += 1
        ns = np.array([p[0] for p in rr_exact_maxsite_pts])
        means = np.array([p[1] for p in rr_exact_maxsite_pts])
        los = np.array([p[2] for p in rr_exact_maxsite_pts])
        his = np.array([p[3] for p in rr_exact_maxsite_pts])
        sems = np.array([p[4] for p in rr_exact_maxsite_pts], dtype=object)
        ks = np.array([p[5] for p in rr_exact_maxsite_pts])
        Ts = means / ns
        Ts_lo = los / ns
        Ts_hi = his / ns
        Ts_sem = np.array([None if s is None else s / n
                           for s, n in zip(sems, ns)], dtype=object)
        yerr = _rr_yerr(Ts, Ts_lo, Ts_hi, Ts_sem, ks)
        ax.errorbar(ns, Ts, yerr=yerr, color=c, ls='-', lw=1.3, alpha=.9,
                    marker='*', ms=5, mfc=c, mec=c, capsize=2.5,
                    elinewidth=1.0, zorder=2, label=rr_exact_maxsite_label)
        _rr_annotate_k(ax, ns, Ts, ks)

    # d=4/d=5 degree-vs-expansion-class test series (task: "Does the local
    # mixing factor track degree" README section) -- exact, max over sites,
    # SAME convention as the d=3 block above (seed-mean with a bar, k
    # labels), just fixed `d` and a separate source file
    # (`load_random_regular_dense_exact_maxsite_d`, since d=3 owns
    # `exact_addstrong_maxsite.json`). Guarded -- no points until
    # `results/summary_maxsite_d<d>.json` exists.
    for d_val, c, mk in ((4, '#f9a825', 'P'), (5, '#6d4c41', 'X')):
        rr_d_label = f'random_regular $d={d_val}$: exact, max over sites'
        rr_d_pts = load_random_regular_dense_exact_maxsite_d(d_val)
        found[rr_d_label] = len(rr_d_pts)
        if not rr_d_pts:
            continue
        ci += 1
        ns = np.array([p[0] for p in rr_d_pts])
        means = np.array([p[1] for p in rr_d_pts])
        los = np.array([p[2] for p in rr_d_pts])
        his = np.array([p[3] for p in rr_d_pts])
        sems = np.array([p[4] for p in rr_d_pts], dtype=object)
        ks = np.array([p[5] for p in rr_d_pts])
        Ts = means / ns
        Ts_lo = los / ns
        Ts_hi = his / ns
        Ts_sem = np.array([None if s is None else s / n
                           for s, n in zip(sems, ns)], dtype=object)
        yerr = _rr_yerr(Ts, Ts_lo, Ts_hi, Ts_sem, ks)
        ax.errorbar(ns, Ts, yerr=yerr, color=c, ls='-', lw=1.1, alpha=.85,
                    marker=mk, ms=4.5, mfc=c, mec=c, capsize=2.2,
                    elinewidth=0.9, zorder=2, label=rr_d_label)
        _rr_annotate_k(ax, ns, Ts, ks)

    # faint guide lines through the path model point at n=16, proportional
    # to ln n and n -- slope references for gates/site, not fits.  Anchored
    # at n=16 (not the largest available n) so both guides stay visible
    # inside the restricted [~3,1e2] x [~5,1e2] axis window.
    if anchor_pt is not None:
        n0, T0 = anchor_pt
        n_grid = np.array(sorted({p[0] for _, pts, _ in series_specs for p in pts}
                                 | {n for fam, _ in CAYLEY
                                    for n, _, _ in load_rank_r_points(fam)}))
        if len(n_grid) >= 2:
            n_lo, n_hi = n_grid.min(), n_grid.max()
            xs = np.geomspace(max(n_lo, 2), n_hi * 1.3, 50)
            k_logn = T0 / np.log(n0)
            k_n = T0 / n0
            ax.plot(xs, k_logn * np.log(xs), color=FS.INK, lw=0.9,
                    ls=':', alpha=.45, zorder=0, clip_on=True)
            ax.plot(xs, k_n * xs, color=FS.INK, lw=0.9, ls=':',
                    alpha=.45, zorder=0, clip_on=True)
            # label placed at x=60, well inside the [3,100] x-window and
            # [5,100] y-window, rather than at the guide lines' endpoints
            # (which sit past x~100+): with bbox_inches='tight' an
            # off-axis label balloons the saved canvas to include it.
            x_lbl = 60.0
            ax.text(x_lbl, k_logn * np.log(x_lbl),
                    r' $\ln n$', color=FS.INK, alpha=.6, fontsize=8,
                    va='center', clip_on=True)
            ax.text(x_lbl, k_n * x_lbl, r' $n$', color=FS.INK,
                    alpha=.6, fontsize=8, va='center', clip_on=True)

    ax.set_xscale('log')
    ax.set_yscale('log')
    # restrict both axes to <= 1e2, per the coordinator's request: this
    # clips the `complete` series and the large-n path model points out of
    # view (they stay in the underlying data/JSON, only the view is cropped).
    ax.set_xlim(3, 100)
    ax.set_ylim(5, 100)
    FS.logminor(ax, 'x')
    FS.logminor(ax, 'y')
    FS.grid(ax)
    ax.set_xlabel(r'$n$')
    ax.set_ylabel('gates per site to reach '
                  r'$\mathrm{additive\_strong}$ at $\varepsilon=10^{-3}$')
    ax.set_title(
        r'additive_strong at $\varepsilon=10^{-3}$: gates per site vs $n$',
        fontsize=10.5)
    fig.text(0.01, 0.01,
             'random_regular [single-zero row] series use a fixed probe '
             "site; the 'max over sites' series are the corrected values "
             '(exact n<=16, rank-8 site-selected n=16-20)',
             ha='left', va='bottom', fontsize=6.5, color=FS.INK, alpha=.75)

    handles, labels = ax.get_legend_handles_labels()
    open_key = Line2D([], [], color=FS.INK, marker='o', ls='none',
                      ms=FS.MS / 2, mfc='none', mew=1.1,
                      label=f'rank {RANK} illegal in a sector (open)')
    # two visual blocks: "exact / max over labels" series first (anything
    # whose label contains 'exact' or 'closed-form', i.e. the reference
    # series that read off dense/closed-form data), then everything else
    # (the rank-r truncated route and the random_regular model series),
    # each block introduced by a blank-handle header entry.
    blank = Line2D([], [], color='none')
    exact_block = [(h, l) for h, l in zip(handles, [str(l) for l in labels])
                  if 'exact' in l or 'closed-form' in l]
    other_block = [(h, l) for h, l in zip(handles, [str(l) for l in labels])
                  if not ('exact' in l or 'closed-form' in l)]
    ordered = ([(blank, 'exact / max over labels')] + exact_block
              + [(blank, 'single-row or model')] + other_block
              + [(open_key, open_key.get_label())])
    leg_handles = [h for h, _ in ordered]
    leg_labels = [l for _, l in ordered]
    ax.legend(handles=leg_handles, labels=leg_labels, fontsize=7,
              loc='center left', bbox_to_anchor=(1.02, 0.5),
              framealpha=.95, handlelength=1.4, handletextpad=0.5,
              labelspacing=0.35, borderaxespad=0.3)

    fig.tight_layout()
    out_png = f'{ROOT}/figures/rank_r_addstrong_cayley.png'
    fig.savefig(out_png, dpi=170, bbox_inches='tight')

    out_json = f'{ROOT}/figures/rank_r_addstrong_cayley.json'
    payload = {
        'rank': RANK,
        'eps': EPS,
        'bar_mode': BAR_MODE,
        'series': {
            f'rank {RANK}: {label}': [
                {'n': n, 'T': T, 'illegal_in_a_sector': bool(op)}
                for n, T, op in load_rank_r_points(folder)
            ]
            for folder, label in CAYLEY
        },
    }
    for label, pts, _ in series_specs:
        payload['series'][label] = [
            {'n': p[0], 'T': p[1], 'single_sector_only': bool(p[2]) if len(p) > 2 else False}
            for p in pts]
    payload['series'][f'rank {RANK}: random_regular'] = [
        {'n': n, 'mean_T': mT, 'lo_T': lo, 'hi_T': hi, 'sem_T': sem,
         'n_seeds': ns_, 'is_open': bool(op)}
        for n, mT, lo, hi, sem, ns_, op in rr_rank_pts]
    payload['series'][rr_exact_label] = [
        {'n': n, 'mean_T': mT, 'lo_T': lo, 'hi_T': hi, 'sem_T': sem,
         'n_seeds': ns_}
        for n, mT, lo, hi, sem, ns_ in rr_exact_pts]
    payload['series'][rr_maxsite_label] = [
        {'n': n, 'mean_T': mT, 'lo_T': lo, 'hi_T': hi, 'sem_T': sem,
         'n_seeds': ns_, 'is_open': bool(op)}
        for n, mT, lo, hi, sem, ns_, op in rr_maxsite_pts]
    payload['series'][rr_exact_maxsite_label] = [
        {'n': n, 'mean_T': mT, 'lo_T': lo, 'hi_T': hi, 'sem_T': sem,
         'n_seeds': ns_}
        for n, mT, lo, hi, sem, ns_ in rr_exact_maxsite_pts]
    payload['series'][tree_maxsite_label] = [
        {'n': n, 'T': T, 'single_sector_only': bool(op)}
        for n, T, op in tree_maxsite_pts]
    for d_val in (4, 5):
        rr_d_pts = load_random_regular_dense_exact_maxsite_d(d_val)
        payload['series'][f'random_regular $d={d_val}$: exact, max over '
                          'sites'] = [
            {'n': n, 'mean_T': mT, 'lo_T': lo, 'hi_T': hi, 'sem_T': sem,
             'n_seeds': ns_}
            for n, mT, lo, hi, sem, ns_ in rr_d_pts]
    payload['series'][cp_label] = [
        {'m': m, 'k': k, 'n': n, 'T': T, 'is_square': bool(is_sq)}
        for m, k, n, T, is_sq in cp_pts]
    with open(out_json, 'w') as f:
        json.dump(payload, f, indent=1)

    print(f'wrote {out_png}')
    print(f'wrote {out_json}')
    print('series found (n points):')
    for k, v in found.items():
        print(f'  {k:28s} {v}')
    if all(v == 0 for k, v in found.items() if k.startswith('rank')):
        print('  NOTE: no rank-r sweep solves found yet (only __probe.json, '
              'or no rank_r_sweep_n*.json at all) -- rank-8 route has no '
              'points; only exact series are plotted. Re-run once '
              'families/rank_r_sweep.py has written real solves.')


if __name__ == '__main__':
    main()
