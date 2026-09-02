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

#: `(cell-family-name-as-written-in-rank_r_sweep-rows, plot label)`.  The
#: sweep's `rec['family']` is the folder under `families/`, e.g.
#: `graphs/hypercube` -- see `shared/registry.py:folder`.
CAYLEY = [
    ('graphs/hypercube', 'hypercube'),
    ('graphs/cycle', 'cycle'),
    ('graphs/lps', 'lps'),
]

#: family-keyed palette (not eps-keyed: this figure's colour carries WHICH
#: FAMILY, same departure from `figstyle`'s eps convention that
#: `path_rank_r.py` takes for its colour = n).  `figstyle.SERIES` supplies
#: the first three so the two figures agree where they can; the rest are
#: added here because this figure draws more series than `figstyle` was
#: written for.
PALETTE = FS.SERIES + ['#2e7d32', '#e08214', '#8e44ad', '#00838f']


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
    by_n = {}           # n -> {'T': worst-sector T, 'open': bool}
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
            rec = by_n.setdefault(n, {'T': None, 'open': False})
            if rec['T'] is None or Tr > rec['T']:
                rec['T'] = Tr
            rec['open'] = rec['open'] or illegal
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
    """ Guarded loader shared by the two Cayley "exact (dense)" series:
    `families/graphs/hypercube/results/exact_addstrong.json` and
    `families/graphs/cycle/results/exact_addstrong_check.json`. Both are
    wired now so a point appears as soon as either lands, with no further
    edit -- as of this run both files exist. The rows live under a top-level
    `"rows"` key (not a bare top-level list) and the depth field is spelled
    `T_reach_0_001` (underscore, not the dotted `T_reach_0.001` used
    elsewhere in this repo -- confirmed by inspecting an actual row).
    `additive_strong` at one `n` is `max` over sectors, same convention as
    the rank-`r` route. """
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
        by_n[n] = T if n not in by_n else max(by_n[n], T)
    return sorted(by_n.items())


def load_hypercube_dense_exact():
    return _load_dense_exact_by_family(
        f'{ROOT}/families/graphs/hypercube/results/exact_addstrong.json')


def load_cycle_dense_exact():
    return _load_dense_exact_by_family(
        f'{ROOT}/families/graphs/cycle/results/exact_addstrong_check.json')


def main():
    found = {}

    fig, ax = plt.subplots(figsize=(7.5, 6.0))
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
                ms=FS.MS, zorder=3, label=f'rank {RANK}: {label}')
        if openm.any():
            ax.plot(ns[openm], Ts[openm], color=c, marker='o', ls='none',
                    ms=FS.MS, mfc='none', mew=1.3, zorder=3)
        # if EVERY point for this family is open, the filled-marker legend
        # entry above never actually got drawn -- add it via a proxy so the
        # family is still in the legend once.
        if openm.all():
            ax.plot([], [], color=c, marker='o', ls='-', lw=FS.LW, ms=FS.MS,
                    label=f'rank {RANK}: {label}')

    # `(label, points, kind)`.  `kind` is `'closed-form'` (a fitted/derived
    # formula, not propagated data -- thin dashed line, small unfilled-style
    # dot) or `'exact'` (propagated/measured/dense data -- solid line, big
    # FILLED marker), per family and file as established in each loader's
    # docstring above.  `path: exact (dense)`, `hypercube: exact (dense)`
    # and `cycle: exact (dense)` are only added when their source file
    # exists -- none of the three exist as of this run.
    series_specs = [
        ('path: closed-form rank-2 model', load_path_closed_form(),
         'closed-form'),
        ('path: exact (dense)', load_path_dense_exact(), 'exact'),
        ('complete: closed-form', load_complete_exact(), 'closed-form'),
        ('star: exact', load_star_exact(), 'exact'),
        ('hypercube: exact (dense)', load_hypercube_dense_exact(), 'exact'),
        ('cycle: exact (dense)', load_cycle_dense_exact(), 'exact'),
    ]
    largest_path_pt = None
    for label, pts, kind in series_specs:
        found[label] = len(pts)
        if not pts:
            continue
        c = PALETTE[ci % len(PALETTE)]
        ci += 1
        ns = np.array([p[0] for p in pts])
        Ts = np.array([p[1] for p in pts]) / ns
        if kind == 'closed-form':
            ax.plot(ns, Ts, color=c, ls='--', lw=1.1, alpha=.85, zorder=1,
                    marker='.', ms=6, label=label)
        else:
            ax.plot(ns, Ts, color=c, ls='-', lw=1.3, alpha=.9, zorder=1,
                    marker='s', ms=6.5, mfc=c, mec=c, label=label)
        if label == 'path: closed-form rank-2 model':
            largest_path_pt = (ns[-1], Ts[-1])

    # faint guide lines through the path point at its largest n, proportional
    # to ln n and n -- slope references for gates/site, not fits.
    if largest_path_pt is not None:
        n0, T0 = largest_path_pt
        n_grid = np.array(sorted({n for _, pts, _ in series_specs for n, _ in pts}
                                 | {n for fam, _ in CAYLEY
                                    for n, _, _ in load_rank_r_points(fam)}))
        if len(n_grid) >= 2:
            n_lo, n_hi = n_grid.min(), n_grid.max()
            xs = np.geomspace(max(n_lo, 2), n_hi * 1.3, 50)
            k_logn = T0 / np.log(n0)
            k_n = T0 / n0
            ax.plot(xs, k_logn * np.log(xs), color=FS.INK, lw=0.9,
                    ls=':', alpha=.45, zorder=0)
            ax.plot(xs, k_n * xs, color=FS.INK, lw=0.9, ls=':',
                    alpha=.45, zorder=0)
            ax.text(xs[-1], k_logn * np.log(xs[-1]),
                    r' $\ln n$', color=FS.INK, alpha=.6, fontsize=8,
                    va='center')
            ax.text(xs[-1], k_n * xs[-1], r' $n$', color=FS.INK,
                    alpha=.6, fontsize=8, va='center')

    ax.set_xscale('log')
    ax.set_yscale('log')
    FS.logminor(ax, 'x')
    FS.logminor(ax, 'y')
    FS.grid(ax)
    ax.set_xlabel(r'$n$')
    ax.set_ylabel('gates per site to reach '
                  r'$\mathrm{additive\_strong}$ at $\varepsilon=10^{-3}$')
    ax.set_title(
        rf'additive_strong, $\varepsilon=10^{{-3}}$: rank-{RANK} route and '
        'exact dense (Cayley) vs closed-form models (path, complete)',
        fontsize=10.5)

    handles, labels = ax.get_legend_handles_labels()
    open_key = Line2D([], [], color=FS.INK, marker='o', ls='none',
                      ms=FS.MS, mfc='none', mew=1.3,
                      label=f'rank {RANK} illegal in a sector (open)')
    FS.legend(ax, handles + [open_key], loc='upper left')

    fig.tight_layout()
    out_png = f'{ROOT}/figures/rank_r_addstrong_cayley.png'
    fig.savefig(out_png, dpi=170)

    out_json = f'{ROOT}/figures/rank_r_addstrong_cayley.json'
    payload = {
        'rank': RANK,
        'eps': EPS,
        'series': {
            f'rank {RANK}: {label}': [
                {'n': n, 'T': T, 'illegal_in_a_sector': bool(op)}
                for n, T, op in load_rank_r_points(folder)
            ]
            for folder, label in CAYLEY
        },
    }
    for label, pts, _ in series_specs:
        payload['series'][label] = [{'n': n, 'T': T} for n, T in pts]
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
