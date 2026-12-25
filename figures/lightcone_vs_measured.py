"""additive_strong measured depth/site vs the lightcone (edge-averaged
epidemic) Monte-Carlo cover-time-per-site prediction, one family-specific
constant per family, fit by least squares over overlapping `n`.

Left panel: measured gates/site `g(n)` (points, provenance in the legend --
exact / rank 8 / closed-form) against, per family, the MC worst-site
cover-time-per-site curve `c_fam * cover(n)/n` (dashed) -- `c_fam` is fit by
ordinary least squares (`c = sum(g*m)/sum(m^2)`, no intercept) over the `n`
where a measured point falls inside that family's simulated MC `n`-range;
MC values at non-grid `n` come from log-log linear interpolation of the MC
curve, never from re-running the simulation.

Right panel: `g(n) / MC(n)` (the SAME quantity `c_fam` above is a
constant-fit to, but plotted per point rather than collapsed to one
number) vs `n`, all families on one axis, to show whether the ratio is
converging to a common constant. Horizontal guide at the mean of each
family's LAST (largest-n) plotted ratio.

Reads (never writes) two input files:
  * `families/graphs/lightcone/results/lightcone_cover.json` -- MC curves
    (`results[fam]` = list of `{n, worst_site_cover_mean,
    worst_site_cover_sem, ...}`, one row per simulated `n`; units are
    layers = gates, NOT yet divided by `n` -- see
    `families/graphs/lightcone/README.md`).
  * the measured-gate loaders already written and exercised in
    `rank_r_addstrong_cayley.py` (imported, not reimplemented) for
    random_regular (exact max-over-sites + rank-8 max-over-sites, SEM
    bars), prism (exact + rank-8), cycle (exact + rank-8), star (exact),
    complete (closed-form), hypercube (exact), cayley (exact), and tree
    (exact max-over-sites + rank-8 max-over-sites, guarded on the results
    dir existing).

    `path` is NOT in `FAMILIES`: `lightcone_cover.json` has no MC curve for
    it (`results` carries no `'path'` key), so there is nothing here to fit
    the family's `exact_addstrong_check.json`/closed-form points against.

Owns and writes only:
  `figures/lightcone_vs_measured.png` / `.json` (this script's own output;
  PNG is gitignored, JSON is the numeric record).

    python figures/lightcone_vs_measured.py
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as FS
import rank_r_addstrong_cayley as R

ROOT = R.ROOT
LIGHTCONE_PATH = f'{ROOT}/families/graphs/lightcone/results/lightcone_cover.json'

PALETTE = FS.SERIES + ['#2e7d32', '#e08214', '#8e44ad', '#00838f',
                       '#b2182b', '#4393c3', '#6a3d9a', '#f9a825',
                       '#6d4c41']

#: `(mc-family-key, plot label)`.  MC family keys are exactly
#: `lightcone_cover.json`'s `results` keys.
FAMILIES = ['cycle', 'prism', 'hypercube', 'star', 'complete', 'tree',
           'random_regular', 'cayley', 'clique_path',
           'random_regular_d4', 'random_regular_d5']


def load_mc_curve(fam):
    """`(ns, cover_per_site, sem_per_site)` sorted by `n`, straight off
    `lightcone_cover.json`'s raw `results` (NOT the `analysis` block, so
    this script's own fit is independent of `analyze.py`'s). Units:
    `cover_per_site = worst_site_cover_mean / n`, layers/site.

    `clique_path` is the one family here where multiple rows can share one
    `n` (e.g. `(2,4)`/`(4,2)` both `n=8` -- `lightcone_cover.py`'s
    `CLIQUE_PATH_INSTANCES` docstring): deduped to one point per `n`, taking
    the MAX `cover_per_site` across instances at that `n` (worst-case over
    aspect ratio, same "max" convention `additive_strong` itself uses over
    sectors/labels). Every other family has one row per `n` already, so
    this dedupe is a no-op for them."""
    doc = json.load(open(LIGHTCONE_PATH))
    rows = sorted(doc['results'][fam], key=lambda r: r['n'])
    by_n = {}
    for r in rows:
        n = r['n']
        cov = r['worst_site_cover_mean'] / n
        sem = r['worst_site_cover_sem'] / n
        if n not in by_n or cov > by_n[n][0]:
            by_n[n] = (cov, sem)
    ns_sorted = sorted(by_n)
    ns = np.array(ns_sorted, dtype=float)
    cov = np.array([by_n[n][0] for n in ns_sorted])
    sem = np.array([by_n[n][1] for n in ns_sorted])
    return ns, cov, sem


def mc_interp(ns_mc, cov_mc, n_query):
    """Log-log linear interpolation of the MC cover/site curve at
    `n_query` (array). `None` (not `nan`) at any `n_query` outside
    `[ns_mc.min(), ns_mc.max()]` -- extrapolation is never silently
    produced."""
    lo, hi = ns_mc.min(), ns_mc.max()
    out = np.full(len(n_query), np.nan)
    inside = (n_query >= lo) & (n_query <= hi)
    if inside.any():
        out[inside] = np.exp(np.interp(np.log(n_query[inside]),
                                       np.log(ns_mc), np.log(cov_mc)))
    return out, inside


def dedupe_prefer(primary, fallback):
    """`primary`/`fallback`: `[(n, T, ...)]`-shaped lists (first two
    fields `n`, `T` in absolute gates, not yet /n). Returns a plain
    `[(n, T, provenance)]` list, `n` in `primary` winning any tie."""
    out = {}
    for n, T, *_ in fallback:
        out[n] = (n, T, 'rank 8')
    for n, T, *_ in primary:
        out[n] = (n, T, 'exact')
    return sorted(out.values())


def measured_points(fam):
    """`[(n, g_per_site, provenance)]` for one family, `provenance` in
    `{'exact', 'rank 8', 'closed-form'}`. `[]` if the family's source
    files are not present (guarded families only: `tree`)."""
    if fam == 'random_regular':
        exact = [(n, mT) for n, mT, *_ in
                 R.load_random_regular_dense_exact_maxsite()]
        rank8 = [(n, mT) for n, mT, *rest in
                R.load_random_regular_rank_r_points_maxsite() if not rest[-1]]
        pts = dedupe_prefer(exact, rank8)
    elif fam in ('random_regular_d4', 'random_regular_d5'):
        # d=4/d=5 degree test series -- exact only (max over sites), no
        # rank-8 sibling was run for these degrees.
        d_val = int(fam[-1])
        pts = [(n, T, 'exact') for n, T, *_ in
              R.load_random_regular_dense_exact_maxsite_d(d_val)]
    elif fam == 'prism':
        pts = dedupe_prefer(R.load_prism_dense_exact(),
                            [(n, T) for n, T, op in R.load_rank_r_points('graphs/prism')
                             if not op])
    elif fam == 'cycle':
        # exact (dense, `results/exact_addstrong_check.json`, argmax-labelled
        # single-zero probe, n <= 16) preferred; rank-8 (`load_rank_r_points`,
        # n = 18, 20, 22 as of this run) fills in where no exact point
        # exists -- same preference order as `prism`/`tree` above. Guarded:
        # a no-op wherever a range has no source.
        pts = dedupe_prefer(
            [(n, T) for n, T, _ in R.load_cycle_dense_exact()],
            [(n, T) for n, T, op in R.load_rank_r_points('graphs/cycle')
             if not op])
    elif fam == 'hypercube':
        pts = [(n, T, 'exact') for n, T, _ in R.load_hypercube_dense_exact()]
    elif fam == 'cayley':
        pts = [(n, T, 'exact') for n, T, _ in R.load_cayley_dense_exact()]
    elif fam == 'star':
        pts = [(n, T, 'exact') for n, T in R.load_star_exact()]
    elif fam == 'complete':
        pts = [(n, T, 'closed-form') for n, T in R.load_complete_exact()]
    elif fam == 'tree':
        exact = R.load_tree_dense_exact_maxsite()
        exact = [(n, T) for n, T, op in exact if not op]
        rank8 = R.load_tree_rank_r_points_maxsite()
        rank8 = [(n, T) for n, T, op in rank8 if not op]
        pts = dedupe_prefer(exact, rank8)
    elif fam == 'clique_path':
        # `load_clique_path_exact` returns `(m, k, n, T, is_square)` --
        # already `additive_strong` (max over sectors, max over the
        # label candidates computed), keyed by `(m,k)` so it can produce
        # TWO points at one `n` (e.g. (2,4)/(4,2) both n=8), unlike every
        # other loader here. `load_mc_curve`'s own dedupe (max over
        # instances at shared `n`) handles the MC side of that; the
        # measured side is left as two distinct points, both plotted.
        pts = [(n, T, 'exact') for m, k, n, T, is_sq in
              R.load_clique_path_exact()]
    else:
        raise ValueError(fam)
    return [(n, T / n, prov) for n, T, prov in pts]


def fit_c(ns, g, ns_mc, cov_mc):
    """Least-squares (no intercept) `c` minimising `sum((g - c*MC)^2)`
    over the subset of `(ns, g)` whose `n` lies inside `[ns_mc.min(),
    ns_mc.max()]`. Returns `(c, ns_used, g_used, mc_used)`, `c = None` if
    fewer than one overlapping point exists."""
    ns = np.asarray(ns, dtype=float)
    g = np.asarray(g, dtype=float)
    mc, inside = mc_interp(ns_mc, cov_mc, ns)
    if not inside.any():
        return None, np.array([]), np.array([]), np.array([])
    ns_u, g_u, mc_u = ns[inside], g[inside], mc[inside]
    c = float(np.sum(g_u * mc_u) / np.sum(mc_u ** 2))
    return c, ns_u, g_u, mc_u


PROV_MARKER = {'exact': 'o', 'rank 8': '^', 'closed-form': 's'}


def main():
    fig, (axL, axR) = plt.subplots(1, 2, figsize=(13.5, 6))

    per_family = {}
    all_x, all_y = [], []
    last_ratios = {}

    for i, fam in enumerate(FAMILIES):
        c = PALETTE[i % len(PALETTE)]
        ns_mc, cov_mc, sem_mc = load_mc_curve(fam)
        pts = measured_points(fam)
        if not pts:
            print(f'{fam}: no measured points found, skipping')
            continue
        ns = np.array([p[0] for p in pts])
        g = np.array([p[1] for p in pts])
        provs = [p[2] for p in pts]

        c_fam, ns_u, g_u, mc_u = fit_c(ns, g, ns_mc, cov_mc)
        per_family[fam] = {
            'c_fam': c_fam,
            'n_overlap': ns_u.tolist(),
            'measured_n': ns.tolist(),
            'measured_g': g.tolist(),
            'provenance': provs,
        }

        # left panel: measured points, one marker style per provenance
        for prov in set(provs):
            sel = [j for j, p in enumerate(provs) if p == prov]
            axL.plot(ns[sel], g[sel], color=c, marker=PROV_MARKER[prov],
                     ls='none', ms=5.5, mfc=c, mec='none',
                     label=f'{fam} ({prov})', zorder=3)
        all_x += list(ns); all_y += list(g)

        # left panel: dashed MC*c_fam curve, drawn over the family's own
        # MC n-range only (never extrapolated past it)
        if c_fam is not None:
            xs = np.geomspace(ns_mc.min(), ns_mc.max(), 80)
            ys = c_fam * np.exp(np.interp(np.log(xs), np.log(ns_mc),
                                          np.log(cov_mc)))
            axL.plot(xs, ys, color=c, ls='--', lw=1.2, alpha=.8, zorder=1,
                     label=f'lightcone MC x c_{fam}={c_fam:.2f}')
            all_x += list(xs); all_y += list(ys)

        # right panel: measured / MC(n) at each measured n inside the MC
        # range (points outside that range have no MC prediction to
        # divide by, so they are omitted here -- not a fabricated value)
        mc_at_ns, inside = mc_interp(ns_mc, cov_mc, ns)
        ns_r, ratio_r = ns[inside], g[inside] / mc_at_ns[inside]
        if len(ns_r):
            order = np.argsort(ns_r)
            ns_r, ratio_r = ns_r[order], ratio_r[order]
            axR.plot(ns_r, ratio_r, color=c, marker='o', ls='-', lw=1.0,
                     ms=5, mfc=c, mec='none', zorder=3, label=fam)
            last_ratios[fam] = float(ratio_r[-1])
            per_family[fam]['ratio_n'] = ns_r.tolist()
            per_family[fam]['ratio'] = ratio_r.tolist()

    mean_last = float(np.mean(list(last_ratios.values()))) if last_ratios else None
    if mean_last is not None:
        axR.axhline(mean_last, color=FS.INK, ls=':', lw=1.1, alpha=.6,
                    zorder=1)

    axL.set_xscale('log'); axL.set_yscale('log')
    axR.set_xscale('log'); axR.set_yscale('log')
    if all_x:
        xlo, xhi = min(all_x) * 0.85, max(all_x) * 1.15
        ylo, yhi = min(all_y) * 0.85, max(all_y) * 1.15
        axL.set_xlim(xlo, xhi); axL.set_ylim(ylo, yhi)
        axR.set_xlim(xlo, xhi)
    FS.logminor(axL, 'x'); FS.logminor(axL, 'y')
    FS.logminor(axR, 'x')
    FS.grid(axL); FS.grid(axR)
    axL.set_xlabel(r'$n$')
    axL.set_ylabel('gates per site to reach additive_strong '
                   r'($\varepsilon=10^{-3}$)')
    axR.set_xlabel(r'$n$')
    axR.set_ylabel('measured / lightcone-MC prediction')
    if mean_last is not None:
        axR.text(axR.get_xlim()[1] * 0.97, mean_last * 1.02,
                 f'mean(last)={mean_last:.2f}', color=FS.INK, fontsize=8,
                 va='bottom', ha='right', clip_on=True)

    fig.suptitle('additive_strong depth vs the lightcone cover time '
                 '(edge-averaged epidemic)', fontsize=11)

    handlesL, labelsL = axL.get_legend_handles_labels()
    axL.legend(handlesL, labelsL, fontsize=6.3, loc='center left',
              bbox_to_anchor=(1.02, 0.5), framealpha=.95,
              handlelength=1.4, handletextpad=0.5, labelspacing=0.3,
              borderaxespad=0.3)
    handlesR, labelsR = axR.get_legend_handles_labels()
    axR.legend(handlesR, labelsR, fontsize=7, loc='center left',
              bbox_to_anchor=(1.02, 0.5), framealpha=.95,
              handlelength=1.4, handletextpad=0.5, labelspacing=0.35,
              borderaxespad=0.3)

    fig.tight_layout()
    out_png = f'{ROOT}/figures/lightcone_vs_measured.png'
    os.makedirs(os.path.dirname(out_png) or '.', exist_ok=True)
    fig.savefig(out_png, dpi=170, bbox_inches='tight')

    out_json = f'{ROOT}/figures/lightcone_vs_measured.json'
    payload = {
        'eps': R.EPS,
        'families': per_family,
        'mean_last_ratio': mean_last,
    }
    with open(out_json, 'w') as f:
        json.dump(payload, f, indent=1)

    print(f'wrote {out_png}')
    print(f'wrote {out_json}')
    print('fitted c_fam (lightcone MC x c_fam) and last-n measured/MC ratio:')
    for fam in FAMILIES:
        rec = per_family.get(fam)
        if not rec:
            print(f'  {fam:16s} no data')
            continue
        c_fam = rec['c_fam']
        last_n = rec['ratio_n'][-1] if rec.get('ratio_n') else None
        last_r = rec['ratio'][-1] if rec.get('ratio') else None
        c_str = f'{c_fam:.2f}' if c_fam is not None else 'n/a'
        r_str = f'{last_r:.2f} @ n={last_n}' if last_r is not None else 'n/a'
        print(f'  {fam:16s} c_fam={c_str:6s}  last ratio={r_str}')
    if mean_last is not None:
        print(f'mean of last-n ratios across families: {mean_last:.2f}')


if __name__ == '__main__':
    main()
