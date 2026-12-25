"""Data selection for the `graphs/tree` form figures.  NO PLOTTING HERE.

Ports five old-style tree scripts (`form_tree_additive.py`, `form_tree_qdep.py`,
`form_tree_gap.py`, `form_tree_amplitude.py`, `form_tree_muq.py`) onto the
`complete_series.py`/`form_complete.py` split: every accessor here reads a
persisted JSON/md source under `families/graphs/tree/` (or `results/` at the
repo root, which is the same tree) and calls `walk_fpp.py`'s model functions
directly -- nothing is re-derived or re-run.  `figures/form_tree.py` imports
this module and does only drawing.

Sources, and what each accessor below reads from them:

  families/graphs/tree/results/shape_lumped_merged.json
      rows, keyed by (n, sector).  `addstrong_data` (mixed sector,
      `T_reach_max_over_single_zero_sites`, the argmax-over-probe-site
      value) and `amplitude_data` (same field for the leaf probe, plus
      `per_site[role=='root']['T_reach_0_001']` for the root probe).
      n=32,33 are `dtype: float32` and `complete: false` (an incomplete
      site-orbit sweep) -- flagged here as `open` rows, not silently
      included as ordinary exact points.

  families/graphs/tree/results/q_sweep/q{q}_n{n}_mixed_leaf.json
      `T_reach_0_001` at the deepest-leaf probe (`v=n-1`), n=7,11,15,23,31,
      q=2,3,4,8.  `qdep_data`.  q=3,4 at n=31 are absent (upstream 590s cap)
      -- not present as keys, never plotted as zero.

  families/graphs/tree/results/q_sweep/q{q}_n{n}_mixed_spectral_site0.json
      `modes[0]['n_minus_1_times_1_minus_lam']`, root site, n=7,15,23 only
      (no n=11,31 runs at q!=2).  `rate_data`'s q=3,4,8 rows.  q=3,n=23's top
      mode is a complex pair there -- the field is `null` in the JSON and is
      skipped, not plotted as zero.

  families/graphs/tree/results/pattern_series.json
      `series['mixed/single_zero']`, n=4..27, field `gap_mu_n` =
      `(n-1)(1-lambda_1)` (ARPACK top mode, Ritz-matched).  `rate_data`'s q=2
      row (mixed and same sector coincide exactly per `scaling_tight.md`, so
      this ONE curve stands for both) and `amplitude_data`'s `mu(n)`.

  families/graphs/tree/results/spectral/spectral_n{n}_mixed_site{v}.json
      `modes[0]['contrib_l1']`, the top ARPACK mode's amplitude contribution
      at the probed site.  `amplitude_data`'s rank-1 markers, n=7,11,15,23
      (root+leaf) and n=24 (leaf only -- no root run stored at n=24).

  families/graphs/tree/mu_series.md
      Hand-transcribed here (not re-parsed): the n=31/63-converged series
      coefficients c2=-2, c3=+2, c4=-2.91 in
          mu(q) = 1 - p - 2p^2 + 2p^3 - 2.91p^4,   p = q/(q^2+1),
      and the four q_sweep.md/mu_series.md "exact" mu(q) values at
      q=2,3,4,8 used as the muq figure's exact points.

  families/graphs/tree/walk_fpp.py
      `modelA_single`, `modelA_union`, `modelB_leaf`, `modelB_root`: the
      walk-FPP first-passage-quantile models, biased birth-death front, no
      fitted amplitude or offset.  Imported directly, evaluated fresh here
      (fast: <3s for every n this file uses, see module docstrings there).
      `build_tree` (via `walk_fpp.leaf_distances`) supplies each site's own
      leaf-distance list, so `modelA_single`/`modelB_leaf` are evaluated at
      the TRUE reported argmax site on every n, including the incomplete
      n=32,33 rows -- not the naive "leaf = n-1" assumption, which is wrong
      whenever the argmax site is a shallower leaf (see `rate`/`addstrong`
      table below: argmax_site is 15, not 30, at n=31).
"""
import os
import json
import math
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TREE = f'{ROOT}/families/graphs/tree'
if TREE not in sys.path:
    sys.path.insert(0, TREE)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
import walk_fpp as W                                             # noqa: E402

QS = (2, 3, 4, 8)
NS_QSWEEP = (7, 11, 15, 23, 31)
NS_SPECTRAL_SITE0 = (7, 15, 23)

#: mu_series.md route 3 (n=31,63 wall-count truncation, agreeing to 4 sig
#: figs -- "n-convergence saturated by n=31").  NOT fitted to any curve
#: plotted here; an independent small-p expansion.
SERIES_COEFFS = dict(c2=-2.0, c3=2.0, c4=-2.91)

#: q_sweep.md / mu_series.md's n=31/63-converged best estimate of
#: mu(q) = lim_n (n-1)(1-lambda_1).  Hand-transcribed (documented here, not
#: re-derived); finite-n values (`rate_data`) approach these from below.
MU_EXACT = {2: 0.33777405, 3: 0.55230701, 4: 0.67173073, 8: 0.84970774}  # TTN-DMRG n=255 (tree/ttn_dmrg_tight.md)


def p_of_q(q):
    return q / (q * q + 1.0)


def mu_series(p, order=4):
    """1 - p - 2p^2 [+ 2p^3 [- 2.91p^4]], `order` in (2, 3, 4)."""
    s = 1.0 - p - 2.0 * p ** 2
    if order >= 3:
        s += SERIES_COEFFS['c3'] * p ** 3
    if order >= 4:
        s += SERIES_COEFFS['c4'] * p ** 4
    return s


def path_rate(p):
    return 1.0 - 2.0 * p


def cycle_rate(p):
    return 2.0 * (1.0 - 2.0 * p)


# ------------------------------------------------------------------ loaders
def _load(fname):
    return json.load(open(f'{TREE}/{fname}'))


_SHAPE = None
_PATTERN = None


def _shape_lumped():
    global _SHAPE
    if _SHAPE is None:
        _SHAPE = _load('results/shape_lumped_merged.json')['rows']
    return _SHAPE


def _pattern_series():
    global _PATTERN
    if _PATTERN is None:
        _PATTERN = _load('results/pattern_series.json')
    return _PATTERN


def _qsweep(q, n, kind):
    """kind in ('mixed_leaf', 'mixed_root', 'same_allzero',
    'mixed_spectral_site0')."""
    try:
        return _load(f'results/q_sweep/q{q}_n{n}_{kind}.json')
    except FileNotFoundError:
        return None


def _spectral(n, sector, site):
    try:
        return _load(f'results/spectral/spectral_n{n}_{sector}_site{site}.json')
    except FileNotFoundError:
        return None


# --------------------------------------------- weekend runs (exact float64, q=2)
# families/graphs/tree/results/weekend/*.json, read directly (not via the
# merge.py output file).  task 'strong': one row per (n, sector, probe site
# orbit); complete when every site orbit is present.  task 'allzero': the
# all-zero row, same sector.  task 'relstrong': a single site orbit (the
# additive argmax), so CONDITIONAL on that orbit also being the relative
# argmax.
_WEEKEND = None


def _weekend():
    global _WEEKEND
    if _WEEKEND is None:
        import glob
        _WEEKEND = [json.load(open(f))
                    for f in sorted(glob.glob(f'{TREE}/results/weekend/*.json'))]
    return _WEEKEND


def weekend_strong(sector='mixed'):
    """{n: (T_reach_max, argmax_site)} for n whose site-orbit sweep is
    COMPLETE (n_done == number of site orbits, float64).  Orbit count from
    `run_shape.site_orbits`; max over the per-orbit rows."""
    from families.graphs.tree import run_shape as R
    by = {}
    for r in _weekend():
        if r.get('task') == 'strong' and r['sector'] == sector:
            by.setdefault(r['n'], []).append(r)
    out = {}
    for n, L in by.items():
        if len({r['marked'] for r in L}) == len(R.site_orbits(n)):
            b = max(L, key=lambda r: r['T_reach_0_001'])
            out[n] = (b['T_reach_0_001'], b['marked'])
    return out


def weekend_allzero(notion):
    """{n: T(1e-3)} for the all-zero row, same sector, exact float64."""
    return {r['n']: r['crossing'][notion]['0.001']
            for r in _weekend() if r.get('task') == 'allzero'}


def weekend_relstrong():
    """{n: (T(1e-3), site)}: relative_strong at ONE site orbit (the additive
    argmax), n=24..33.  Conditional on that orbit being the relative argmax."""
    return {r['n']: (r['crossing']['relative_strong_orbit_max']['0.001'], r['marked'])
            for r in _weekend() if r.get('task') == 'relstrong'}


# ============================================================ 1. rate (mu(n,q))
def rate_data(qs=QS):
    """(n-1)(1-lambda_1) vs n, per q.  q=2: `pattern_series.json`
    `mixed/single_zero` (mixed and same sectors coincide exactly, so this one
    curve stands for both -- see module docstring).  q=3,4,8: q_sweep
    spectral-site0 top mode, n=7,15,23 only.

    Returns {q: (n_array, mu_array)}.
    """
    out = {}
    rows2 = _pattern_series()['series']['mixed/single_zero']
    n2 = np.array([r['n'] for r in rows2], float)
    g2 = np.array([r['gap_mu_n'] for r in rows2], float)
    out[2] = (n2, g2)
    for q in qs:
        if q == 2:
            continue
        ns, gs = [], []
        for n in NS_SPECTRAL_SITE0:
            d = _qsweep(q, n, 'mixed_spectral_site0')
            if d is None:
                continue
            g = d['modes'][0].get('n_minus_1_times_1_minus_lam')
            if g is None:      # complex top-mode pair at this (q,n); no real gap
                continue
            ns.append(n); gs.append(g)
        if ns:
            out[q] = (np.array(ns, float), np.array(gs, float))
    return out


def rate_form(q):
    """The series-limit horizontal line, `mu(q)` from the full p^4 series."""
    return mu_series(p_of_q(q), order=4)


# ==================================================== 2. additive strong T_reach
def addstrong_data(sector='mixed'):
    """`T_reach_max_over_single_zero_sites` (argmax over probe site) vs n,
    `shape_lumped_merged.json`, n=4..33.  n=32,33 (`dtype=='float32'`,
    `complete==False`) are split out as `open` -- a partial site-orbit sweep,
    not a fully-verified argmax.

    Also returns `argmax_site` per n, so the model can be evaluated at the
    TRUE reported argmax rather than assuming the deepest leaf (n-1) -- the
    two differ at several n, e.g. n=31: argmax_site=15, not 30.

    Returns dict(n_full, T_full, n_open, T_open, argmax_site: {n: site}).
    """
    rows = [r for r in _shape_lumped() if r['sector'] == sector]
    full = sorted((r['n'], r['T_reach_max_over_single_zero_sites'])
                  for r in rows if r['complete'])
    part = sorted((r['n'], r['T_reach_max_over_single_zero_sites'])
                  for r in rows if not r['complete'])
    argmax_site = {r['n']: r['argmax_site'] for r in rows}
    if sector in ('mixed', 'same'):
        # weekend float64 complete sweeps (n=32..34) replace the float32
        # partial n=32,33 rows and extend to n=34
        wk = weekend_strong(sector)
        part = [p for p in part if p[0] not in wk]
        full = sorted([f for f in full if f[0] not in wk] +
                      [(n, v[0]) for n, v in wk.items()])
        for n, v in wk.items():
            argmax_site[n] = v[1]
    nf, Tf = (np.array(x, float) for x in zip(*full)) if full else (np.array([]),) * 2
    no, To = (np.array(x, float) for x in zip(*part)) if part else (np.array([]),) * 2
    return dict(n_full=nf, T_full=Tf, n_open=no, T_open=To,
                argmax_site=argmax_site,
                src='families/graphs/tree/results/shape_lumped_merged.json:rows '
                    "(sector='mixed', field T_reach_max_over_single_zero_sites; "
                    'n=32,33 float32/incomplete -> open)')


def addstrong_form_A(n, argmax_site, q=2, eps=1e-3):
    """walk_fpp.modelA_single at the TRUE argmax site (its own leaf-distance
    list), not the naive v=n-1 assumption.  `modelA_single` returns its
    quantile in per-site (`T/(n-1)`) units (checked against the exact
    `T_reach/(n-1)` values directly, matching to <1%) -- multiply by `n-1`
    for the raw-layers `T_reach` this row plots."""
    n = int(n)
    return W.modelA_single(q, n, int(argmax_site), eps=eps) * (n - 1)


def addstrong_form_B(n, argmax_site, q=2, eps=1e-3):
    """walk_fpp.modelB_leaf, same true-argmax-site probe, for comparison.
    Same per-site-to-raw-layers scaling as `addstrong_form_A`."""
    n = int(n)
    return W.modelB_leaf(q, n, int(argmax_site), eps=eps) * (n - 1)


# =========================================================== 3. q-dependence
def qdep_data(qs=QS, ns=NS_QSWEEP):
    """T_reach(1e-3)/(n-1) vs n, deepest-leaf probe (v=n-1), per q.
    `q_sweep/q{q}_n{n}_mixed_leaf.json`.  q=3,4 at n=31 timed out upstream
    (590s cap) and are absent from the source -- not plotted as zero.

    Returns {q: (n_array, T_over_nm1_array)}.
    """
    out = {}
    for q in qs:
        ns_have, vals = [], []
        for n in ns:
            d = _qsweep(q, n, 'mixed_leaf')
            if d is None:
                continue
            T3 = d.get('T_reach_0_001')
            if T3 is None:
                continue
            ns_have.append(n); vals.append(T3 / (n - 1))
        if ns_have:
            out[q] = (np.array(ns_have, float), np.array(vals, float))
    return out


def qdep_form(n, q, eps=1e-3):
    """walk_fpp.modelA_single at the deepest-leaf probe (v=n-1) -- the
    naive single-far-leaf model this row uses.  `modelA_single` already
    returns its quantile in per-site (`T/(n-1)`) units -- checked directly
    against the exact `T_reach/(n-1)` column here, no rescaling needed (see
    `addstrong_form_A`'s docstring for the same model's OTHER unit, raw
    layers, used on that row)."""
    n = int(n)
    return W.modelA_single(q, n, n - 1, eps=eps)


# =========================================================== 4. mu(q) series
def muq_exact():
    """The four converged mu(q) values, q=2,3,4,8 (module docstring)."""
    qs = np.array(sorted(MU_EXACT), float)
    mus = np.array([MU_EXACT[int(q)] for q in qs], float)
    return qs, mus


# ============================================================= 5. amplitude
def amplitude_data(q=2):
    """ln(A_eff) = mu(n) T(n)/(n-1) - ln(1e3), q=2, root and argmax-leaf
    probes, plus the EXACT rank-1 amplitude ln(A1) at the same (n, site),
    from `reference/amplitude.json` (`mn_exact_tight.md`/`amp_reconcile_tight.md`
    -- exact enumeration n<=15, converged lumped Lanczos n=23,24,31; NOT the
    old `spectral.py` `contrib_l1`, whose Ritz vectors are unconverged near
    the clustered top of the spectrum). Also returns the q=3 leaf exact ln(A1)
    points (n=7,15,31) for cross-q comparison.

    mu(n): `pattern_series.json` mixed/single_zero `gap_mu_n`, n=4..27.
    T(n): `shape_lumped_merged.json` mixed rows -- leaf =
    `T_reach_max_over_single_zero_sites` (the argmax probe, same field
    `addstrong_data` uses), root = `per_site[role=='root']['T_reach_0_001']`.
    Only n present in BOTH pattern_series and shape_lumped_merged are used
    (n=4..27, the pattern_series ceiling).
    """
    rows = [r for r in _shape_lumped() if r['sector'] == 'mixed']
    by_n = {r['n']: r for r in rows}
    mu_of_n = {r['n']: r['gap_mu_n']
               for r in _pattern_series()['series']['mixed/single_zero']}

    ns = np.array(sorted(n for n in mu_of_n if n in by_n), float)
    leaf_T = np.array([by_n[n]['T_reach_max_over_single_zero_sites'] for n in ns])
    root_T = np.array([[p['T_reach_0_001'] for p in by_n[n]['per_site']
                        if p['role'] == 'root'][0] for n in ns])
    mu = np.array([mu_of_n[n] for n in ns])

    ln1000 = math.log(1000.0)
    lnA_leaf = mu * leaf_T / (ns - 1) - ln1000
    lnA_root = mu * root_T / (ns - 1) - ln1000

    amp = json.load(open(f'{TREE}/reference/amplitude.json'))
    rank1_root_n, rank1_root_ln = [], []
    rank1_leaf_n, rank1_leaf_ln = [], []
    q3_leaf_n, q3_leaf_ln = [], []
    for r in amp['rows']:
        if r['q'] == q:
            if r.get('ln_A1_root') is not None:
                rank1_root_n.append(r['n']); rank1_root_ln.append(r['ln_A1_root'])
            if r.get('ln_A1_leaf') is not None:
                rank1_leaf_n.append(r['n']); rank1_leaf_ln.append(r['ln_A1_leaf'])
        if r['q'] == 3 and r.get('ln_A1_leaf') is not None:
            q3_leaf_n.append(r['n']); q3_leaf_ln.append(r['ln_A1_leaf'])

    return dict(
        n=ns, lnA_root=lnA_root, lnA_leaf=lnA_leaf,
        rank1_root_n=np.array(rank1_root_n, float),
        rank1_root_ln=np.array(rank1_root_ln, float),
        rank1_leaf_n=np.array(rank1_leaf_n, float),
        rank1_leaf_ln=np.array(rank1_leaf_ln, float),
        q3_leaf_n=np.array(q3_leaf_n, float),
        q3_leaf_ln=np.array(q3_leaf_ln, float),
        src='families/graphs/tree/results/{shape_lumped_merged,pattern_series}.json'
            ' (exact T, mu(n)); reference/amplitude.json (exact rank-1 ln A1)')


# ======================================= 6. notions.json (antidepth/addweak/relstrong)
#
# `reference/notions.json` (built by `reference_emit.py:emit_notions`) is the
# single source for all three: `crossings` (T(eps) per (q,n) per notion,
# dense route n<=10/8 + lumped-extra route n>=11, `derived` (rank-1 and
# effective amplitudes at the largest n per q), copied verbatim from upstream
# JSON/log, nothing re-derived except the arithmetic explicitly marked
# "derived" there (f1(0)^2, f1(0)*E|f1|, A_eff=eps*lam1^-T).

_NOTIONS = None
_MU_REF = None


def _notions():
    global _NOTIONS
    if _NOTIONS is None:
        _NOTIONS = _load('reference/notions.json')
    return _NOTIONS


def mu_ref(q):
    """mu(q), reference/mu_series.json's exact_large_n_mu (TTN-DMRG large-n
    limit); tree_series.MU_EXACT above carries the same values."""
    global _MU_REF
    if _MU_REF is None:
        d = _load('reference/mu_series.json')
        _MU_REF = {r['q']: r['mu'] for r in d['exact_large_n_mu']}
    return _MU_REF[q]


def notions_series(notion, qs=(2, 3, 4)):
    """T(1e-3) vs n, per q, for one notion key in notions.json's `crossings`
    rows. Returns {q: (n_array, T_array)}, n ascending."""
    out = {}
    for q in qs:
        ns, Ts = [], []
        for r in _notions()['crossings']:
            if r['q'] != q:
                continue
            v = r.get(notion)
            if not v or v.get('0.001') is None:
                continue
            ns.append(r['n']); Ts.append(v['0.001'])
        if q == 2:
            if notion == 'additive_strong':
                wk = {n: v[0] for n, v in weekend_strong('mixed').items()}
            elif notion in ('anticoncentration', 'relative_weak', 'additive_weak'):
                wk = weekend_allzero(notion)
            else:
                wk = {}
            for n, T in wk.items():       # weekend exact float64 supersedes
                if n in ns:
                    Ts[ns.index(n)] = T
                else:
                    ns.append(n); Ts.append(T)
        if ns:
            order = np.argsort(ns)
            out[q] = (np.array(ns, float)[order], np.array(Ts, float)[order])
    return out


def notions_amp_at_max_n(field, qs=(2, 3, 4)):
    """The `derived` row's `field` (either 'rank1_anti_amp'/'rank1_add_amp'
    or an `A_eff` notion key) at the LARGEST n available per q -- the single
    fixed amplitude the form lines below use (no per-n interpolation, no
    fitting). Returns {q: (n_used, value)}."""
    by_q = {}
    for r in _notions()['derived']:
        if r['q'] in qs:
            by_q.setdefault(r['q'], []).append(r)
    out = {}
    for q, rs in by_q.items():
        r = max(rs, key=lambda r: r['n'])
        val = r[field] if field in ('rank1_anti_amp', 'rank1_add_amp') else r['A_eff'].get(field)
        if val is not None:
            out[q] = (r['n'], val)
    return out


def antidepth_form(n, q, kind, eps=1e-3):
    """`(n-1)/mu(q) * ln(C/eps)`. `kind='rank1'`: C = f1(0)^2 at the largest
    n per q (`rank1_anti_amp`). `kind='band'`: C = the measured effective
    amplitude `A_eff['anticoncentration']` at that same largest n."""
    mu = mu_ref(q)
    field = 'rank1_anti_amp' if kind == 'rank1' else 'anticoncentration'
    _, C = notions_amp_at_max_n(field, (q,))[q]
    return (n - 1) / mu * math.log(C / eps)


def addweak_form(n, q, eps=1e-3):
    """`(n-1)/mu(q) * ln(C/eps)`, C = f1(0)*E|f1| at the largest n per q
    (`rank1_add_amp`)."""
    mu = mu_ref(q)
    _, C = notions_amp_at_max_n('rank1_add_amp', (q,))[q]
    return (n - 1) / mu * math.log(C / eps)


def relstrong_form_c(q=2, eps=1e-3, n_match=24):
    """The additive constant `c` in `relstrong_form` s.t. the form matches
    the exact `relative_strong` T(1e-3) at n=n_match exactly (solved, not
    fitted in a least-squares sense -- one point pins one parameter)."""
    mu = mu_ref(q)
    n, T = notions_series('relative_strong', (q,))[q]
    idx = int(np.where(n == n_match)[0][0])
    T_match = T[idx]
    return T_match * mu / (n_match - 1) - math.log(1.0 / eps) - n_match * math.log(2.0)


def relstrong_form(n, q=2, eps=1e-3, c=None):
    """`(n-1)/mu(q) * [ln(1/eps) + n*ln2 + c]`."""
    mu = mu_ref(q)
    if c is None:
        c = relstrong_form_c(q, eps)
    return (n - 1) / mu * (math.log(1.0 / eps) + n * math.log(2.0) + c)


ALL = dict(rate=rate_data, addstrong=addstrong_data, qdep=qdep_data,
           muq=muq_exact, amplitude=amplitude_data)
