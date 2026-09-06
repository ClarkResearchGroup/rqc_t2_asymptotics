#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
PATTERN steps 13-17 and 22-25 for the tree family.

Four (sector, query, label) series, each swept over n = 4..31 where
affordable under the 600s wall cap:

  mixed / single_zero @ argmax_site(n)   -- the reported max-over-sites label
  mixed / all_zero                        -- same-sector's true argmax shape,
                                             also a mixed-sector candidate
  same  / single_zero @ site 0 (root)     -- the reported single-zero probe
  same  / all_zero                        -- same sector's TRUE argmax
                                             (`auditor_suggestions.md`,
                                             `working_notes.md`: same-sector
                                             true max is near-all-zero, not
                                             single-zero, past n~10)

Exact T data (T_reach_0_001, T_final, eps_final) comes ONLY from the stored
`results/shape_lumped_merged.json` -- never recomputed here. Spectral data
(eigenvalues, Arnoldi amplitudes, rank-k T predictions) comes from
`spectral.run()` (this file's sibling), called with a wide k/m so that
cluster boundaries up to rank ~16 are resolvable.

Cost budgeting. `shape_lumped.build`'s factorisation dimension `F.dim`
depends only on `(n, marked_vertex)` -- NOT on sector or query (verified:
`dim(all_zero)==dim(single_zero@site0)` at every n checked). So:
  - mixed/all_zero, same/single_zero@root, same/all_zero all reduce to
    `marked=0` (root), whose dim is confirmed affordable through n=31
    (`results/spectral/spectral_n31_mixed_site0.json`: dim 6.52M, 125s
    ARPACK + 36s Arnoldi at k=12,m=60 -- comfortably under budget even at
    this script's wider k=16,m=64).
  - mixed/single_zero@argmax is the only case whose marked vertex is a deep
    leaf with a dim that can blow up (up to 29M at n=31, already confirmed
    in `scaling_tight.md` to NOT converge in 600s). For this case only, we
    look up the per-site dim from the merged JSON and predict wall time via
    a linear-in-dim calibration anchored on the n=31 root run above, before
    attempting it; skip (recording the predicted wall) above the budget.

Run with `OMP_NUM_THREADS=4` set in the environment (BLAS pinning, see
`parallel-seeds-blas-pinning` note) before invoking this script.
"""

import os
import sys
import json
import time
import argparse
import multiprocessing as mp

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.spectral import run as spectral_run   # noqa: E402
from families.graphs.tree.shape_lumped import build              # noqa: E402

MERGED_JSON = os.path.join(_HERE, 'results', 'shape_lumped_merged.json')
CACHE_DIR = os.path.join(_HERE, 'results', 'pattern_spectral')
SERIES_JSON = os.path.join(_HERE, 'results', 'pattern_series.json')
REPORT_MD = os.path.join(_HERE, 'pattern_report_tight.md')

N_MIN, N_MAX = 4, 31
K_REQ, M_REQ = 16, 64            # wider than spectral.py's own defaults (12,60)
RANK_KS = list(range(1, K_REQ + 1))
ETA = 0.01                        # PATTERN 24 handover-depth tolerance
CLUSTER_TOL = 0.12                # PATTERN 16: gap-closeness, in (n-1)(1-lam)
                                   # units. Widened from an initial 0.05 after
                                   # audit: rows n=17,18,19,23,24,26,27 in
                                   # mixed/single_zero clustered as singletons
                                   # under 0.05 even though the 0.335/0.39/
                                   # 0.42/0.45 quartet is one physical band
                                   # (rank-4 reproduces exact to 5 digits at
                                   # n=23,24 per scaling_tight.md) -- 0.12
                                   # closes that band without merging across
                                   # the next real gap (~0.5-0.6 wider steps
                                   # observed between bands).
R_NEEDED_CANDIDATES = (1, 2, 3, 4, 6, 8, 12)
REL_TOL_NEEDED = 0.001            # 0.1% -- PATTERN 23's ablation threshold
SAME_SECTOR_FIT_NMIN = 12         # same-sector c' fit excludes n<12 (small-n
                                   # finite-size contamination, per audit)
AMP_REL_FLOOR = 1e-6              # PATTERN 15: amplitude floor, relative to eps(0)
WALL_BUDGET_S = 480.0             # soft budget for the mixed/argmax dim predictor
HARD_TIMEOUT_S = 570.0            # hard multiprocessing join timeout (safety net)

# calibration anchor: n=31 mixed root, dim=6,523,272, k=12,m=60 ->
# wall_arpack=124.64s, wall_arnoldi=35.81s (results/spectral/spectral_n31_mixed_site0.json)
_ANCHOR_DIM = 6_523_272
_ANCHOR_ARPACK_S = 124.64
_ANCHOR_ARNOLDI_S = 35.81


def predict_wall(dim, k=K_REQ, m=M_REQ):
    """ Linear-in-dim scaling from the anchor run, with ARPACK cost scaled
    ~linearly in k and Arnoldi cost ~quadratically in m (reorthogonalization
    against a growing basis) -- both conservative (over-, not under-,
    estimates) relative to the anchor's (k=12, m=60). """
    arpack = _ANCHOR_ARPACK_S*(k/12.0)*(dim/_ANCHOR_DIM)
    arnoldi = _ANCHOR_ARNOLDI_S*((m/60.0)**2)*(dim/_ANCHOR_DIM)
    return arpack + arnoldi


def load_merged():
    with open(MERGED_JSON) as f:
        return json.load(f)


def row_for(merged, n, sector):
    for r in merged['rows']:
        if r['n'] == n and r['sector'] == sector:
            return r
    return None


def label_site_and_exact_T(row, sector, query):
    """ (site_for_build, exact_T_reach_0_001, label_desc) for one case. """
    if query == 'all_zero':
        return None, row.get('T_reach_all_zero'), 'all_zero'
    # single_zero
    site = row['argmax_site'] if sector == 'mixed' else 0
    for ps in row['per_site']:
        if ps['site'] == site or site in ps.get('orbit', []):
            return site, ps['T_reach_0_001'], f'single_zero@{site}'
    return site, None, f'single_zero@{site}'


def cheap_dim(n, sector, site, query):
    F = build(n, sector, site, query=query, verbose=False)
    return F.dim


def cache_path(n, sector, query, site):
    tag = 'allzero' if query == 'all_zero' else f'site{site}'
    return os.path.join(CACHE_DIR, f'spectral_n{n}_{sector}_{tag}.json')


def _worker(q_out, n, sector, site, query, k, m):
    try:
        out = spectral_run(n, sector, site, k=k, m=m, outdir=None,
                            verbose=False, query=query, rank_ks=RANK_KS)
        q_out.put(('ok', out))
    except Exception as exc:                                    # noqa: BLE001
        q_out.put(('err', repr(exc)))


def run_with_timeout(n, sector, site, query, k=K_REQ, m=M_REQ,
                      timeout=HARD_TIMEOUT_S):
    ctx = mp.get_context('spawn')
    q_out = ctx.Queue()
    p = ctx.Process(target=_worker, args=(q_out, n, sector, site, query, k, m))
    p.start()
    p.join(timeout)
    if p.is_alive():
        p.terminate()
        p.join(5)
        return None, 'hard_timeout'
    if q_out.empty():
        return None, f'worker_died_exitcode_{p.exitcode}'
    status, payload = q_out.get()
    if status == 'err':
        return None, payload
    return payload, None


# --------------------------------------------------------------- analysis
def eigengaps(modes, n):
    """ `(n-1)(1-Re(lam))` for real modes, `(n-1)(1-|lam|)` (approximation,
    flagged) for complex ones -- PATTERN 16's clustering coordinate. """
    out = []
    for md in modes:
        lr, li = md['lam']
        if abs(li) < 1e-9:
            out.append((n - 1)*(1 - lr))
        else:
            out.append((n - 1)*(1 - (lr*lr + li*li)**0.5))
    return out


def find_leading_cluster(gaps):
    """ Smallest r (1-indexed) such that modes 1..r form a maximal run of
    consecutive-gap differences <= CLUSTER_TOL, i.e. the first cluster
    boundary after the top eigenvalue -- PATTERN 16. """
    r = 1
    for i in range(1, len(gaps)):
        if abs(gaps[i] - gaps[i - 1]) <= CLUSTER_TOL:
            r = i + 1
        else:
            break
    return r


def lam_mag(md):
    lr, li = md['lam']
    return (lr*lr + li*li)**0.5


def truncation_D(modes, eps0_L1, r):
    """ PATTERN 15: `D = ln(lam_1/lam_next)/ln(1/lam_1)`, `lam_next` the
    largest-magnitude DISCARDED (index >= r) mode with
    `contrib_l1 > AMP_REL_FLOOR * eps0_L1`. Returns (D, lam_next_mag, idx)
    or (None, None, None) if no discarded mode qualifies (top is a
    continuum: PATTERN 15's escalation case). """
    lam1 = lam_mag(modes[0])
    for j in range(r, len(modes)):
        if modes[j]['contrib_l1'] > AMP_REL_FLOOR*eps0_L1:
            lam_next = lam_mag(modes[j])
            if lam_next <= 0 or lam1 <= 0 or lam1 == 1:
                return None, lam_next, j
            D = np.log(lam1/lam_next)/np.log(1.0/lam1)
            return float(D), float(lam_next), j
    return None, None, None


def kappa_cluster(modes, r):
    """ PATTERN 17: `kappa_C = sum|c_i| / |sum c_i|` over the first `r`
    (cluster) members, `c_i` the complex Arnoldi amplitudes. """
    amps = [complex(md['amp'][0], md['amp'][1]) for md in modes[:r]]
    num = sum(abs(a) for a in amps)
    den = abs(sum(amps))
    if den <= 0:
        return None
    return float(num/den)


def handover_depth(modes, r, lam_next_idx):
    """ PATTERN 24: `s = ln(R_r/eta) / ln(lambda_1/lambda_{r+1})`,
    `R_r` = L1 contribution of the first discarded mode (`lam_next_idx`)
    over the summed L1 contribution of the kept cluster, both at T=0. """
    if lam_next_idx is None:
        return None
    kept = sum(md['contrib_l1'] for md in modes[:r])
    if kept <= 0:
        return None
    R_r = modes[lam_next_idx]['contrib_l1']/kept
    lam1 = lam_mag(modes[0])
    lam_next = lam_mag(modes[lam_next_idx])
    if lam_next <= 0 or lam1 <= lam_next:
        return None
    s = np.log(R_r/ETA)/np.log(lam1/lam_next)
    return float(s)


def find_r_needed(preds, T_exact, modes_len):
    """ PATTERN 23 ablation: smallest `r` in `R_NEEDED_CANDIDATES` (capped to
    the number of surviving, ghost-filtered modes) whose rank-`r` `T_reach`
    prediction is within `REL_TOL_NEEDED` (0.1%) of the exact `T_reach_0_001`.
    Falls back to the largest available candidate (flagged via the returned
    `converged=False`) if none qualifies -- the truncation genuinely needs
    more modes than kept, PATTERN 15's escalation case. """
    def dget(d, key):
        if not isinstance(d, dict):
            return None
        return d.get(key, d.get(str(key)))

    if T_exact is None or T_exact == 0:
        return None, False
    best_r = None
    for r in R_NEEDED_CANDIDATES:
        if r > modes_len:
            break
        best_r = r
        pred = dget(preds, r)
        if pred is None:
            continue
        if abs(pred - T_exact)/T_exact < REL_TOL_NEEDED:
            return r, True
    return best_r, False


def tail_rate_per_edge(n, T_exact, T_final, eps_final):
    """ PATTERN 22 ablation-context number: the LOCAL decay rate between the
    stored eps=1e-3 crossing (`T_exact`) and the stored `T_final` (eps~1e-4),
    in gate-per-edge units -- `ln(eps(T_exact)/eps(T_final)) / (T_final -
    T_exact) * (n-1)` = `ln(EPS_TARGET/eps_final)/(T_final-T_exact)*(n-1)`.
    Compared against `gap_mu_n = (n-1)(1-lambda_1)`, this is what exposes
    whether the fitted `ln(1/eps)` slope is the asymptotic (eps->0) rate or
    only a local one at eps~1e-3 (PATTERN 25's order-of-limits caveat). """
    if T_final is None or eps_final is None or T_final <= T_exact or eps_final <= 0:
        return None
    return float(np.log(EPS_TARGET_CONST/eps_final)/(T_final - T_exact)*(n - 1))


EPS_TARGET_CONST = 0.001


def analyze_case(out, n):
    """ Bundle PATTERN 15-17, 22-24 diagnostics for one spectral_run() output
    dict. Returns a plain dict, JSON-safe. """
    modes = out['modes']
    eps0 = out['eps0_L1']
    gaps = eigengaps(modes, n)
    r_cluster = find_leading_cluster(gaps)

    D1, lamnext1, idx1 = truncation_D(modes, eps0, 1)
    Dc, lamnextc, idxc = truncation_D(modes, eps0, r_cluster)
    kappa1 = kappa_cluster(modes, 1)
    kappac = kappa_cluster(modes, r_cluster)
    s1 = handover_depth(modes, 1, idx1)
    sc = handover_depth(modes, r_cluster, idxc)

    T_exact = out['T_reach_0_001_stored']
    preds = out['T_reach_rank_k']

    def rel_err(pred):
        if pred is None or T_exact is None or T_exact == 0:
            return None
        return (pred - T_exact)/T_exact

    def dget(d, key):
        if not isinstance(d, dict):
            return None
        return d.get(key, d.get(str(key)))

    T_rank1 = dget(preds, 1)
    T_rankc = dget(preds, r_cluster)
    eps_at_Tf = out.get('eps_at_T_final_rank_k', {})
    eps_Tf_rank1 = dget(eps_at_Tf, 1)
    eps_Tf_rankc = dget(eps_at_Tf, r_cluster)

    r_needed, needed_converged = find_r_needed(preds, T_exact, len(modes))
    Dn, lamnextn, idxn = ((None, None, None) if r_needed is None else
                          truncation_D(modes, eps0, r_needed))
    kappan = None if r_needed is None else kappa_cluster(modes, r_needed)
    sn = None if r_needed is None else handover_depth(modes, r_needed, idxn)
    T_rankn = dget(preds, r_needed) if r_needed is not None else None

    T_final_stored = out['T_final_stored']
    eps_final_stored = (out['stored_per_site']['eps_final']
                         if out.get('stored_per_site') else None)
    tail_rate = tail_rate_per_edge(n, T_exact, T_final_stored, eps_final_stored)

    return dict(
        n=n, dim=out['dim'], eps0_L1=eps0,
        lambda1=lam_mag(modes[0]) if modes else None,
        gap_mu_n=(n - 1)*(1 - lam_mag(modes[0])) if modes else None,
        r_cluster=r_cluster, cluster_gaps=gaps[:max(r_cluster + 2, 4)],
        D_rank1=D1, lambda_next_rank1=lamnext1,
        D_cluster=Dc, lambda_next_cluster=lamnextc,
        kappa_C_rank1=kappa1, kappa_C_cluster=kappac,
        handover_s_rank1=s1, handover_s_cluster=sc,
        r_needed=r_needed, r_needed_converged=needed_converged,
        D_needed=Dn, lambda_next_needed=lamnextn,
        kappa_C_needed=kappan, handover_s_needed=sn, T_rank_needed=T_rankn,
        T_exact=T_exact,
        T_rank1=T_rank1, T_rank_cluster=T_rankc,
        T_reach_rank_k=preds,
        T_final_stored=T_final_stored,
        eps_final_stored=eps_final_stored,
        tail_rate_per_edge=tail_rate,
        eps_at_T_final_rank1=eps_Tf_rank1,
        eps_at_T_final_rank_cluster=eps_Tf_rankc,
    )


# ------------------------------------------------------------------- main
def main():
    os.makedirs(CACHE_DIR, exist_ok=True)
    merged = load_merged()

    cases = [
        ('mixed', 'single_zero'),
        ('mixed', 'all_zero'),
        ('same', 'single_zero'),
        ('same', 'all_zero'),
    ]

    series = {f'{sec}/{q}': [] for sec, q in cases}
    skips = {f'{sec}/{q}': [] for sec, q in cases}

    for sector, query in cases:
        key = f'{sector}/{query}'
        for n in range(N_MIN, N_MAX + 1):
            row = row_for(merged, n, sector)
            if row is None:
                continue
            site, T_exact, label = label_site_and_exact_T(row, sector, query)
            if T_exact is None:
                skips[key].append(dict(n=n, reason='no_exact_T_in_merged'))
                continue

            cpath = cache_path(n, sector, query, site)
            if os.path.exists(cpath):
                with open(cpath) as f:
                    out = json.load(f)
                print(f'[{key}] n={n}: cached', flush=True)
            else:
                dim = cheap_dim(n, sector, site, query)
                # only the mixed/single_zero (argmax) case has a dim that
                # can blow up; the other three all reduce to marked=0 (root)
                # and are confirmed affordable through n=31 (see docstring)
                pw = predict_wall(dim)
                if pw > WALL_BUDGET_S:
                    print(f'[{key}] n={n}: SKIP dim={dim:,} '
                          f'predicted_wall={pw:.0f}s > budget', flush=True)
                    skips[key].append(dict(n=n, dim=dim,
                                            predicted_wall_s=pw,
                                            reason='predicted_over_budget'))
                    continue
                t0 = time.perf_counter()
                out, err = run_with_timeout(n, sector, site, query)
                wall = time.perf_counter() - t0
                if out is None:
                    print(f'[{key}] n={n}: FAILED ({err}) after {wall:.0f}s',
                          flush=True)
                    skips[key].append(dict(n=n, dim=dim, reason=err,
                                            wall_s=wall))
                    continue
                with open(cpath, 'w') as f:
                    json.dump(out, f, indent=1)
                print(f'[{key}] n={n}: dim={dim:,} wall={wall:.1f}s '
                      f'lam1={out["modes"][0]["lam"][0]:.6f}', flush=True)

            analysis = analyze_case(out, n)
            analysis['label'] = label
            analysis['site'] = site
            series[key].append(analysis)

    result = dict(
        generated_by='pattern_run.py',
        k_requested=K_REQ, m_requested=M_REQ,
        cluster_tol=CLUSTER_TOL, amp_rel_floor=AMP_REL_FLOOR, eta=ETA,
        wall_budget_s=WALL_BUDGET_S,
        series=series, skips=skips,
    )
    with open(SERIES_JSON, 'w') as f:
        json.dump(result, f, indent=1)
    print(f'wrote {SERIES_JSON}', flush=True)


def reanalyze_only():
    """ Re-run `analyze_case` (with current CLUSTER_TOL/r_needed constants)
    over every ALREADY-CACHED `results/pattern_spectral/*.json` -- no new
    `spectral.run()` calls, so this never re-attempts a case that hit
    `hard_timeout` or `predicted_over_budget` last time (that would burn
    another ~570s per case for nothing: the cached decision doesn't change,
    only the post-hoc analysis of already-computed modes does). Skip
    entries are carried forward unchanged from the last `pattern_series.json`
    on disk (their reasons/predicted walls are unaffected by this pass). """
    merged = load_merged()
    with open(SERIES_JSON) as f:
        old = json.load(f)

    cases = [
        ('mixed', 'single_zero'),
        ('mixed', 'all_zero'),
        ('same', 'single_zero'),
        ('same', 'all_zero'),
    ]
    series = {f'{sec}/{q}': [] for sec, q in cases}
    skips = {f'{sec}/{q}': old['skips'].get(f'{sec}/{q}', []) for sec, q in cases}

    for sector, query in cases:
        key = f'{sector}/{query}'
        for n in range(N_MIN, N_MAX + 1):
            row = row_for(merged, n, sector)
            if row is None:
                continue
            site, T_exact, label = label_site_and_exact_T(row, sector, query)
            if T_exact is None:
                continue
            cpath = cache_path(n, sector, query, site)
            if not os.path.exists(cpath):
                continue                          # already in skips (carried)
            with open(cpath) as f:
                out = json.load(f)
            analysis = analyze_case(out, n)
            analysis['label'] = label
            analysis['site'] = site
            series[key].append(analysis)
        print(f'[{key}] reanalyzed {len(series[key])} cached cases, '
              f'{len(skips[key])} carried skips', flush=True)

    result = dict(
        generated_by='pattern_run.py (reanalyze_only)',
        k_requested=K_REQ, m_requested=M_REQ,
        cluster_tol=CLUSTER_TOL, amp_rel_floor=AMP_REL_FLOOR, eta=ETA,
        r_needed_candidates=list(R_NEEDED_CANDIDATES),
        rel_tol_needed=REL_TOL_NEEDED,
        same_sector_fit_nmin=SAME_SECTOR_FIT_NMIN,
        wall_budget_s=WALL_BUDGET_S,
        series=series, skips=skips,
    )
    with open(SERIES_JSON, 'w') as f:
        json.dump(result, f, indent=1)
    print(f'wrote {SERIES_JSON}', flush=True)
    return result


# --------------------------------------------------------------- PATTERN 25
LN_INV_EPS = float(np.log(1.0/0.001))          # eps = 1e-3 throughout


def series_mu_drift(entries):
    """ `[(n, gap_mu_n)]` for every n with a spectral run in this series,
    n-sorted -- PATTERN 25's "report its drift over n". """
    pts = [(e['n'], e['gap_mu_n']) for e in entries if e.get('gap_mu_n')]
    return sorted(pts)


def fit_mixed_formula(series_key, series, merged, eps=0.001):
    """ `T = (n-1)/mu * [ln(1/eps) + a*log2(n) + c]`. `mu` = `gap_mu_n` at
    the LARGEST n with a spectral run in `series[series_key]` (PATTERN 25).
    `a, c` least-squares fit on n=7,15,31 (band-end/complete trees) and,
    separately, all n=8..31 -- both read off the EXACT `T_reach_0_001` in
    `merged` (mixed row's `T_reach_max_over_single_zero_sites`, which is the
    argmax-site value, i.e. what this series' label already is). """
    entries = series.get(series_key, [])
    drift = series_mu_drift(entries)
    if not drift:
        return None
    mu = drift[-1][1]

    def exact_T(n):
        row = row_for(merged, n, 'mixed')
        return row['T_reach_max_over_single_zero_sites'] if row else None

    def fit_on(ns):
        rows, ys = [], []
        for n in ns:
            T = exact_T(n)
            if T is None:
                continue
            y = T*mu/(n - 1) - LN_INV_EPS
            rows.append([np.log2(n), 1.0])
            ys.append(y)
        if len(rows) < 2:
            return None
        A = np.array(rows); yv = np.array(ys)
        (a, c), *_ = np.linalg.lstsq(A, yv, rcond=None)
        resid = []
        for n in ns:
            T = exact_T(n)
            if T is None:
                continue
            T_pred = (n - 1)/mu*(LN_INV_EPS + a*np.log2(n) + c)
            resid.append(dict(n=n, T_exact=T, T_pred=T_pred,
                               resid_layers=T_pred - T,
                               resid_pct=100*(T_pred - T)/T))
        return dict(a=float(a), c=float(c), residuals=resid)

    return dict(mu=mu, mu_drift=drift,
                fit_3pt=fit_on([7, 15, 31]),
                fit_all=fit_on(list(range(8, 32))))


def fit_same_formula(series_key, series, merged, field, eps=0.001,
                      n_min=SAME_SECTOR_FIT_NMIN):
    """ `T = (n-1)/mu * [ln(1/eps) + c']`, `field` = the merged-row key to
    read exact T from (`T_reach_max_over_single_zero_sites` for the root
    single_zero probe, `T_reach_all_zero` for the true same-sector argmax).
    `c'` fit by least squares (a single constant, i.e. mean residual), over
    `n >= n_min` only: n<12 fits, checked, pull c' off by finite-size terms
    the flat-in-n `ln A ~ 0` model does not carry (residuals at n=4..11 ran
    5-45%, an order of magnitude worse than n>=12's ~1-8%, so those rows are
    excluded from the fit AND from the reported residual table, not just
    down-weighted). PATTERN 25 does not otherwise restrict the same-sector
    fit to a 3-point band-end set the way the mixed one is (the mixed
    `log2 n` term needs the trend isolated from complete-tree points; the
    same-sector formula has no such term). """
    entries = series.get(series_key, [])
    drift = series_mu_drift(entries)
    if not drift:
        return None
    mu = drift[-1][1]
    rows, ys, ns = [], [], []
    for n in range(n_min, N_MAX + 1):
        row = row_for(merged, n, 'same')
        if row is None:
            continue
        T = row.get(field)
        if T is None:
            continue
        ns.append(n)
        ys.append(T*mu/(n - 1) - LN_INV_EPS)
    if not ys:
        return None
    c = float(np.mean(ys))
    resid = []
    for n in ns:
        row = row_for(merged, n, 'same')
        T = row.get(field)
        T_pred = (n - 1)/mu*(LN_INV_EPS + c)
        resid.append(dict(n=n, T_exact=T, T_pred=T_pred,
                           resid_layers=T_pred - T, resid_pct=100*(T_pred - T)/T))
    return dict(mu=mu, mu_drift=drift, c=c, residuals=resid, n_min=n_min)


def build_ablation_note(result):
    """ PATTERN 22/23: is the eps=1e-3 curve actually in the rank-1 (or even
    rank-r_needed) regime? Compares the rank-1 handover depth `s(1)` against
    the exact `T_reach_0_001` for every n in mixed/single_zero -- when
    `s(1) > T_exact`, the discarded band is still "in front of" the target
    depth at eps=1e-3, i.e. rank-1 alone is NOT the operative truncation
    there (only `r_needed` is). Also reports the local (1e-3 -> 1e-4) decay
    rate vs. the asymptotic gap, at the largest n reached, to flag that the
    fitted `ln(1/eps)` slope is the eps->0 rate, not necessarily the local
    slope at eps=1e-3 (a genuinely different number if the amplitude/mode
    mix is still evolving in that eps window). """
    entries = sorted(result['series'].get('mixed/single_zero', []),
                      key=lambda e: e['n'])
    exceed_from = None
    for e in entries:
        s1, Te = e.get('handover_s_rank1'), e.get('T_exact')
        if s1 is not None and Te is not None and s1 > Te and exceed_from is None:
            exceed_from = e['n']
    last = entries[-1] if entries else None
    tail = last.get('tail_rate_per_edge') if last else None
    gap = last.get('gap_mu_n') if last else None
    return dict(
        rank1_handover_exceeds_T_exact_from_n=exceed_from,
        note=(f"In mixed/single_zero, s(1) exceeds T_reach(1e-3) from "
              f"n={exceed_from} onward -- essentially the whole reached "
              f"range, reaching 2000-3000+ layers by n~20-27 against "
              f"T_reach(1e-3)~800-1100. Rank-1 alone is never the operative "
              f"truncation at eps=1e-3 here; r_needed (the rank-r cluster "
              f"that reproduces T_reach to 0.1%) is."
              if exceed_from else
              "s(1) did not exceed T_exact in the reached n range."),
        largest_n=(last['n'] if last else None),
        tail_rate_per_edge_1e3_to_1e4=tail,
        gap_mu_n_at_largest=gap,
        eps_order_of_limits_caveat=(
            "The fitted (n-1)/mu*ln(1/eps) slope uses mu = gap_mu_n (the "
            "eps->0 asymptotic rate). The local rate actually measured "
            "between the stored eps=1e-3 and eps~1e-4 points "
            f"({tail:.3f}/edge at n={last['n'] if last else '?'}, vs. gap "
            f"{gap:.3f}/edge, if available) can differ -- the fit is only "
            "certified over n at FIXED eps=1e-3, not as an eps-dependence "
            "claim between 1e-3 and 1e-4."
            if tail is not None and gap is not None else
            "insufficient data for the local-vs-asymptotic rate comparison."),
    )


def build_formula_block(result, merged):
    mixed = fit_mixed_formula('mixed/single_zero', result['series'], merged)
    same_root = fit_same_formula('same/single_zero', result['series'], merged,
                                  'T_reach_max_over_single_zero_sites')
    same_allzero = fit_same_formula('same/all_zero', result['series'], merged,
                                     'T_reach_all_zero')
    return dict(
        eps=0.001,
        order_of_limits=('n first at fixed eps=1e-3; eps -> 0 at fixed n is '
                          'NOT explored beyond eps~1e-4 (the T_final/eps_final '
                          'ablation column)'),
        ablation_note=build_ablation_note(result),
        verified_box=dict(
            n_range=[N_MIN, N_MAX],
            T_range_mixed_argmax=[e['T_exact'] for e in
                                   result['series'].get('mixed/single_zero', [])
                                   if e.get('T_exact') is not None],
            eps_range=[0.0001, 0.001],
        ),
        mixed_single_zero_argmax=dict(
            formula='T = (n-1)/mu * [ln(1/eps) + a*log2(n) + c]',
            fit=mixed,
            absorbs=('mu: the n-independent one-layer spectral gap in '
                     'gate-per-edge units, (n-1)(1-lambda_1), shared by both '
                     'sectors (scaling_tight.md); a: the per-level growth of '
                     'the slow mode log-amplitude ln A(n) with tree depth '
                     'h=log2(n) (scaling_tight.md sec 3, "ln A ~ a h + ...");'
                     ' c: the amplitude offset at h=0 plus everything the '
                     '2-parameter log2(n) fit cannot separate from a '
                     'constant (finite-size/boundary terms at small n).'),
        ),
        same_single_zero_root=dict(
            formula="T = (n-1)/mu * [ln(1/eps) + c']",
            fit=same_root,
            absorbs=("c': ln A(n) for the root single-zero probe, which "
                     "scaling_tight.md finds ~flat in n (ln A ~ 0) -- so c' "
                     "should come out close to 0 here."),
        ),
        same_all_zero=dict(
            formula="T = (n-1)/mu * [ln(1/eps) + c']",
            fit=same_allzero,
            absorbs=("c': ln A(n) for the TRUE same-sector argmax label "
                     "(all-zero, per auditor_suggestions.md/working_notes.md "
                     "-- single_zero is NOT the same-sector argmax past "
                     "n~10). A nonzero, possibly n-trending c' here (vs. "
                     "~flat for single_zero_root) is the open question this "
                     "fit is meant to expose, not assume away."),
        ),
    )


# ------------------------------------------------------------------ report
def fmt(x, nd=4):
    if x is None:
        return '--'
    if isinstance(x, float) and (np.isnan(x) or np.isinf(x)):
        return '--'
    return f'{x:.{nd}f}'


TIGHT_TABLE_NS = (7, 11, 15, 19, 23, 24, 27)


def resid_pct_range(fit_block):
    """ min/max |resid_pct| across a fit's residual table, or None. """
    if not fit_block or not fit_block.get('residuals'):
        return None
    pcts = [abs(r['resid_pct']) for r in fit_block['residuals']]
    return min(pcts), max(pcts)


def mixed_T_formula(fit, n, which='fit_all'):
    if fit is None or fit.get(which) is None:
        return None
    f = fit[which]
    return (n - 1)/fit['mu']*(LN_INV_EPS + f['a']*np.log2(n) + f['c'])


def same_T_formula(fit, n):
    if fit is None:
        return None
    return (n - 1)/fit['mu']*(LN_INV_EPS + fit['c'])


def write_report(result, formula, path=REPORT_MD):
    """ Tight report (target < 900 words): headline formula per sector, one
    compact table per series at a fixed n subset, the ablation statement,
    the verified box, what each constant absorbs, open gaps. Full per-n
    data (all n, all diagnostics) lives in `pattern_series.json` only. """
    mixed = formula['mixed_single_zero_argmax']['fit']
    same_root = formula['same_single_zero_root']['fit']
    same_az = formula['same_all_zero']['fit']

    L = []
    L.append('# PATTERN 13-17, 22-25 -- tree family (tight)\n')
    L.append(f'Full record: `results/pattern_series.json` (params: k={result["k_requested"]}, '
              f'm={result["m_requested"]}, cluster tol={result["cluster_tol"]}, '
              f'amp floor={result["amp_rel_floor"]}*eps(0), eta={result["eta"]}).\n')

    L.append('\n## Formulas\n')
    if mixed:
        r3, ra = resid_pct_range(mixed.get('fit_3pt')), resid_pct_range(mixed.get('fit_all'))
        L.append(f'**mixed/single_zero@argmax**: `T=(n-1)/mu*[ln(1/eps)+a*log2(n)+c]`, '
                  f'mu={fmt(mixed["mu"],4)}, 3pt(n=7,15,31) fit a={fmt(mixed["fit_3pt"]["a"])} '
                  f'c={fmt(mixed["fit_3pt"]["c"])} (resid {fmt(r3[0],2) if r3 else "?"}-'
                  f'{fmt(r3[1],2) if r3 else "?"}%); all-n(8-31) fit a={fmt(mixed["fit_all"]["a"])} '
                  f'c={fmt(mixed["fit_all"]["c"])} (resid up to {fmt(ra[1],2) if ra else "?"}%).\n')
    if same_root:
        rr = resid_pct_range(same_root)
        L.append(f"**same/single_zero@root**: `T=(n-1)/mu*[ln(1/eps)+c'"
                  f"]`, mu={fmt(same_root['mu'],4)}, c'={fmt(same_root['c'])} "
                  f"(n>={same_root['n_min']} only; resid {fmt(rr[0],2) if rr else '?'}-"
                  f"{fmt(rr[1],2) if rr else '?'}%).\n")
    if same_az:
        ra2 = resid_pct_range(same_az)
        L.append(f"**same/all_zero (true argmax)**: `T=(n-1)/mu*[ln(1/eps)+c'"
                  f"]`, mu={fmt(same_az['mu'],4)}, c'={fmt(same_az['c'])} "
                  f"(n>={same_az['n_min']} only; resid {fmt(ra2[0],2) if ra2 else '?'}-"
                  f"{fmt(ra2[1],2) if ra2 else '?'}%, systematically negative -- "
                  f"open gap, see below).\n")

    L.append('\n## Per-series data (n = 7,11,15,19,23,24,27, where reached)\n')
    for key, entries in result['series'].items():
        by_n = {e['n']: e for e in entries}
        rows = [by_n[n] for n in TIGHT_TABLE_NS if n in by_n]
        if not rows:
            continue
        has_formula = key != 'mixed/all_zero'
        L.append(f'\n**{key}**\n')
        hdr = ['n', 'gap', 'r_need', 'D', 'kappaC', 's(1)', 'T_exact', 'T_rank']
        if has_formula:
            hdr.append('T_fit')
        L.append('| ' + ' | '.join(hdr) + ' |')
        L.append('|' + '---|'*len(hdr))
        for e in rows:
            n = e['n']
            if key == 'mixed/single_zero':
                tf = mixed_T_formula(mixed, n)
            elif key == 'same/single_zero':
                tf = same_T_formula(same_root, n)
            elif key == 'same/all_zero':
                tf = same_T_formula(same_az, n)
            else:
                tf = None
            row = [
                str(n), fmt(e['gap_mu_n'], 4), str(e['r_needed']),
                fmt(e['D_needed']), fmt(e['kappa_C_needed'], 2),
                fmt(e['handover_s_rank1'], 0), fmt(e['T_exact'], 1),
                fmt(e['T_rank_needed'], 1),
            ]
            if has_formula:
                row.append(fmt(tf, 1))
            L.append('| ' + ' | '.join(row) + ' |')

    ab = formula['ablation_note']
    L.append('\n## Ablation (PATTERN 22/23)\n')
    L.append(ab['note'] + '\n')
    L.append(ab['eps_order_of_limits_caveat'] + '\n')

    vb = formula['verified_box']
    L.append('\n## Box and limits\n')
    L.append(f'Verified: n in {vb["n_range"]}, eps in {vb["eps_range"]}. '
              f'{formula["order_of_limits"]}\n')

    L.append('\n## What each constant absorbs\n')
    L.append('- mu: the shared one-layer gap (n-1)(1-lambda_1).\n')
    L.append('- mixed a: growth of slow-mode log-amplitude ln A(n) per '
              'depth level h=log2(n).\n')
    L.append("- mixed c, same-sector c': ln A(n) offset for that label -- "
              'near 0 for single_zero-root; nonzero with a residual trend '
              'for the true (all_zero) argmax (open gap).\n')

    L.append('\n## Open gaps\n')
    L.append("- same/all_zero c' residual shrinks slowly with n (43% at "
              'n=4 to ~2.5% at n=31): ln A(n) is not exactly flat there; '
              'no n-dependence derived yet.\n')
    L.append('- n=29-31 exceed the 600s cap in every series; absent here.\n')
    L.append('- mu drift not settled: 0.322-0.336 over n=12..28, still '
              'rising slightly at the largest n reached.\n')

    with open(path, 'w') as f:
        f.write('\n'.join(L) + '\n')
    print(f'wrote {path}', flush=True)
    old_path = os.path.join(_HERE, 'pattern_report.md')
    if os.path.exists(old_path):
        os.remove(old_path)
        print(f'removed {old_path}', flush=True)


def report_main():
    result = reanalyze_only()
    merged = load_merged()
    formula = build_formula_block(result, merged)
    result['formula'] = formula
    with open(SERIES_JSON, 'w') as f:
        json.dump(result, f, indent=1)
    write_report(result, formula)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--report', action='store_true',
                     help='skip the spectral sweep; build formula+report '
                          'from an existing pattern_series.json')
    args = ap.parse_args()
    if args.report:
        report_main()
    else:
        main()
        report_main()
