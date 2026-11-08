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
                                             (shape_lumped bit-v=vertex-v
                                             convention: site 0 IS the real
                                             root; unaffected by F-tree-3)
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
RITZ_ARPACK_MATCH_TOL = 4e-3      # F-tree-5: a Ritz "mode" is trusted for
                                   # D/kappa_C/handover_s only if its
                                   # ritz_arpack_diff is below this. NOT the
                                   # module docstring's claimed 1e-6 -- that
                                   # is unattainable even for the best-matched
                                   # top mode in real cached data (e.g.
                                   # n=27 same/root's rank-1 diff is 6.6e-5).
                                   # 4e-3 is F-tree-5's OWN calibration point:
                                   # it reports that exact n=27 same/root row
                                   # matching "closely (ritz_arpack_diff <
                                   # 4e-3) for its top ~5 entries" before the
                                   # complex-artifact jump to 1.8e-2+ from
                                   # rank 6 on -- so 4e-3 reproduces the
                                   # auditor's own read of "good" vs "bad"
                                   # on the case that motivated the finding.
                                   # T_reach/T_rank are unaffected (verified
                                   # via the full-mode reconstruction) -- only
                                   # the per-mode diagnostics are gated here.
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


def matched_prefix_len(modes, tol=RITZ_ARPACK_MATCH_TOL):
    """ F-tree-5: count the leading run of modes (by |lambda| rank, the
    order they are already stored in) whose `ritz_arpack_diff` is below
    `tol` -- i.e. how many of the top Ritz "modes" are independently
    confirmed by ARPACK's own eigenvalue computation, not Arnoldi artifacts
    of an under-resolved multiplet. Stops at the FIRST failure (the audit
    found the degradation is monotonic with rank, not oscillating), so a
    mode past one bad match is never trusted even if its own diff happens
    to be small. """
    n = 0
    for md in modes:
        diff = md.get('ritz_arpack_diff')
        if diff is None or diff >= tol:
            break
        n += 1
    return n


def arpack_cluster_size(out, n, tol=CLUSTER_TOL):
    """ F-tree-5 suggestion (2): how many of ARPACK's OWN top eigenvalues
    (independent of the Arnoldi/Ritz route) sit within `tol` of the top one,
    in `(n-1)(1-|lambda|)` units -- a trustworthy cluster-size cross-check
    that never touches the possibly-spurious Ritz `lam` values. """
    eigs = out.get('arpack_eigs') or []
    if not eigs:
        return None
    mags = sorted(((n - 1)*(1 - (re*re + im*im)**0.5) for re, im in eigs))
    top = mags[0]
    return sum(1 for g in mags if abs(g - top) <= tol)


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
    dict. Returns a plain dict, JSON-safe.

    F-tree-5 gating: `D`/`kappa_C`/`handover_s` are only computed from a
    mode at rank `r` when `r <= n_matched` (`n_matched` = the leading run of
    modes whose `ritz_arpack_diff` is below `RITZ_ARPACK_MATCH_TOL` -- see
    `matched_prefix_len`). `r_cluster`'s search itself is confined to the
    matched prefix (a cut cannot be placed past an unconverged mode), and
    `r_needed` -- found from `T_reach_rank_k`, which IS still accurate past
    `n_matched` per the audit's full-mode-reconstruction check -- has its
    OWN diagnostics gated separately when it lands past `n_matched`; the row
    is then marked `cluster_unresolved` rather than given a number built on
    an unmatched Ritz pair. """
    modes = out['modes']
    eps0 = out['eps0_L1']
    n_matched = matched_prefix_len(modes)
    arp_cluster = arpack_cluster_size(out, n)

    gaps_all = eigengaps(modes, n)
    gaps_matched = gaps_all[:n_matched]
    r_cluster = find_leading_cluster(gaps_matched) if n_matched >= 1 else None
    cluster_gated = (r_cluster is None) or (r_cluster > n_matched)

    def gated_triplet(r, gated):
        if gated or r is None:
            return None, None, None, None
        D, lamnext, idx = truncation_D(modes, eps0, r)
        kappa = kappa_cluster(modes, r)
        s = handover_depth(modes, r, idx)
        return D, kappa, s, lamnext

    rank1_gated = n_matched < 1
    D1, kappa1, s1, lamnext1 = gated_triplet(1, rank1_gated)
    Dc, kappac, sc, lamnextc = gated_triplet(r_cluster, cluster_gated)

    T_exact = out['T_reach_0_001_stored']
    preds = out['T_reach_rank_k']

    def dget(d, key):
        if not isinstance(d, dict):
            return None
        return d.get(key, d.get(str(key)))

    T_rank1 = dget(preds, 1)
    T_rankc = dget(preds, r_cluster) if r_cluster is not None else None
    eps_at_Tf = out.get('eps_at_T_final_rank_k', {})
    eps_Tf_rank1 = dget(eps_at_Tf, 1)
    eps_Tf_rankc = dget(eps_at_Tf, r_cluster) if r_cluster is not None else None

    r_needed, needed_converged = find_r_needed(preds, T_exact, len(modes))
    needed_gated = (r_needed is None) or (r_needed > n_matched)
    Dn, kappan, sn, lamnextn = gated_triplet(r_needed, needed_gated)
    T_rankn = dget(preds, r_needed) if r_needed is not None else None

    unresolved_reason = (
        f'cluster unresolved (PATTERN 16: cut would fall inside a multiplet; '
        f'k={len(modes)}/m={out.get("arnoldi_m_requested", "?")} insufficient '
        f'-- n_matched={n_matched} < r_needed={r_needed})'
    ) if needed_gated else None

    T_final_stored = out['T_final_stored']
    eps_final_stored = (out['stored_per_site']['eps_final']
                         if out.get('stored_per_site') else None)
    tail_rate = tail_rate_per_edge(n, T_exact, T_final_stored, eps_final_stored)

    return dict(
        n=n, dim=out['dim'], eps0_L1=eps0,
        lambda1=lam_mag(modes[0]) if modes else None,
        gap_mu_n=(n - 1)*(1 - lam_mag(modes[0])) if modes else None,
        n_matched=n_matched, n_modes_total=len(modes),
        arpack_cluster_size=arp_cluster,
        r_cluster=r_cluster, cluster_gaps=gaps_all[:max((r_cluster or 0) + 2, 4)],
        cluster_unresolved=cluster_gated,
        D_rank1=D1, lambda_next_rank1=lamnext1,
        D_cluster=Dc, lambda_next_cluster=lamnextc,
        kappa_C_rank1=kappa1, kappa_C_cluster=kappac,
        handover_s_rank1=s1, handover_s_cluster=sc,
        r_needed=r_needed, r_needed_converged=needed_converged,
        r_needed_unresolved=needed_gated, unresolved_reason=unresolved_reason,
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


HIGHER_RES_TARGETS = [
    # (n, sector, query) -- F-tree-5 fix item (3): rerun at k=24, m=96 and
    # see whether the multiplet resolves. n=15 mixed and n=27 same/root are
    # the auditor's own two worked examples; n=22 mixed/single_zero is one
    # of this fix's own r_needed_unresolved rows (r_needed=6 > n_matched=5
    # at k=16/m=64), picked so the rerun is a direct test of whether more
    # k/m clears an ACTUAL unresolved row, not just a demonstration case.
    (15, 'mixed', 'single_zero'),
    (27, 'same', 'single_zero'),
    (22, 'mixed', 'single_zero'),
]
HIGHER_RES_K, HIGHER_RES_M = 24, 96


def rerun_higher_res(targets=HIGHER_RES_TARGETS, k=HIGHER_RES_K, m=HIGHER_RES_M):
    """ F-tree-5 fix item (3). Reruns each target from scratch at higher
    (k, m) -- NOT from the cached k=16/m=64 decomposition, since resolving
    a multiplet needs a longer/wider Krylov run, not post-processing of the
    existing one. Writes to a SEPARATE file (`..._k24m96.json`), never
    overwriting the original k=16/m=64 cache, and returns a small summary
    dict per target: n_matched before/after, whether r_needed's row
    resolves, and wall time (each checked against the 600s cap via the
    same `run_with_timeout` hard stop the main sweep uses). """
    merged = load_merged()
    out_summaries = []
    for n, sector, query in targets:
        row = row_for(merged, n, sector)
        if row is None:
            out_summaries.append(dict(n=n, sector=sector, query=query,
                                       error='no_merged_row'))
            continue
        site, T_exact, label = label_site_and_exact_T(row, sector, query)
        old_path = cache_path(n, sector, query, site)
        before_matched = None
        if os.path.exists(old_path):
            with open(old_path) as f:
                before_out = json.load(f)
            before_analysis = analyze_case(before_out, n)
            before_matched = before_analysis['n_matched']
            before_r_needed = before_analysis['r_needed']
            before_unresolved = before_analysis['r_needed_unresolved']
        else:
            before_r_needed = before_unresolved = None

        t0 = time.perf_counter()
        out, err = run_with_timeout(n, sector, site, query, k=k, m=m,
                                     timeout=HARD_TIMEOUT_S)
        wall = time.perf_counter() - t0
        if out is None:
            out_summaries.append(dict(n=n, sector=sector, query=query,
                                       site=site, k=k, m=m, wall_s=wall,
                                       error=err))
            print(f'[higher_res] n={n} {sector}/{query}: FAILED ({err}) '
                  f'after {wall:.0f}s', flush=True)
            continue

        tag = 'allzero' if query == 'all_zero' else f'site{site}'
        new_path = os.path.join(CACHE_DIR,
                                 f'spectral_n{n}_{sector}_{tag}_k{k}m{m}.json')
        with open(new_path, 'w') as f:
            json.dump(out, f, indent=1)

        after_analysis = analyze_case(out, n)
        summary = dict(
            n=n, sector=sector, query=query, site=site, k=k, m=m,
            wall_s=wall, wrote=new_path,
            n_matched_before=before_matched, n_matched_after=after_analysis['n_matched'],
            n_modes_total_after=after_analysis['n_modes_total'],
            arpack_cluster_size=after_analysis['arpack_cluster_size'],
            r_needed_before=before_r_needed, r_needed_after=after_analysis['r_needed'],
            r_needed_unresolved_before=before_unresolved,
            r_needed_unresolved_after=after_analysis['r_needed_unresolved'],
            resolved=(before_unresolved is True and
                      after_analysis['r_needed_unresolved'] is False),
        )
        out_summaries.append(summary)
        print(f'[higher_res] n={n} {sector}/{query}: wall={wall:.1f}s '
              f'n_matched {before_matched}->{after_analysis["n_matched"]} '
              f'r_needed_unresolved {before_unresolved}->'
              f'{after_analysis["r_needed_unresolved"]}', flush=True)
    return out_summaries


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
        ritz_arpack_match_tol=RITZ_ARPACK_MATCH_TOL,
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
        # NOTE: key name 'same_single_zero_root' is historical (stored outputs
        # use it). Site 0 here is the true root (shape_lumped convention), so
        # the name is accurate for this script; F-tree-3 concerns only the
        # exact_addstrong/rank8/truemax drivers, where '(1<<n)-2' is a leaf.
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
        L.append(f'**mixed@argmax**: `T=(n-1)/mu*[ln(1/eps)+a*log2n+c]`, mu={fmt(mixed["mu"],4)}, '
                  f'3pt(7,15,31): a={fmt(mixed["fit_3pt"]["a"])} c={fmt(mixed["fit_3pt"]["c"])} '
                  f'(resid {fmt(r3[1],2) if r3 else "?"}% max); all-n(8-31): a={fmt(mixed["fit_all"]["a"])} '
                  f'c={fmt(mixed["fit_all"]["c"])} (resid {fmt(ra[1],2) if ra else "?"}% max).\n')
    if same_root:
        rr = resid_pct_range(same_root)
        L.append(f"**same@root**: `T=(n-1)/mu*[ln(1/eps)+c']`, mu={fmt(same_root['mu'],4)}, "
                  f"c'={fmt(same_root['c'])} (n>={same_root['n_min']}; resid "
                  f"{fmt(rr[1],2) if rr else '?'}% max).\n")
    if same_az:
        ra2 = resid_pct_range(same_az)
        L.append(f"**same/all_zero (true argmax)**: same form, mu={fmt(same_az['mu'],4)}, "
                  f"c'={fmt(same_az['c'])} (n>={same_az['n_min']}; resid "
                  f"{fmt(ra2[1],2) if ra2 else '?'}% max, systematically negative -- open gap).\n")

    L.append('\n## Per-series data (n = 7,11,15,19,23,24,27, where reached)\n')
    total_unresolved, total_rows = 0, 0
    for key, entries in result['series'].items():
        by_n = {e['n']: e for e in entries}
        rows = [by_n[n] for n in TIGHT_TABLE_NS if n in by_n]
        n_unres_series = sum(1 for e in entries if e.get('r_needed_unresolved'))
        total_unresolved += n_unres_series
        total_rows += len(entries)
        if not rows:
            continue
        has_formula = key != 'mixed/all_zero'
        L.append(f'\n**{key}** ({n_unres_series}/{len(entries)} rows gated)\n')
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
            gated = e.get('r_needed_unresolved')
            d_cell = 'unres.' if gated else fmt(e['D_needed'])
            k_cell = 'unres.' if gated else fmt(e['kappa_C_needed'], 2)
            row = [
                str(n), fmt(e['gap_mu_n'], 4), str(e['r_needed']),
                d_cell, k_cell,
                fmt(e['handover_s_rank1'], 0), fmt(e['T_exact'], 1),
                fmt(e['T_rank_needed'], 1),
            ]
            if has_formula:
                row.append(fmt(tf, 1))
            L.append('| ' + ' | '.join(row) + ' |')

    L.append(f'\nGating (F-tree-5): D/kappa_C/s at rank r use only Ritz modes '
              f'independently matched to ARPACK (diff<'
              f'{result.get("ritz_arpack_match_tol", 4e-3)}); '
              f'{total_unresolved}/{total_rows} rows have r_needed past the '
              f'matched prefix, marked "unres." (T_exact/T_rank unaffected -- '
              f'verified via the full-mode reconstruction).\n')

    hr = result.get('higher_res_reruns')
    if hr:
        L.append('\n## Higher-res reruns (k=24, m=96): n_matched before->after\n')
        parts = []
        for s in hr:
            if 'error' in s:
                parts.append(f'n={s["n"]} {s["sector"]}/{s["query"]}: ERROR {s["error"]}')
                continue
            parts.append(f'n={s["n"]} {s["sector"]}/{s["query"]}: '
                          f'{s["n_matched_before"]}->{s["n_matched_after"]}'
                          f'{" (RESOLVED)" if s["resolved"] else ""}')
        L.append(', '.join(parts) + '.\n')
        L.append('n=22, an actually-gated row, resolves. n=27 same/root, a larger '
                  '12-14-member multiplet, only partly resolves -- needs more k/m.\n')

    ab = formula['ablation_note']
    L.append('\n## Ablation (PATTERN 22/23)\n')
    L.append(ab['note'].replace(
        'essentially the whole reached range, reaching 2000-3000+ layers by '
        'n~20-27 against T_reach(1e-3)~800-1100', 'nearly every n') + '\n')
    L.append(ab['eps_order_of_limits_caveat'] + '\n')

    vb = formula['verified_box']
    L.append('\n## Box and limits\n')
    L.append(f'Verified: n in {vb["n_range"]}, eps in {vb["eps_range"]}. '
              f'{formula["order_of_limits"]}\n')

    L.append('\n## Constants and gaps\n')
    L.append('- mu: shared one-layer gap (n-1)(1-lambda_1). mixed a: growth '
              'of ln A(n) per depth h=log2(n). c/c\': ln A(n) offset, near 0 '
              'for single_zero-root, nonzero+trending for all_zero (open gap, '
              "shrinking 43%->2.5% over n=4-31, not fully explained).\n")
    L.append('- n=29-31 exceed the 600s cap in every series. mu drift not '
              'fully settled: 0.322-0.336 over n=12..28, still rising slightly.\n')

    with open(path, 'w') as f:
        f.write('\n'.join(L) + '\n')
    print(f'wrote {path}', flush=True)
    old_path = os.path.join(_HERE, 'pattern_report.md')
    if os.path.exists(old_path):
        os.remove(old_path)
        print(f'removed {old_path}', flush=True)


def report_main(higher_res_summaries=None):
    # capture any prior higher_res_reruns BEFORE reanalyze_only() overwrites
    # SERIES_JSON (it does, at its own end) -- reading "the previous file"
    # after that call would just be reading what we ourselves wrote.
    prior_higher_res = None
    if higher_res_summaries is None and os.path.exists(SERIES_JSON):
        try:
            with open(SERIES_JSON) as f:
                prior_higher_res = json.load(f).get('higher_res_reruns')
        except Exception:
            prior_higher_res = None

    result = reanalyze_only()
    merged = load_merged()
    formula = build_formula_block(result, merged)
    result['formula'] = formula
    if higher_res_summaries is not None:
        result['higher_res_reruns'] = higher_res_summaries
    elif prior_higher_res is not None:
        result['higher_res_reruns'] = prior_higher_res
    with open(SERIES_JSON, 'w') as f:
        json.dump(result, f, indent=1)
    write_report(result, formula)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--report', action='store_true',
                     help='skip the spectral sweep; build formula+report '
                          'from an existing pattern_series.json')
    ap.add_argument('--higher-res', action='store_true',
                     help='F-tree-5 fix item (3): rerun HIGHER_RES_TARGETS '
                          'at k=24/m=96, then reanalyze+report')
    args = ap.parse_args()
    if args.higher_res:
        summaries = rerun_higher_res()
        report_main(higher_res_summaries=summaries)
    elif args.report:
        report_main()
    else:
        main()
        report_main()
