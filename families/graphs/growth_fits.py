#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
growth_fits.py -- FIT, not derivation (PATTERN.md 11, 22-25 in spirit).

Fits five phenomenological forms to the additive_strong gate-depth-per-site
g(n) = T(eps=1e-3)/n for three graph families:

  random_regular (d=3, n=6..20, mean over seeds, SEM available)
  prism           (n=6..20, single deterministic instance per n, no SEM)
  cycle           (n=8,12,16 only, single deterministic instance per n, no SEM)

Forms fit (weighted least squares against SEM where available; ordinary
least squares -- reported via a Gaussian-likelihood AIC -- otherwise):
  (a) g = a + b ln n
  (b) g = a + b sqrt(n)
  (c) g = a + b n^p          (p free, nonlinear)
  (d) g = a + b ln n + c (ln n)^2
  (e) g = a + b n             (linear -- the path/cycle-like class)

For each family/form: parameters, chi^2/dof, AIC gap to the best form in
that family, and leave-one-out (refit without that point) predictions at
n=18 and n=20 (skipped where that n is not itself a data point, e.g. cycle).

Also: a lightcone-style check for random_regular -- g(n) regressed against
the *instance* diameter (per seed, from ensemble.instance_info), and the
mixed/same T_reach ratio per n for all three families (is it ~constant?).

This is a fit-quality exercise over n<=20 data, not a proof of asymptotic
form -- see the "separation_n_estimate" block and the caller-facing report
for how far the current n-range is from being able to tell ln n from
sqrt(n) apart at the current noise floor.

Output: families/graphs/random_regular/results/growth_fits.json
(per project convention this script/its output are NOT committed).
"""
import json
import os
import sys

import numpy as np
from scipy.optimize import brentq, curve_fit

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO)

from families.graphs.random_regular import ensemble  # noqa: E402

RR_RESULTS = os.path.join(REPO, "families/graphs/random_regular/results")
PRISM_RESULTS = os.path.join(REPO, "families/graphs/prism/results")
CYCLE_RESULTS = os.path.join(REPO, "families/graphs/cycle/results")
LPS_RESULTS = os.path.join(REPO, "families/graphs/lps/results")

OUT_PATH = os.path.join(RR_RESULTS, "growth_fits.json")


# ---------------------------------------------------------------- data ----

def load_rr_per_seed():
    """n -> seed -> {same, mixed, addstrong, diameter}."""
    import glob

    recs = {}
    for f in glob.glob(os.path.join(RR_RESULTS, "exact_maxsite", "*.json")):
        d = json.load(open(f))
        n, seed = d["n"], d["seed"]
        recs.setdefault(n, {}).setdefault(seed, {})
        for r in d["rows"]:
            recs[n][seed][r["sector"]] = r["T_reach_max_over_sites"]
            recs[n][seed]["diameter"] = r["instance_info"]["diameter"]

    for f in glob.glob(os.path.join(RR_RESULTS, "rank8_maxsite_n*.json")):
        d = json.load(open(f))
        n, seed = d["n"], d["seed"]
        recs.setdefault(n, {}).setdefault(seed, {})
        for sec, row in d["rows"].items():
            recs[n][seed][sec] = row["T_reach_argmax_site"]
        info = ensemble.instance_info(n, d=d["d"], seed=seed)
        recs[n][seed]["diameter"] = info["diameter"]

    # drop n=16 seed 0: not part of the canonical seeds-4..11 set used
    # everywhere else (and not counted in summary_maxsite.json's mean/SEM).
    if 16 in recs and 0 in recs[16]:
        del recs[16][0]

    out = {}
    for n in sorted(recs):
        out[n] = {}
        for seed in sorted(recs[n]):
            rec = recs[n][seed]
            same, mixed = rec.get("same"), rec.get("mixed")
            addstrong = max(v for k, v in rec.items() if k in ("same", "mixed"))
            out[n][seed] = {
                "same": same,
                "mixed": mixed,
                "addstrong": addstrong,
                "diameter": rec.get("diameter"),
                "ratio_mixed_over_same": (mixed / same if (same and mixed) else None),
            }
    return out


def rr_g_of_n(per_seed):
    """n -> (g_mean, sem) using addstrong/n per seed, matching
    summary_maxsite.json's own aggregation (verified to reproduce it)."""
    ns, gs, sems = [], [], []
    for n in sorted(per_seed):
        vals = [v["addstrong"] / n for v in per_seed[n].values()]
        vals = np.asarray(vals)
        mean = vals.mean()
        sem = vals.std(ddof=1) / np.sqrt(len(vals)) if len(vals) > 1 else np.nan
        ns.append(n)
        gs.append(mean)
        sems.append(sem)
    return np.array(ns, dtype=float), np.array(gs), np.array(sems)


def load_prism_g():
    d = json.load(open(os.path.join(PRISM_RESULTS, "exact_addstrong.json")))
    byn = {}
    for r in d["rows"]:
        byn.setdefault(r["n"], {})[r["sector"]] = r["T_reach_0_001"]
    # n=18, 20 from the rank-8 sweep (max rank available, r=8)
    for n in (18, 20):
        f = os.path.join(LPS_RESULTS, f"rank_r_sweep_n{n}__graphs_prism.json")
        dd = json.load(open(f))
        for row in dd["rows"]:
            r_max = max(int(k) for k in row["T_reach_by_r"])
            byn.setdefault(n, {})[row["sector"]] = row["T_reach_by_r"][str(r_max)]

    ns = sorted(byn)
    g = np.array([max(byn[n].values()) / n for n in ns])
    ratio = {n: byn[n]["mixed"] / byn[n]["same"] for n in ns}
    return np.array(ns, dtype=float), g, byn, ratio


def load_cycle_g():
    d = json.load(open(os.path.join(CYCLE_RESULTS, "exact_addstrong_check.json")))
    byn = {}
    for r in d["rows"]:
        byn.setdefault(r["n"], {})[r["sector"]] = r["T_reach_0_001"]
    ns = sorted(byn)
    g = np.array([max(byn[n].values()) / n for n in ns])
    ratio = {n: byn[n]["mixed"] / byn[n]["same"] for n in ns}
    return np.array(ns, dtype=float), g, byn, ratio


# --------------------------------------------------------------- fitting ---

def wls_linear(X, y, w):
    W = np.diag(w)
    XtW = X.T @ W
    beta = np.linalg.solve(XtW @ X, XtW @ y)
    resid = y - X @ beta
    chi2 = float(np.sum(w * resid ** 2))
    return beta, chi2


def fit_all_forms(n, g, sem):
    n = np.asarray(n, dtype=float)
    g = np.asarray(g, dtype=float)
    weighted = sem is not None and not np.any(np.isnan(sem))
    if weighted:
        w = 1.0 / np.asarray(sem, dtype=float) ** 2
    else:
        w = np.ones_like(g)
    N = len(n)

    def aic(chi2_or_rss, k):
        if weighted:
            return chi2_or_rss + 2 * k
        return N * np.log(max(chi2_or_rss, 1e-300) / N) + 2 * k

    results = {}

    X = np.column_stack([np.ones(N), np.log(n)])
    beta, chi2 = wls_linear(X, g, w)
    results["a_lnn"] = {
        "form": "g = a + b*ln(n)", "params": {"a": beta[0], "b": beta[1]},
        "chi2": chi2, "dof": N - 2, "chi2_per_dof": chi2 / max(N - 2, 1),
        "k": 2, "aic": aic(chi2, 2),
        "_predict": lambda nn, b=beta: b[0] + b[1] * np.log(nn),
    }

    X = np.column_stack([np.ones(N), np.sqrt(n)])
    beta, chi2 = wls_linear(X, g, w)
    results["b_sqrtn"] = {
        "form": "g = a + b*sqrt(n)", "params": {"a": beta[0], "b": beta[1]},
        "chi2": chi2, "dof": N - 2, "chi2_per_dof": chi2 / max(N - 2, 1),
        "k": 2, "aic": aic(chi2, 2),
        "_predict": lambda nn, b=beta: b[0] + b[1] * np.sqrt(nn),
    }

    def model_c(nn, a, b, p):
        return a + b * np.power(nn, p)
    try:
        popt, _ = curve_fit(
            model_c, n, g, p0=[float(g.min()), 1.0, 0.5],
            sigma=(sem if weighted else None), absolute_sigma=weighted, maxfev=30000,
        )
        resid = g - model_c(n, *popt)
        chi2 = float(np.sum(w * resid ** 2)) if weighted else float(np.sum(resid ** 2))
        results["c_npow"] = {
            "form": "g = a + b*n^p", "params": {"a": popt[0], "b": popt[1], "p": popt[2]},
            "chi2": chi2, "dof": N - 3, "chi2_per_dof": chi2 / max(N - 3, 1),
            "k": 3, "aic": aic(chi2, 3),
            "_predict": lambda nn, pp=popt: pp[0] + pp[1] * np.power(nn, pp[2]),
        }
    except Exception as e:
        results["c_npow"] = {"form": "g = a + b*n^p", "error": str(e)}

    X = np.column_stack([np.ones(N), np.log(n), np.log(n) ** 2])
    beta, chi2 = wls_linear(X, g, w)
    results["d_lnn2"] = {
        "form": "g = a + b*ln(n) + c*ln(n)^2",
        "params": {"a": beta[0], "b": beta[1], "c": beta[2]},
        "chi2": chi2, "dof": N - 3, "chi2_per_dof": chi2 / max(N - 3, 1),
        "k": 3, "aic": aic(chi2, 3),
        "_predict": lambda nn, b=beta: b[0] + b[1] * np.log(nn) + b[2] * np.log(nn) ** 2,
    }

    X = np.column_stack([np.ones(N), n])
    beta, chi2 = wls_linear(X, g, w)
    results["e_linear"] = {
        "form": "g = a + b*n", "params": {"a": beta[0], "b": beta[1]},
        "chi2": chi2, "dof": N - 2, "chi2_per_dof": chi2 / max(N - 2, 1),
        "k": 2, "aic": aic(chi2, 2),
        "_predict": lambda nn, b=beta: b[0] + b[1] * nn,
    }

    aics = {k: v["aic"] for k, v in results.items() if "aic" in v}
    best = min(aics, key=aics.get)
    for k in results:
        if "aic" in results[k]:
            results[k]["delta_aic_vs_best"] = results[k]["aic"] - aics[best]
    results["_best"] = best
    results["_weighted"] = weighted
    return results


def loo_predict(n, g, sem, target_n):
    """Refit every form on all points except target_n, predict g(target_n)."""
    n = np.asarray(n, dtype=float)
    if target_n not in n:
        return None
    mask = n != target_n
    sem_sub = None if sem is None or np.any(np.isnan(sem)) else np.asarray(sem)[mask]
    fits = fit_all_forms(n[mask], np.asarray(g)[mask], sem_sub)
    actual = float(np.asarray(g)[n == target_n][0])
    preds = {}
    for k, v in fits.items():
        if k.startswith("_"):
            continue
        if "_predict" in v:
            preds[k] = {"predicted": float(v["_predict"](target_n)),
                        "actual": actual}
    return preds


def strip_predict(fits):
    return {k: ({kk: vv for kk, vv in v.items() if kk != "_predict"} if isinstance(v, dict) else v)
            for k, v in fits.items()}


# ------------------------------------------------------------------ main ---

def main():
    rr_per_seed = load_rr_per_seed()
    rr_n, rr_g, rr_sem = rr_g_of_n(rr_per_seed)

    prism_n, prism_g, prism_byn, prism_ratio = load_prism_g()
    cycle_n, cycle_g, cycle_byn, cycle_ratio = load_cycle_g()

    out = {
        "generated_by": "families/graphs/growth_fits.py",
        "note": "FIT exercise (PATTERN.md 11, 22-25 in spirit), not a derivation. "
                "g(n) = T(eps=1e-3)/n, additive_strong = max over sectors of max "
                "over sites. Weighted least squares where SEM is available "
                "(random_regular, seeds), ordinary least squares otherwise "
                "(prism, cycle -- single deterministic instance per n).",
        "families": {},
    }

    # ---- random_regular ----
    rr_fits = fit_all_forms(rr_n, rr_g, rr_sem)
    rr_loo18 = loo_predict(rr_n, rr_g, rr_sem, 18.0)
    rr_loo20 = loo_predict(rr_n, rr_g, rr_sem, 20.0)
    out["families"]["random_regular"] = {
        "n": rr_n.tolist(), "g": rr_g.tolist(), "sem": rr_sem.tolist(),
        "fits": strip_predict(rr_fits),
        "loo_predict_n18": rr_loo18, "loo_predict_n20": rr_loo20,
    }

    # ---- prism ----
    prism_fits = fit_all_forms(prism_n, prism_g, None)
    prism_loo18 = loo_predict(prism_n, prism_g, None, 18.0)
    prism_loo20 = loo_predict(prism_n, prism_g, None, 20.0)
    out["families"]["prism"] = {
        "n": prism_n.tolist(), "g": prism_g.tolist(), "sem": None,
        "fits": strip_predict(prism_fits),
        "loo_predict_n18": prism_loo18, "loo_predict_n20": prism_loo20,
        "note": "n=18,20 from rank-8 truncated route (rank_r_sweep, r_max=8), "
                "n=6..16 exact (dense_2n_deviation).",
    }

    # ---- cycle ----
    cycle_fits = fit_all_forms(cycle_n, cycle_g, None)
    out["families"]["cycle"] = {
        "n": cycle_n.tolist(), "g": cycle_g.tolist(), "sem": None,
        "fits": strip_predict(cycle_fits),
        "loo_predict_n18": None, "loo_predict_n20": None,
        "note": "only n=8,12,16 on disk (exact_addstrong_check.json); "
                "no n=18/20 data so no LOO at those points -- 3 points total, "
                "so the k=3 forms (c,d) have 0 dof and cannot be judged by AIC "
                "against the k=2 forms here.",
    }

    # ---- lightcone / diameter comparison (random_regular only) ----
    diam_pts_n, diam_pts_g, diam_pts_d = [], [], []
    per_n_mean_diam = {}
    for n in sorted(rr_per_seed):
        diams = [v["diameter"] for v in rr_per_seed[n].values()]
        per_n_mean_diam[n] = float(np.mean(diams))
        for seed, v in rr_per_seed[n].items():
            diam_pts_n.append(n)
            diam_pts_g.append(v["addstrong"] / n)
            diam_pts_d.append(v["diameter"])
    diam_pts_g = np.array(diam_pts_g)
    diam_pts_d = np.array(diam_pts_d, dtype=float)
    # unweighted OLS of g on diameter, pooled over all seeds/n
    X = np.column_stack([np.ones(len(diam_pts_d)), diam_pts_d])
    beta_gd, _ = wls_linear(X, diam_pts_g, np.ones(len(diam_pts_d)))
    resid = diam_pts_g - X @ beta_gd
    ss_res = np.sum(resid ** 2)
    ss_tot = np.sum((diam_pts_g - diam_pts_g.mean()) ** 2)
    r2_gd = 1 - ss_res / ss_tot
    corr_gd = float(np.corrcoef(diam_pts_g, diam_pts_d)[0, 1])

    # log_{d-1} n expectation, d=3 -> log_2 n
    expected_diam = {int(n): float(np.log2(n)) for n in per_n_mean_diam}

    out["random_regular_diameter_check"] = {
        "note": "pooled over all (n, seed) pairs; g_seed = addstrong_seed/n vs "
                "instance diameter (ensemble.instance_info, d=3 so expected "
                "diameter ~ log_2(n)).",
        "mean_diameter_by_n": {str(k): v for k, v in per_n_mean_diam.items()},
        "expected_log2_n_by_n": {str(k): v for k, v in expected_diam.items()},
        "g_vs_diameter_ols": {"a": beta_gd[0], "b_per_unit_diameter": beta_gd[1],
                               "r_squared": r2_gd, "pearson_r": corr_gd},
    }

    # ---- per-sector mixed/same ratio, all 3 families ----
    rr_ratio_by_n = {}
    for n in sorted(rr_per_seed):
        ratios = [v["ratio_mixed_over_same"] for v in rr_per_seed[n].values()
                  if v["ratio_mixed_over_same"] is not None]
        rr_ratio_by_n[n] = {"mean": float(np.mean(ratios)), "std": float(np.std(ratios, ddof=1)),
                             "n_seeds": len(ratios)}
    all_rr_ratio_means = np.array([v["mean"] for v in rr_ratio_by_n.values()])
    out["mixed_same_ratio"] = {
        "random_regular": {str(k): v for k, v in rr_ratio_by_n.items()},
        "random_regular_cv_across_n": float(all_rr_ratio_means.std(ddof=1) / all_rr_ratio_means.mean()),
        "prism": {str(k): v for k, v in prism_ratio.items()},
        "prism_cv_across_n": float(np.std(list(prism_ratio.values()), ddof=1) / np.mean(list(prism_ratio.values()))),
        "cycle": {str(k): v for k, v in cycle_ratio.items()},
        "cycle_cv_across_n": float(np.std(list(cycle_ratio.values()), ddof=1) / np.mean(list(cycle_ratio.values()))),
    }

    # ---- separation-n estimate: ln n vs sqrt n, random_regular ----
    ln_predict = rr_fits["a_lnn"]["_predict"]
    sqrt_predict = rr_fits["b_sqrtn"]["_predict"]
    sem_ref = float(rr_sem[-1])  # n=20 SEM, held fixed as a conservative proxy

    def diff_minus_3sem(nn):
        return abs(ln_predict(nn) - sqrt_predict(nn)) - 3 * sem_ref

    # bracket search upward from n=20
    lo, hi = 20.0, 40.0
    found = None
    while hi <= 200000:
        if diff_minus_3sem(lo) * diff_minus_3sem(hi) < 0:
            found = brentq(diff_minus_3sem, lo, hi)
            break
        lo, hi = hi, hi * 2
    out["separation_n_estimate"] = {
        "method": "extrapolate the (a) ln n and (b) sqrt(n) WLS fits already made "
                  "to random_regular; hold SEM fixed at the current n=20 value "
                  "(sem={:.4f}) as a conservative proxy for future SEM (more seeds "
                  "would shrink it further, so this is an upper bound on the n needed); "
                  "solve for the n where |g_ln(n) - g_sqrt(n)| = 3*sem.".format(sem_ref),
        "sem_used": sem_ref,
        "n_star": found,
        "caveat": "if the two curves never separate within the searched range "
                  "(n up to 2e5) this is None -- means they are too close in "
                  "slope over the fitted range to distinguish this way at this SEM.",
    }

    # drop internal lambdas before dumping (strip_predict already done for fits;
    # loo_predict dicts have no lambdas)
    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2, default=float)
    print(f"wrote {OUT_PATH}")

    # ---- console summary ----
    for fam in ("random_regular", "prism", "cycle"):
        fits = out["families"][fam]["fits"]
        best = None
        for k, v in fits.items():
            if k.startswith("_"):
                best = v
                continue
        best_key = fits.get("_best")
        print(f"\n{fam}: best form = {best_key} ({fits[best_key]['form']})")
        for k, v in fits.items():
            if k.startswith("_"):
                continue
            print(f"  {k}: {v['form']:30s} chi2/dof={v['chi2_per_dof']:.4f}  "
                  f"dAIC={v['delta_aic_vs_best']:.3f}  params={v['params']}")

    print("\nseparation n* (ln vs sqrt, 3-SEM):", out["separation_n_estimate"]["n_star"])
    print("\ng vs diameter: r^2=%.4f pearson_r=%.4f slope=%.4f" %
          (r2_gd, corr_gd, beta_gd[1]))
    print("\nmixed/same ratio CV across n: rr=%.4f prism=%.4f cycle=%.4f" % (
        out["mixed_same_ratio"]["random_regular_cv_across_n"],
        out["mixed_same_ratio"]["prism_cv_across_n"],
        out["mixed_same_ratio"]["cycle_cv_across_n"]))


if __name__ == "__main__":
    main()
