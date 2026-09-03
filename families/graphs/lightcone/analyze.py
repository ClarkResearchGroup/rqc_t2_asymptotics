#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing for lightcone_cover.py's raw Monte Carlo: scaling-class fits
of worst-site cover time / n against ln(n), sqrt(n), n; and ratios of the
measured additive_strong gates/site against the predicted max_s C(s)/n.
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
RESULTS_DIR = os.path.join(HERE, 'results')


def load(path):
    with open(path) as f:
        return json.load(f)


def r_squared(y, yhat):
    y = np.asarray(y, dtype=float)
    yhat = np.asarray(yhat, dtype=float)
    ss_res = np.sum((y - yhat) ** 2)
    ss_tot = np.sum((y - y.mean()) ** 2)
    return 1.0 - ss_res / ss_tot if ss_tot > 0 else float('nan')


def fit_power_law(ns, ys, p_grid=None):
    """ F-lc-2: free power-law fit g(n) = a*n^p + b, grid-searched over p
    (least squares in a,b at each p; report the best p by R^2).  ln(n) and
    n^p for small p are numerically close over any finite n-range, so this
    is expected to land near p~0 and be near-indistinguishable in R^2 from
    the ln_n fit in fit_scaling -- that degeneracy is the point: it is
    reported explicitly rather than letting the fixed-form comparison imply
    ln n is established as the true functional form. """
    if p_grid is None:
        p_grid = np.arange(0.02, 1.001, 0.02)
    ns = np.asarray(ns, dtype=float)
    ys = np.asarray(ys, dtype=float)
    best = None
    for p in p_grid:
        x = ns ** p
        A = np.vstack([x, np.ones_like(x)]).T
        coef, *_ = np.linalg.lstsq(A, ys, rcond=None)
        yhat = A @ coef
        r2 = r_squared(ys, yhat)
        if best is None or r2 > best['r2']:
            best = {'p': float(p), 'a': float(coef[0]), 'b': float(coef[1]),
                    'r2': float(r2)}
    return best


def fit_scaling(ns, ys):
    """ Fit g(n) = a*f(n) + b for f in {ln n, sqrt n, n}; report R^2 for
    each and the best.  Also report a free power-law fit n^p (F-lc-2) next
    to these three fixed candidates -- see fit_power_law's docstring for why
    it is reported separately rather than folded into 'best'. """
    ns = np.asarray(ns, dtype=float)
    ys = np.asarray(ys, dtype=float)
    forms = {
        'ln_n': np.log(ns),
        'sqrt_n': np.sqrt(ns),
        'n': ns,
    }
    out = {}
    for name, x in forms.items():
        A = np.vstack([x, np.ones_like(x)]).T
        coef, *_ = np.linalg.lstsq(A, ys, rcond=None)
        yhat = A @ coef
        out[name] = {
            'a': float(coef[0]),
            'b': float(coef[1]),
            'r2': float(r_squared(ys, yhat)),
        }
    best = max(out, key=lambda k: out[k]['r2'])
    out['best'] = best
    out['power'] = fit_power_law(ns, ys)
    return out


def cover_curve(rows):
    ns = [r['n'] for r in rows]
    worst = [r['worst_site_cover_mean'] / r['n'] for r in rows]
    worst_sem = [r['worst_site_cover_sem'] / r['n'] for r in rows]
    typical = [r['typical_site_cover_mean'] / r['n'] for r in rows]
    causal = [r['all_pairs_causal_time'] / r['n'] for r in rows]
    return ns, worst, worst_sem, typical, causal


def measured_prism():
    path = os.path.join(ROOT, 'families/graphs/prism/results/exact_addstrong.json')
    d = load(path)
    by_n = {}
    for r in d['rows']:
        n = r['n']
        g = r['T_reach_0_001'] / n
        by_n.setdefault(n, []).append(g)  # both sectors; take max (worst)
    return {n: max(vs) for n, vs in by_n.items()}


def measured_cycle():
    path = os.path.join(ROOT, 'families/graphs/cycle/results/exact_addstrong_check.json')
    d = load(path)
    by_n = {}
    for r in d['rows']:
        n = r['n']
        g = r['T_reach_0_001'] / n
        by_n.setdefault(n, []).append(g)
    return {n: max(vs) for n, vs in by_n.items()}


def measured_star():
    path = os.path.join(ROOT, 'families/graphs/star/results/additive_strong.json')
    d = load(path)
    by_n = {}
    for r in d['A_gate']:
        n = r['n']
        g = r['T@0.001'] / n
        by_n.setdefault(n, []).append(g)
    return {n: max(vs) for n, vs in by_n.items()}


def measured_complete():
    path = os.path.join(ROOT, 'families/graphs/complete/reference/additive_strong.json')
    d = load(path)
    by_n = {}
    for law in d['depth_law']:
        for row in law['rows']:
            n = row['n']
            for er in row['eps_rows']:
                if abs(er['eps'] - 0.001) < 1e-12:
                    by_n.setdefault(n, []).append(er['T_exact'] / n)
    return {n: max(vs) for n, vs in by_n.items()}


def measured_clique_path():
    """ `graphs/clique_path`'s measured `additive_strong` gates/site, from
    `lumped.py`'s `run_battery` (`b=0` and single-zero-end labels only, same
    max-over-label-candidates convention `figures/rank_r_addstrong_cayley.py`
    uses -- the interior-clique 'single-zero mid' rows are never the argmax,
    per `working_notes.md`'s argmax check).  Multiple `(m,k)` instances can
    share one `n` (e.g. `(2,4)`/`(4,2)` both `n=8`); keyed by `n` like every
    other `measured_*` here, taking the MAX across `(m,k)` at a shared `n`
    (same convention `measured_prism`/`measured_cycle` use across sectors). """
    path = os.path.join(ROOT, 'families/graphs/clique_path/results/additive_strong_battery.json')
    d = load(path)
    by_n = {}
    for r in d:
        if r.get('label') not in ('b=0', 'single-zero end'):
            continue
        T = r.get('T_reach')
        if T is None:
            continue
        n = r['n']
        by_n.setdefault(n, []).append(T / n)
    return {n: max(vs) for n, vs in by_n.items()}


def measured_random_regular():
    path = os.path.join(ROOT, 'families/graphs/random_regular/results/summary_maxsite.json')
    d = load(path)
    return {int(n): row['mean_T_over_n'] for n, row in d['by_n'].items()}


def nearest_predicted(ns_pred, worst_pred, n):
    ns_pred = np.asarray(ns_pred)
    idx = int(np.argmin(np.abs(ns_pred - n)))
    return ns_pred[idx], worst_pred[idx]


def main():
    cov = load(os.path.join(RESULTS_DIR, 'lightcone_cover.json'))['results']

    summary = {'families': {}, 'ratios': {}}

    for fam, rows in cov.items():
        if len(rows) < 3:
            summary['families'][fam] = {'note': 'too few n points to fit', 'n_points': len(rows)}
            continue
        ns, worst, worst_sem, typical, causal = cover_curve(rows)
        fit = fit_scaling(ns, worst)
        summary['families'][fam] = {
            'n_grid': ns,
            'worst_over_n': worst,
            'worst_over_n_sem': worst_sem,
            'typical_over_n': typical,
            'causal_over_n': causal,
            'scaling_fit': fit,
        }

    measured_fns = {
        'prism': measured_prism,
        'cycle': measured_cycle,
        'star': measured_star,
        'complete': measured_complete,
        'random_regular': measured_random_regular,
        'clique_path': measured_clique_path,
    }

    for fam, fn in measured_fns.items():
        if fam not in summary['families'] or 'n_grid' not in summary['families'][fam]:
            continue
        ns_pred = summary['families'][fam]['n_grid']
        worst_pred = summary['families'][fam]['worst_over_n']
        measured = fn()
        rows = []
        for n, g_meas in sorted(measured.items()):
            n_near, g_pred = nearest_predicted(ns_pred, worst_pred, n)
            if abs(n_near - n) > 0.25 * n:  # too far to compare meaningfully
                continue
            rows.append({
                'n': n,
                'n_predicted_at': int(n_near),
                'measured_g_per_site': g_meas,
                'predicted_maxsite_cover_per_site': g_pred,
                'ratio_measured_over_predicted': g_meas / g_pred if g_pred else None,
            })
        summary['ratios'][fam] = rows

    # Merge into the single results file the task asks everything to land
    # in, rather than splitting into a second file.
    combined_path = os.path.join(RESULTS_DIR, 'lightcone_cover.json')
    combined = load(combined_path)
    combined['analysis'] = summary
    with open(combined_path, 'w') as f:
        json.dump(combined, f, indent=1)
    print(f'merged analysis into {combined_path}')

    # console summary
    for fam, info in summary['families'].items():
        if 'scaling_fit' not in info:
            continue
        best = info['scaling_fit']['best']
        r2 = info['scaling_fit'][best]['r2']
        pw = info['scaling_fit']['power']
        print(f'{fam:16s} best-fit class: {best:8s} R^2={r2:.4f}  '
              f'(ln_n R2={info["scaling_fit"]["ln_n"]["r2"]:.4f}, '
              f'sqrt_n R2={info["scaling_fit"]["sqrt_n"]["r2"]:.4f}, '
              f'n R2={info["scaling_fit"]["n"]["r2"]:.4f})  '
              f'free power fit: p={pw["p"]:.2f} R^2={pw["r2"]:.4f}')

    print()
    for fam, rows in summary['ratios'].items():
        print(f'--- {fam} measured/predicted ratio ---')
        for r in rows:
            print(f'  n={r["n"]:>5} (pred@n={r["n_predicted_at"]}): '
                  f'measured={r["measured_g_per_site"]:.3f} '
                  f'predicted={r["predicted_maxsite_cover_per_site"]:.3f} '
                  f'ratio={r["ratio_measured_over_predicted"]:.3f}')


if __name__ == '__main__':
    main()
