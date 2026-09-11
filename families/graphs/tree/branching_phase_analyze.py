#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Analysis for branching_phase.py output: fits g(q), martingale W, tail
exponent beta, and the clock-coefficient comparison. Prints a plain-text
report; no plotting.
"""
import argparse
import glob

import numpy as np

MU = {2: 0.3392, 3: 0.55237, 4: 0.67173, 8: 0.8497}

# q_sweep.md section 4, leaf 7->15 increment (nats)
LEAF_7_15 = {2: 2.673, 3: 3.292, 4: 3.677, 8: 4.193}


def fit_g(times, Zmean, Fmean, h, stop_margin=2, z_lo=5.0, z_hi_frac=0.3):
    """Linear fit of ln(Zmean) vs t over the window Z in [z_lo, z_hi_frac*n]
    and front mean < h - stop_margin - 0.5 (safety margin below the stop
    condition itself)."""
    Zmean = np.asarray(Zmean)
    Fmean = np.asarray(Fmean)
    times = np.asarray(times)
    n = 2 ** (h + 1) - 1
    z_hi = z_hi_frac * n
    mask = (Zmean >= z_lo) & (Zmean <= z_hi) & (Fmean < h - stop_margin - 0.5)
    if mask.sum() < 3:
        return None, None, mask
    A = np.vstack([times[mask], np.ones(mask.sum())]).T
    slope, intercept = np.linalg.lstsq(A, np.log(Zmean[mask]), rcond=None)[0]
    return slope, intercept, mask


def fit_rate(times, y, mask):
    """Generic linear fit of y vs t over mask (for front radius, wall count
    growth rates -- NOT log, front/wall grow ~linearly in t once past the
    initial transient, so fit y vs t directly)."""
    times = np.asarray(times)
    y = np.asarray(y)
    if mask.sum() < 3:
        return None, None
    A = np.vstack([times[mask], np.ones(mask.sum())]).T
    slope, intercept = np.linalg.lstsq(A, y[mask], rcond=None)[0]
    return slope, intercept


def analyze_file(path):
    d = np.load(path)
    q = int(d['q'])
    h = int(d['h'])
    n = int(d['n'])
    R = int(d['R'])
    times = d['times']
    Zmean = d['Zmean']
    Fmean = d['Fmean']
    Wmean = d['Wmean']
    Z_sample = d['Z_sample']  # (n_checkpoints, R)

    g, intercept_g, mask_g = fit_g(times, Zmean, Fmean, h)
    front_rate, _ = fit_rate(times, Fmean, mask_g if mask_g is not None else
                              np.zeros_like(times, dtype=bool))
    wall_rate, _ = fit_rate(times, Wmean, mask_g if mask_g is not None else
                             np.zeros_like(times, dtype=bool))

    out = dict(q=q, h=h, n=n, R=R, t_final=times[-1], g=g,
               front_rate=front_rate, wall_rate=wall_rate,
               n_fit_pts=int(mask_g.sum()) if mask_g is not None else 0)

    if g is not None and g > 0:
        # martingale W_t = Z_t * exp(-g t) at the LAST usable checkpoint
        # (largest t still within the fit window) -- best-estimated W sample
        idx_last = np.where(mask_g)[0][-1]
        t_w = times[idx_last]
        Z_w = Z_sample[idx_last]
        W = Z_w * np.exp(-g * t_w)
        out['t_w'] = t_w
        out['W_mean'] = W.mean()
        out['W_var'] = W.var()
        qs = [1, 5, 10, 25, 50, 75, 90, 99]
        out['W_quantiles'] = {p: np.quantile(W, p / 100.0) for p in qs}

        # left-tail exponent beta from P(W<w) ~ w^beta
        Wpos = W[W > 0]
        Wpos_sorted = np.sort(Wpos)
        Rn = len(Wpos_sorted)
        # empirical CDF via rank/Rn
        cdf = np.arange(1, Rn + 1) / Rn
        # use smallest 1-2 decades with enough points: take w in
        # [quantile(0.5%), quantile(10%)] as default window
        lo_q, hi_q = 0.005, 0.10
        lo_i = max(1, int(lo_q * Rn))
        hi_i = int(hi_q * Rn)
        if hi_i > lo_i + 10:
            w_win = Wpos_sorted[lo_i:hi_i]
            cdf_win = cdf[lo_i:hi_i]
            A = np.vstack([np.log(w_win), np.ones(len(w_win))]).T
            beta, _ = np.linalg.lstsq(A, np.log(cdf_win), rcond=None)[0]
            out['beta'] = beta
            out['beta_w_range'] = (w_win[0], w_win[-1])
            out['beta_n_pts'] = len(w_win)
            # sensitivity: alternate window (1%-20%)
            lo_i2 = max(1, int(0.01 * Rn))
            hi_i2 = int(0.20 * Rn)
            if hi_i2 > lo_i2 + 10:
                w_win2 = Wpos_sorted[lo_i2:hi_i2]
                cdf_win2 = cdf[lo_i2:hi_i2]
                A2 = np.vstack([np.log(w_win2), np.ones(len(w_win2))]).T
                beta2, _ = np.linalg.lstsq(A2, np.log(cdf_win2), rcond=None)[0]
                out['beta_alt'] = beta2

        mu = MU.get(q)
        if mu is not None and g > 0:
            alpha = mu / g
            out['alpha'] = alpha
            out['mu'] = mu
            out['coef_pred'] = (alpha + 0.5) / mu
        leaf_incr = LEAF_7_15.get(q)
        if leaf_incr is not None and mu is not None:
            out['coef_emp'] = leaf_incr / (mu * np.log(2))

    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--pattern', type=str,
                     default='results/branching_phase/*.npz')
    args = ap.parse_args()
    files = sorted(glob.glob(args.pattern))
    results = []
    for f in files:
        try:
            r = analyze_file(f)
            results.append(r)
        except Exception as e:
            print(f"FAILED {f}: {e}")
    for r in results:
        print("=" * 70)
        print(f"q={r['q']} h={r['h']} n={r['n']} R={r['R']} "
              f"t_final={r['t_final']:.3f} n_fit_pts={r['n_fit_pts']}")
        print(f"  g={r.get('g')}, front_rate={r.get('front_rate')}, "
              f"wall_rate={r.get('wall_rate')}")
        if 'alpha' in r:
            print(f"  mu={r['mu']} alpha=mu/g={r['alpha']:.4f}")
            print(f"  W: t_w={r['t_w']:.3f} mean={r['W_mean']:.4f} "
                  f"var={r['W_var']:.4f}")
            print(f"  W quantiles: {r['W_quantiles']}")
            if 'beta' in r:
                print(f"  beta(tail, w in {r['beta_w_range']}, "
                      f"n={r['beta_n_pts']}) = {r['beta']:.4f}"
                      + (f" (alt window: {r['beta_alt']:.4f})"
                         if 'beta_alt' in r else ""))
            if 'coef_pred' in r:
                print(f"  clock coef predicted (alpha+.5)/mu = "
                      f"{r['coef_pred']:.4f}")
            if 'coef_emp' in r:
                print(f"  clock coef empirical (leaf7->15/(mu ln2)) = "
                      f"{r['coef_emp']:.4f}")


if __name__ == '__main__':
    main()
