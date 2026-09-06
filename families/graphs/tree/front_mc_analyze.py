#!/usr/bin/env python3
"""Analysis pass over results/front_mc/*.npz -> the tables front_mc.md quotes."""
import numpy as np
from scipy import stats

RESDIR = 'results/front_mc'
MU = {2: 0.3363, 8: 0.8497}


def rate_a(q):
    return q * q / (q * q + 1.0)


def load(q, n, probe):
    return np.load(f'{RESDIR}/q{q}_n{n}_{probe}.npz')


def tail_slope(tau_flat, lo=1e-3, hi=1e-2):
    s = np.sort(tau_flat)
    N = len(s)
    surv = (N - np.arange(N)) / N
    mask = (surv <= hi) & (surv >= lo)
    if mask.sum() < 5:
        return np.nan
    t_fit = s[mask]
    y = np.log(surv[mask])
    A = np.vstack([t_fit, np.ones_like(t_fit)]).T
    slope, _ = np.linalg.lstsq(A, y, rcond=None)[0]
    return slope


def arrival_stats(q, n, probe):
    d = load(q, n, probe)
    tau = d['tau_far'].flatten()
    tau = tau[~np.isnan(tau)]
    k = int(d['hmax'])
    a = rate_a(q)
    mean_emp = tau.mean()
    q999_emp = np.quantile(tau, 0.999)
    mean_gam = k / a
    q999_gam = stats.gamma.ppf(0.999, a=k, scale=1 / a)
    slope_emp = tail_slope(tau)
    return dict(k=k, mean_emp=mean_emp, mean_gam=mean_gam,
                q999_emp=q999_emp, q999_gam=q999_gam,
                slope_emp=slope_emp, slope_theory=-a)


def R_w_curve(q, n, probe, which):
    d = load(q, n, probe)
    times = d['times']
    q2 = q * q
    if which == 'far':
        D = d['D_far']
        tau = d['tau_far']
    else:
        D = d['D_par']
        tau = d['tau_par'][:, None]
    R = tau.shape[0]
    out_t, out_R = [], []
    for t in [5, 10, 20, 30, 40, 50]:
        i = int(np.argmin(np.abs(times - t)))
        surv_per_site = np.mean(np.where(np.isnan(tau), 0.0, tau) > t, axis=0)
        # P(tau>t): nan means never arrived by t_max -> treat as arrived-by-tmax
        # unknown; approximate arrived if tau observed and <=t, else count as
        # "not yet arrived" only if truly nan (never arrived in whole run).
        arrived_by_t = (~np.isnan(tau)) & (tau <= t)
        p_tau_gt_t = 1.0 - arrived_by_t.mean(axis=0)
        p_tau_gt_t = p_tau_gt_t.mean()
        Rw = D[i] - p_tau_gt_t * (1 - 1.0 / q2)
        out_t.append(times[i])
        out_R.append(Rw)
    return np.array(out_t), np.array(out_R)


def R_w_slope(q, n, probe, which):
    d = load(q, n, probe)
    times = d['times']
    q2 = q * q
    D = d['D_far'] if which == 'far' else d['D_par']
    tau = d['tau_far'] if which == 'far' else d['tau_par'][:, None]
    Rw = np.empty_like(times)
    for i, t in enumerate(times):
        arrived_by_t = (~np.isnan(tau)) & (tau <= t)
        p_tau_gt_t = (1.0 - arrived_by_t.mean(axis=0)).mean()
        Rw[i] = D[i] - p_tau_gt_t * (1 - 1.0 / q2)
    absR = np.abs(Rw)
    floor = np.median(absR[times > 0.8 * times.max()])
    mask = (absR > 3 * floor) & (times > times.max() * 0.3)
    if mask.sum() < 5:
        return np.nan, floor
    A = np.vstack([times[mask], np.ones(mask.sum())]).T
    slope, _ = np.linalg.lstsq(A, np.log(absR[mask]), rcond=None)[0]
    return slope, floor


def S_stats(q, n, probe):
    d = load(q, n, probe)
    times, S = d['times'], d['S']
    floor = np.median(S[times > 0.85 * times.max()])

    def tstar(level):
        mask = S > max(3 * floor, 0)
        idx = np.where((S[:-1] > level) & (S[1:] <= level))[0]
        if len(idx) == 0:
            return np.nan
        i = idx[-1]
        t0, t1 = times[i], times[i + 1]
        s0, s1 = S[i], S[i + 1]
        if s0 <= 0 or s1 <= 0:
            return np.nan
        frac = (np.log(level) - np.log(s0)) / (np.log(s1) - np.log(s0))
        return t0 + frac * (t1 - t0)

    t_1e2 = tstar(1e-2)
    t_1e3 = tstar(1e-3)
    mask = (S > 3 * floor) & (times > times.max() * 0.15)
    slope = np.nan
    if mask.sum() >= 5:
        A = np.vstack([times[mask], np.ones(mask.sum())]).T
        slope, _ = np.linalg.lstsq(A, np.log(S[mask]), rcond=None)[0]
    return dict(floor=floor, t_1e2=t_1e2, t_1e3=t_1e3, slope=slope)


if __name__ == '__main__':
    import json
    out = {}
    for q in (2, 8):
        for n in (15, 31, 63, 127):
            for probe in ('leaf', 'root'):
                key = f'q{q}_n{n}_{probe}'
                arr = arrival_stats(q, n, probe)
                rf_s, rf_floor = R_w_slope(q, n, probe, 'far')
                rp_s, rp_floor = R_w_slope(q, n, probe, 'par')
                s_s = S_stats(q, n, probe)
                _, Rw_far_tbl = R_w_curve(q, n, probe, 'far')
                _, Rw_par_tbl = R_w_curve(q, n, probe, 'par')
                out[key] = dict(arrival=arr,
                                 Rw_far_slope=rf_s, Rw_far_floor=rf_floor,
                                 Rw_par_slope=rp_s, Rw_par_floor=rp_floor,
                                 Rw_far_table=Rw_far_tbl.tolist(),
                                 Rw_par_table=Rw_par_tbl.tolist(),
                                 S=s_s)
    print(json.dumps(out, indent=1, default=float))
