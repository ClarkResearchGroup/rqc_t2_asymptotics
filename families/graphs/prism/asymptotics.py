#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Asymptotic-form guesser for `graphs/prism` `additive_strong` (PATTERN.md).

Reads:
  - families/graphs/prism/results/exact_addstrong.json   (n=6..16, both sectors)
  - families/graphs/lps/results/rank_r_sweep_n{n}__graphs_prism.json
    for n in RANK_NS (rank-8 Krylov eigenvalues `lam`, `legal_ranks`,
    `T_reach_by_r`), owned by families/graphs/lps -- read-only here.

Does NOT solve anything new: it reads what the two drivers already produced
and (a) picks the true dominant mode `lambda_1(n)` per sector (PATTERN 15:
"first eigenvalue with amplitude at the label" -- the multiplet-safe legal
rank whose `T_reach_by_r` has converged, not necessarily `lam[0]`), (b) fits
`n(1-lambda_1)` against a few closed-form candidates (PATTERN 2, step 2 in
the procedure), (c) extracts the amplitude `A(n)` from the exact eps(T) curves by
regressing at *fixed* slope `ln(lambda_1)` over the flattest available
window (PATTERN 11, 18-19), and (d) tests power-law vs exponential growth of
`A(n)`.

Writes families/graphs/prism/results/asymptotics.json (gitignored).

    python families/graphs/prism/asymptotics.py
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
EXACT_PATH = os.path.join(HERE, 'results', 'exact_addstrong.json')
LPS_RESULTS = os.path.join(REPO, 'families', 'graphs', 'lps', 'results')
RANK_NS = (12, 16, 18, 20, 22)          # extend here as more sweeps land
OUT_PATH = os.path.join(HERE, 'results', 'asymptotics.json')

Q = 2
C_Q = Q / (Q**2 + 1)                    # cycle theory's c_q, families/graphs/cycle/theory.tex


def load_rank_sweeps():
    data = {}
    for n in RANK_NS:
        p = os.path.join(LPS_RESULTS, f'rank_r_sweep_n{n}__graphs_prism.json')
        if not os.path.exists(p):
            continue
        d = json.load(open(p))
        for row in d['rows']:
            data[(n, row['sector'])] = row
    return data


def true_lambda1(row, tol=0.15):
    """PATTERN 15: the first eigenvalue *with amplitude at the label* --
    not necessarily lam[0]. Diagnosed from T_reach_by_r convergence: a
    top-of-list degenerate cluster that is `illegal` at rank 1 (splits the
    multiplet) can still carry ~zero *net* amplitude at this particular
    probe label, in which case truncating right after that cluster gives a
    T_reach wildly off from the converged (full-rank) value -- order-100%
    relative error, distinct in scale from the few-percent error a
    genuinely-dominant single mode gives at rank 1 (that error is from
    dropping *subleading* modes, not from missing the leading one; finite
    eps=1e-3 still has non-negligible subleading-mode contribution).
    `tol=0.15` separates the two regimes cleanly on this family's data
    (observed: ~2-8% for "right mode, just needs more terms" vs ~40-50%
    for "top cluster has ~zero amplitude here").
    """
    lam = row['lam']
    trbr = row['T_reach_by_r']
    ranks_sorted = sorted(int(k) for k in trbr)
    converged = trbr[str(ranks_sorted[-1])]
    legal = row['legal_ranks']
    idx = None
    for r in legal:
        if converged != 0 and abs(trbr[str(r)] - converged) / abs(converged) < tol:
            idx = r - 1
            break
    if idx is None:
        idx = legal[0] - 1
    return lam[idx], idx


def flat_window(Ts, ln_eps, ln_l1, tol=1e-4, min_pts=3):
    """Local rate (ln_eps[i+1]-ln_eps[i])/(T[i+1]-T[i]) flat to `tol`
    against ln_l1, largest-T end of the run (PATTERN 11). Falls back to the
    best (smallest-residual) window of size `min_pts` if nothing is flat to
    `tol` -- flagged in the caller.
    """
    rates = []
    for i in range(len(Ts) - 1):
        rates.append((ln_eps[i + 1] - ln_eps[i]) / (Ts[i + 1] - Ts[i]))
    flat_idx = [i for i, rt in enumerate(rates) if abs(rt - ln_l1) < tol]
    if len(flat_idx) >= min_pts:
        return flat_idx[-min_pts:], True
    # fallback: last min_pts intervals available (closest to convergence,
    # since rate empirically approaches ln_l1 monotonically from below at
    # large T for this family)
    return list(range(max(0, len(rates) - min_pts), len(rates))), False


def fit_amplitude(Ts, eps, ln_l1):
    import statistics
    ln_eps = [math.log(e) for e in eps]
    idx, is_flat = flat_window(Ts, ln_eps, ln_l1)
    window_T = [Ts[i + 1] for i in idx]  # right endpoint of each flat interval
    A_vals = [math.exp(ln_eps[Ts.index(t)] - ln_l1 * t) for t in window_T]
    A_mean = statistics.mean(A_vals)
    A_relspread = (max(A_vals) - min(A_vals)) / A_mean if A_mean else float('nan')
    return dict(window_T=window_T, A_vals=A_vals, A=A_mean,
                A_relspread=A_relspread, is_flat=is_flat)


def lstsq3(xs, ys):
    """Least squares fit y = a + b*x1 + c*x2 via normal equations, no numpy
    dependency (this env's system python lacks it; keep this script
    runnable without extra deps)."""
    import itertools
    n = len(xs)
    X = [[1.0, x[0], x[1]] for x in xs]
    XtX = [[sum(X[k][i] * X[k][j] for k in range(n)) for j in range(3)] for i in range(3)]
    Xty = [sum(X[k][i] * ys[k] for k in range(n)) for i in range(3)]
    # solve 3x3 via Cramer's rule
    def det3(m):
        return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])
                - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
                + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))
    D = det3(XtX)
    coef = []
    for col in range(3):
        M = [row[:] for row in XtX]
        for row in range(3):
            M[row][col] = Xty[row]
        coef.append(det3(M) / D)
    resid = [ys[k] - (coef[0] + coef[1]*X[k][1] + coef[2]*X[k][2]) for k in range(n)]
    return coef, resid


def linfit(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx)**2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    resid = [y - (a + b * x) for x, y in zip(xs, ys)]
    return a, b, resid


def main():
    exact = json.load(open(EXACT_PATH))
    rows_exact = {(r['n'], r['sector']): r for r in exact['rows']}
    sweeps = load_rank_sweeps()

    ns_available = sorted({n for (n, sec) in sweeps})
    sectors = ('same', 'mixed')

    # -- lambda_1 table --------------------------------------------------
    lam1_table = {}
    for n in ns_available:
        for sec in sectors:
            row = sweeps.get((n, sec))
            if row is None:
                continue
            l1, idx0 = true_lambda1(row)
            lam1_table[(n, sec)] = dict(lambda1=l1, lam_index=idx0,
                                         lam_top4=row['lam'][:4],
                                         legal_ranks=row['legal_ranks'],
                                         illegal_ranks=row['illegal_ranks'])

    # -- rate fits: n(1-lambda1) = a + b/n + c/n^2, and same in m=n/2 ----
    rate_fits = {}
    for sec in sectors:
        ns = [n for n in ns_available if (n, sec) in lam1_table]
        if len(ns) < 3:
            continue
        y_n = [n * (1 - lam1_table[(n, sec)]['lambda1']) for n in ns]
        coef_n, resid_n = lstsq3([(1.0/n, 1.0/n**2) for n in ns], y_n)
        ms = [n / 2 for n in ns]
        y_m = [m * (1 - lam1_table[(n, sec)]['lambda1']) for n, m in zip(ns, ms)]
        coef_m, resid_m = lstsq3([(1.0/m, 1.0/m**2) for m in ms], y_m)

        # candidates evaluated pointwise, residual reported at every n
        cand = {}
        for n, m in zip(ns, ms):
            l1 = lam1_table[(n, sec)]['lambda1']
            empirical_n = n * (1 - l1)
            empirical_m = m * (1 - l1)
            candA = 2 * (1 - 2 * C_Q * math.cos(math.pi / n))   # cycle form, argument n
            candB = 2 * (1 - 2 * C_Q * math.cos(math.pi / m))   # cycle form, argument m (ring size)
            cand[n] = dict(empirical_n=empirical_n, empirical_m=empirical_m,
                            cycle_form_arg_n=candA, resid_arg_n=empirical_n - candA,
                            cycle_form_arg_m=candB, resid_arg_m=empirical_m - candB)
        rate_fits[sec] = dict(ns=ns,
                               fit_n_a_b_c=coef_n, fit_n_resid=resid_n,
                               fit_m_a_b_c=coef_m, fit_m_resid=resid_m,
                               candidates_by_n=cand)

    # -- amplitude fits (only where exact curve AND lambda1 both exist) -
    amp_fits = {}
    for n in sorted(set(n for (n, _s) in rows_exact) & set(ns_available)):
        for sec in sectors:
            if (n, sec) not in lam1_table or (n, sec) not in rows_exact:
                continue
            l1 = lam1_table[(n, sec)]['lambda1']
            ln_l1 = math.log(l1)
            r = rows_exact[(n, sec)]
            Ts = sorted(int(k) for k in r['eps_curve'])
            eps = [r['eps_curve'][str(t)] for t in Ts]
            fit = fit_amplitude(Ts, eps, ln_l1)
            amp_fits[(n, sec)] = fit

    # power vs exponential growth of A(n), per sector
    growth_fits = {}
    for sec in sectors:
        pts = sorted((n, amp_fits[(n, sec)]['A']) for (n, s) in amp_fits if s == sec
                     for n in [n] if (n, sec) in amp_fits)
        pts = [(n, amp_fits[(n, sec)]['A']) for n in ns_available if (n, sec) in amp_fits]
        if len(pts) < 2:
            growth_fits[sec] = dict(note='fewer than 2 usable (n, A) points', points=pts)
            continue
        ln_n = [math.log(n) for n, _ in pts]
        ln_A = [math.log(A) for _, A in pts]
        n_vals = [n for n, _ in pts]
        a_p, p_pow, resid_pow = linfit(ln_n, ln_A)   # ln A = a_p + p*ln n  (power law)
        a_e, g_exp, resid_exp = linfit(n_vals, ln_A)  # ln A = a_e + g*n     (exponential)
        growth_fits[sec] = dict(points=pts,
                                 power_law=dict(ln_prefactor=a_p, power=p_pow, resid=resid_pow),
                                 exponential=dict(ln_prefactor=a_e, rate=g_exp, resid=resid_exp),
                                 note=('only %d points: both forms fit exactly / '
                                       'cannot discriminate' % len(pts)) if len(pts) <= 2 else '')

    out = dict(
        generated_by='families/graphs/prism/asymptotics.py',
        q=Q, c_q=C_Q,
        lambda1_table={f'{n}_{sec}': v for (n, sec), v in lam1_table.items()},
        rate_fits=rate_fits,
        amplitude_fits={f'{n}_{sec}': v for (n, sec), v in amp_fits.items()},
        growth_fits=growth_fits,
    )
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, 'w') as f:
        json.dump(out, f, indent=1, default=str)
    print('wrote', OUT_PATH)


if __name__ == '__main__':
    main()
