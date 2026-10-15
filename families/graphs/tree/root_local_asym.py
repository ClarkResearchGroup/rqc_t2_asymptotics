#!/usr/bin/env python3
"""
root_local_asym.py -- weak_asym.py's two-class model with ALL constants a priori:
rates mu, nu2 (n -> inf), band weight W_B = omega_inf (n+1)/4, and now the root
constants w_R(inf), a_R(inf) from root_local (results/root_local/summary.json)
instead of the per-n measured w_R, a_R.  Same references (exact crossings, else the
validated mode-sum curves) and the same n = 11..31 test set as weak_asym.py.
Prints max / mean |err| of T per row and per eps, for
  (b) a-priori W_B, measured w_R, a_R   (weak_asym's previous a-priori model)
  (c) a-priori W_B, w_R(inf), a_R(inf)  (fully a priori)
Output: results/root_local/asym_apriori.json
"""
import os, glob, json
import numpy as np
import weak_asym as WA

HERE = os.path.dirname(os.path.abspath(__file__))
SUM = os.path.join(HERE, 'results', 'root_local', 'summary.json')


def main():
    summ = json.load(open(SUM))
    WR = {int(k): v['w'] for k, v in summ['inf'].items()}
    AR = {int(k): v['a_R'] for k, v in summ['inf'].items()}
    exact = {(r['n'], r['q']): r['crossing'] for r in json.load(open(WA.EXACT))}
    errs, rows = {}, []
    for q in (2, 3, 4, 8):
        files = sorted(glob.glob(os.path.join(WA.RES, f'anatomy_n*_q{q}.json')),
                       key=lambda s: int(s.split('_n')[1].split('_')[0]))
        for fn in files:
            r = json.load(open(fn))
            n = r['n']
            if n < 11:
                continue
            ms = r['modes']
            wR_m, aR_m = ms[0]['w'], ms[0]['w'] ** 0.5 * ms[0]['Eabs']
            lR = np.log1p(-WA.MU[q] / (n - 1)) * (n - 1)
            lB = np.log1p(-WA.NU2[q] / (n - 1)) * (n - 1)
            WBa = WA.OMEGA[q] * (n + 1) / 4

            def mk(wR, aR, W):
                return (lambda t: wR * np.exp(lR * t) + W * np.exp(lB * t),
                        lambda t: np.sqrt((aR * np.exp(lR * t)) ** 2 + WA.CZ ** 2 * W * np.exp(2 * lB * t)))
            models = {'b': mk(wR_m, aR_m, WBa), 'c': mk(WR[q], AR[q], WBa)}
            ts = {c['t']: c for c in r['curves']}
            tt = np.array(sorted(ts))

            def from_curve(key, eps):
                ys = np.array([ts[t][key] for t in tt])
                i = np.flatnonzero(ys <= eps)
                if i.size == 0 or i[0] == 0:
                    return None
                i = i[0]
                f = (np.log(ys[i - 1]) - np.log(eps)) / (np.log(ys[i - 1]) - np.log(ys[i]))
                return float((tt[i - 1] + f * (tt[i] - tt[i - 1])) * (n - 1))
            row = dict(n=n, q=q, cmp={})
            for key, ki in (('anticoncentration', 0), ('additive_weak', 1)):
                for eps in (0.1, 0.01, 0.001, 1e-6):
                    ex = exact.get((n, q), {}).get(key, {}).get(str(eps))
                    if ex is None:
                        ex = from_curve('anti' if key.startswith('anti') else 'L1', eps)
                    if ex is None:
                        continue
                    for mname, mod in models.items():
                        T = WA.solve(mod[ki], eps) * (n - 1)
                        rel = 100 * (T / ex - 1)
                        row['cmp'][f'{key}@{eps}@{mname}'] = dict(exact=ex, model=T, rel_pct=rel)
                        errs.setdefault((key, mname), []).append((rel, q, n, eps))
            rows.append(row)
    out = {}
    for (key, mname), v in sorted(errs.items()):
        a = np.array([x[0] for x in v])
        i = int(np.argmax(np.abs(a)))
        small = np.array([x[0] for x in v if x[3] <= 1e-3])
        out[f'{key}/{mname}'] = dict(N=len(a), max_abs=float(np.abs(a).max()), at=v[i][1:],
                                     signed=float(a[i]), mean_abs=float(np.abs(a).mean()),
                                     max_abs_eps_le_1e3=float(np.abs(small).max()))
        print(f'{key:18s} model {mname}: N={len(a)} max|err|={np.abs(a).max():5.2f}% '
              f'(q,n,eps)={v[i][1:]} signed {a[i]:+.2f}; mean|err|={np.abs(a).mean():.2f}%; '
              f'max|err| eps<=1e-3: {np.abs(small).max():.2f}%')
    json.dump(dict(summary=out, rows=rows, w_R_inf=WR, a_R_inf=AR),
              open(os.path.join(HERE, 'results', 'root_local', 'asym_apriori.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
