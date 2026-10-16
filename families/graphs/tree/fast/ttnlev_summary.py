#!/usr/bin/env python3
"""ttnlev_summary.py -- final table from ladder logs.
For each (geo, q, chi_max, alpha) run: lam = min over levels (a rigorous upper bound if the Ritz
solves are converged), val_inf = Aitken extrapolation of the last three regular levels in L.
Usage: python ttnlev_summary.py results/ttnlev_*_f.jsonl results/ttnlev_*_k.jsonl"""
import sys, json, collections
import numpy as np


def tail(v):
    v = list(v)
    if len(v) < 3:
        return v[-1], np.nan
    d1, d2 = v[-1] - v[-2], v[-2] - v[-3]
    if d2 == 0 or d1 / d2 <= 0 or d1 / d2 >= 0.9:
        return v[-1], abs(d1)
    r = d1 / d2
    return v[-1] + d1 * r / (1 - r), abs(d1 * r / (1 - r))


def main(files):
    runs = collections.defaultdict(dict)
    for fn in files:
        for l in open(fn):
            if not l.startswith('{'):
                continue
            r = json.loads(l)
            runs[(r['geo'], r['q'], r['chi_max'], r.get('alpha', 0.0), r['eps'] if r['eps'] > 1e-39 else 0)][r['L']] = r
    for k in sorted(runs):
        rr = runs[k]
        Ls = sorted(rr)
        reg = [L for L in Ls if L >= 5 and (L == 5 or abs(rr[L]['val'] / rr[L - 1]['val'] - 1) < 0.2 if L - 1 in rr else True)]
        # drop levels after the first glitch
        good = []
        for L in Ls:
            if L < 5:
                continue
            if good and abs(rr[L]['val'] / rr[good[-1]]['val'] - 1) > 0.2:
                break
            good.append(L)
        if not good:
            continue
        v = [rr[L]['val'] for L in good]
        ve, vt = tail(v)
        lam = min(rr[L]['lam'] for L in good)
        print(f"{k[0]:6s} q={k[1]:g} chi={k[2]:3d} alpha={k[3]:g} Lmax={good[-1]:2d} T={rr[good[-1]]['T']:6.0f}s "
              f"lam<={lam:.12f} val_last={v[-1]:.6f} val_inf={ve:.6f}(tail {vt:.1e})")


if __name__ == '__main__':
    main(sys.argv[1:])
