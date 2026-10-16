#!/usr/bin/env python3
"""ttnlev_analyze.py -- tabulate ladder runs: lam_L, val_L per level, geometric (Aitken) tail in L,
and the spread over eps.   Usage: python ttnlev_analyze.py results/ttnlev_*_prod.jsonl"""
import sys, json, collections
import numpy as np


def aitken(v):
    v = np.asarray(v, float)
    if len(v) < 3:
        return v[-1], abs(v[-1] - v[-2]) if len(v) > 1 else np.nan
    d1, d2 = v[-1] - v[-2], v[-2] - v[-3]
    if d2 == 0 or d1 / d2 <= 0 or d1 / d2 >= 0.95:
        return v[-1], abs(d1) / (1 - 0.95)
    r = d1 / d2
    return v[-1] + d1 * r / (1 - r), abs(d1 * r / (1 - r))


def main(files):
    rows = []
    for fn in files:
        rows += [json.loads(l) for l in open(fn) if l.strip().startswith('{')]
    d = collections.defaultdict(dict)
    for r in rows:
        d[(r['geo'], r['q'], r['eps'], r.get('gmax', 0.0))][r['L']] = r
    for k in sorted(d):
        rr = d[k]
        Ls = sorted(rr)
        lam = [rr[L]['lam'] for L in Ls]
        val = [rr[L]['val'] for L in Ls]
        ve, vt = aitken(val[3:]) if len(val) > 5 else (val[-1], np.nan)
        T = rr[Ls[-1]]['T']
        print(f"{k[0]:6s} q={k[1]:g} eps={k[2]:.0e} Lmax={Ls[-1]} c={[rr[L]['chi'] for L in Ls[4:7]]} T={T:6.0f}s "
              f"lam_min={min(lam):.12f} val_last={val[-1]:.6f} val_inf~{ve:.6f}(+-{vt:.1e})")
        print('      val_L:', ' '.join(f'{L}:{rr[L]["val"]:.6f}' for L in Ls if L >= 3))


if __name__ == '__main__':
    main(sys.argv[1:])
