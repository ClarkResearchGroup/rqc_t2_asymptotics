#!/usr/bin/env python3
"""Cross-checks for mu_series_exact.py.
(1) h=3 (n=15) exact series vs ARPACK on the full 2^14-1 subset space
    (mu_series.smallest_eig) at large q: residual must scale like p^(K+1).
(2) infinite-tree series vs the n->inf TTN values in results/muq/summary.json.
"""
import json
from fractions import Fraction
import mu_series as ms
from mu_series_exact import bloch, root_eigen_series


def series_val(c, p):
    return sum(float(ck) * p**k for k, ck in enumerate(c))


def main():
    K = 12
    P, H, _ = bloch(K, 3)
    c15 = root_eigen_series(H, K)
    _, E, _, ve = ms.complete_binary_tree(4)
    print("(1) n=15: series(K=12) vs ARPACK")
    for q in (16, 32, 64, 128):
        p = ms.p_of_q(q)
        mu = ms.smallest_eig(E, ve, p)
        r = mu - series_val(c15, p)
        print(f"  q={q:4d} p={p:.5f} mu={mu:.15f} resid={r:+.2e} resid/p^13={r/p**13:+.3g}")
    P, H, _ = bloch(K + 2, None)
    cinf = root_eigen_series(H, K + 2)
    rows = json.load(open('results/muq/summary.json'))['rows']
    print("(2) infinite tree: series(K=14) vs TTN n->inf mu")
    for r in rows:
        if r['q'] >= 3:
            p = r['p']
            s = series_val(cinf, p)
            print(f"  q={r['q']:6g} p={p:.4f} mu_ttn={r['mu']:.12f} series={s:.12f}"
                  f" diff={r['mu']-s:+.2e}  last term={float(cinf[-1])*p**14:.1e}")


if __name__ == '__main__':
    main()
