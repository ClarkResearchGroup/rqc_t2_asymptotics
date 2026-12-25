#!/usr/bin/env python3
"""
root_local_check.py -- exact finite-tree check of root_local's Walsh lumping (h = 2, 3;
n = 7, 15) against weak_anatomy.

The full lumped Walsh space (sector 'none', all Aut orbits) is the whole cube, so its
eigenvectors are parity-definite.  The lowest nonzero even mode, normalised under the full
product measure, has w_full = f(0)^2 / E_pi f^2; under weak_anatomy's even-class measure
w_even = pi(even) w_full, pi(even) = (1 + c^n)/2.  E|f| is computed on the label cube.
Output: results/root_local/check_finite.json
"""
import os, json, itertools
import numpy as np
import root_local as RL

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    out = []
    for q in (2, 3, 4, 8):
        P = RL.params(q)
        for h in (2, 3):
            n = 2 ** (h + 1) - 1
            ex = RL.RootExplorer(q, h, sector='none', Dfull=h)
            ex.grow(1e9)
            r, V = RL.solve(ex, k=4, with_S=False)
            # first mode with gap > 1e-8 and f(0) != 0 is the even root mode
            m = next(mm for mm in r['modes'] if mm['lam'] > 1e-8 and mm['w'] > 1e-8)
            pe = (1 + P['c'] ** n) / 2
            an = json.load(open(os.path.join(HERE, 'results', 'weak', f'anatomy_n{n}_q{q}.json')))
            m0 = an['modes'][0]
            rec = dict(q=q, h=h, n=n, gap=m['lam'], w_even=pe * m['w'], w_full=m['w'],
                       exact_gap=m0['gap'], exact_w=m0['w'],
                       rel_err_w=pe * m['w'] / m0['w'] - 1)
            out.append(rec)
            print(f"q={q} n={n}: gap {m['lam']:.6f} (anatomy {m0['gap']:.6f})  "
                  f"w_even {pe * m['w']:.6f} (anatomy {m0['w']:.6f})  rel {rec['rel_err_w']:+.1e}")
    json.dump(out, open(os.path.join(HERE, 'results', 'root_local', 'check_finite.json'), 'w'),
              indent=1)


if __name__ == '__main__':
    main()
