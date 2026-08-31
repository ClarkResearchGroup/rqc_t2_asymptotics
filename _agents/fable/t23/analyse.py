#!/usr/bin/env python3
"""Analysis of the deep sweep: slope test (2a vs fitted), zero-parameter
formula residuals, and the residual's decay along the path."""
import json, sys
from math import log, log10, exp, pi
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import deep_sweep as ds


def load(q):
    if q == 2:
        blob = json.loads((HERE/'deep_sweep.json').read_text())
        blob4 = json.loads((HERE/'deep_sweep_q2_4096.json').read_text())
        blob['ns'].update(blob4['ns'])
    else:
        blob = json.loads((HERE/'deep_sweep_q3.json').read_text())
    return blob


def T_formula(n, q, eps, cc, slope_factor=2.0, origin=0.0):
    """Solve  eps = slope_factor*a*(tau1 - origin) * K(n) * lam_*^T  for T."""
    lstar = ds.lam_star(n, q)
    la = ds.log_amp_fluid_half(n, q)
    L = log(1.0/lstar)
    T = (log(1.0/eps) + la)/L + cc['S']*log(n)*0.0 + 20.0   # crude start
    for _ in range(200):
        tau1 = T - cc['S']*log(n)
        lin = slope_factor*cc['a']*(tau1 - origin)
        if lin <= 0:
            lin = 1e-9
        Tn = (log(lin) + la + log(1.0/eps))/L
        if abs(Tn - T) < 1e-13:
            T = Tn
            break
        T = Tn
    return T


def analyse(q):
    blob = load(q)
    cc = blob['consts']
    two_a = 2.0*cc['a']
    print(f'==== q={q}:  derived a = {cc["a"]:.6f}, notion slope 2a = {two_a:.6f} ====')

    print('\n-- local slope of sqrt(kappa) vs tau_1, per decade pair --')
    ns = sorted(blob['ns'], key=int)
    for n in ns:
        rows = sorted(blob['ns'][n], key=lambda r: r['tau1'])
        t = np.array([r['tau1'] for r in rows])
        s = np.array([r['sqrt_kappa'] for r in rows])
        sl = np.diff(s)/np.diff(t)
        idx = [1, len(sl)//4, len(sl)//2, 3*len(sl)//4, len(sl) - 1]
        lab = '  '.join(f'{sl[i]:.4f}@t1={t[i]:.0f}' for i in idx)
        print(f'  n={int(n):5d}: {lab}')
    print(f'  target 2a = {two_a:.6f}   (fitted-window value in the doc: 1.3125*)')

    print('\n-- intercept  sqrt(kappa) - 2a*tau_1  (should converge per n) --')
    for n in ns:
        rows = sorted(blob['ns'][n], key=lambda r: r['tau1'])
        vals = [(r['tau1'], r['sqrt_kappa'] - two_a*r['tau1']) for r in rows]
        pick = [vals[2], vals[len(vals)//2], vals[-6], vals[-1]]
        lab = '  '.join(f'{c:+.4f}@t1={t:.0f}' for t, c in pick)
        print(f'  n={int(n):5d}: {lab}')

    print('\n-- zero-parameter formula residual T_form - T_exact (layers) --')
    header = [1, 2, 3, 6, 9, 12, 15, 20, 25, 30]
    print('  eps=1e-k, k: ' + ' '.join(f'{k:7d}' for k in header))
    resid = {}
    for n in ns:
        rows = {round(-log10(r['eps'])): r for r in blob['ns'][n]}
        line = []
        for k in header:
            r = rows.get(k)
            if r is None:
                line.append('     --')
                continue
            tf = T_formula(int(n), q, r['eps'], cc)
            resid[(int(n), k)] = tf - r['T']
            line.append(f'{tf - r["T"]:+7.3f}')
        print(f'  n={int(n):5d}:     ' + ' '.join(line))

    print('\n-- same, times tau_1 (bounded <-> residual = O(1/tau_1)) --')
    for n in ns:
        rows = {round(-log10(r['eps'])): r for r in blob['ns'][n]}
        line = []
        for k in header:
            r = rows.get(k)
            if r is None or (int(n), k) not in resid:
                line.append('     --')
                continue
            line.append(f'{resid[(int(n), k)]*r["tau1"]:+7.3f}')
        print(f'  n={int(n):5d}:     ' + ' '.join(line))
    return blob, resid


if __name__ == '__main__':
    analyse(2)
    print()
    analyse(3)
