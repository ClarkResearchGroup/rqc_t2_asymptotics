#!/usr/bin/env python3
"""Two-class models for anticoncentration depth vs n, Cayley and binary.
Loads exact curves (results/cayley_anti/anti_*.json, reference/notions.json),
defines the models, prints exact-vs-model tables, writes results/cayley_anti/summary_q{q}.json.

Models [APPROXIMATE, conditional on W_B = c*n and n-independent gaps]:
  Cayley:  anti(T) = c_C n lam_B^T,         lam_B = 1 - nu_C/(n-1)       (pure band)
  binary:  anti(T) = w_R lam_R^T + c_B n lam_B^T,  lam_R = 1-mu/(n-1), lam_B = 1-nu2/(n-1)
Calibration (exact mode sums, not fitted to the curves):
  Cayley c_C, nu_C : n=22 symmetric-sector eigenmodes (cayley_anti_modes.py), band = gap<~0.7 (q=2)
  binary w_R, c_B  : weak-anatomy/weak-model data at the largest n (31 q=2, 23 q=3).
"""
import os, sys, json, glob
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, 'results', 'cayley_anti')
EPSS = (1e-2, 1e-3, 1e-4)

PAR = {
    2: dict(mu=0.33777, nu2=0.4039, wR=2.436, cB=18.537/31, band_cut=0.7),
    3: dict(mu=0.5523, nu2=0.6494, wR=2.531, cB=16.825/23, band_cut=0.8),
}


def cayley_params(q):
    m = json.load(open(os.path.join(RES, f'modes_d3_n22_q{q}.json')))['modes']
    band = [x for x in m if x['gap'] < PAR[q]['band_cut']]
    return dict(nu=band[0]['gap'], c=sum(x['w'] for x in band)/22.0, nband=len(band),
                W22=sum(x['w'] for x in band))


def solve_T(terms, eps, n):
    """ terms = [(W, nu)], anti(T)=sum W (1-nu/(n-1))^T ; smallest T with anti=eps """
    f = lambda T: np.log(sum(W*(1 - nu/(n - 1))**T for W, nu in terms)) - np.log(eps)
    hi = 10.0*(n - 1)
    while f(hi) > 0:
        hi *= 2
    return brentq(f, 1e-6, hi, xtol=1e-9)


def model_cayley(n, eps, q, cp=None):
    cp = cp or cayley_params(q)
    return solve_T([(cp['c']*n, cp['nu'])], eps, n)


def model_binary(n, eps, q):
    p = PAR[q]
    return solve_T([(p['wR'], p['mu']), (p['cB']*n, p['nu2'])], eps, n)


def load_exact(q):
    cay, binr = {}, {}
    for fn in glob.glob(os.path.join(RES, f'anti_d3_n*_q{q}.json')):
        r = json.load(open(fn)); cay[r['n']] = r
    for fn in glob.glob(os.path.join(RES, f'anti_d2_n*_q{q}.json')):
        r = json.load(open(fn)); binr[r['n']] = r
    ref = json.load(open(os.path.join(HERE, 'reference', 'notions.json')))['crossings']
    for c in ref:
        if c['q'] == q and c['n'] not in binr and 'anticoncentration' in c:
            a = c['anticoncentration']
            binr[c['n']] = dict(n=c['n'], crossing={k: v for k, v in a.items()}, from_ref=True)
    return cay, binr


def cross(r, eps):
    c = r['crossing']
    for k in (str(eps), repr(eps), f'{eps:g}'):
        if k in c and c[k] is not None:
            return c[k]
    return None


def late_gap(r):
    a = np.array(r['anti']); n = r['n']
    if len(a) < 120:
        return None
    lam = (a[-1]/a[-101])**(1/100)
    return (n - 1)*(1 - lam)


if __name__ == '__main__':
    q = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    cay, binr = load_exact(q)
    cp = cayley_params(q)
    print(f'q={q} Cayley calib: nu={cp["nu"]:.5f} c=W_B/n={cp["c"]:.4f} (W_B(22)={cp["W22"]:.3f}, {cp["nband"]} modes)')
    print(f'binary params: {PAR[q]}')
    out = dict(q=q, cayley_params=cp, binary_params=PAR[q], cayley=[], binary=[])
    print('\nCAYLEY  n : exact t=T/(n-1) at 1e-2,1e-3,1e-4 | model | model-exact (1e-3) | late nu')
    for n in sorted(cay):
        r = cay[n]
        ex = [cross(r, e) for e in EPSS]
        t = [None if x is None else x/(n - 1) for x in ex]
        md = [model_cayley(n, e, q, cp)/(n - 1) for e in EPSS]
        lg = late_gap(r)
        row = dict(n=n, pairfilled=(n % 2 == 0), t_exact=t, t_model=md, late_gap=lg, T_exact=ex)
        out['cayley'].append(row)
        f = lambda x: '  -- ' if x is None else f'{x:6.2f}'
        print(f'{n:3d} {"C" if n in (4,10,22,46) else " "}', ' '.join(f(x) for x in t), '|', ' '.join(f(x) for x in md),
              '|', f(None if t[1] is None else md[1] - t[1]), '|', None if lg is None else round(lg, 4))
    print('\nBINARY  n : exact | model | model-exact (1e-3)')
    for n in sorted(binr):
        if n < 7:
            continue
        r = binr[n]
        ex = [cross(r, e) for e in EPSS]
        t = [None if x is None else x/(n - 1) for x in ex]
        md = [model_binary(n, e, q)/(n - 1) for e in EPSS]
        out['binary'].append(dict(n=n, t_exact=t, t_model=md, T_exact=ex))
        f = lambda x: '  -- ' if x is None else f'{x:6.2f}'
        print(f'{n:3d}', ' '.join(f(x) for x in t), '|', ' '.join(f(x) for x in md),
              '|', f(None if t[1] is None else md[1] - t[1]))
    json.dump(out, open(os.path.join(RES, f'summary_q{q}.json'), 'w'), indent=1)
