#!/usr/bin/env python3
"""Collect mu_series_exact.py outputs into results/museries/coeffs.json:
height-saturation table c_k(h), first saturating height per k, and a few
derived series (in x = 1/q, and of log mu) for pattern-spotting."""
import json, glob, re
from fractions import Fraction
import sympy as sy

R = 'results/museries/'
runs = {}
for f in glob.glob(R + 'h*_K*.json') + glob.glob(R + 'inf_K*.json'):
    d = json.load(open(f))
    key = 'inf' if d['h'] is None else d['h']
    if key not in runs or d['K'] > runs[key]['K']:
        runs[key] = d
cinf = [Fraction(s) for s in runs['inf']['coeffs']]
Kinf = runs['inf']['K']
hs = sorted(k for k in runs if k != 'inf')

table = {str(h): runs[h]['coeffs'] for h in hs}
first_sat = {}
for k in range(len(cinf)):
    ok = [h for h in hs if k < len(runs[h]['coeffs'])]
    sat = None
    for h in reversed(ok):
        if Fraction(runs[h]['coeffs'][k]) == cinf[k]:
            sat = h
        else:
            break
    first_sat[k] = sat

# derived series
p, x = sy.symbols('p x')
mu = sum(sy.Rational(c.numerator, c.denominator) * p**k for k, c in enumerate(cinf))
mux = sy.series(mu.subs(p, x / (1 + x**2)), x, 0, Kinf + 1).removeO()
logmu = sy.series(sy.log(mu), p, 0, Kinf + 1).removeO()
inv = sy.series(1 / mu, p, 0, Kinf + 1).removeO()
der = {
    'mu_in_x=1/q': [str(sy.Poly(mux, x).coeff_monomial(x**k)) for k in range(Kinf + 1)],
    'log_mu_in_p': [str(sy.Poly(logmu, p).coeff_monomial(p**k)) for k in range(Kinf + 1)],
    'inv_mu_in_p': [str(sy.Poly(inv, p).coeff_monomial(p**k)) for k in range(Kinf + 1)],
}
out = dict(
    definition='mu(q) = lim_n (n-1)(1-lambda_1) = sum_k c_k p^k, p = q/(q^2+1)',
    status='EXACT rationals (Bloch/RS perturbation theory, Fraction arithmetic, '
           'no truncation: left-vector supports are exactly the states <= k-1 '
           'forward hops from the root-edge orbit; infinite tree = no leaves)',
    coeffs={f'c{k}': str(c) for k, c in enumerate(cinf)},
    coeffs_float={f'c{k}': float(c) for k, c in enumerate(cinf)},
    K_infinite_tree=Kinf,
    saturation_in_height=dict(
        note='c_k(h) on the complete tree of height h (n = 2^(h+1)-1); '
             'first_saturated_h[k] = smallest h from which c_k(h) equals the '
             'infinite-tree value for every larger h computed',
        heights=hs, K_finite=min(runs[h]['K'] for h in hs),
        c_k_of_h=table, first_saturated_h=first_sat),
    checks=dict(
        n15_vs_arpack='h=3 series (K=12) minus ARPACK mu on full 2^14-1 space: '
                      '|resid| <= 1.3e-14 at q=16,32,64,128 (machine precision)',
        inf_vs_ttn='infinite-tree series (K=14) minus TTN n->inf mu: '
                   '|diff| <= 2.3e-13 for q >= 14, consistent with truncation for q < 14',
        reproduces='1,-1,-2,2,-3,3/2 exactly; n=7 route-2 values 1,-1,-2,0,4 exactly'),
    derived_series=der,
)
json.dump(out, open(R + 'coeffs.json', 'w'), indent=1)
for k, c in enumerate(cinf):
    row = ' '.join(f'{str(Fraction(runs[h]["coeffs"][k])) if k < len(runs[h]["coeffs"]) else "-":>12}' for h in hs)
    print(f'c{k:<2} sat_h={first_sat[k]}  inf={str(c):>28} | {row}')
for k, v in der.items():
    print(k, v)
