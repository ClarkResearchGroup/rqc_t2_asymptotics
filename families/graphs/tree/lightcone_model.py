"""Lightcone + hole-relaxation heuristic for the tree's mixed-sector additive_strong depth.

Model (no fitted constants except the hole weight kappa, which is what this script
measures): from a single Pauli at probe site v, the support front crosses each edge
after an Exp(a) wait, a = q^2/(q^2+1) (the probability a wall ring spreads the
support), in ring units t = layers/(n-1).  A site w at distance k is reached at
tau_w ~ Gamma(k, a).  After arrival the site's hole cluster relaxes with the slow
rate mu(q).  Deviation proxy: eps(t) = sum_{leaves w} D_w(t),
   D_w(t) = P(tau_w > t) + kappa * (a/(a-mu))^k e^{-mu t} P(Gamma(k, a-mu) <= t),
the second term being the exponential tail of tau_w + Exp(mu).  T_model/(n-1) solves
eps(t) = 1e-3.  `kappa_needed` inverts this at the exact T to see what weight the
data demand (results/q_sweep/).  See working_notes.md 2026-09-06.
"""
import json, math, sys
from scipy.stats import gamma
from scipy.optimize import brentq
from shape_lumped import build_tree

MU = {2: 0.3363, 3: 0.55237, 4: 0.67173, 8: 0.8497}   # exact large-n gaps (q_sweep, wall notes)

def leaf_distances(n, v):
    edges, *_ = build_tree(n); adj = {i: [] for i in range(n)}
    for a, b in edges: adj[a].append(b); adj[b].append(a)
    d = {v: 0}; fr = [v]
    while fr:
        nf = []
        for x in fr:
            for y in adj[x]:
                if y not in d: d[y] = d[x] + 1; nf.append(y)
        fr = nf
    return [d[u] for u in range(n) if len(adj[u]) == 1 and u != v]

def D_w(k, a, m, kappa, t):
    return gamma(k, scale=1/a).sf(t) + kappa*(a/(a-m))**k*math.exp(-m*t)*gamma(k, scale=1/(a-m)).cdf(t)

def T_model(q, n, v, kappa, eps=1e-3):
    a = q*q/(q*q+1); m = MU[q]; ds = leaf_distances(n, v)
    return brentq(lambda t: sum(D_w(k, a, m, kappa, t) for k in ds) - eps, 0.1, 500)

def kappa_needed(q, n, v, t, eps=1e-3):
    a = q*q/(q*q+1); m = MU[q]; ds = leaf_distances(n, v)
    fpp = sum(gamma(k, scale=1/a).sf(t) for k in ds)
    hole = sum((a/(a-m))**k*math.exp(-m*t)*gamma(k, scale=1/(a-m)).cdf(t) for k in ds)
    return (eps - fpp)/hole, fpp/eps

if __name__ == '__main__':
    D = 'results/q_sweep/'
    print('q  n site  T/(n-1) exact   FPP only   kappa=1/q^2   kappa_needed  FPP share')
    for q in (2, 3, 4, 8):
        for n in (7, 11, 15, 23, 31):
            for site, v in (('leaf', n-1), ('root', 0)):
                try: r = json.load(open(D + f'q{q}_n{n}_mixed_{site}.json'))
                except Exception: continue
                T = r.get('T_reach_0_001') or r.get('T_reach')
                if T is None: continue
                t = T/(n-1); kn, share = kappa_needed(q, n, v, t)
                print(f'{q} {n:2d} {site:4s} {t:8.2f} {T_model(q,n,v,0):9.2f} {T_model(q,n,v,1/q**2):9.2f} {kn:12.3f} {share:8.2f}')
