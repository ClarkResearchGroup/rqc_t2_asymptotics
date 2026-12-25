#!/usr/bin/env python3
"""Anticoncentration depth T(eps)/(n-1), exact vs the fully a-priori two-class
model, for the binary tree (root degree 2) and the degree-3 Cayley tree, q=2.

Model (every constant at n -> inf, computed by local infinite-tree solvers):
  binary:  K^T(0,0)/pi(0) - 1 = w_R (1-mu/(n-1))^T + omega N_ch (1-nu2/(n-1))^T
  Cayley:  same without the root term (no degree-2 vertex)
  N_ch = number of cherries (vertices whose children are exactly two leaves).
Constants: mu (mu_gap.py), nu2 (leaf_local.py), omega_inf (leaf_local.py),
w_R (root_local.py).  Exact data: results/cayley_anti/summary_q2.json.
Output: figures/anti_apriori_q2.png, results/cayley_anti/apriori_q2.json.
"""
import os, json
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
MU, NU2, OMEGA, WR = 0.3377740476, 0.4061384, 2.3408, 2.09948
EPSS = (1e-2, 1e-3, 1e-4)
BLUE, ORANGE = '#2a78d6', '#eb6834'
INK, MUTED = '#222222', '#6b6b6b'


def binary_children(n):
    return [[c for c in (2*i + 1, 2*i + 2) if c < n] for i in range(n)]


def cayley_children(n):
    ch = [[] for _ in range(n)]
    queue, qi, nxt = [0], 0, 1
    while nxt < n:
        v = queue[qi]; qi += 1
        for _ in range(min(3 if v == 0 else 2, n - nxt)):
            ch[v].append(nxt); queue.append(nxt); nxt += 1
    return ch


def cherries(ch):
    return sum(1 for c in ch if len(c) == 2 and not ch[c[0]] and not ch[c[1]])


def solve_t(terms, eps, n):
    """ t = T/(n-1) with sum W (1 - g/(n-1))^T = eps """
    f = lambda T: np.log(sum(W*(1 - g/(n - 1))**T for W, g in terms)) - np.log(eps)
    hi = 10.0*(n - 1)
    while f(hi) > 0:
        hi *= 2
    return brentq(f, 1e-9, hi, xtol=1e-10)/(n - 1)


def predict(n, eps, tree, nch=None):
    nch = nch if nch is not None else cherries(
        binary_children(n) if tree == 'binary' else cayley_children(n))
    terms = [(OMEGA*nch, NU2)]
    if tree == 'binary':
        terms.append((WR, MU))
    return solve_t(terms, eps, n)


def main():
    s = json.load(open(os.path.join(HERE, 'results', 'cayley_anti', 'summary_q2.json')))
    data = {'binary': [(d['n'], d['t_exact']) for d in s['binary']],
            'cayley': [(d['n'], d['t_exact']) for d in s['cayley']
                       if d['pairfilled'] and d['n'] >= 6]}
    complete = {'binary': {7, 15, 31}, 'cayley': {10, 22}}
    out = {}
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(7.2, 7.0), sharex=True,
                                  gridspec_kw=dict(height_ratios=[3, 1.3], hspace=0.08))
    for tree, col, lab in (('binary', ORANGE, 'binary tree'),
                           ('cayley', BLUE, 'degree-3 Cayley tree')):
        ns = np.array([n for n, _ in data[tree]])
        tex = np.array([t[1] for _, t in data[tree]])
        tpr = np.array([predict(n, 1e-3, tree) for n in ns])
        out[tree] = dict(n=ns.tolist(), exact=tex.tolist(), predicted=tpr.tolist(),
                         relerr={str(e): [(predict(n, e, tree)/t[i] - 1) if t[i] else None for n, t in data[tree]]
                                 for i, e in enumerate(EPSS)})
        x = np.log2(ns)
        comp = np.array([n in complete[tree] for n in ns])
        ax.plot(x[~comp], tex[~comp], 'o', ms=5, color=col, alpha=0.55, mec='none')
        ax.plot(x[comp], tex[comp], 'o', ms=9, color=col, mec='white', mew=1.5,
                label=f'{lab}: exact')
        # smooth large-n continuation on complete trees
        if tree == 'binary':
            hs = np.arange(2, 12); ncomp = 2**(hs + 1) - 1; nch = (ncomp + 1)//4
        else:
            hs = np.arange(2, 11); ncomp = 3*2**hs - 2; nch = 3*2**(hs - 2)
        tl = [predict(n, 1e-3, tree, k) for n, k in zip(ncomp, nch)]
        ax.plot(np.log2(ncomp), tl, '-', lw=2, color=col, label=f'{lab}: a-priori model')
        axr.plot(x, 100*(tpr/tex - 1), 'o-', ms=5, lw=1.2, color=col)
    ax.set_ylabel(r'$T(\varepsilon=10^{-3})\,/\,(n-1)$', color=INK)
    ax.set_title('Anticoncentration depth, $q=2$: exact vs a-priori two-class model',
                 color=INK, fontsize=11)
    ax.legend(frameon=False, fontsize=9, loc='upper left')
    ax.text(0.99, 0.03, r'model: $w_R\lambda_\mu^T + \omega_\infty N_{\rm ch}\lambda_{\nu_2}^T$'
            '\n' r'$\mu=0.3378,\ \nu_2=0.4061,\ \omega_\infty=2.35,\ w_R=2.10$'
            '\n(Cayley: no root term; large dots = complete trees)',
            transform=ax.transAxes, ha='right', va='bottom', fontsize=8, color=MUTED)
    axr.axhline(0, color=MUTED, lw=0.8)
    axr.set_ylabel('model/exact $-1$ (%)', color=INK)
    axr.set_xlabel(r'$\log_2 n$', color=INK)
    for a in (ax, axr):
        a.grid(alpha=0.25, lw=0.6)
        for sp in ('top', 'right'):
            a.spines[sp].set_visible(False)
    ax.set_xlim(2.4, 11.2)
    fig.savefig(os.path.join(HERE, 'figures', 'anti_apriori_q2.png'), dpi=160,
                bbox_inches='tight')
    json.dump(out, open(os.path.join(HERE, 'results', 'cayley_anti', 'apriori_q2.json'), 'w'),
              indent=1)
    for tree in out:
        for e, r in out[tree]['relerr'].items():
            r = np.array([x for x, n in zip(r, out[tree]['n']) if x is not None and n >= 11])
            print(tree, e, 'n>=11 max|err| %.1f%%  mean %.1f%%  (%d pts)' % (100*abs(r).max(),
                  100*abs(r).mean(), len(r)))


if __name__ == '__main__':
    main()
