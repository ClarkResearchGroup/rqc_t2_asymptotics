"""Relative-weak depth at eps = 1e-2 (q = 2) for tree, star, path: data vs prediction.

Quantity: total gates T (= layers; edge_averaged, one gate per layer in all three)
divided by the number of edges n-1, against log2 n.  Stored data only; the
predictions are closed-form evaluations (no sweeps run here).

Data (all exact crossings of the stored eps(T) curve at eps = 1e-2, max over labels):
  tree  families/graphs/tree/reference/notions.json  crossings[q=2].relative_weak['0.01']
        (dense n=4..10; lumped same-sign orbit n=11..31), extended to n=37 by the
        all-zero-row runs of tree/weekend (exact, float64; all-zero is the argmax)
  star  families/graphs/star/results/phase1{,_large,_xl}.json  'relative_weak@0.01'
        (stabiliser-orbit chain gated vs dense; max over (hub bit, weight) classes);
        weak_reach/n*_full_q2.json 'relative_weak@0.01' (full max, to n=448) overrides
  path  results/exact_weekend_2026-10-16 + families/graphs/path/results/exact_dense path_zero_same_n*.json, n=17..32:
        exact dense float64 at the ALL-ZERO row only (same sector) -- a single-row
        lower bound on the max over labels; argmax label is 10...01 (see footnote)
  path  families/graphs/path/results/path__relative_weak__same.json (dense, n=4..10)
        and ..._formula.json (rank-1 closed-form amplitude x exact lambda_1, n>=12; both
        parity blocks, max taken) -- semi-analytic, drawn open.
Predictions at eps = 1e-2:
  tree  two-class a-priori model of tree/exploration/anti_apriori_fig.py
  star  star/theory.tex eq:relweakdepth, lambda_1 from results/lumped_spectrum.json
  path  path/theory.tex eq:relweakdepth, lambda_1 = (1 - 0.8 cos(pi/n))/(n-1)
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exact_weekend as W
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
G = os.path.join(ROOT, 'families', 'graphs')
EPS = 1e-2
BLUE, ORANGE, GREEN = '#2a78d6', '#eb6834', '#1baf7a'     # tree, star, path
INK, MUTED, GRID, SURF = '#222222', '#6b6b6b', '#e6e6e6', 'white'
MU, NU2, OMEGA, WR = 0.33777405, 0.40614, 2.35, 2.102

# ---------------- data ----------------
tree = json.load(open(f'{G}/tree/reference/notions.json'))['crossings']
TREE = sorted(W.tree_zero('relative_weak', '0.01').items())
STAR = []
for f in ('phase1', 'phase1_large', 'phase1_xl'):
    STAR += [(r['n'], r['relative_weak@0.01']) for r in json.load(open(f'{G}/star/results/{f}.json'))]
STAR = sorted({**dict(sorted(set(STAR))), **W.star_weak('relative_weak', '0.01')}.items())
PATH_X = sorted((r['n'], r['T_reach_0.01']) for r in
                json.load(open(f'{G}/path/results/path__relative_weak__same.json')))
pf = json.load(open(f'{G}/path/results/path__relative_weak__same__formula.json'))
d = {}
for r in pf:                       # two parity blocks: take the max per n
    d[r['n']] = max(d.get(r['n'], 0), r['T_reach_0.01'])
PATH_C = sorted((n, v) for n, v in d.items() if n > 10)
PATH_Z = sorted(W.path_zero_rel('0.01').items())   # exact, all-zero row only

# ---------------- predictions ----------------
def binary_children(n):
    return [[c for c in (2*i + 1, 2*i + 2) if c < n] for i in range(n)]

def cherries(n):
    ch = binary_children(n)
    return sum(1 for c in ch if len(c) == 2 and not ch[c[0]] and not ch[c[1]])

def tree_pred(n):
    terms = [(OMEGA*cherries(n), NU2), (WR, MU)]
    f = lambda T: np.log(sum(W*(1 - g/(n - 1))**T for W, g in terms)) - np.log(EPS)
    hi = 10.0*(n - 1)
    while f(hi) > 0: hi *= 2
    return brentq(f, 1e-9, hi, xtol=1e-10)/(n - 1)

ls = json.load(open(f'{G}/star/results/lumped_spectrum.json'))
LSN = np.array([r['n'] for r in ls]); LSG = np.array([1 - r['p0'][1] for r in ls])
def star_lam1(n):    # n(1-lambda_1) is smooth in 1/n: interpolate it
    x = np.interp(1/n, 1/LSN[::-1], (LSN*LSG)[::-1])
    return 1 - x/n

def star_pred(n, q=2):
    s = (q - 1)/(q + 1)
    A = (1/s)*((q - 1)/q)**(2/q**2)*n/EPS
    return np.log(A)/np.log(1/star_lam1(n))/(n - 1)

def path_pred(n, q=2):
    s = (q - 1)/(q + 1)
    A = 8*s*n/np.pi**2*(1 + np.pi**2/n**2*(3*q/(q - 1)**2 - 1/6))/EPS
    lam = 1 - (1 - 0.8*np.cos(np.pi/n))/(n - 1)
    return np.log(A)/np.log(1/lam)/(n - 1)

if __name__ == '__main__':
    # self-check of predictions against stored data
    for nm, dat, pr in (('tree', TREE, tree_pred), ('star', STAR, star_pred),
                        ('path', PATH_X + PATH_C, path_pred)):
        print(nm, ' '.join(f'{n}:{pr(n)*(n-1)/t:.3f}' for n, t in dat if n in (4, 6, 8, 10, 12, 16, 24, 31, 32, 40, 64, 128, 448)))

    fig, ax = plt.subplots(figsize=(8.4, 5.6))
    lw, ms, rim = 1.6, 6, 1.4
    def pts(dat, col, filled=True, mk='o', m=ms):
        x = np.log2([n for n, _ in dat]); y = [t/(n - 1) for n, t in dat]
        ax.plot(x, y, mk, ms=m, color=col, mfc=col if filled else SURF, mec=col if not filled else SURF,
                mew=rim if filled else 1.3, zorder=5, ls='none')
    # tree
    ntg = np.unique(np.round(np.geomspace(11, 1023, 90)).astype(int))
    tx = np.log2(ntg); ty = [tree_pred(int(n)) for n in ntg]
    ax.plot(tx, ty, '-', color=BLUE, lw=lw, solid_capstyle='round', zorder=3)
    pts(TREE, BLUE)
    # star
    ns = np.unique(np.round(np.geomspace(8, 1024, 90)).astype(int))
    ax.plot(np.log2(ns), [star_pred(n) for n in ns], '-', color=ORANGE, lw=lw, zorder=3)
    pts([(n, t) for n, t in STAR if n <= 12 or n > 40 or n % 4 == 0], ORANGE)   # thinned where dense
    # path
    npth = np.unique(np.round(np.geomspace(8, 1024, 90)).astype(int))
    ax.plot(np.log2(npth), [path_pred(n) for n in npth], '-', color=GREEN, lw=lw, zorder=3)
    pts(PATH_X, GREEN); pts(PATH_C, GREEN, filled=False)
    pts(PATH_Z, GREEN, mk='D', m=4)

    ax.set_xlim(1.8, 10.9); ax.set_ylim(0, 56)
    ax.set_xticks(range(2, 11)); ax.set_xticklabels([str(k) for k in range(2, 11)])
    ax.set_xlabel(r'$\log_2 n$   (n = 4 ... 1024)', color=INK)
    ax.set_ylabel(r'depth $T/(n-1)$   [gates per edge; 1 gate = 1 layer]', color=INK)
    ax.set_title(r'Relative weak error: depth to reach $\varepsilon=1\%$, $q=2$', color=INK, fontsize=12, loc='left')
    ax.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    for sp in ('left', 'bottom'): ax.spines[sp].set_color('#bbbbbb')
    ax.tick_params(colors=INK, labelsize=9)

    fam = [
        Line2D([], [], color=BLUE, lw=lw, marker='o', ms=ms, mec=SURF, mew=rim,
               label='tree (binary): a-priori two-class model, no fitted constants\n'
                     r'   $\mu,\nu_2$ solved; $\omega_\infty,w_R$ numerical local solvers'),
        Line2D([], [], color=ORANGE, lw=lw, marker='o', ms=ms, mec=SURF, mew=rim,
               label='star: derived closed-form amplitude, no fitted constants\n'
                     r'   (uses exact $\lambda_1$ of the lumped chain)'),
        Line2D([], [], color=GREEN, lw=lw, marker='o', ms=ms, mec=SURF, mew=rim,
               label='path: derived closed-form amplitude, no fitted constants\n'
                     r'   (uses exact $\lambda_1=[1-\frac{4}{5}\cos\frac{\pi}{n}]/(n-1)$)'),
    ]
    key = [
        Line2D([], [], color=MUTED, ls='none', marker='o', ms=ms, label='filled marker: exact numerics'),
        Line2D([], [], color=MUTED, ls='none', marker='o', ms=ms, mfc=SURF, mew=1.3,
               label='open marker: path closed form (rank-1 amplitude $\\times$ exact $\\lambda_1$)'),
        Line2D([], [], color=MUTED, ls='none', marker='D', ms=ms - 1,
               label='diamond: path exact at the all-zero row only (n = 17..32;\n'
                     '   single-row lower bound, argmax is 10...01)'),
        Line2D([], [], color=MUTED, lw=lw, label='line: prediction'),
    ]
    l1 = ax.legend(handles=fam, loc='upper left', frameon=False, fontsize=8.4, labelcolor=INK,
                   handlelength=2.2, labelspacing=0.9, bbox_to_anchor=(0.0, 1.0))
    ax.add_artist(l1)
    ax.legend(handles=key, loc='lower right', frameon=False, fontsize=8.4, labelcolor=INK,
              bbox_to_anchor=(1.0, 0.0))
    fig.text(0.01, -0.02,
             'Each point is the max over labels of the relative weak error (diamonds: one row only), crossing eps = 1e-2 on the stored curve.\n'
             'Argmax: tree all-zero label (from n = 16; other orbit at n = 12), path 10...01, star (hub 0, weight n-1).\n'
             'Exact range: tree n = 4..37 (all-zero row), star 6..448 (every 4th n shown for 13..40), path dense 4..10, 17..32 at the all-zero row.\n'
             'Sources: families/graphs/{tree,star,path}; predictions evaluated, not refitted.',
             fontsize=7.6, color=MUTED, va='top', ha='left')
    os.makedirs(os.path.dirname(os.path.join(ROOT, 'figures', 'relweak_tree_star_path_q2.png')), exist_ok=True)
    fig.savefig(os.path.join(ROOT, 'figures', 'relweak_tree_star_path_q2.png'), dpi=170, bbox_inches='tight',
                facecolor=SURF)
