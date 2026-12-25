"""Weak-notion depth per site T/n vs n for graphs/cycle and graphs/path, q = 2.
(anticoncentration, relative_weak, additive_weak = measurable_weak), eps = 1e-2, 1e-3.
Depth T = layers = gates (edge_averaged, one gate per layer); unit T/n = gates per site
(figures/addstrong_depth_vs_n.py's unit for the same two families; relweak_tree_star_path_q2.py
uses T/(n-1) for the path, a 1 - 1/n factor).  x = n on a log axis, so a form linear in ln n
is a straight line.  Below each panel: data minus form, in layers (signed).  Stored data only;
the forms are closed-form evaluations, nothing is fitted and nothing is re-run.

Data (all exact dense 2^n float64 unless marked)
  b = 0 same-sector row, T_reach_diag / T_reach_rel / T_reach_L1 at eps (L1 = 2 TVD):
      results/exact_weekend_2026-10-16 + families/graphs/{cycle,path}/results/exact_dense
      {cycle,path}_zero_same_n*.json (duplicates by n agree to the bit):
      cycle n = 19..26, 28, 30, 32;  path n = 17..26, 28, 30, 32.
  all-label dense, small n:
      cycle n = 4..10  reference/curve_same_n4_10.json, curves re-read with depth_to_reach
           (anticoncentration = b=0 entry = max-diagonal only where label 0 is the diagonal argmax
           at every T from the eps = 1e-2 crossing on, i.e. n = 7..10; relative_weak = rel_pair;
           additive_weak = 2*tvd_max, i.e. L1 units like the b = 0 files).
      cycle n = 14, 15, 16  (eps = 1e-3 only) results/exact_weekend_2026-10-16/argmax
           cycle_argmax_same_n*: all 2^n labels by dihedral orbit, additive_weak, label 0 is the max.
      path n = 4..10   results/path__relative_weak__same.json, results/additive.json (exact_same)
  path semi-analytic, n = 12..128: results/path__{anticoncentration,relative_weak,additive_weak}
      __same__formula.json = exact finite-n rank-1 amplitude x exact lambda_1 (not an expansion).
Which points are the notion itself
  anticoncentration is the (0,0) kernel entry (theory/convergence_notions.tex l.246): b = 0 IS the
  notion for both families.  relative_weak / additive_weak are maxima over labels.
  cycle: label 0 is the all-label argmax of additive_weak through n = 16 (scan files, dense to n = 12)
  and of relative_weak only through n = 10 (cycle/theory.tex s4); b = 0 points beyond are single-row
  (translucent halo).  path: the argmax is 10...01, not b = 0, so b = 0 points for relative_weak /
  additive_weak (n >= 17) are single-row lower bounds on the amplitude (hollow markers).
Forms (eps enters only through ln(A/eps); lambda_1 exact, A expanded)
  T = ln(A/eps) / ln(1/lambda_1(n)),  q = 2, s = 1/3, c = 2/5
  cycle  families/graphs/cycle/theory.tex eq:antidepth, eq:addweakdepth (l.127-147):
         lambda_1 = 1 - 2[1-2c cos(pi/n)]/n   (cycle/spectrum.py lambda_1)
         anticoncentration = relative_weak: A = (4 s^2/pi^2) n^2
         additive_weak:   A = (2 s/pi) kappa n,  kappa = 0.674333969 (cycle/additive.py KAPPA)
  path   families/graphs/path/asymptotics.py depth_row (A_anticoncentration, A_relative_weak,
         A_additive_weak; theory.tex eq:anticdepth, eq:relweakdepth, eq:addweakdepth):
         lambda_1 = 1 - [1-2c cos(pi/n)]/(n-1);
         A_ac = (8 s n/pi^2)[1 - pi^2/n^2 (q/(q-1)^2 + 1/6)]; A_rw = same lead, +pi^2/n^2 (3q/(q-1)^2 - 1/6);
         A_aw = (4/pi) sqrt(s n/pi) [1 + (3-s^2)/(16 s n)]
  Leading ln n coefficient per site: 5.00 (anticoncentration, relative_weak), 2.50 (additive_weak).

Table (residual = data - form in layers; trend = |residual| over the last 4 points of the row:
shrinking / flat / growing; flat means the change is within max(0.5 layer, 20% of the mean)):
    family notion             eps    src    n range   #  res@nmin  res@nmax  trend(last 4)
    cycle  anticoncentration  0.01   exact   7-32    15     -0.41     +2.30  growing
    cycle  anticoncentration  0.001  exact   7-32    15     -0.41     +1.56  growing
    cycle  relative_weak      0.01   exact   4-32    18     +5.51     +2.30  growing
    cycle  relative_weak      0.001  exact   4-32    18     +5.51     +1.56  growing
    cycle  additive_weak      0.01   exact   4-32    18     +4.19     +5.45  flat
    cycle  additive_weak      0.001  exact   4-32    21     +4.19     +5.07  flat
    path   anticoncentration  0.01   exact  17-32    13     +0.73     +5.79  growing
    path   anticoncentration  0.01   semi   12-128    8     +1.05     +0.00  flat
    path   anticoncentration  0.001  exact  17-32    13     +0.48     +3.81  growing
    path   anticoncentration  0.001  semi   12-128    8     +1.05     +0.00  flat
    path   relative_weak      0.01   exact   4-32    20     +0.84     +0.78  shrinking
    path   relative_weak      0.01   semi   12-128    8     +0.34     +0.00  flat
    path   relative_weak      0.001  exact   4-32    20     +0.84     -0.94  shrinking
    path   relative_weak      0.001  semi   12-128    8     +0.34     +0.00  flat
    path   additive_weak      0.01   exact   4-32    20     +4.88     -0.40  shrinking
    path   additive_weak      0.01   semi   12-128    8     +8.58     +1.18  shrinking
    path   additive_weak      0.001  exact   4-32    20     +4.88     -0.99  shrinking
    path   additive_weak      0.001  semi   12-128    8     +8.58     +1.18  shrinking

semi rows: path, exact rank-1 amplitude x exact lambda_1, so semi - form is the amplitude-expansion error
alone (eps-independent).  Cycle has no semi-analytic series.
    python figures/graphs_weak_Tvn.py        ->  figures/graphs_weak_Tvn.png
"""
import glob
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import figstyle as FS
import exact_weekend as W
from shared.solvers import depth_to_reach
from families.graphs.cycle import spectrum as CYC_SP
from families.graphs.cycle import additive as CYC_AD
from families.graphs.path import asymptotics as PATH_AS

G = W.G
EPS = (1e-2, 1e-3)
EKEY = {1e-2: '0.01', 1e-3: '0.001'}
FAMS = ('cycle', 'path')
NOTIONS = ('anticoncentration', 'relative_weak', 'additive_weak')
ROWKEY = {'anticoncentration': 'T_reach_diag', 'relative_weak': 'T_reach_rel',
          'additive_weak': 'T_reach_L1'}
S = 1.0 / 3.0                                  # s = (q-1)/(q+1), q = 2
CERT_REL_CYCLE = 10                            # cycle/theory.tex s4: merge verified n = 7..10
CERT_ADD_CYCLE = W.CERT_N                      # 16: argmax scan files


# ---------------------------------------------------------------- forms
def form(fam, notion, n, eps):
    if fam == 'cycle':
        lam = CYC_SP.lambda_1(n, 2)
        if notion == 'additive_weak':
            lnA = np.log((2 * S / np.pi) * CYC_AD.KAPPA * n)
        else:
            lnA = np.log(4 * S * S / np.pi ** 2 * n * n)
        return (lnA - np.log(eps)) / -np.log(lam)
    return PATH_AS.depth_row(n, 2, eps, notion)


# ---------------------------------------------------------------- data
# pts[(fam, notion)][kind][n][eps] = T,  kind in 'cert' | 'row' | 'semi'
pts = {(f, nt): {'cert': {}, 'row': {}, 'semi': {}} for f in FAMS for nt in NOTIONS}


def put(fam, nt, kind, n, eps, T):
    pts[(fam, nt)][kind].setdefault(int(n), {})[eps] = float(T)


def load_zero_same(fam):
    files = (glob.glob(f'{W.WK}/{fam}_zero_same_n*.json')
             + glob.glob(f'{G}/{fam}/results/exact_dense/**/{fam}_zero_same_n*.json',
                         recursive=True))
    seen, worst = {}, 0.0
    for f in sorted(files):
        d = json.load(open(f))
        assert (d['family'], d['sector'], d['row'], d['q'], d['dtype'], d['exact']) == \
            (fam, 'same', 'zero', 2, 'float64', True), f
        cur = {nt: {e: d[ROWKEY[nt]][EKEY[e]] for e in EPS} for nt in NOTIONS}
        if d['n'] in seen:
            worst = max(worst, max(abs(cur[nt][e] - seen[d['n']][nt][e])
                                   for nt in NOTIONS for e in EPS))
        seen[d['n']] = cur
    for n, cur in seen.items():
        for nt in NOTIONS:
            if fam == 'cycle':
                kind = ('cert' if nt == 'anticoncentration'
                        else 'cert' if (nt == 'relative_weak' and n <= CERT_REL_CYCLE)
                        or (nt == 'additive_weak' and n <= CERT_ADD_CYCLE) else 'row')
            else:
                kind = 'cert' if nt == 'anticoncentration' else 'row'
            for e in EPS:
                put(fam, nt, kind, n, e, cur[nt][e])
    return worst, sorted(seen)


def load_cycle_dense():
    doc = json.load(open(f'{G}/cycle/reference/curve_same_n4_10.json'))
    assert doc['sector'] == 'same'
    by = {}
    for r in doc['rows']:
        by.setdefault(r['n'], {}).setdefault(r['parity'], {})[r['T']] = r
    summ = {r['n']: r for r in doc['summary']}
    for n, bl in sorted(by.items()):
        Tm = min(len(bl[0]), len(bl[1]))
        Ts = np.arange(1, Tm + 1)
        comb = lambda k: np.array([max(bl[0][t][k], bl[1][t][k]) for t in Ts])
        rel_pair, rel_diag, tv = comb('rel_pair'), comb('rel_diag'), 2 * comb('tvd_max')
        # label 0 is the diagonal argmax at every T from the eps = 1e-2 crossing on (above the floor)
        t0 = int(depth_to_reach(Ts, rel_diag, max(EPS)))
        zero_diag = all(bl[0][t]['argmax_rel'] == 0 for t in Ts if t >= t0
                        and bl[0][t]['argmax_rel'] != -1)
        for e in EPS:
            Tr = depth_to_reach(Ts, rel_pair, e)
            assert abs(Tr - summ[n][f'T_rel_{e:g}']) < 1e-9
            put('cycle', 'relative_weak', 'cert', n, e, Tr)
            put('cycle', 'additive_weak', 'cert', n, e, depth_to_reach(Ts, tv, e))
            if zero_diag:
                put('cycle', 'anticoncentration', 'cert', n, e,
                    depth_to_reach(Ts, rel_diag, e))


def load_cycle_argmax_scan():
    """additive_weak, eps = 1e-3, all labels (dihedral orbit reps): label 0 must be the max."""
    for n in (14, 15, 16):
        rows = []
        for f in glob.glob(f'{W.WK}/argmax/cycle_argmax_same_n{n}_c*.json'):
            d = json.load(open(f))
            assert d['eps'] == 1e-3 and d['exact'] and d['dtype'] == 'float64'
            rows += d['rows']
        top = max(rows, key=lambda r: r[2])
        assert top[0] == 0, (n, top)
        put('cycle', 'additive_weak', 'cert', n, 1e-3, top[2])


def load_path_dense():
    for r in json.load(open(f'{G}/path/results/path__relative_weak__same.json')):
        for e in EPS:
            put('path', 'relative_weak', 'cert', r['n'], e, r[f'T_reach_{EKEY[e]}'])
    doc = json.load(open(f'{G}/path/results/additive.json'))
    assert doc['eps_unit'] == '2*TVD'
    for r in doc['exact_same']:
        assert r['argmax_bits_deep'] == '1' + '0' * (r['n'] - 2) + '1'
        for e in EPS:
            put('path', 'additive_weak', 'cert', r['n'], e, r[f'T_reach_{EKEY[e]}'])


def load_path_semi():
    for nt in NOTIONS:
        best = {}
        for r in json.load(open(f'{G}/path/results/path__{nt}__same__formula.json')):
            if r['q'] != 2 or r['n'] < 12:
                continue
            if nt == 'anticoncentration' and r['parity'] != 0:
                continue
            for e in EPS:
                v = r[f'T_reach_{EKEY[e]}']
                best[(r['n'], e)] = max(best.get((r['n'], e), 0.0), v)   # max over parity blocks
        for (n, e), v in best.items():
            put('path', nt, 'semi', n, e, v)


dup_worst = {}
dup_ns = {}
for _f in FAMS:
    dup_worst[_f], dup_ns[_f] = load_zero_same(_f)
load_cycle_dense()
load_cycle_argmax_scan()
load_path_dense()
load_path_semi()

# cross-check against the existing loader (single-row path relative error)
for _e in EPS:
    _ref = W.path_zero_rel(EKEY[_e])
    for _n, _v in _ref.items():
        assert abs(pts[('path', 'relative_weak')]['row'][_n][_e] - _v) < 1e-9


# ---------------------------------------------------------------- table
def series(fam, nt, e, kinds):
    out = {}
    for k in kinds:
        for n, d in pts[(fam, nt)][k].items():
            if e in d:
                out[n] = d[e]
    return [(n, out[n], out[n] - form(fam, nt, n, e)) for n in sorted(out)]


def trend(res):
    a = np.abs([r for _, _, r in res][-4:])
    d = a[-1] - a[0]
    if abs(d) <= max(0.5, 0.2 * a.mean()):
        return 'flat'
    return 'shrinking' if d < 0 else 'growing'


def table():
    hdr = (f'{"family":6s} {"notion":18s} {"eps":6s} {"src":5s} {"n range":>8s} {"#":>3s} '
           f'{"res@nmin":>9s} {"res@nmax":>9s}  trend(last 4)')
    lines = [hdr]
    for fam in FAMS:
        for nt in NOTIONS:
            for e in EPS:
                for src, kinds in (('exact', ('cert', 'row')), ('semi', ('semi',))):
                    res = series(fam, nt, e, kinds)
                    if not res:
                        continue
                    lines.append(f'{fam:6s} {nt:18s} {e:<6g} {src:5s} '
                                 f'{res[0][0]:>3d}-{res[-1][0]:<4d} {len(res):>3d} '
                                 f'{res[0][2]:>+9.2f} {res[-1][2]:>+9.2f}  {trend(res)}')
    return '\n'.join(lines)


# ---------------------------------------------------------------- figure
XLIM = {'cycle': (3.6, 38), 'path': (3.6, 150)}
XTICKS = {'cycle': [4, 8, 16, 32], 'path': [4, 8, 16, 32, 64, 128]}
TITLE = {'anticoncentration': 'anticoncentration', 'relative_weak': 'relative error (weak)',
         'additive_weak': 'additive = measurable error (weak)'}
RES_NMIN = 10    # residual strip is scaled to the points with n >= RES_NMIN (the forms are asymptotic)


def mark(a, kind, fam, n, y, c):
    if kind == 'cert':
        a.plot(n, y, 'o', ms=5, color=c, zorder=4, mec='white', mew=0.5)
    elif kind == 'semi':
        a.plot(n, y, '+', ms=6, mew=1.2, color=c, zorder=3)
    elif fam == 'cycle':            # single row, argmax not certified: halo
        a.plot(n, y, 'o', ms=5, color=c, zorder=4, mec='white', mew=0.5)
        a.plot(n, y, 'o', ms=12, mec='none', color=c, alpha=FS.HALO_ALPHA, zorder=1)
    else:                           # single row, known lower bound: hollow
        a.plot(n, y, 'o', ms=5.5, mfc='white', mec=c, mew=1.3, zorder=4)


def draw(ax, axr, fam, nt):
    xs = np.geomspace(6 if fam == 'path' else 4, XLIM[fam][1], 160)   # path A_ac < 0 below n ~ 4.6
    rec, rlo, rhi = [], 0.0, 0.0
    for i, e in enumerate(EPS):
        c = FS.SERIES[i]
        ax.plot(xs, np.array([form(fam, nt, x, e) for x in xs]) / xs, '-', color=c, lw=FS.LW,
                zorder=2)
        for kind in ('cert', 'row', 'semi'):
            dd = {n: d[e] for n, d in pts[(fam, nt)][kind].items() if e in d}
            if not dd:
                continue
            n = np.array(sorted(dd))
            T = np.array([dd[k] for k in n])
            R = T - np.array([form(fam, nt, k, e) for k in n])
            big = n >= RES_NMIN
            if big.any():
                rlo, rhi = min(rlo, R[big].min()), max(rhi, R[big].max())
            mark(ax, kind, fam, n, T / n, c)
            rec.append((kind, n, R, c))
    pad = 0.18 * max(rhi - rlo, 1.5)
    ylo, yhi = rlo - pad, rhi + pad
    for kind, n, R, c in rec:          # residuals off the strip (small n) are not drawn
        keep = (R > ylo + 0.4 * pad) & (R < yhi - 0.4 * pad)
        if keep.any():
            mark(axr, kind, fam, n[keep], R[keep], c)
    axr.set_ylim(ylo, yhi)
    ax.set_title(f'{fam}: {TITLE[nt]}', fontsize=9.5, loc='left')
    ax.set_xlim(*XLIM[fam])
    FS.logticks(ax, XTICKS[fam], axis='x')
    FS.grid(ax)
    ax.tick_params(labelbottom=False, labelsize=8.5)
    axr.axhline(0, color=FS.INK, lw=0.8, zorder=1)
    FS.grid(axr)
    axr.tick_params(labelsize=8.5)
    axr.set_ylabel('data $-$ form\n(layers)', fontsize=8)


def main():
    tab = table()
    print(tab)
    print(f'duplicate-n max |diff| between exact_weekend and exact_dense copies: '
          f'cycle {dup_worst["cycle"]:.2g}, path {dup_worst["path"]:.2g}')
    fig = plt.figure(figsize=(11.2, 12.4))
    outer = GridSpec(3, 2, figure=fig, left=0.07, right=0.985, top=0.955, bottom=0.195,
                     hspace=0.30, wspace=0.20)
    for r, nt in enumerate(NOTIONS):
        for c, fam in enumerate(FAMS):
            inner = GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[r, c],
                                            height_ratios=[3.4, 1], hspace=0.07)
            ax = fig.add_subplot(inner[0])
            axr = fig.add_subplot(inner[1], sharex=ax)
            draw(ax, axr, fam, nt)
            if c == 0:
                ax.set_ylabel('$T/n$  (gates per site)')
            if r == 2:
                axr.set_xlabel('$n$  (log axis)')
    fig.suptitle(r'Weak notions, graphs/cycle and graphs/path, $q=2$: depth per site vs $n$, '
                 'exact dense data against the asymptotic forms', fontsize=11, y=0.992)
    h = FS.eps_keys(EPS) + [
        FS.form_key('asymptotic form (theory.tex), exact $\\lambda_1$'),
        Line2D([], [], color=FS.INK, marker='o', ls='none', ms=5,
               label='exact dense: the notion itself (all-label max; anticoncentration: $b=0$)'),
        Line2D([], [], color=FS.INK, marker='o', ls='none', ms=5.5, mfc='white', mew=1.3,
               label='path, exact at $b=0$ only: lower bound (argmax is $10\\ldots01$)'),
        FS.big_key('cycle, exact at $b=0$ only, halo: label 0 verified as argmax to $n=16$\n'
                   '(additive) / $n=10$ (relative); not verified beyond'),
        Line2D([], [], color=FS.INK, marker='+', ls='none', ms=6, mew=1.2,
               label='path, semi-analytic: exact rank-1 amplitude $\\times$ exact $\\lambda_1$'),
    ]
    fig.legend(handles=h, loc='lower center', ncol=2, fontsize=8.5, framealpha=.95,
               bbox_to_anchor=(0.5, 0.065))
    fig.text(0.07, 0.012,
             'Depth $T$ = layers = gates (one gate per layer). Residual strips are signed and scaled to the points with '
             '$n\\geq10$; smaller-$n$ residuals off the strip are not drawn (see the stdout table).\n'
             'Cycle: $T=\\ln(A/\\varepsilon)/\\ln(1/\\lambda_1)$, $A=(4s^2/\\pi^2)n^2$ (anticoncentration = relative) '
             'or $(2s/\\pi)\\kappa n$ (additive), $\\kappa=0.6743$. Path: A from families/graphs/path/asymptotics.py.\n'
             'Leading $\\ln n$ coefficient per site: 5.00 (anticoncentration, relative), 2.50 (additive). '
             'Data: results/exact_weekend_2026-10-16, families/graphs/{cycle,path}/results.',
             fontsize=7.6, color='#555555', va='bottom', ha='left')
    os.makedirs(HERE, exist_ok=True)
    fig.savefig(f'{HERE}/graphs_weak_Tvn.png', dpi=150)


if __name__ == '__main__':
    main()
