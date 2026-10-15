#!/usr/bin/env python3
"""Path-law and fixed-eps additive-strong figures for the tree family (q=2,3,4).

  (A) form_tree_addstrong_path.png  per-level increment of t_y(h)=T/(n-1) at eps=exp(-y h),
      root and deepest-leaf probes, vs the a-priori c(y), c_leaf(y).
  (B) form_tree_addstrong.png       eps=1e-3, exact T/(n-1) vs log2 n (q=2), root and deepest
      leaf, vs the walk model (R2) and the exact-amplitude tail formula (R1).
  (C) form_tree_qdep.png            v*(q) a priori vs measured per-doubling slopes.

Reads only stored data (reference/*.json, results/*), plus cheap model evaluations
(walk_fpp.py walk quantiles; prediction_s.py w=4 window chain for q>4).  No fitted constants.
Epistemic labels: derived = c(y) from the window-chain cumulant function, no fit;
exact = true eps(t); MC = Monte Carlo of the true dynamics.
Cover-time tau: P(tau>t)=eps/2 crossing (lies above the exact depth).
TV statistic: best count-statistic TV = eps/2 crossing (lower bound on eps => lies below
the exact depth).
"""
import os, re, sys, json, math
import numpy as np
from tree_figstyle import (BLUE, ORANGE, AQUA, YELLOW, INK, MUTED, QCOL, style, dots, line,
                           note, save, plt)
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
sys.path.insert(0, HERE)
R = lambda *p: os.path.join(HERE, *p)
YS = [0.25, 0.5, 1.0]
QS = [2, 3, 4]
MU2 = 0.33777405
LEAF_N = {2: {7: 6, 15: 14}, 3: {7: 3, 15: 7}, 4: {7: 3, 15: 7}}   # deepest-leaf site of exact curves


# ============================================================ data loaders
def load_r3():
    return json.load(open(R('reference', 'addstrong_r3.json')))


def c_tables(r3):
    c, cl = {}, {}
    for q in QS:
        for y in YS:
            c[(q, y)] = r3['root_c'][str(q)]['rows'][str(y)]['c_w6']
            cl[(q, y)] = r3['leaf_c'][str(q)]['rows'][str(y)]['c_leaf_w6']
    return c, cl


def cross(t, e, lvl):
    idx = np.where(e <= lvl)[0]
    if len(idx) == 0:
        return np.nan
    i = idx[0]
    if i == 0:
        return t[0]
    l0, l1 = np.log(e[i - 1]), np.log(e[i])
    return t[i - 1] + (np.log(lvl) - l0) / (l1 - l0) * (t[i] - t[i - 1])


def exact_t(q, n, m, eps):
    d = np.load(R('results', 'cutoff_test', f'curve_q{q}_n{n}_m{m}.npz'))
    return cross(d['Ts'].astype(float) / (n - 1), d['Es'], eps)


def exact_series(q, y, probe):
    """{h: t_y(h)} from the exact curves (h=2,3,4 root; h=2,3 leaf)."""
    out = {}
    for h in (2, 3, 4):
        n = 2 ** (h + 1) - 1
        if probe == 'root':
            m = 0
        elif n in LEAF_N[q]:
            m = LEAF_N[q][n]
        else:
            continue
        eps = math.exp(-y * h)
        if eps < 1.1e-4:
            continue
        t = exact_t(q, n, m, eps)
        if not np.isnan(t):
            out[h] = (t, 0.0)
    return out


def parse_blocks(path, header_re):
    """split a text report into {(q,y): [lines]} by header regex with groups q, y."""
    blocks, cur = {}, None
    for ln in open(path):
        m = re.match(header_re, ln)
        if m:
            cur = (int(m.group(1)), float(m.group(2))); blocks[cur] = []
        elif cur is not None and re.match(r'^\s+\d+\s', ln):
            blocks[cur].append(ln)
        elif ln.startswith('  [') or ln.startswith('==='):
            pass
    return blocks


NUM = r'(nan|[\d.]+)'


def mc_root_cover(r3):
    """root cover time tau: {(q,y): {h: (t, se)}}; mc_validation (h<=11), logcorr (h<=13, q=2,4)."""
    out = {}
    for key, v in r3['mc_validation']['root_cover_time']['by_q_y'].items():
        q, y = key.split(',')
        out[(int(q), float(y))] = {r['h']: (r['t'], r['sigma']) for r in v['rows']}
    bl = parse_blocks(R('results', 'logcorr', 'analysis.txt'), r'===== q=(\d) y=([\d.]+):')
    for k, lines in bl.items():
        for ln in lines:
            m = re.match(r'^\s+(\d+)\s+\d+\s+\d+\s+([\d.]+)\+-([\d.]+)', ln)
            if m:
                out.setdefault(k, {})[int(m.group(1))] = (float(m.group(2)), float(m.group(3)))
    return out


def mc_root_tv():
    """root TV-statistic crossing: {(q,y): {h: (t, se)}}.  logcorr (pooled, h<=13) preferred over count_tv2."""
    out = {}
    txt = open(R('results', 'count_tv2', 'analysis.txt')).read().split('--- q=')
    for blk in txt[1:]:
        m = re.match(r'(\d) y=([\d.]+): crossing TV_best', blk)
        if not m:
            continue
        k = (int(m.group(1)), float(m.group(2))); d = {}
        for ln in blk.splitlines()[1:]:
            mm = re.match(r'^\s+(\d+)\s+\d+\s+[\d.]+\s+' + NUM + r'\+-\s*' + NUM, ln)
            if mm and mm.group(2) != 'nan':
                d[int(mm.group(1))] = (float(mm.group(2)), float(mm.group(3)))
        out[k] = d
    bl = parse_blocks(R('results', 'logcorr', 'analysis.txt'), r'===== q=(\d) y=([\d.]+):')
    for k, lines in bl.items():
        for ln in lines:
            m = re.match(r'^\s+(\d+)\s+\d+\s+\d+\s+[\d.]+\+-[\d.]+\s*\|\s+\d+\s+([\d.]+)\+-([\d.]+)', ln)
            if m:
                out.setdefault(k, {})[int(m.group(1))] = (float(m.group(2)), float(m.group(3)))
    return out


def mc_leaf():
    """deepest-leaf cover time and best TV crossing from results/leaf_path/table_all.txt."""
    cov, tv = {}, {}
    txt = open(R('results', 'leaf_path', 'table_all.txt')).read().split('--- q=')
    for blk in txt[1:]:
        m = re.match(r'(\d) y=([\d.]+): crossing', blk)
        k = (int(m.group(1)), float(m.group(2))); cov[k], tv[k] = {}, {}
        for ln in blk.splitlines()[1:]:
            mm = re.match(r'^\s+(\d+)\s+\d+\s+([\d.]+)\+-([\d.]+)\s+\S+\s+\|\s+\S+\s+' + NUM + r'\+-\s*' + NUM, ln)
            if mm:
                h = int(mm.group(1))
                cov[k][h] = (float(mm.group(2)), float(mm.group(3)))
                if mm.group(4) != 'nan':
                    tv[k][h] = (float(mm.group(4)), float(mm.group(5)))
    return cov, tv


def increments(d, hmax=99, se_max=0.3):
    """{h: (t_h - t_{h-1}, se)} from consecutive h; drop points with se > se_max."""
    hs, inc = sorted(d), {}
    for h in hs:
        if h - 1 in d and h <= hmax:
            se = math.hypot(d[h][1], d[h - 1][1])
            if se <= se_max:
                inc[h] = (d[h][0] - d[h - 1][0], se)
    return inc


# ===================================================================== (A)
def fig_A():
    r3 = load_r3()
    c, cl = c_tables(r3)
    cov = mc_root_cover(r3)
    tv = mc_root_tv()
    lcov, ltv = mc_leaf()
    fig, axes = plt.subplots(2, 3, figsize=(11.6, 6.9), sharey='row', sharex=True)
    rows = []
    for ri, probe in enumerate(('root', 'leaf')):
        for ci, y in enumerate(YS):
            ax = axes[ri, ci]; style(ax)
            for q in QS:
                col = QCOL[q]
                cy = c[(q, y)] if probe == 'root' else cl[(q, y)]
                ax.axhline(cy, color=col, lw=2.0, zorder=2)
                ax.text(13.45, cy + 0.12, f'{cy:.2f}', ha='right', va='bottom', fontsize=7.5, color=INK)
                # exact
                inc = increments(exact_series(q, y, probe))
                if inc:
                    hs = sorted(inc)
                    dots(ax, hs, [inc[h][0] for h in hs], col, 'exact', ms=7.5, zorder=5)
                    rows.append((probe, q, y, 'exact', hs[-1], inc[hs[-1]][0], cy))
                # cover MC and TV MC
                dcov = cov.get((q, y), {}) if probe == 'root' else lcov.get((q, y), {})
                dtv = tv.get((q, y), {}) if probe == 'root' else ltv.get((q, y), {})
                for dd, mk, name in ((dcov, '^', 'cover'), (dtv, 'v', 'TV')):
                    inc = increments(dd)
                    if not inc:
                        continue
                    hs = sorted(inc)
                    ax.errorbar(hs, [inc[h][0] for h in hs], yerr=[inc[h][1] for h in hs], fmt='none',
                                ecolor=col, elinewidth=0.9, alpha=0.5, zorder=3)
                    ax.plot(hs, [inc[h][0] for h in hs], mk, ms=5.2, color=col, mec='white', mew=0.7,
                            ls='none', alpha=0.95, zorder=4)
                    # agreement: mean of the last 3 increments (stat. noise) vs prediction
                    last = hs[-3:]
                    mean = float(np.mean([inc[h][0] for h in last]))
                    rows.append((probe, q, y, name, f'{last[0]}-{last[-1]}', mean, cy))
            tit = ('root probe' if probe == 'root' else 'deepest-leaf probe') + f',  y = {y:g}'
            ax.set_title(tit, fontsize=10, loc='left')
            ax.set_xlim(2.5, 13.5)
            ax.set_ylim(*((2.2, 10.0) if probe == 'root' else (3.6, 13.4)))
            if ci == 0:
                ax.set_ylabel(r'$t_y(h)-t_y(h-1)$,  $t=T/(n-1)$')
            if ri == 1:
                ax.set_xlabel(r'height $h$  ($n=2^{h+1}-1$)')
    # legend (figure level)
    qh = [Line2D([], [], color=QCOL[q], lw=2.5, label=f'q = {q}') for q in QS]
    gr = '#8a8a8a'
    mh = [Line2D([], [], marker='o', color=gr, mec='white', ls='none', ms=7.5,
                 label='exact (true ε)'),
          Line2D([], [], marker='^', color=gr, mec='white', ls='none', ms=6.5,
                 label='MC cover time τ (above exact depth)'),
          Line2D([], [], marker='v', color=gr, mec='white', ls='none', ms=6.5,
                 label='MC TV statistic (lower bound)'),
          Line2D([], [], color=gr, lw=2.0, label='a priori c(y), c_leaf(y) (derived)')]
    leg = fig.legend(handles=qh + mh, loc='lower center', ncol=7, frameon=False, fontsize=9,
                     bbox_to_anchor=(0.5, -0.045), columnspacing=1.4, handletextpad=0.5)
    fig.suptitle(r'Path law $\varepsilon=e^{-yh}$: per-level increment of $T/(n-1)$ vs prediction  '
                 r'(lines: window-chain $c(y)$, $w=6$, no fit)', fontsize=11, y=0.995)
    fig.text(0.5, 0.945, 'exact: h ≤ 4 (root), h ≤ 3 (leaf);  MC: h ≤ 13;  error bars 1 s.e. (points with s.e. > 0.3 omitted)',
             ha='center', fontsize=8.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.02, 1, 0.97))
    save(fig, 'form_tree_addstrong_path.png')
    print('\n(A) agreement: increment vs prediction  (pct = data/pred - 1)')
    print(f'{"probe":5} {"q":>1} {"y":>4} {"source":6} {"h":>6} {"incr":>7} {"pred":>7} {"pct":>7}')
    for probe, q, y, name, h, v, cy in rows:
        print(f'{probe:5} {q:>1} {y:>4g} {name:6} {str(h):>6} {v:7.3f} {cy:7.3f} {100*(v/cy-1):+7.1f}')


# ===================================================================== (B)
def fig_B():
    import walk_fpp as W
    d = json.load(open(R('results', 'shape_lumped_merged.json')))['rows']
    rows = {r['n']: r for r in d if r['sector'] == 'mixed' and r['complete'] and r['n'] <= 31 and r['n'] >= 4}
    ns = sorted(rows)
    amp = {(r['q'], r['n']): r for r in json.load(open(R('reference', 'amplitude.json')))['rows']}
    eps = 1e-3
    exact = {'root': {}, 'leaf': {}}
    for n in ns:
        for ps in rows[n]['per_site']:
            if ps['role'] == 'root':
                exact['root'][n] = ps['T_reach_0_001'] / (n - 1)
            if (n - 1) in ps['orbit']:
                exact['leaf'][n] = ps['T_reach_0_001'] / (n - 1)
    model = {'root': {}, 'leaf': {}}
    for n in ns:
        for probe, v in (('root', 0), ('leaf', n - 1)):
            model[probe][n] = (W.modelA_single(2, n, v, eps=eps), W.modelA_union(2, n, v, eps=eps))
    r1 = {'root': {}, 'leaf': {}}
    for n in (7, 15, 31):
        r1['root'][n] = (math.log(1 / eps) + amp[(2, n)]['ln_A1_root']) / MU2
        r1['leaf'][n] = (math.log(1 / eps) + amp[(2, n)]['ln_A1_leaf']) / MU2
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 6.9), sharex=True,
                             gridspec_kw=dict(height_ratios=[3, 1.25], hspace=0.08, wspace=0.18))
    print('\n(B) fixed eps=1e-3, q=2: model/exact - 1 (%), n<=31')
    for ci, probe in enumerate(('root', 'leaf')):
        ax, axr = axes[0, ci], axes[1, ci]; style(ax, axr)
        x = np.array(ns); xl = np.log2(x)
        ex = np.array([exact[probe][n] for n in ns])
        sg = np.array([model[probe][n][0] for n in ns])
        un = np.array([model[probe][n][1] for n in ns])
        line(ax, xl, sg, ORANGE, lw=2.0, zorder=3)
        line(ax, xl, un, YELLOW, lw=2.0, zorder=3)
        n1 = sorted(r1[probe]); v1 = [r1[probe][n] for n in n1]
        line(ax, np.log2(n1), v1, AQUA, lw=2.0, zorder=3)
        dots(ax, xl, ex, BLUE, 'exact', ms=6.5, zorder=5)
        axr.axhline(0, color=MUTED, lw=0.8, zorder=1)
        line(axr, xl, 100 * (sg / ex - 1), ORANGE, lw=1.6)
        line(axr, xl, 100 * (un / ex - 1), YELLOW, lw=1.6)
        e1 = [100 * (r1[probe][n] / exact[probe][n] - 1) for n in n1]
        line(axr, np.log2(n1), e1, AQUA, lw=1.6)
        ax.set_title(('root probe' if probe == 'root' else 'deepest-leaf probe') +
                     r',  $q=2$, $\varepsilon=10^{-3}$', fontsize=10, loc='left')
        axr.set_xlabel(r'$\log_2 n$')
        if ci == 0:
            ax.set_ylabel(r'$T/(n-1)$ at $\varepsilon=10^{-3}$')
            axr.set_ylabel('model/exact − 1  (%)')
        full = [n for n in ns if n in (7, 15, 31)]
        for lab, arr in (('R2 single', sg), ('R2 union', un)):
            err = 100 * (arr / ex - 1)
            print(f'  {probe:4} {lab:9} mean|err| n=4..31 {np.mean(np.abs(err)):5.1f}%  '
                  f'n=15,31: ' + ', '.join(f'{err[ns.index(n)]:+.1f}' for n in (15, 31)))
        print(f'  {probe:4} R1        n=7,15,31: ' + ', '.join(f'{100*(r1[probe][n]/exact[probe][n]-1):+.1f}' for n in n1))
    hh = [Line2D([], [], marker='o', color=BLUE, mec='white', ls='none', ms=7, label='exact (complete + incomplete trees, n=4..31)'),
          Line2D([], [], color=ORANGE, lw=2.2, label='R2: walk model, farthest leaf only (a priori)'),
          Line2D([], [], color=YELLOW, lw=2.2, label='R2: walk model, union over all leaves (a priori)'),
          Line2D([], [], color=AQUA, lw=2.2,
                 label=r'R1: $[\ln(1/\varepsilon)+\ln A_1]/\mu$, exact $A_1$, $\mu=0.33777$ (complete trees n=7,15,31)')]
    fig.legend(handles=hh, loc='lower center', ncol=2, frameon=False, fontsize=8.8,
               bbox_to_anchor=(0.5, -0.07))
    fig.suptitle(r'Depth to reach $\varepsilon=10^{-3}$, $q=2$: exact vs R2 (walk model) and R1 (exact-amplitude tail)',
                 fontsize=11, y=0.96)
    save(fig, 'form_tree_addstrong.png')


# ===================================================================== (C)
def window_vstar(q, w=4):
    import prediction_s as PS
    from scipy.optimize import minimize_scalar
    m = PS.MAP(q, [1] * w); top = 0.997 * m.r
    def cy(y):
        f = lambda s: (math.log(2) + y + math.log(m.rho(s))) / s
        ss = np.linspace(0.02, top, 40); vals = [f(s) for s in ss]; i = int(np.argmin(vals))
        res = minimize_scalar(f, bounds=(ss[max(i - 1, 0)], ss[min(i + 1, 39)]), method='bounded',
                              options={'xatol': 1e-7})
        return res.fun
    return cy(0.0), cy(0.25)


def fig_C():
    r3 = load_r3()
    c, cl = c_tables(r3)
    walk = json.load(open(R('reference', 'walk_fpp.json')))['vstar']
    cov = mc_root_cover(r3)
    # a-priori window chain: q=2,3,4 from stored w=6 grids; q>4 on the fly, w=4 (q=2: w=4 5.559 vs w=6 5.563)
    qgrid = [2, 3, 4, 5, 6, 8, 11, 16]
    vstar_ref = json.load(open(R('reference', 'walk_fpp.json')))['window_chain_vstar']
    vs, c25 = {}, {}
    for q in qgrid:
        if q in QS:
            vs[q], c25[q] = vstar_ref[str(q)]['v_star_w6'], c[(q, 0.25)]
        else:
            vs[q], c25[q] = window_vstar(q)
    fig, ax = plt.subplots(figsize=(7.4, 5.2)); style(ax)
    qa = np.array(qgrid, float)
    line(ax, np.log2(qa), [vs[q] for q in qgrid], BLUE, lw=2.2, zorder=3)
    line(ax, np.log2(qa), [c25[q] for q in qgrid], ORANGE, lw=2.2, zorder=3)
    wq = [2, 3, 4, 8]
    line(ax, np.log2(wq), [walk[str(q)]['v_star_r_inf'] for q in wq], AQUA, lw=2.0, zorder=3)
    # exact fixed-eps slope, root probe, n=15 -> 31
    xs, ys = [], []
    print('\n(C) per-doubling slopes vs prediction')
    for q in (2, 3, 4, 8):
        a = json.load(open(R('results', 'q_sweep', f'q{q}_n15_mixed_root.json')))['T_reach_0_001'] / 14
        b = json.load(open(R('results', 'q_sweep', f'q{q}_n31_mixed_root.json')))['T_reach_0_001'] / 30
        xs.append(q); ys.append(b - a)
        print(f'  exact eps=1e-3 root n=15->31 q={q}: slope {b-a:.3f}  v*(window) {vs[q] if q in vs else float("nan"):.3f}  '
              f'pct {100*((b-a)/vs[q]-1) if q in vs else float("nan"):+.1f}  walk r=inf {walk[str(q)]["v_star_r_inf"]:.3f}')
    dots(ax, np.log2(xs), ys, BLUE, 'exact', ms=8, zorder=6)
    # MC cover-time slope at y=0.25, largest-h 3-level secant
    mq, my = [], []
    for q in (2, 3, 4):
        d = cov[(q, 0.25)]; hs = sorted(d); h1 = hs[-1]; h0 = h1 - 3
        sl = (d[h1][0] - d[h0][0]) / 3
        mq.append(q); my.append(sl)
        print(f'  MC cover q={q} y=0.25 secant h={h0}->{h1}: {sl:.3f}  c(0.25) {c25[q]:.3f}  pct {100*(sl/c25[q]-1):+.1f}')
    dots(ax, np.log2(mq), my, ORANGE, 'mc', ms=7.5, zorder=6)
    ax.set_xticks(np.log2(qa)); ax.set_xticklabels([str(q) for q in qgrid])
    ax.set_xlabel('q'); ax.set_ylabel('per-doubling cost  d[T/(n−1)]/d log₂n')
    ax.set_title('Per-doubling cost of the root probe, v*(q) vs data', fontsize=10.5, loc='left')
    hh = [Line2D([], [], color=BLUE, lw=2.2, label='v*(q): window chain, y→0 (a priori; q≤4 w=6, q>4 w=4)'),
          Line2D([], [], color=ORANGE, lw=2.2, label='c(0.25): window chain, path ε=e^{−0.25h} (a priori)'),
          Line2D([], [], color=AQUA, lw=2.2, label='v*: bare walk model, r=∞ (q=2,3,4,8)'),
          Line2D([], [], marker='o', color=BLUE, mec='white', ls='none', ms=7.5,
                 label='exact, fixed ε=10⁻³, n=15→31'),
          Line2D([], [], marker='^', color=ORANGE, mec='white', ls='none', ms=7,
                 label='MC cover time, y=0.25, 3-level secant at largest h')]
    ax.legend(handles=hh, loc='upper right', frameon=False, fontsize=8.3)
    save(fig, 'form_tree_qdep.png')


if __name__ == '__main__':
    which = sys.argv[1:] or ['A', 'B', 'C']
    if 'A' in which: fig_A()
    if 'B' in which: fig_B()
    if 'C' in which: fig_C()
