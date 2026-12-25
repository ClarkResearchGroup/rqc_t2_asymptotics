"""graphs/cycle and graphs/path, q = 2: spectral gap, rate per site n(1 - lambda_1)
vs n on a LINEAR x axis; closed form (line) vs dense eigenvalues (dots), then a
residual strip (log |.|).

CLOSED FORMS (repo evaluators cycle/spectrum.py and path/spectrum.py; theory.tex
section 1 of each family)
  cycle: 1 - lambda_1 = 2 (1 - 2c cos(pi/n)) / n, c = q/(q^2+1) = 2/5
         = 2/(5n) + O(n^-3);          n (1 - lambda_1) -> 2/5.
  path:  1 - lambda_1 = (1 - 2c cos(pi/n)) / (n - 1)
         = 1/(5 (n-1)) + O(n^-3);     n (1 - lambda_1) -> 1/5, approached
         like 1 + 1/n because of the (n-1) in the stated leading form.
  Both agree with the theory.tex text (cycle theory.tex section 1, path theory.tex
  section 1).

DENSE EIGENVALUES.  The stored spectrum files hold only gate residuals (cycle
reference/spectrum.json 'spectrum': max |closed - dense| over the whole parity
block, n = 4..12; path results/spectrum.json 'closed_form', n = 4..10), not the
dense eigenvalues themselves.  The dots are therefore recomputed here with the
repo's own dense routines (cycle spectrum.block_spectrum_dense, n = 4..12;
path spectrum.block_spectrum_dense(sector='same'), n = 4..10; lambda_1 = second
eigenvalue, max over the two parity blocks; about 2 s in total) and the stored
whole-spectrum gate residuals are drawn as hollow markers.  The cycle
reference 'g_out' rows n = 13..24 are closed-form values (status [D], no dense
check), so they are not plotted as data.  The closed-form line is dashed
beyond the last dense n: no dense data there, nothing extrapolated.

RESIDUAL STRIP (units of n(1 - lambda_1), at the dense n)
  dense - closed   (filled dots; values below 1e-17, including exact zeros,
                    are drawn at 1e-17)
  stored gate      (hollow; n * max over the whole block spectrum)
  dense - leading form of theory.tex section 1 (cycle 2/(5n); path 1/(5(n-1)),
                    i.e. n/(5(n-1)) in these units)
  path only: dense - 1/5 (the limit itself)
Trend = |residual| over the last 4 points: ratio last/first > 1.1 growing,
< 0.9 shrinking, else flat.  Rows whose residuals are all < 1e-13 sit at the
float64 floor and are tagged 'floor'.

    python figures/graphs_gap.py

OUTPUT (regenerate by running the script)
    [note] cycle reference g_out rows: n=4..24, status ['[D]', '[V]']; max |one_minus_lambda_1 - closed| = 0.0e+00.  Rows n>12 are closed-form only.
    [gate] cycle: written-out closed form vs spectrum.lambda_1, n=4..64: max |diff| = 3.1e-15
    [form] cycle: n(1-lambda_1) at n=8,16,32,64,1000 = 0.521793, 0.430744, 0.407704, 0.401927, 0.400008   limit 0.4
    [gate] path: written-out closed form vs spectrum.lambda_1, n=4..64: max |diff| = 3.2e-15
    [form] path: n(1-lambda_1) at n=8,16,32,64,1000 = 0.298167, 0.229730, 0.210428, 0.204154, 0.200204   limit 0.2
    family residual in n(1-lambda_1)                   n range   #    res@nmin    res@nmax  last4|res|
    --------------------------------------------------------------------------------------------------
    cycle  dense - closed form                          4..12    9   -6.66e-16   +3.33e-15  growing  (float64 floor)
    cycle  dense - theory.tex leading form              4..12    9   +4.69e-01   +5.45e-02  shrinking
    cycle  stored gate (whole spectrum) x n             4..12    9   +1.78e-15   +8.06e-14  growing  (float64 floor)
    path   dense - closed form                          4..10    7   -5.55e-16   -3.22e-15  flat  (float64 floor)
    path   dense - theory.tex leading form              4..10    7   +3.12e-01   +4.35e-02  shrinking
    path   dense - 1/5 (limit)                          4..10    7   +3.79e-01   +6.57e-02  shrinking
    path   stored gate (whole spectrum) x n             4..10    7   +2.22e-15   +8.88e-15  growing  (float64 floor)
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import figstyle as FS
from families.graphs.cycle import spectrum as CSP
from families.graphs.path import spectrum as PSP

Q = 2
G = f'{ROOT}/families/graphs'
COL = {'cycle': '#c00000', 'path': '#1f4e79'}
MK = {'cycle': 's', 'path': 'o'}
GOLD = '#b8860b'
GREY = '#7f7f7f'
FLOOR = 1e-17
NMAX_LINE = 34
C = Q/(Q*Q + 1.0)

TABLE = []


def trend(res):
    a = np.abs(np.asarray(res, float)[-4:])
    if a.size < 2 or a[0] == 0:
        return 'n/a'
    r = a[-1]/a[0]
    return 'growing' if r > 1.1 else 'shrinking' if r < 0.9 else 'flat'


def record(fam, what, ns, res):
    res = np.asarray(res, float)
    floor = np.abs(res).max() < 1e-13
    TABLE.append(dict(fam=fam, what=what, n0=int(ns[0]), n1=int(ns[-1]),
                      npts=len(ns), r0=res[0], r1=res[-1], trend=trend(res),
                      floor=floor))


def fmt_table():
    hdr = (f"{'family':6s} {'residual in n(1-lambda_1)':42s} {'n range':>8s} {'#':>3s} "
           f"{'res@nmin':>11s} {'res@nmax':>11s}  last4|res|")
    out = [hdr, '-'*len(hdr)]
    for r in TABLE:
        out.append(f"{r['fam']:6s} {r['what']:42s} {r['n0']:>3d}..{r['n1']:<3d} "
                   f"{r['npts']:>3d} {r['r0']:+11.2e} {r['r1']:+11.2e}  "
                   f"{r['trend']}{'  (float64 floor)' if r['floor'] else ''}")
    return '\n'.join(out)


# ---------------------------------------------------------------- the forms
def closed(fam, n):
    """n(1 - lambda_1), the closed forms written out (array-friendly); gated
    against the repo evaluators spectrum.lambda_1 in main()."""
    g = 1.0 - 2.0*C*np.cos(np.pi/np.asarray(n, float))
    return 2.0*g if fam == 'cycle' else g*n/(n - 1.0)


def closed_repo(fam, n):
    return n*(1.0 - (CSP.lambda_1 if fam == 'cycle' else PSP.lambda_1)(n, Q))


def leading(fam, n):
    """theory.tex section 1 leading form, in units of n(1 - lambda_1)."""
    return 2.0/5.0 + 0*n if fam == 'cycle' else n/(5.0*(n - 1.0))


LIMIT = {'cycle': 2.0/5.0, 'path': 1.0/5.0}


def dense_lambda1(fam, n):
    if fam == 'cycle':
        return max(CSP.block_spectrum_dense(n, Q, p)[0][1] for p in (0, 1))
    return max(PSP.block_spectrum_dense(n, Q, 'same', p)[1] for p in (0, 1))


def stored_gate(fam):
    """{n: max |closed - dense| over the whole block spectrum}, q = 2."""
    if fam == 'cycle':
        d = json.load(open(f'{G}/cycle/reference/spectrum.json'))['spectrum']
        out = {}
        for r in d:
            if r['q'] == Q:
                out[r['n']] = max(out.get(r['n'], 0.0), r['maxdiff'])
        return out
    d = json.load(open(f'{G}/path/results/spectrum.json'))['closed_form']
    return {r['n']: r['multiset_max_abs_diff'] for r in d if r['q'] == Q}


def gout_rows():
    d = json.load(open(f'{G}/cycle/reference/spectrum.json'))['g_out']
    rows = [r for r in d if r['q'] == Q]
    return min(r['n'] for r in rows), max(r['n'] for r in rows), \
        sorted({r['status'] for r in rows}), \
        max(abs(r['one_minus_lambda_1'] - (1 - CSP.lambda_1(r['n'], Q))) for r in rows)


def draw(fam, axm, axr, ns, dense, gate):
    c = COL[fam]
    nmax_d = ns[-1]
    n_line = np.linspace(4, NMAX_LINE, 300)
    y = closed(fam, n_line)
    ins = n_line <= nmax_d
    axm.plot(n_line[ins], y[ins], color=FS.INK, lw=FS.LW, zorder=3)
    axm.plot(n_line[n_line >= nmax_d], y[n_line >= nmax_d], color=FS.INK, lw=FS.LW,
             ls='--', zorder=3)
    axm.axhline(LIMIT[fam], color=GREY, lw=1.2, ls=(0, (1, 2.5)), zorder=2)
    lim_txt = '2/5' if fam == 'cycle' else '1/5'
    axm.plot(n_line, leading(fam, n_line) + 0*n_line, color=GOLD, lw=1.0, ls='-.',
             zorder=2)
    axm.plot(ns, dense, MK[fam], ms=6, color=c, ls='none', zorder=5)
    axm.set_xlim(0, NMAX_LINE + 2)
    axm.set_xticks(range(0, NMAX_LINE + 3, 4))
    axm.set_ylim(0.3 if fam == 'cycle' else 0.1, 0.95 if fam == 'cycle' else 0.65)
    FS.grid(axm)
    axm.set_ylabel(r'$n\,(1-\lambda_1)$   (rate per site)')
    plt.setp(axm.get_xticklabels(), visible=False)
    lead_lab = (r'theory.tex leading form $2/(5n)$, i.e. $2/5$' if fam == 'cycle'
                else r'theory.tex leading form $1/(5(n-1))$, i.e. $n/(5(n-1))$')
    h = [Line2D([], [], color=c, marker=MK[fam], ls='none', ms=6,
                label=f'dense eigenvalue, n = {ns[0]} to {ns[-1]} (recomputed, same-sign blocks)'),
         Line2D([], [], color=FS.INK, lw=FS.LW,
                label='closed form $\\lambda_1(n)$ (solid: dense data exist; dashed: none)'),
         Line2D([], [], color=GOLD, lw=1.0, ls='-.', label=lead_lab),
         Line2D([], [], color=GREY, lw=1.2, ls=(0, (1, 2.5)),
                label=f'limit {lim_txt}')]
    axm.legend(handles=h, fontsize=7.6, loc='upper right', framealpha=.95)
    rng = f'n = {ns[0]}..{ns[-1]}'
    axm.set_title(f'{fam}: spectral gap, $q=2$ - dense data only at {rng} (no extrapolation)',
                  fontsize=9.5)
    # residual strip
    nsa = np.array(ns, float)
    r_dc = np.array(dense) - closed(fam, nsa)
    r_gate = np.array([gate[n] for n in ns])*nsa
    r_lead = np.array(dense) - leading(fam, nsa)
    series = [('dense $-$ closed form', np.abs(r_dc), 'o', FS.INK, '-', True),
              ('stored whole-spectrum gate (hollow)', r_gate, 'o', GREY, ':', False),
              ('dense $-$ theory.tex leading form', np.abs(r_lead), 's', GOLD, '--', True)]
    if fam == 'path':
        r_lim = np.array(dense) - LIMIT[fam]
        series.append(('dense $-$ 1/5 (limit)', np.abs(r_lim), '^', '#2e7d32', '--', True))
    for lab, v, mk, cc, ls, filled in series:
        axr.plot(nsa, np.maximum(v, FLOOR), ls, marker=mk, ms=4.8, color=cc,
                 mfc=cc if filled else 'white', lw=1.1, label=lab, zorder=3)
    FS.logminor(axr, 'y')
    axr.set_xlim(0, NMAX_LINE + 2)
    axr.set_xticks(range(0, NMAX_LINE + 3, 4))
    axr.set_ylim(5e-18, 3)
    FS.grid(axr)
    axr.set_xlabel('$n$  (sites)')
    axr.set_ylabel(r'$|{\rm residual}|$ in $n(1-\lambda_1)$', fontsize=9)
    axr.legend(fontsize=7.2, loc='center right', framealpha=.95)
    axr.text(.01, .04, 'values < 1e-17 (incl. exact 0) drawn at 1e-17',
             transform=axr.transAxes, fontsize=6.8, color=GREY)
    record(fam, 'dense - closed form', ns, r_dc)
    record(fam, 'dense - theory.tex leading form', ns, r_lead)
    if fam == 'path':
        record(fam, 'dense - 1/5 (limit)', ns, np.array(dense) - LIMIT[fam])
    record(fam, 'stored gate (whole spectrum) x n', ns, r_gate)


def main():
    ns_d = {'cycle': list(range(4, 13)), 'path': list(range(4, 11))}
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.6),
                             gridspec_kw=dict(height_ratios=[2.6, 1.6], hspace=.12,
                                              wspace=.24, left=.075, right=.985,
                                              top=.925, bottom=.075), sharex='col')
    for col, fam in enumerate(('cycle', 'path')):
        ns = ns_d[fam]
        dense = [n*(1.0 - dense_lambda1(fam, n)) for n in ns]
        draw(fam, axes[0, col], axes[1, col], ns, dense, stored_gate(fam))
    fig.suptitle(r'spectral gap of graphs/cycle and graphs/path: closed form vs dense '
                 r'eigenvalues, $q=2$ (dense data reach $n=12$ / $n=10$ only)',
                 fontsize=10.5, y=.985)
    os.makedirs(HERE, exist_ok=True)
    fig.savefig(f'{HERE}/graphs_gap.png', dpi=150)
    lo, hi, st, dev = gout_rows()
    print(f'[note] cycle reference g_out rows: n={lo}..{hi}, status {st}; '
          f'max |one_minus_lambda_1 - closed| = {dev:.1e}.  Rows n>12 are closed-form only.')
    for fam in ('cycle', 'path'):
        gate = max(abs(closed(fam, n) - closed_repo(fam, n)) for n in range(4, 65))
        print(f'[gate] {fam}: written-out closed form vs spectrum.lambda_1, '
              f'n=4..64: max |diff| = {gate:.1e}')
        n = np.array([8.0, 16.0, 32.0, 64.0, 1e3])
        print(f'[form] {fam}: n(1-lambda_1) at n=8,16,32,64,1000 = '
              + ', '.join(f'{closed(fam, x):.6f}' for x in n)
              + f'   limit {LIMIT[fam]}')
    tab = fmt_table()
    print(tab)
    print('wrote figures/graphs_gap.png')


if __name__ == '__main__':
    main()
