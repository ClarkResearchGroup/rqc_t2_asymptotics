"""graphs/cycle and graphs/path, q = 2, edge-averaged layers (1 gate per layer, so
T in layers = gates): the strong notions on LINEAR axes, claimed form against
exact data.

Rows (columns: cycle | path), eps = 1e-3:
  (a) additive_strong (= measurable_strong, prop:meas at k=2): T/n (gates per
      site) vs n, then model - exact in layers and in %.
  (b) relative_strong: T vs n, then model - exact in layers and in %.
      Exact data are SHORT-RANGE (cycle n = 8..16, path n = 4, 6, 8); the
      closed forms continue to larger n off axis.

EXACT DATA (read from stored files, no new numerics)
  additive_strong: figures/exact_weekend.py loaders cycle_strong() / path_strong().
    cycle: single-zero 'probe' row b = 2^n - 2, max over sectors (mixed attains
    it); n = 8, 12, 16 from cycle/results/exact_addstrong_check.json, n = 18..32
    from results/exact_weekend_2026-10-16 + cycle/results/exact_dense.
    path: single-zero rows at the chain END / MIDDLE, max over sectors (end,
    mixed attains it where both are stored); n = 4..14, 16 from
    path/results/exact_addstrong_check.json + overnight n16, n = 17..26 from
    exact_weekend_2026-10-16, n = 28, 30 from path/results/exact_dense (end row).
    HALO (translucent disk) = n > 16 (exact_weekend.CERT_N): exact AT THAT ONE
    ROW, argmax not certified.  Certification actually on file: cycle all-label
    scans n = 8, 12 (argmax_check.json) and n = 14..16 (exact_weekend argmax/);
    path all-label scan n = 8 only (argmax_check.json), end-vs-middle row n <= 14.
  relative_strong: cycle reference/relative_strong.json 'depth_law' (q=2, eps=1e-3,
    n = 8..16, log-interpolated crossing); path results/mixed_form.json 'exact'
    (n = 4, 6, 8; six stored depths per n, crossing log-interpolated here with
    shared.solvers.depth_to_reach).

MODELS (all T = ln(A/eps) / (-ln lambda_1), lambda_1 exact)
  path additive_strong
    'rank-2 wall model': A = max(mixed_form.amp_additive_strong, same-sign
      additive weak), evaluated at EVERY n here with the repo evaluator and
      gated against results/path__additive_strong__mixed__formula.json at its
      n (4, 6, 8, 10, 12, 16, 24, 32): max |T/T_json - 1| printed below.
    'closed form': theory.tex eq:addstrongdepth, A = 4 pi^2 q^n / ((q-1)^2 n^3)
      (asymptotics.depth_row).
  cycle additive_strong
    'rank-1 model': A = u_1(b*) E_pi|u_1^mix| / E_pi[u_1^2]
      (mixed_strong.A_mix_closed's formula), E|u_1^mix| EXACT (2^n sum) for
      n <= 18 and MONTE CARLO (10^6 samples, fixed seed) for n >= 19 -- open
      markers; the Monte-Carlo SE moves T by <= 0.1 layer (printed).
    'closed form': theory.tex eq:addstrongdepth,
      A = 2 pi q/(q^2-1) q^n E|u_1^mix| / n^3 (same E|u|, same exact/MC split).
      E|u_1^mix| has no closed form, so the cycle 'closed form' is only as
      closed as that expectation.
  slope guides (dotted): summary-table leading coefficient, T/n = c n with
      c = 5 ln2 / 2 = 1.733 (cycle) and 5 ln2 = 3.466 (path), anchored at the
      largest exact point.  Not fits.
  relative_strong
    path: 'rank-2 wall model' = A from mixed_form.amp_relative_strong (all n 4..20;
      gated against path__relative_strong__mixed__formula.json), 'closed form' =
      asymptotics.depth_row (A_rs = 2 pi^2 q^(2n+2) / ((q-1)^3 (q+1) n^3)).
    cycle: 'derived' = c_1(b*) = u_1(b*)^2 / E[u_1^2] (exact closed form,
      mixed_strong.stage_relative_amplitude), 'closed form' = theory.tex
      eq:relstrongdepth, c_1 = 2 pi^2 q^2 q^(2n) / ((q-1)^4 n^4), 'two-term (JSON)'
      = relative_strong.stage_depth_law with the MEASURED plateau amplitude
      (not a prediction).

Residual = model - exact.  Trend = |residual| over the last 4 points (last 3
for path relative_strong): ratio last/first of those 4 > 1.1 growing,
< 0.9 shrinking, else flat.  No further interpretation.

    python figures/graphs_strong_Tvn_form.py

OUTPUT (2026-10-21 run; regenerate by running the script)
    [gate] path_strong() vs end-row/mixed files, n=17..30 (12 pts): max |ratio-1| = 0.0e+00
    [gate] path rank-2 model vs path__additive_strong__mixed__formula.json at n=[4, 6, 8, 10, 12, 16, 24, 32]: max |T/T_json-1| = 0.0e+00
    [gate] cycle Monte-Carlo E|u_1^mix| (n>=19, 1e+06 samples): max SE effect on T = 0.057 layers
    [gate] path relative_strong rank-2 model vs path__relative_strong__mixed__formula.json at n=[4, 6, 8, 10, 12, 16]: max |T/T_json-1| = 0.0e+00
    family notion             model                       n range   #    res@nmin L (%)    res@nmax L (%)  last4|res| L / %
    -----------------------------------------------------------------------------------------------------------------------
    cycle  additive_strong    rank-1 amplitude             8..32   15     -0.15 ( -0.11)   +141.69 ( +9.10)  growing / growing
    cycle  additive_strong    closed form (eq.)            8..32   15     +0.23 ( +0.17)   +141.81 ( +9.11)  growing / growing
    path   additive_strong    rank-2 wall                  4..30   19  +1.2e-05 (+2.2e-05)   +234.46 ( +8.51)  growing / growing
    path   additive_strong    closed form (eq.)            4..30   19     +6.30 (+12.00)   +238.04 ( +8.64)  growing / growing
    cycle  relative_strong    derived c_1(b*)              8..16    5     -1.06 ( -0.53)    -12.07 ( -1.46)  growing / growing
    cycle  relative_strong    closed form (eq.)            8..16    5     +7.53 ( +3.75)     -6.17 ( -0.75)  growing / shrinking
    cycle  relative_strong    two-term (JSON, measured A)   8..16    5     -0.99 ( -0.49)     -1.17 ( -0.14)  shrinking / shrinking
    cycle  relative_strong    leading 3.466 n^2            8..16    5    +21.04 (+10.48)    +61.46 ( +7.44)  growing / shrinking
    path   relative_strong    rank-2 wall                  4..8     3  -1.6e-06 (-2.4e-06)  -4.3e-03 (-1.1e-03)  growing / growing  all |res| < 0.01 L
    path   relative_strong    closed form (eq.)            4..8     3     +6.33 ( +9.36)     +8.35 ( +2.16)  growing / shrinking
    path   relative_strong    leading 6.931 n^2            4..8     3    +43.28 (+64.01)    +56.27 (+14.53)  growing / shrinking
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
import exact_weekend as W
from shared.solvers import depth_to_reach
from families.graphs.path import asymptotics as PAS
from families.graphs.path import mixed_form as PMF
from families.graphs.path import wall_form as PWF
from families.graphs.cycle import mixed_eigenvector as CME
from families.graphs.cycle import spectrum as CSP

EPS = 1e-3
Q = 2
G = f'{ROOT}/families/graphs'
MC_SAMPLES = 10**6
COL = {'cycle': '#c00000', 'path': '#1f4e79'}
MK = {'cycle': 's', 'path': 'o'}
GOLD = '#b8860b'
GREY = '#7f7f7f'
# summary-table leading coefficient of T/n per n (additive strong)
C_LEAD = {'cycle': 0.5*np.log(Q)*(Q*Q + 1.0)/(Q - 1.0)**2,
          'path': np.log(Q)*(Q*Q + 1.0)/(Q - 1.0)**2}
# relative_strong T ~ c n^2, c = ln(q)(q^2+1)/(q-1)^2 (cycle), twice that (path)
C_REL = {'cycle': np.log(Q)*(Q*Q + 1.0)/(Q - 1.0)**2,
         'path': 2*np.log(Q)*(Q*Q + 1.0)/(Q - 1.0)**2}

TABLE = []          # rows for the stdout table


# ------------------------------------------------------------ helpers
def trend(res):
    a = np.abs(np.asarray(res, float)[-4:])
    if a.size < 2 or a[0] == 0:
        return 'n/a'
    r = a[-1]/a[0]
    return 'growing' if r > 1.1 else 'shrinking' if r < 0.9 else 'flat'


def record(fam, notion, model, ns, T_model, T_exact, note=''):
    """Append a table row; residual = model - exact at the exact-data n."""
    ns = np.asarray(ns)
    res = np.asarray(T_model, float) - np.asarray(T_exact, float)
    pct = 100.0*res/np.asarray(T_exact, float)
    if np.abs(res).max() < 0.01:
        note = 'all |res| < 0.01 L'
    TABLE.append(dict(fam=fam, notion=notion, model=model, n0=int(ns[0]),
                      n1=int(ns[-1]), npts=int(ns.size), r0=res[0], r1=res[-1],
                      p0=pct[0], p1=pct[-1], trend=trend(res), trend_pct=trend(pct), note=note))


def num(x, w=9):
    return f'{x:+{w}.2f}' if abs(x) >= 0.01 or x == 0 else f'{x:+{w}.1e}'


def fmt_table():
    hdr = (f"{'family':6s} {'notion':18s} {'model':26s} {'n range':>8s} {'#':>3s} "
           f"{'res@nmin L (%)':>17s} {'res@nmax L (%)':>17s}  last4|res| L / %")
    out = [hdr, '-'*len(hdr)]
    for r in TABLE:
        out.append(f"{r['fam']:6s} {r['notion']:18s} {r['model']:26s} "
                   f"{r['n0']:>3d}..{r['n1']:<3d} {r['npts']:>3d} "
                   f"{num(r['r0'])} ({num(r['p0'], 6)}) {num(r['r1'])} ({num(r['p1'], 6)})  "
                   f"{r['trend']} / {r['trend_pct']}{('  ' + r['note']) if r['note'] else ''}")
    return '\n'.join(out)


def sub(d, ns):
    return np.array([d[n] for n in ns], float)


# ------------------------------------------------------------ additive_strong
def additive_models():
    """Return {fam: dict(n=..., T_a=..., T_b=..., mc=bool array)}; prints gates."""
    out = {}
    # path: rank-2 wall model (exact amplitude) and the closed form
    ns = np.arange(4, 33)
    Ta, Tb = [], []
    for n in ns:
        rate = -np.log(PWF.lam(int(n), Q, 1))
        am = PMF.amp_additive_strong(int(n), Q)['value']
        asame = max(PWF.amp_additive(int(n), Q, 1, 0)[0],
                    PWF.amp_additive(int(n), Q, 1, 1)[0])
        Ta.append(np.log(max(am, asame)/EPS)/rate)
        Tb.append(PAS.depth_row(int(n), Q, EPS, 'additive_strong'))
    Ta, Tb = np.array(Ta), np.array(Tb)
    js = {r['n']: r['T_reach_0.001'] for r in json.load(open(
        f'{G}/path/results/path__additive_strong__mixed__formula.json'))
        if r['q'] == Q and r.get('T_reach_0.001') is not None and r['n'] <= 32}
    gate = max(abs(Ta[list(ns).index(n)]/t - 1.0) for n, t in js.items())
    print(f'[gate] path rank-2 model vs path__additive_strong__mixed__formula.json '
          f'at n={sorted(js)}: max |T/T_json-1| = {gate:.1e}')
    out['path'] = dict(n=ns, T_a=Ta, T_b=Tb, mc=np.zeros(ns.size, bool))
    # cycle: rank-1 amplitude and the closed form; E|u| exact n<=18, MC beyond
    ns = np.arange(6, 33)
    Ta, Tb, mc, dT = [], [], [], []
    for n in ns:
        n = int(n)
        rate = -np.log(CSP.lambda_1(n, Q))
        _, e2 = CME.moments_exact(n, Q)
        ub = CME.u_at_b_star(n, Q)
        if n <= 18:
            ea, se = CME.E_abs_exact(n, Q), 0.0
        else:
            ea, se = CME.E_abs(n, Q, samples=MC_SAMPLES, seed=1)
        A1 = ub*ea/e2
        Abox = 2*np.pi*Q/(Q*Q - 1.0)*float(Q)**n*ea/n**3
        Ta.append(np.log(A1/EPS)/rate)
        Tb.append(np.log(Abox/EPS)/rate)
        mc.append(n > 18)
        dT.append(se/ea/rate)
    print(f'[gate] cycle Monte-Carlo E|u_1^mix| (n>=19, {MC_SAMPLES:.0e} samples): '
          f'max SE effect on T = {max(dT):.3f} layers')
    out['cycle'] = dict(n=ns, T_a=np.array(Ta), T_b=np.array(Tb), mc=np.array(mc))
    return out


def check_path_rows():
    """Is W.path_strong() the END-row MIXED crossing where those files exist?"""
    import glob
    ends = {}
    for f in (glob.glob(f'{W.WK}/path_end_mixed_n*.json')
              + glob.glob(f'{G}/path/results/exact_dense/**/path_end_mixed_n*.json',
                          recursive=True)):
        d = json.load(open(f))
        ends[d['n']] = d['T_reach_0_001']
    ps = W.path_strong()
    dev = max(abs(ps[n]/t - 1.0) for n, t in ends.items())
    print(f'[gate] path_strong() vs end-row/mixed files, n={min(ends)}..{max(ends)} '
          f'({len(ends)} pts): max |ratio-1| = {dev:.1e}')


def draw_additive(fig, gs, col, fam, mod, ex):
    ns = sorted(ex)
    Tex = sub(ex, ns)
    nm = mod['n']
    Ta, Tb = mod['T_a'], mod['T_b']
    row_only = np.array([W.is_row_only(n) for n in ns])
    ax = fig.add_subplot(gs[0, col])
    axl = fig.add_subplot(gs[1, col], sharex=ax)
    axp = fig.add_subplot(gs[2, col], sharex=ax)
    c = COL[fam]
    la = 'rank-2 wall model (exact amplitude)' if fam == 'path' else \
        'rank-1 model (exact amplitude, E|u| exact n$\\leq$18)'
    lb = 'closed form, theory.tex eq. (addstrongdepth)'
    ax.plot(nm, Ta/nm, color=FS.INK, lw=FS.LW, zorder=3)
    ax.plot(nm, Tb/nm, color=GOLD, lw=FS.LW, ls='--', zorder=3)
    if mod['mc'].any():
        ax.plot(nm[mod['mc']], (Ta/nm)[mod['mc']], 'o', ms=3.6, mfc='white',
                mec=FS.INK, mew=.9, zorder=4)
    n_ns = np.array(ns)
    ax.plot(n_ns[row_only], (Tex/n_ns)[row_only], 'o', ms=12, mec='none',
            color=c, alpha=FS.HALO_ALPHA, zorder=1)
    ax.plot(n_ns, Tex/n_ns, MK[fam], ms=5.5, color=c, ls='none', zorder=5)
    # slope guide anchored at the largest exact point
    n0, y0 = n_ns[-1], Tex[-1]/n_ns[-1]
    gx = np.array([n0 - 14, 36.0])
    ax.plot(gx, y0 + C_LEAD[fam]*(gx - n0), color=GREY, lw=1.2, ls=(0, (1, 2.5)),
            zorder=2)
    ax.set_xlim(0, 36)
    ax.set_xticks(range(0, 37, 4))
    ax.set_ylim(0, 80 if fam == 'cycle' else 150)
    FS.grid(ax)
    ax.set_ylabel('$T/n$  (gates per site)')
    plt.setp(ax.get_xticklabels(), visible=False)
    cert = ('cycle: all-label scans n=8,12,14-16' if fam == 'cycle' else
            'path: all-label scan n=8 only; end vs middle n$\\leq$14')
    h = [Line2D([], [], color=c, marker=MK[fam], ls='none', ms=5.5,
                label=('exact, single-zero probe row (mixed)' if fam == 'cycle'
                       else 'exact, single-zero end row (mixed)')),
         FS.big_key(f'n>16: exact at that one row, argmax not certified\n({cert})'),
         Line2D([], [], color=FS.INK, lw=FS.LW, label=la),
         Line2D([], [], color=GOLD, lw=FS.LW, ls='--', label=lb)]
    if mod['mc'].any():
        h.append(Line2D([], [], color=FS.INK, marker='o', mfc='white', ls='none',
                        ms=3.6, label='open: E|u| by Monte Carlo ($10^6$ samples)'))
    h.append(Line2D([], [], color=GREY, lw=1.2, ls=(0, (1, 2.5)),
                    label=(f'slope guide {C_LEAD[fam]:.3f}$\\,n$ per site '
                           f'(summary table), anchored at $n={n0}$; not a fit')))
    ax.legend(handles=h, fontsize=7.4, loc='upper left', framealpha=.95)
    ax.set_title(f'{fam}: additive_strong = measurable_strong, '
                 r'$\varepsilon=10^{-3}$, $q=2$, exact float64', fontsize=9.5)
    # residuals at the exact n
    idx = [int(np.where(nm == n)[0][0]) for n in ns]
    for ax2, as_pct, yl in ((axl, False, 'model $-$ exact  [layers]'),
                            (axp, True, 'model $-$ exact  [%]')):
        for T_mod, st, mk, cc in ((Ta, '-', 'o', FS.INK), (Tb, '--', 's', GOLD)):
            r = T_mod[idx] - Tex
            y = 100*r/Tex if as_pct else r
            if cc == FS.INK:
                ax2.plot(n_ns[row_only], y[row_only], 'o', ms=12, mec='none',
                         color=GREY, alpha=FS.HALO_ALPHA, zorder=1)
            ax2.plot(n_ns, y, st, marker=mk, ms=3.6, color=cc, lw=FS.LW, zorder=3)
        ax2.axhline(0, color='k', lw=.7, zorder=2)
        ax2.set_ylabel(yl, fontsize=8.5)
        FS.grid(ax2)
    plt.setp(axl.get_xticklabels(), visible=False)
    axp.set_xlabel('$n$  (sites)')
    axp.set_xticks(range(0, 37, 4))
    record(fam, 'additive_strong', 'rank-2 wall' if fam == 'path' else 'rank-1 amplitude',
           n_ns, Ta[idx], Tex)
    record(fam, 'additive_strong', 'closed form (eq.)', n_ns, Tb[idx], Tex)
    return ax


# ------------------------------------------------------------ relative_strong
def relative_cycle():
    d = json.load(open(f'{G}/cycle/reference/relative_strong.json'))['depth_law']
    rows = sorted([r for r in d if r['q'] == Q and abs(r['eps'] - EPS) < 1e-12],
                  key=lambda r: r['n'])
    ns = [r['n'] for r in rows]
    Tex = np.array([r['T_exact'] for r in rows])
    T2 = np.array([r['T_two_term'] for r in rows])
    nm = np.arange(6, 21)
    Td, Tc = [], []
    for n in nm:
        n = int(n)
        rate = -np.log(CSP.lambda_1(n, Q))
        _, e2 = CME.moments_exact(n, Q)
        ub = CME.u_at_b_star(n, Q)
        Td.append(np.log(ub*ub/e2/EPS)/rate)
        c1 = 2*np.pi**2*Q*Q/(Q - 1.0)**4*float(Q)**(2*n)/n**4
        Tc.append(np.log(c1/EPS)/rate)
    return dict(ns=np.array(ns), Tex=Tex, T2=T2, nm=nm, Ta=np.array(Td),
                Tb=np.array(Tc))


def relative_path():
    d = json.load(open(f'{G}/path/results/mixed_form.json'))['exact']
    ns, Tex = [], []
    for n in sorted({r['n'] for r in d if r['q'] == Q}):
        rr = sorted([r for r in d if r['q'] == Q and r['n'] == n and r['above_floor']],
                    key=lambda r: r['T'])
        T = depth_to_reach([r['T'] for r in rr], [r['eps_r_exact'] for r in rr], EPS)
        ns.append(n)
        Tex.append(T)
    nm = np.arange(4, 21)
    Ta, Tb = [], []
    for n in nm:
        n = int(n)
        rate = -np.log(PWF.lam(n, Q, 1))
        Ta.append(np.log(PMF.amp_relative_strong(n, Q)[0]/EPS)/rate)
        Tb.append(PAS.depth_row(n, Q, EPS, 'relative_strong'))
    js = {r['n']: r['T_reach_0.001'] for r in json.load(open(
        f'{G}/path/results/path__relative_strong__mixed__formula.json'))
        if r['q'] == Q and r['n'] <= 20}
    Ta_all = {int(n): t for n, t in zip(nm, Ta)}
    gate = max(abs(Ta_all[n]/t - 1.0) for n, t in js.items())
    print(f'[gate] path relative_strong rank-2 model vs '
          f'path__relative_strong__mixed__formula.json at n={sorted(js)}: '
          f'max |T/T_json-1| = {gate:.1e}')
    far = {n: (PAS.depth_row(n, Q, EPS, 'relative_strong'),
               np.log(PMF.amp_relative_strong(n, Q)[0]/EPS)
               / -np.log(PWF.lam(n, Q, 1))) for n in (64, 128)}
    return dict(ns=np.array(ns), Tex=np.array(Tex), nm=nm, Ta=np.array(Ta),
                Tb=np.array(Tb), far=far)


def draw_relative(fig, gs, col, fam, dat):
    ax = fig.add_subplot(gs[0, col])
    axl = fig.add_subplot(gs[1, col], sharex=ax)
    axp = fig.add_subplot(gs[2, col], sharex=ax)
    c = COL[fam]
    nm, ns, Tex = dat['nm'], dat['ns'], dat['Tex']
    ax.plot(nm, dat['Ta'], color=FS.INK, lw=FS.LW, zorder=3)
    ax.plot(nm, dat['Tb'], color=GOLD, lw=FS.LW, ls='--', zorder=3)
    gx = np.linspace(0, 20, 50)
    ax.plot(gx, C_REL[fam]*gx**2, color=GREY, lw=1.2, ls=(0, (1, 2.5)), zorder=2)
    h = [Line2D([], [], color=c, marker=MK[fam], ls='none', ms=5.5,
                label='exact (stored depth curves)')]
    if fam == 'cycle':
        ax.plot(ns, dat['T2'], 'D', ms=4.5, mfc='white', mec=FS.INK, mew=1.0,
                ls='none', zorder=4)
        h += [Line2D([], [], color=FS.INK, lw=FS.LW,
                     label=r'derived: $c_1(b^*)=u_1(b^*)^2/E[u_1^2]$ (exact closed)'),
              Line2D([], [], color=GOLD, lw=FS.LW, ls='--',
                     label='closed form, theory.tex eq. (relstrongdepth)'),
              Line2D([], [], color=FS.INK, marker='D', mfc='white', ls='none', ms=4.5,
                     label='two-term (JSON), measured plateau amplitude')]
    else:
        h += [Line2D([], [], color=FS.INK, lw=FS.LW,
                     label='rank-2 wall model (exact amplitude)'),
              Line2D([], [], color=GOLD, lw=FS.LW, ls='--',
                     label='closed form $A_{rs}=2\\pi^2q^{2n+2}/((q-1)^3(q+1)n^3)$')]
    h.append(Line2D([], [], color=GREY, lw=1.2, ls=(0, (1, 2.5)),
                    label=f'leading ${C_REL[fam]:.3f}\\,n^2$ (summary table)'))
    ax.plot(ns, Tex, MK[fam], ms=6, color=c, ls='none', zorder=5)
    ax.set_xlim(0, 20)
    ax.set_xticks(range(0, 21, 2))
    ax.set_ylim(0, 1350 if fam == 'cycle' else 3000)
    FS.grid(ax)
    ax.set_ylabel('$T$  [layers]')
    plt.setp(ax.get_xticklabels(), visible=False)
    ax.legend(handles=h, fontsize=7.4, loc='upper left', framealpha=.95)
    rng = 'n = 8..16' if fam == 'cycle' else 'n = 4, 6, 8'
    ax.set_title(f'{fam}: relative_strong, $\\varepsilon=10^{{-3}}$, $q=2$ - '
                 f'exact only at {rng} (short range)', fontsize=9.5)
    if fam == 'path':
        far = dat['far']
        ax.text(.02, .50, f'closed form continues off axis (no exact data there):\n'
                f'T = {far[128][0]:.3g} at n=128 (rank-2 amplitude: {far[128][1]:.3g})',
                transform=ax.transAxes, fontsize=7.2, ha='left', va='top', color=GREY)
    else:
        ax.text(.98, .04, 'no exact relative_strong depth beyond n=16 on file',
                transform=ax.transAxes, fontsize=7.2, ha='right', va='bottom', color=GREY)
    idx = [int(np.where(nm == n)[0][0]) for n in ns]
    series = [(dat['Ta'][idx], '-', 'o', FS.INK), (dat['Tb'][idx], '--', 's', GOLD)]
    if fam == 'cycle':
        series.append((dat['T2'], ':', 'D', GREY))
    for ax2, as_pct, yl in ((axl, False, 'model $-$ exact  [layers]'),
                            (axp, True, 'model $-$ exact  [%]')):
        for T_mod, st, mk, cc in series:
            r = T_mod - Tex
            ax2.plot(ns, 100*r/Tex if as_pct else r, st, marker=mk, ms=3.6,
                     color=cc, lw=FS.LW, zorder=3)
        ax2.axhline(0, color='k', lw=.7, zorder=2)
        ax2.set_ylabel(yl, fontsize=8.5)
        FS.grid(ax2)
    plt.setp(axl.get_xticklabels(), visible=False)
    axp.set_xlabel('$n$  (sites)')
    axp.set_xticks(range(0, 21, 2))
    record(fam, 'relative_strong', 'rank-2 wall' if fam == 'path' else 'derived c_1(b*)',
           ns, dat['Ta'][idx], Tex)
    record(fam, 'relative_strong', 'closed form (eq.)', ns, dat['Tb'][idx], Tex)
    if fam == 'cycle':
        record(fam, 'relative_strong', 'two-term (JSON, measured A)', ns, dat['T2'], Tex)
        record(fam, 'relative_strong', 'leading 3.466 n^2', ns, C_REL[fam]*ns.astype(float)**2, Tex)
    else:
        record(fam, 'relative_strong', 'leading 6.931 n^2', ns, C_REL[fam]*ns.astype(float)**2, Tex)


# ------------------------------------------------------------ main
def main():
    check_path_rows()
    ex = {'cycle': W.cycle_strong(), 'path': W.path_strong()}
    mods = additive_models()
    rc, rp = relative_cycle(), relative_path()

    fig = plt.figure(figsize=(12.0, 15.5))
    ga = fig.add_gridspec(3, 2, height_ratios=[3.4, 1.1, 1.1], left=.075, right=.985,
                          top=.955, bottom=.545, hspace=.10, wspace=.27)
    gb = fig.add_gridspec(3, 2, height_ratios=[2.9, 1.1, 1.1], left=.075, right=.985,
                          top=.485, bottom=.045, hspace=.10, wspace=.27)
    for col, fam in enumerate(('cycle', 'path')):
        draw_additive(fig, ga, col, fam, mods[fam], ex[fam])
    draw_relative(fig, gb, 0, 'cycle', rc)
    draw_relative(fig, gb, 1, 'path', rp)
    fig.suptitle('graphs/cycle and graphs/path, strong notions on linear axes: claimed form '
                 'vs exact data  ($q=2$, edge-averaged layers, 1 gate per layer)',
                 fontsize=10.5, y=.985)
    fig.savefig(f'{HERE}/graphs_strong_Tvn_form.png', dpi=150)
    tab = fmt_table()
    print(tab)
    print('wrote figures/graphs_strong_Tvn_form.png')
    return tab


if __name__ == '__main__':
    main()
