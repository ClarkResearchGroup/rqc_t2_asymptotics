"""The `graphs/tree` form figures: five PNGs, replacing the five old-style
scripts `form_tree_additive.py`, `form_tree_qdep.py`, `form_tree_gap.py`,
`form_tree_amplitude.py`, `form_tree_muq.py`.

Built on the `complete_series.py`/`form_complete.py` split: all data loading
lives in `tree_series.py` (which reads `families/graphs/tree/results/*.json`
and calls `walk_fpp.py`'s model functions directly, nothing re-derived); this
file only draws, using `figstyle.py`'s two-panel convention (left = quantity,
right = `|.|` on a log axis) and filled-patch colour keys.

    python figures/form_tree.py

EPISTEMIC STATUS, PER FIGURE (also stated in each function's own docstring):

  form_tree_rate       EXACT dots ((n-1)(1-lambda_1), ARPACK top mode).
                        MODEL: horizontal line at the series limit mu(q),
                        4th-order small-p expansion, nothing fitted.
  form_tree_addstrong   EXACT dots (T_reach, argmax over probe site).
                        n<=31 lumped; n=32..34 float64 shape-lumped
                        weekend runs, complete over all site orbits (these
                        replace the old float32 partial n=32,33 open markers). MODEL: walk-FPP first-passage quantile
                        (modelA_single, solid; modelB_leaf, thin dotted),
                        both evaluated at the TRUE reported argmax site's own
                        leaf-distances -- not the naive "farthest leaf is
                        n-1" assumption, which is wrong at several n (e.g.
                        n=31: argmax is a depth-4 leaf, not the depth-5
                        one). NOTHING FITTED -- no free parameters anywhere
                        in either model curve.
  form_tree_qdep        EXACT dots (T_reach(1e-3)/(n-1), deepest-leaf probe
                        v=n-1). MODEL: the single-far-leaf walk-FPP form
                        (modelA_single at v=n-1) -- deliberately the naive
                        assumption this time, since the deepest leaf IS the
                        probe by construction here. Nothing fitted.
  form_tree_muq         EXACT dots: mu(q) at q=2,3,4,8 (TTN-DMRG n=255
                        value, tree_series.MU_EXACT from ttn_dmrg_tight.md,
                        not re-derived here). MODEL: the p^4 series (solid)
                        plus its p^2/p^3 truncations (thin) -- an
                        independent small-p expansion, NOT fitted to these
                        four points -- and two grey REFERENCE lines (path,
                        cycle) with no claim of matching the tree at all.
  form_tree_amplitude    EXACT dots: ln(A_eff), root and leaf probes,
                        MEASURED T (no model line is drawn -- see that
                        function's own docstring for why). OPEN markers:
                        the EXACT rank-1 amplitude ln A1 (root/leaf, q=2,
                        plus leaf, q=3), from exact enumeration and a
                        converged lumped Lanczos -- a SEPARATE exact
                        quantity, not a form. Right panel is NOT a
                        form-vs-exact residual; it is the gap between
                        these two exact-ish quantities (see docstring).
"""
import os
import math

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

import tree_series as S
import figstyle as FS

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGSIZE = (11.6, 4.5)
DPI = 170

#: this family needs FOUR colour-keyed series (q=2,3,4,8), one more than
#: figstyle.SERIES carries -- a local palette, the same pattern
#: form_complete.py uses for its own N_COLOUR (eigenvector figures).
Q_COLOUR = {2: '#1f4e79', 3: '#c00000', 4: '#2e7d32', 8: '#7b3fa0'}


def _panels():
    return plt.subplots(1, 2, figsize=FIGSIZE)


def _q_keys(qs, label='q'):
    return [Patch(facecolor=Q_COLOUR[q], label=f'${label}={q}$') for q in qs]


def _save(fig, out):
    fig.tight_layout()
    fig.savefig(f'{ROOT}/families/graphs/tree/figures/{out}.png', dpi=DPI)
    plt.close(fig)
    print('wrote', out)


# ============================================================ 1. rate (mu(n,q))
def fig_rate(qs=S.QS):
    """`(n-1)(1-lambda_1)` vs `n`.  EXACT dots: q=2 (mixed and same sectors
    coincide identically, one curve for both, `tree_series.rate_data`'s
    docstring) and q=3,4,8 from the q-sweep spectral top mode.  MODEL:
    horizontal line at the series limit `mu(q) = 1-p-2p^2+2p^3-2.91p^4`,
    `p=q/(q^2+1)` -- an independent small-p expansion (`mu_series.md`), not
    fitted to these curves.  Right panel: `|exact-form|` on log y.
    """
    d = S.rate_data(qs)
    fig, (axL, axR) = _panels()
    alln = np.concatenate([d[q][0] for q in d])

    for q in sorted(d):
        c = Q_COLOUR[q]
        n, y = d[q]
        form = S.rate_form(q)
        axL.axhline(form, color=c, lw=FS.LW, zorder=1)
        axL.plot(n, y, '.', color=c, ms=FS.MS, zorder=3)
        axR.plot(n, np.abs(y - form), '.', color=c, ms=FS.MS, zorder=3)

    keys = [FS.form_key(r'series limit $\mu(q)$'), FS.exact_key(r'exact $(n{-}1)(1-\lambda_1)$')]
    keys += _q_keys(sorted(d))
    FS.legend(axL, keys, loc='center right')
    axL.set_xlabel('$n$')
    axR.set_xlabel('$n$')
    axL.set_ylabel(r'$(n-1)(1-\lambda_1)$')
    axR.set_ylabel(r'$|(n-1)(1-\lambda_1)-\mu(q)|$')
    FS.logminor(axR, 'y')
    for ax in (axL, axR):
        FS.grid(ax)
    _save(fig, 'form_tree_rate')
    return d


# ==================================================== 2. additive strong T_reach
def fig_addstrong(q=2, eps=1e-3):
    """`T_reach(1e-3)` vs `n`, log-log.  EXACT dots: mixed sector, argmax
    over probe site (`T_reach_max_over_single_zero_sites`).  n=32,33 are
    OPEN markers -- `dtype: float32`, `complete: false` (partial site-orbit
    sweep upstream), not a fully verified argmax.  MODEL (solid):
    `walk_fpp.modelA_single`, the walk first-passage quantile, evaluated at
    the TRUE reported argmax site's own leaf-distances -- not the naive
    "farthest leaf is n-1" assumption, which differs from the true argmax at
    several n (e.g. n=31: argmax is a depth-4 leaf, not the deepest depth-5
    one).  `walk_fpp.modelB_leaf` (thin dotted) is drawn alongside for
    comparison, same true-argmax probe.  NEITHER model has a free
    parameter -- no fitting anywhere on this figure.  Right panel:
    `|form/exact-1|` on log y, both models, at every n (the model does not
    depend on the float32/partial flag, so it is evaluated there too).
    """
    d = S.addstrong_data('mixed')
    n_full, T_full = d['n_full'], d['T_full']
    n_open, T_open = d['n_open'], d['T_open']
    argmax = d['argmax_site']
    alln = np.concatenate([n_full, n_open])
    order = np.argsort(alln)
    alln = alln[order]

    modelA = np.array([S.addstrong_form_A(n, argmax[int(n)], q, eps) for n in alln])
    modelB = np.array([S.addstrong_form_B(n, argmax[int(n)], q, eps) for n in alln])
    exact_all = np.concatenate([T_full, T_open])[order]

    fig, (axL, axR) = _panels()
    c = Q_COLOUR[q]

    axL.plot(alln, modelA, '-', color=c, lw=FS.LW, zorder=2)
    axL.plot(alln, modelB, ':', color=c, lw=1.1, alpha=.85, zorder=2)
    axL.plot(n_full, T_full, '.', color=c, ms=FS.MS, zorder=4)
    if len(n_open):
        axL.plot(n_open, T_open, 'o', mfc='none', mec=c, ms=FS.MS * .95,
                  mew=1.2, zorder=4)

    for y, ls, lab in ((modelA, '-', 'model A (single far leaf, true argmax)'),
                        (modelB, ':', 'model B (max over leaves, true argmax)')):
        with np.errstate(divide='ignore', invalid='ignore'):
            rel = np.abs(y / exact_all - 1.0)
        axR.plot(alln, rel, '.' + ls, color=c, ms=FS.MS * .85, lw=1.0, zorder=3)

    keys = [FS.form_key('model A (solid)'),
            FS.exact_key('exact, max over all site orbits\n($n\\leq31$ lumped; $n=32..34$ float64 shape-lumped)')]
    if len(n_open):
        keys.append(FS.big_key('float32, partial sweep'))
    FS.legend(axL, keys, loc='lower right', title=f'$q={q}$')
    axL.set_xscale('log'); axL.set_yscale('log')
    FS.logticks(axL, [4, 8, 16, 32], axis='x')
    FS.logminor(axL, 'y')
    axR.set_xscale('log')
    FS.logticks(axR, [4, 8, 16, 32], axis='x')
    axL.set_xlabel('$n$'); axR.set_xlabel('$n$')
    axL.set_ylabel(r'$T_{\rm reach}(10^{-3})$   [layers]')
    axR.set_ylabel(r'$|{\rm form}/{\rm exact}-1|$')
    FS.logminor(axR, 'y')
    for ax in (axL, axR):
        FS.grid(ax)
    _save(fig, 'form_tree_addstrong')
    return d


# =========================================================== 3. q-dependence
def fig_qdep(qs=S.QS, eps=1e-3):
    """`T_reach(1e-3)/(n-1)` vs `log2(n)`, deepest-leaf probe (`v=n-1`),
    across q.  EXACT dots: `q_sweep/q{q}_n{n}_mixed_leaf.json`, n=7,11,15,
    23,31 (q=3,4 at n=31 timed out upstream and are simply absent -- never
    plotted as zero).  MODEL (solid line, colour-keyed by q): the
    single-far-leaf walk-FPP form (`walk_fpp.modelA_single` at `v=n-1`) --
    the naive assumption is exactly right here, since the probe IS the
    deepest leaf by construction.  Nothing fitted.  Right panel:
    `|form/exact-1|` on log y.
    """
    d = S.qdep_data(qs)
    fig, (axL, axR) = _panels()

    for q in sorted(d):
        c = Q_COLOUR[q]
        n, y = d[q]
        axL.plot(np.log2(n), y, '.', color=c, ms=FS.MS, zorder=3)
        ng = np.arange(int(n.min()), int(n.max()) + 1)
        ng = ng[(ng > 1)]
        form_dense = np.array([S.qdep_form(x, q, eps) for x in ng])
        axL.plot(np.log2(ng), form_dense, '-', color=c, lw=FS.LW, zorder=2)

        form_at_n = np.array([S.qdep_form(x, q, eps) for x in n])
        with np.errstate(divide='ignore', invalid='ignore'):
            rel = np.abs(form_at_n / y - 1.0)
        axR.plot(np.log2(n), rel, '.', color=c, ms=FS.MS, zorder=3)

    keys = [FS.form_key('single-far-leaf model'), FS.exact_key('exact, leaf probe')]
    keys += _q_keys(sorted(d))
    FS.legend(axL, keys, loc='upper left')
    axL.set_xlabel(r'$\log_2 n$'); axR.set_xlabel(r'$\log_2 n$')
    axL.set_ylabel(r'$T_{\rm reach}(10^{-3})/(n-1)$   [gates/site]')
    axR.set_ylabel(r'$|{\rm form}/{\rm exact}-1|$')
    FS.logminor(axR, 'y')
    for ax in (axL, axR):
        FS.grid(ax)
    _save(fig, 'form_tree_qdep')
    return d


# =========================================================== 4. mu(q) series
def fig_muq():
    """`mu` vs `p=q/(q^2+1)`.  EXACT dots: `mu(q)` at q=2,3,4,8
    (n=31/63-converged best estimate, `mu_series.md`, hand-transcribed, not
    re-derived).  MODEL: the p^4 series (solid) -- an independent small-p
    expansion, NOT fitted to these four points -- plus its p^2 and p^3
    truncations (thin lines), and two grey REFERENCE curves (path `1-2p`,
    cycle `2(1-2p)`) shown only to place the tree's rate relative to graphs
    with no branching, not as candidate forms for it.  Right panel:
    `|exact-series(p^4)|` on log y, at the four q points.
    """
    qs, mus = S.muq_exact()
    ps = S.p_of_q(qs)
    fig, (axL, axR) = _panels()

    pp = np.linspace(0.01, 0.5, 300)
    axL.plot(pp, [S.mu_series(p, order=2) for p in pp], ':', color=FS.INK,
              lw=1.3, zorder=2)
    axL.plot(pp, [S.mu_series(p, order=3) for p in pp], '--', color=FS.INK,
              lw=1.3, zorder=2)
    axL.plot(pp, [S.mu_series(p, order=4) for p in pp], '-', color=FS.INK,
              lw=FS.LW * 1.2, zorder=3)
    axL.plot(pp, S.path_rate(pp), '-', color='#7f7f7f', lw=1.2, alpha=.8, zorder=1)
    axL.plot(pp, S.cycle_rate(pp), '-', color='#7f7f7f', lw=1.2, alpha=.5, zorder=1)

    for q, p, m in zip(qs, ps, mus):
        axL.plot(p, m, '.', color=FS.INK, ms=FS.MS * 1.3, zorder=5)
        axL.annotate(f'$q={int(q)}$', xy=(p, m), xytext=(4, 5),
                      textcoords='offset points', fontsize=8.5)

    form4 = np.array([S.mu_series(p, order=4) for p in ps])
    axR.plot(ps, np.abs(mus - form4), '.', color=FS.INK, ms=FS.MS * 1.3, zorder=3)

    keys = [FS.form_key('series to $p^4$'), FS.exact_key('exact $\\mu(q)$')]
    from matplotlib.lines import Line2D
    keys += [Line2D([], [], color=FS.INK, lw=1.3, ls=':', label='series to $p^2$'),
             Line2D([], [], color=FS.INK, lw=1.3, ls='--', label='series to $p^3$'),
             Line2D([], [], color='#7f7f7f', lw=1.2, label='path: $1-2p$'),
             Line2D([], [], color='#7f7f7f', lw=1.2, alpha=.5, label='cycle: $2(1-2p)$')]
    FS.legend(axL, keys, loc='upper right')
    axL.set_xlabel('$p=q/(q^2+1)$'); axR.set_xlabel('$p=q/(q^2+1)$')
    axL.set_ylabel(r'$\mu$')
    axL.set_ylim(-0.1, 1.5)
    axR.set_ylabel(r'$|\mu_{\rm exact}-{\rm series}(p^4)|$')
    FS.logminor(axR, 'y')
    for ax in (axL, axR):
        FS.grid(ax)
    _save(fig, 'form_tree_muq')
    return dict(qs=qs, ps=ps, mus=mus)


# ============================================================= 5. amplitude
def fig_amplitude(q=2):
    """`ln(A_eff) = mu(n) T(n)/(n-1) - ln(1e3)` vs `log2(n)`, q=2, root and
    argmax-leaf probes -- EXACT dots, both `mu(n)` and `T(n)` measured
    (`tree_series.amplitude_data`).  OPEN markers: the EXACT rank-1 amplitude
    `ln A1 = ln(f_1(b_v) * E_pi|f_1|)`, from exact enumeration (n<=15) and a
    converged lumped Lanczos (n=23,24,31) (`reference/amplitude.json`,
    `mn_exact_tight.md`, `amp_reconcile_tight.md`) -- a SEPARATE exact
    quantity (rank-1 truncation of the same expansion), not a model. A third
    q=3 leaf series (triangles) is included for cross-q comparison
    (`mn_arity_tight.md`).

    NO FORM/MODEL LINE IS DRAWN. The growth law of `ln A1` in `n` is open
    (q=2 increments still growing at n=31; q=3 leaf increments nearly
    constant) -- there is no closed form to draw as a line.

    RIGHT PANEL IS NOT A FORM-VS-EXACT RESIDUAL. It is
    `|ln A1 - ln(A_eff)|` -- the gap between the two EXACT-ish quantities on
    the left panel (rank-1 amplitude vs the full multi-mode effective
    amplitude), at the n where both are available. The mode expansion is
    non-normal (`scaling_tight.md`: sub-leading modes can be 20-50x the
    leading one and mostly cancel), so this gap can be large in either
    direction -- it measures how much rank-1 truncation misses, not a
    formula's error.
    """
    d = S.amplitude_data(q)
    n = d['n']
    fig, (axL, axR) = _panels()
    C_ROOT, C_LEAF, C_Q3 = Q_COLOUR[2], '#c00000', Q_COLOUR[3]

    axL.plot(np.log2(n), d['lnA_root'], '.', color=C_ROOT, ms=FS.MS, zorder=3)
    axL.plot(np.log2(n), d['lnA_leaf'], '.', color=C_LEAF, ms=FS.MS, zorder=3)
    axL.plot(np.log2(d['rank1_root_n']), d['rank1_root_ln'], 'o', mfc='none',
              mec=C_ROOT, ms=FS.MS * 1.1, mew=1.3, zorder=4)
    axL.plot(np.log2(d['rank1_leaf_n']), d['rank1_leaf_ln'], 'o', mfc='none',
              mec=C_LEAF, ms=FS.MS * 1.1, mew=1.3, zorder=4)
    axL.plot(np.log2(d['q3_leaf_n']), d['q3_leaf_ln'], '^', mfc='none',
              mec=C_Q3, ms=FS.MS * 1.1, mew=1.3, zorder=4)

    def _resid(rank1_n, rank1_ln, eff_n, eff_ln, color):
        eff = dict(zip(eff_n.astype(int), eff_ln))
        xs, ys = [], []
        for nn, ln1 in zip(rank1_n, rank1_ln):
            e = eff.get(int(nn))
            if e is None:
                continue
            xs.append(math.log2(nn)); ys.append(abs(ln1 - e))
        if xs:
            axR.plot(xs, ys, 'o', mfc='none', mec=color, ms=FS.MS, mew=1.3, zorder=3)

    _resid(d['rank1_root_n'], d['rank1_root_ln'], n, d['lnA_root'], C_ROOT)
    _resid(d['rank1_leaf_n'], d['rank1_leaf_ln'], n, d['lnA_leaf'], C_LEAF)

    keys = [Patch(facecolor=C_ROOT, label='root probe'),
            Patch(facecolor=C_LEAF, label='leaf probe (argmax)'),
            FS.exact_key(r'exact $\ln A_{\rm eff}$ (from exact $T$)'),
            FS.big_key('exact rank-1 $\\ln A_1$ ($q=2$)'),
            Line2D([0], [0], marker='^', mfc='none', mec=C_Q3, mew=1.3,
                   ls='none', ms=FS.MS * 1.1, label='exact rank-1 $\\ln A_1$, leaf ($q=3$)')]
    FS.legend(axL, keys, loc='upper left', title=f'$q={q}$')
    axL.set_xlabel(r'$\log_2 n$'); axR.set_xlabel(r'$\log_2 n$')
    axL.set_ylabel(r'$\ln A$')
    axR.set_ylabel(r'$|\ln A_1-\ln A_{\rm eff}|$'
                    '\n(rank-1 vs effective; NOT a form residual)')
    FS.logminor(axR, 'y')
    for ax in (axL, axR):
        FS.grid(ax)
    _save(fig, 'form_tree_amplitude')
    return d


# ==================================================== 6. antidepth (anti/relweak)
def fig_antidepth(qs=(2, 3, 4), eps=1e-3):
    """`T(1e-3)` vs `n`: anticoncentration (dots) and relative_weak (open
    x, same colour), q=2,3,4 -- EXACT, `reference/notions.json` `crossings`
    (dense route at small n, lumped-extra route at larger n; see each row's
    own `route` field there). MODEL, per q, both using a SINGLE FIXED
    amplitude read off at the largest n available for that q (no per-n
    interpolation, no fitting): rank-1 form (dashed)
    `(n-1)/mu(q)*ln(f1(0)^2/eps)`, f1(0) the same-sign slow mode's root
    value; band form (solid) `(n-1)/mu(q)*ln(C_a/eps)`, `C_a` the measured
    effective amplitude `A_eff` for anticoncentration at that same n.
    `mu(q)` is `reference/mu_series.json`'s exact large-n value. Right
    panel: `|form/exact-1|` for anticoncentration against both forms;
    relative_weak carries no form here (the two notions' T(1e-3) coincide
    almost everywhere per `notions.md`'s argmax note, so it is shown only
    for comparison).
    """
    anti = S.notions_series('anticoncentration', qs)
    relw = S.notions_series('relative_weak', qs)
    fig, (axL, axR) = _panels()

    for q in qs:
        c = Q_COLOUR[q]
        if q in anti:
            n, T = anti[q]
            n_dense = np.linspace(n.min(), n.max(), 200)
            r1 = np.array([S.antidepth_form(x, q, 'rank1', eps) for x in n_dense])
            bd = np.array([S.antidepth_form(x, q, 'band', eps) for x in n_dense])
            axL.plot(n_dense, r1, '--', color=c, lw=FS.LW, zorder=2)
            axL.plot(n_dense, bd, '-', color=c, lw=FS.LW, zorder=2)
            axL.plot(n, T, '.', color=c, ms=FS.MS, zorder=4)

            r1n = np.array([S.antidepth_form(x, q, 'rank1', eps) for x in n])
            bdn = np.array([S.antidepth_form(x, q, 'band', eps) for x in n])
            with np.errstate(divide='ignore', invalid='ignore'):
                axR.plot(n, np.abs(r1n / T - 1.0), '.', color=c, ms=FS.MS * .85, zorder=3)
                axR.plot(n, np.abs(bdn / T - 1.0), 'x', color=c, ms=FS.MS * .8, mew=1.2, zorder=3)
        if q in relw:
            n, T = relw[q]
            axL.plot(n, T, 'x', color=c, ms=FS.MS * .9, mew=1.3, zorder=4)

    keys = [FS.exact_key('anticoncentration (exact)'),
            Line2D([], [], color=FS.INK, marker='x', ls='none', ms=FS.MS * .9,
                   mew=1.3, label='relative_weak (exact)'),
            FS.form_key('rank-1 form (dashed)', ls='--'),
            FS.form_key('band form (solid)', ls='-')]
    keys += _q_keys(qs)
    FS.legend(axL, keys, loc='lower right')
    axL.set_title('exact, all-zero row: $q=2$ $n\\leq31$ lumped, $n=32..37$ shape-lumped float64', fontsize=8.5)
    axL.set_xlabel('$n$'); axR.set_xlabel('$n$')
    axL.set_ylabel(r'$T_{\rm reach}(10^{-3})$   [layers]')
    axR.set_ylabel(r'$|{\rm form}/{\rm exact}-1|$   (anticoncentration; $\bullet$ rank-1, $\times$ band)')
    FS.logminor(axR, 'y')
    for ax in (axL, axR):
        FS.grid(ax)
    _save(fig, 'form_tree_antidepth')
    return dict(anti=anti, relw=relw)


# ======================================================== 7. additive weak
def fig_addweak(qs=(2, 3, 4), eps=1e-3):
    """`T(1e-3)` vs `n` for additive_weak (= measurable_weak), q=2,3,4 --
    EXACT, `reference/notions.json` `crossings`. MODEL (solid): the rank-1
    form `(n-1)/mu(q)*ln(f1(0)*E|f1|/eps)`, a SINGLE fixed amplitude
    (`f1(0)*E|f1|`, the same-sign slow mode's root value times its L1 norm)
    read off at the largest n available per q -- nothing fitted. Right
    panel: `|form/exact-1|` on log y.
    """
    d = S.notions_series('additive_weak', qs)
    fig, (axL, axR) = _panels()

    for q in qs:
        if q not in d:
            continue
        c = Q_COLOUR[q]
        n, T = d[q]
        n_dense = np.linspace(n.min(), n.max(), 200)
        form_dense = np.array([S.addweak_form(x, q, eps) for x in n_dense])
        axL.plot(n_dense, form_dense, '-', color=c, lw=FS.LW, zorder=2)
        axL.plot(n, T, '.', color=c, ms=FS.MS, zorder=4)

        form_at_n = np.array([S.addweak_form(x, q, eps) for x in n])
        with np.errstate(divide='ignore', invalid='ignore'):
            axR.plot(n, np.abs(form_at_n / T - 1.0), '.', color=c, ms=FS.MS, zorder=3)

    keys = [FS.form_key(r'rank-1 form $(n{-}1)/\mu\,\ln(f_1(0)E|f_1|/\varepsilon)$'),
            FS.exact_key('exact additive_weak ($q=2$: to $n=37$, weekend float64)')]
    keys += _q_keys([q for q in qs if q in d])
    FS.legend(axL, keys, loc='lower right')
    axL.set_xlabel('$n$'); axR.set_xlabel('$n$')
    axL.set_ylabel(r'$T_{\rm reach}(10^{-3})$   [layers]')
    axR.set_ylabel(r'$|{\rm form}/{\rm exact}-1|$')
    FS.logminor(axR, 'y')
    for ax in (axL, axR):
        FS.grid(ax)
    _save(fig, 'form_tree_addweak')
    return d


# ==================================================== 8. relative strong
def fig_relstrong(q=2, eps=1e-3, n_match=24):
    """`T(1e-3)` vs `n`, log-log, q=2. EXACT dots: relative_strong (dense
    route n=4..10, orbit-max route n=11..24 -- both merged in
    `reference/notions.json`'s `crossings`, one continuous series) and
    additive_strong (dense n=4..10, orbit-max n=11..24, shape_lumped tail
    n=25..33) shown for comparison, no form drawn for it. MODEL (solid,
    relative_strong only): `(n-1)/mu(q)*[ln(1/eps) + n*ln2 + c]`, with the
    additive constant `c` SOLVED so the form matches the exact value at
    n={n_match} exactly (one point pins one parameter -- not a least-squares
    fit). Right panel: `|form/exact-1|` for relative_strong only.
    """
    relS = S.notions_series('relative_strong', (q,))[q]
    addS = S.notions_series('additive_strong', (q,))[q]
    c = S.relstrong_form_c(q, eps, n_match)
    fig, (axL, axR) = _panels()

    n_r, T_r = relS
    n_a, T_a = addS
    n_dense = np.linspace(n_r.min(), max(n_r.max(), n_a.max()), 300)
    form_dense = np.array([S.relstrong_form(x, q, eps, c) for x in n_dense])

    c_rel, c_add = Q_COLOUR[q], FS.SERIES[1]
    axL.plot(n_dense, form_dense, '-', color=c_rel, lw=FS.LW, zorder=2)
    axL.plot(n_r, T_r, '.', color=c_rel, ms=FS.MS, zorder=4)
    axL.plot(n_a, T_a, '.', color=c_add, ms=FS.MS, zorder=3)
    wk = S.weekend_relstrong()
    n_c = np.array([n for n in sorted(wk) if n > n_match], float)
    T_c = np.array([wk[int(n)][0] for n in n_c])
    axL.plot(n_c, T_c, 'D', mfc='none', mec=c_rel, ms=FS.MS * .75, mew=1.2, zorder=4)
    axL.axvline(n_match, color=FS.INK, lw=.8, ls=':', alpha=.5, zorder=1)

    form_at_n = np.array([S.relstrong_form(x, q, eps, c) for x in n_r])
    with np.errstate(divide='ignore', invalid='ignore'):
        axR.plot(n_r, np.abs(form_at_n / T_r - 1.0), '.', color=c_rel, ms=FS.MS, zorder=3)

    form_c = np.array([S.relstrong_form(x, q, eps, c) for x in n_c])
    axR.plot(n_c, np.abs(form_c / T_c - 1.0), 'D', mfc='none', mec=c_rel,
             ms=FS.MS * .75, mew=1.2, zorder=3)

    keys = [FS.form_key(r'form, $c$ matched at $n{=}%d$' % n_match),
            Patch(facecolor=c_rel, label='relative_strong (exact, orbit-max, $n\\leq24$)'),
            Line2D([], [], color=c_rel, marker='D', mfc='none', ls='none', mew=1.2,
                   ms=FS.MS * .75, label='relative_strong, $n=25..33$: exact at ONE site orbit,\nCONDITIONAL on it being the argmax (= additive argmax)'),
            Patch(facecolor=c_add, label='additive_strong (exact, all site orbits, to $n=34$)')]
    FS.legend(axL, keys, loc='upper left', title=f'$q={q}$')
    axL.set_xscale('log'); axL.set_yscale('log')
    FS.logticks(axL, [4, 8, 16, 32], axis='x')
    FS.logminor(axL, 'y')
    axR.set_xscale('log')
    FS.logticks(axR, [4, 8, 16, 32], axis='x')
    axL.set_xlabel('$n$'); axR.set_xlabel('$n$')
    axL.set_ylabel(r'$T_{\rm reach}(10^{-3})$   [layers]')
    axR.set_ylabel(r'$|{\rm form}/{\rm exact}-1|$   (relative_strong; open = conditional)')
    FS.logminor(axR, 'y')
    for ax in (axL, axR):
        FS.grid(ax)
    _save(fig, 'form_tree_relstrong')
    return dict(relS=relS, addS=addS, c=c)


TREE_FIGS = (fig_rate, fig_addstrong, fig_qdep, fig_muq, fig_amplitude,
             fig_antidepth, fig_addweak, fig_relstrong)


if __name__ == '__main__':
    plt.rcParams['text.usetex'] = False
    for fn in TREE_FIGS:
        fn()
