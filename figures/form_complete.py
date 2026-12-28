"""The `graphs/complete` \\S2 form figures: ONE figure per boxed formula.

Built on the `perfect_matching` split -- all the content is in
`complete_series.py`, which reads `families/graphs/complete/reference/*.json`
(plus a handful of the family's own closed-form utility calls, see that
file's header) and computes no physics beyond that.  This file only draws.

    python figures/form_complete.py

Conventions shared with `form_pm.py` / `figstyle.py`: two panels (quantity,
then `|error|` on a log axis), one legend box on the left panel, colour keyed
as filled patches, log axes with decade minors never switched off.  See
`figstyle.py`'s module docstring for why those three are not negotiable.

WHERE THIS FAMILY'S FIGURES DEPART FROM `perfect_matching`'s, AND WHY.

* **No big/translucent "claim not verified" marker anywhere in this file.**
  `perfect_matching` needed one because its reduced routes each propagate
  ONE row and a separate dense `2^n` check is needed, at every size, to know
  that row is the argmax. `graphs/complete` is `edge_averaged`, so `Phi^T` is
  PSD at every `T` and the Gram-collapse lemma + gate-rule corollary
  (`README.md` item 7) put every pair-max on a diagonal UNCONDITIONALLY --
  and every label class here is an `S_n`-orbit, so an orbit-lumped "exact"
  curve already IS the max over labels, not an approximation of it. There is
  no size-dependent claim left to flag.
* **Two figures (`eigenvector_same`, `eigenvector_mixed`) are plotted
  against `y=|a|/n`, not `n`.** Those two boxes are POINTWISE statements on
  the label range at fixed `n,q`; colour there carries `n` (patches keyed by
  size, not `epsilon`), and the right panel is RELATIVE deviation
  `|u_exact/u_form - 1|`, not an absolute gap -- the box's own remainder is
  multiplicative, `u_1=\\sqrt{n}\\,G(y)\\,(1+O(n^{-1}))`, and a relative
  diagnostic is what that statement is about. Both departures are named in
  each figure's own docstring, not just here.
* **`fig_addstrong`'s right panel is not `|T_form-T_exact|`.** See its
  docstring and `complete_series.addstrong`'s: the raw gap is real and does
  not shrink to zero over the six doublings this family reaches, which is a
  correct feature of a `Theta(\\ln n/\\ln n)`-slow correction term and would
  read as a failing form if drawn as a closing residual. The flatness
  diagnostic is what \\S2.4 is established by.
"""
import os
import math

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import complete_series as S
import figstyle as FS

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGSIZE = (11.6, 4.5)
DPI = 170

TICKS = [4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096]

RESID_LAB = r'$|T_{\rm form}-T_{\rm exact}|$   (layers)'
DEPTH_LAB = r'$T$   (layers)'


def _panels():
    return plt.subplots(1, 2, figsize=FIGSIZE)


def _xaxis(axes, n):
    """Same rule as `form_pm.py`: label the biggest real sizes even off the
    power-of-two grid, because the largest `n` a sweep reaches is the one a
    reader is most likely to want to read off, uneven spacing or not."""
    have = sorted({int(x) for x in n})
    ticks = [t for t in TICKS if min(n) <= t <= max(n)]
    for t in have[-2:]:
        if t not in ticks and all(abs(np.log(t / u)) > 0.12 for u in ticks):
            ticks.append(t)
    ticks = sorted(set(ticks))
    for ax in axes:
        FS.logticks(ax, ticks, axis='x')
        ax.set_xlabel('$n$')
        FS.grid(ax)


def _save(fig, out):
    fig.tight_layout()
    os.makedirs(f'{ROOT}/families/graphs/complete/figures', exist_ok=True)
    fig.savefig(f'{ROOT}/families/graphs/complete/figures/{out}.png', dpi=DPI)
    plt.close(fig)
    print('wrote', out)


def _dense(n, k=60):
    """Coarser than `form_pm.py`'s (`k=500`): this family's `lambda_1` is an
    EXACT tridiagonal solve, not a formula, and `complete_series.lambda1_exact`
    caches it, but a dense LINE still means one solve per grid point. `k=60`
    log-spaced points is enough to look smooth on these axes and keeps every
    figure here under a few seconds -- `n=4096` alone costs ~0.5s."""
    return np.geomspace(min(n), max(n), k)


# ------------------------------------------------------------ 1. eigenvalue
#: colour carries j here (the eigenvalue INDEX), not eps -- this box has no
#: eps at all. Same three-slot palette, repurposed exactly as
#: `form_pm.fig_addstrong_q` repurposes it for q, with a legend title saying
#: so (`figstyle.legend`'s `title` argument exists for this).
def fig_rate(q=2):
    """eq:rate.  `n(1-lambda_j) = j\\,\\theta_1(q) + O(1/n)`, `j=1,2,3`."""
    d = S.rate(q=q)
    js = d['js']
    alln = np.concatenate([d['curves'][j][0] for j in js])
    fig, (axL, axR) = _panels()

    for i, j in enumerate(js):
        c = FS.SERIES[i]
        n, y = d['curves'][j]
        axL.axhline(d['form'][j], color=c, ls=':', lw=1.1, zorder=1)
        axL.plot(n, y, '.', color=c, ms=FS.MS, zorder=3)
        axR.plot(n, np.abs(y - d['form'][j]), '.', color=c, ms=FS.MS, zorder=3)

    keys = [FS.form_key(r'$j\,\theta_1(q)$', ls=':'), FS.exact_key(r'exact $n(1-\lambda_j)$')]
    keys += [Patch(facecolor=FS.SERIES[i], label=f'$j={j}$') for i, j in enumerate(js)]
    FS.legend(axL, keys, loc='lower right', title=f'$q={q}$')
    axL.set_ylabel(d['ylab'])
    axR.set_ylabel(r'$|n(1-\lambda_j)-j\theta_1(q)|$')
    FS.logminor(axR, 'y')
    _xaxis((axL, axR), alln)
    _save(fig, 'form_complete_rate')
    return d


# ------------------------------------------------- 2. eigenvector (same-sign)
#: colour carries n on both eigenvector figures -- patches keyed by size.
N_COLOUR = dict(zip((32, 128, 512), FS.SERIES))


def _n_keys(ns):
    return [Patch(facecolor=N_COLOUR[n], label=f'$n={n}$') for n in ns]


def fig_eigenvector_same(q=2):
    """\\S2.1.1.  `u_1(a)=\\sqrt{n}\\,G(y)`, `y=|a|/n`, plotted against `y` (NOT
    `n`) -- see this file's module docstring. `G` does not depend on `n`, so
    ONE dense line serves every size; only the exact dots vary with `n`."""
    d = S.eigenvector_same(q=q)
    fig, (axL, axR) = _panels()

    axL.plot(d['ydense'], d['Gdense'], color=FS.INK, lw=FS.LW, zorder=2)
    for n in d['ns']:
        c = N_COLOUR[n]
        p = d['profiles'][n]
        axL.plot(p['y'], p['exact'] / math.sqrt(n), '.', color=c, ms=FS.MS, zorder=3)
        with np.errstate(divide='ignore', invalid='ignore'):
            rel = np.abs(p['exact'] / p['form'] - 1.0)
        axR.plot(p['y'], rel, '.', color=c, ms=FS.MS * 0.8, zorder=3)

    FS.legend(axL, [FS.form_key('$G(y)$'), FS.exact_key(r'exact $u_1(a)/\sqrt{n}$')]
              + _n_keys(d['ns']), loc='lower right', title=f'$q={q}$')
    axL.set_xlabel('$y=|a|/n$')
    axR.set_xlabel('$y=|a|/n$')
    axL.set_ylabel(r'$u_1(a)/\sqrt{n}$')
    axR.set_ylabel(r'$|u_{1,\rm exact}/u_{1,\rm form}-1|$')
    FS.logminor(axR, 'y')
    for ax in (axL, axR):
        FS.grid(ax)
    _save(fig, 'form_complete_eigenvector_same')
    return d


# ------------------------------------------------- 3. eigenvector (mixed)
def fig_eigenvector_mixed(q=2):
    """\\S2.1.2.  `u_bulk(a)`, `y=|a|/n`, `h=0..n-2` (the live shell; `h=n-1`
    is the trap and is off this axis by construction -- `G_bulk` has a pole
    there). `G_bulk` DOES depend on `n` (the `n/(n-|a|-1)` boundary factor),
    so unlike the same-sign figure each `n` draws its OWN form line, in its
    own colour -- the same pattern `form_pm.py` uses for a per-`eps` line.

    `u_trap` is not on these axes: it is the exact indicator of one shell,
    with nothing approximate to score against a form (see
    `complete_series.eigenvector_mixed`'s docstring). Caption: `u_trap`
    verified to the bit (`reference/mixed_eigenvector.json:trap`,
    `log_pi_shell_diff = 0.0`); its one approximate property, the angle to
    the cluster plane, is `\\sqrt{\\kappa_q/n}\\,(1+O(1/n))`, not plotted here.
    """
    d = S.eigenvector_mixed(q=q)
    fig, (axL, axR) = _panels()

    inlier_vals = []
    for n in d['ns']:
        c = N_COLOUR[n]
        p = d['profiles'][n]
        order = np.argsort(p['y'])
        axL.plot(p['y'][order], p['form'][order] / math.sqrt(n), '-',
                  color=c, lw=FS.LW, zorder=2)
        axL.plot(p['y'], p['exact'] / math.sqrt(n), '.', color=c, ms=FS.MS, zorder=3)
        with np.errstate(divide='ignore', invalid='ignore'):
            rel = np.abs(p['exact'] / p['form'] - 1.0)
        axR.plot(p['y'], rel, '.', color=c, ms=FS.MS * 0.8, zorder=3)
        # the boundary factor n/(n-|a|-1) means the last few live-shell
        # points are a POLE, by construction (u_bulk's own docstring: it
        # vanishes at the true eigenvector's trap direction, and diverges in
        # the naive continuum picture the closer |a| sits to n-1). Scale the
        # panel to the BULK of the profile, same rule `form_pm.py` uses for a
        # form that diverges away from the data: those last points run off
        # the top rather than compressing the other 95% of the curve to a
        # flat line at the bottom.
        inlier = p['y'] <= 1.0 - 5.0 / n
        inlier_vals.append((p['exact'][inlier] / math.sqrt(n)))
        inlier_vals.append((p['form'][inlier] / math.sqrt(n)))

    lo = min(v.min() for v in inlier_vals)
    hi = max(v.max() for v in inlier_vals)
    pad = 0.08 * (hi - lo)
    axL.set_ylim(lo - pad, hi + pad)

    FS.legend(axL, [FS.form_key(r'$G_{\rm bulk}(n,y)$, per $n$'),
                    FS.exact_key(r'exact $u_{\rm bulk}(a)/\sqrt{n}$')]
              + _n_keys(d['ns']), loc='lower left', title=f'$q={q}$, bulk member')
    axL.set_xlabel('$y=|a|/n$  ($h\\leq n-2$, live shell)')
    axR.set_xlabel('$y=|a|/n$')
    axL.set_ylabel(r'$u_{\rm bulk}(a)/\sqrt{n}$')
    axR.set_ylabel(r'$|u_{\rm bulk,exact}/u_{\rm bulk,form}-1|$')
    FS.logminor(axR, 'y')
    for ax in (axL, axR):
        FS.grid(ax)
    _save(fig, 'form_complete_eigenvector_mixed')
    return d


# ---------------------------------------- the depth figures (n on x, log-log)
def _depth(out, series, form_fn, keys, loc='upper right', left_log=None,
           second_marker=None):
    """Shared shape for the four depth figures.  `second_marker`, if given,
    is `(curves_dict, marker)` for a SECOND exact series in the SAME colour
    as the primary -- used once, by `fig_antidepth`, for relative weak beside
    anticoncentration (see that figure's docstring for why this is a plain
    second marker and not the halo convention)."""
    q = series['q']
    epss = sorted(series['curves'], reverse=True)
    alln = np.concatenate([series['curves'][e][0] for e in epss])
    nn = _dense(alln)
    fig, (axL, axR) = _panels()

    for i, eps in enumerate(epss):
        c = FS.SERIES[i]
        axL.plot(nn, [form_fn(x, eps, q) for x in nn], color=c, lw=FS.LW, zorder=2)
        n, y = series['curves'][eps]
        axL.plot(n, y, '.', color=c, ms=FS.MS, zorder=3)
        f = series['forms'][eps][1]
        axR.plot(n, np.abs(f - y), '.', color=c, ms=FS.MS, zorder=3)
        if second_marker is not None:
            cd, mk = second_marker
            n2, y2 = cd[eps]
            axL.plot(n2, y2, mk, color=c, ms=FS.MS * 0.85, zorder=3, mfc='none')
            f2 = np.array([form_fn(x, eps, q) for x in n2])
            axR.plot(n2, np.abs(f2 - y2), mk, color=c, ms=FS.MS * 0.85,
                      zorder=3, mfc='none')

    ys = np.concatenate([series['curves'][e][1] for e in epss])
    lo, hi = ys.min(), ys.max()
    if left_log:
        axL.set_ylim(lo / 1.15, hi * 1.15)
    else:
        pad = 0.08 * (hi - lo)
        axL.set_ylim(lo - pad, hi + pad)

    FS.legend(axL, keys + FS.eps_keys(epss), loc=loc)
    axL.set_ylabel(DEPTH_LAB)
    axR.set_ylabel(RESID_LAB)
    if left_log:
        FS.logticks(axL, left_log, axis='y')
    FS.logminor(axR, 'y')
    _xaxis((axL, axR), alln)
    _save(fig, out)
    return series


# --------------------------------------- 4. anticoncentration / relative weak
def fig_antidepth():
    """eq:antidepth.  Anticoncentration ('.') is the primary series --
    \\S2.1.1's `G(0)^2=1-q^{-2}` is exactly this row's amplitude; relative
    weak ('x', open) is a SECOND exact series in the same colour, not a halo:
    the two are different functionals that agree closely but not exactly (see
    `complete_series.antidepth`'s docstring for the `n=4` exception, `2.48`
    layers at `eps=0.1`) and neither is a subset of the other's `n`-range
    here, so `figstyle.py`'s two established halo meanings do not apply."""
    d = S.antidepth()
    return _depth(
        'form_complete_antidepth', d, S.antidepth_form,
        [FS.form_key(), FS.exact_key('anticoncentration'),
         Line2D([], [], color=FS.INK, marker='x', ls='none', ms=FS.MS * 0.85,
                label='relative error (weak)')],
        loc='upper right', second_marker=(d['relweak_curves'], 'x'))


# ------------------------------------------ 5. additive / measurable weak
def fig_addweak():
    """eq:addweakdepth.  `A_{\\rm aw}=\\sqrt{2(1-q^{-2})n/\\pi}`. No
    dominant-label caveat needed here (module docstring): `eps_a` in
    `phase1.json` is already the exact max over `S_n`-orbits."""
    d = S.addweak()
    return _depth(
        'form_complete_addweak', d, S.addweak_form,
        [FS.form_key(), FS.exact_key('additive $=$ measurable (weak)')],
        loc='upper right')


# ------------------------------------------------- 6. relative strong
def fig_relstrong():
    """eq:relstrongdepth. `T=\\Theta(n^2)`, the only row in a different
    complexity class -- log-log axes, a line of slope 2."""
    d = S.relstrong()
    return _depth(
        'form_complete_relstrong', d, S.relstrong_form,
        [FS.form_key(), FS.exact_key('relative error (strong)')],
        loc='upper left',
        left_log=[200, 500, 1000, 2000, 5000])


# ------------------------------------------------- 7. additive strong
def fig_addstrong(q=2):
    """The additive-strong row of \\S2.4 (`additive_strong.py`).

    LEFT: `T` vs `n`, log-log.  Line = `predict_T` CALIBRATED per `eps` (`o1
    = measured_o1_at_max_n[eps]`, `additive_strong.stage_forward_check`'s own
    fit-at-the-largest-`n`-check-back-down); dots = exact. This is the
    correct, working comparison -- the zero-parameter line (`o1=0`)
    undershoots by `9%-14%` uniformly and is not what this panel is for.

    RIGHT: **NOT** `|T_form-T_exact|`. It is `|(C-K(q))\\ln n|`, `C` the
    `\\ln n`-coefficient the EXACT curve implies at each `(n,\\eps)`
    (`complete_series.addstrong`'s `flat` field) -- the flatness diagnostic
    that establishes `K(q)` across six doublings, drawn on the same `|.|`-log
    axis this file uses everywhere else, so a reader used to that axis reads
    it correctly: three roughly HORIZONTAL bands, not decaying, not
    diverging. That is the evidence; `T_form` closing on `T_exact` at large
    `n` is a separate, true, but weaker statement already shown on the left.
    Caption must say the right panel is the flatness residual, not the
    formula gap, and must quote the successive-doubling slope
    (`1.2537` vs the derived `K(2)=1.25`, `0.30%` off by `n=2048\\to4096`).
    """
    d = S.addstrong(q=q)
    epss = sorted(d['curves'], reverse=True)
    alln = np.concatenate([d['curves'][e][0] for e in epss])
    nn = _dense(alln)
    fig, (axL, axR) = _panels()

    for i, eps in enumerate(epss):
        c = FS.SERIES[i]
        o1 = d['o1_at_max_n'].get(f'{eps:g}', d['o1_at_max_n'].get(str(eps)))
        axL.plot(nn, [S.ADS.predict_T(int(round(x)), q, eps, o1=o1) for x in nn],
                  color=c, lw=FS.LW, zorder=2)
        n, y = d['curves'][eps]
        axL.plot(n, y, '.', color=c, ms=FS.MS, zorder=3)

        nf, f = d['flat'][eps]
        axR.plot(nf, np.abs(f), '.-', color=c, lw=1.0, ms=FS.MS, zorder=3)

    ys = np.concatenate([d['curves'][e][1] for e in epss])
    axL.set_ylim(ys.min() / 1.15, ys.max() * 1.15)
    FS.legend(axL, [FS.form_key('predict$_T$ (calibrated $O_1$)'),
                    FS.exact_key('exact')] + FS.eps_keys(epss),
              loc='upper left', title=f'additive $=$ measurable (strong), $q={q}$')
    axL.set_ylabel(DEPTH_LAB)
    axR.set_ylabel(r'$|(C-K(q))\ln n|$   (the flatness diagnostic)')
    FS.logminor(axL, 'y')
    FS.logminor(axR, 'y')
    _xaxis((axL, axR), alln)
    _save(fig, 'form_complete_addstrong')
    return d


SECTION2 = (fig_rate, fig_eigenvector_same, fig_eigenvector_mixed,
            fig_antidepth, fig_addweak, fig_addstrong, fig_relstrong)


if __name__ == '__main__':
    plt.rcParams['text.usetex'] = False
    for fn in SECTION2:
        fn()
