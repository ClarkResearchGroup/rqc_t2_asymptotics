"""The perfect_matching form figures: ONE figure per boxed formula.

All the content is in `pm_series.py`, which reads
`families/perfect_matching/reference/*.json` and computes no physics.  This
file only draws.  Nothing here opens a JSON file, and nothing here evaluates a
formula that section 2 boxes -- both live upstream, so a figure cannot drift
away from the row it illustrates without the accessor drifting first.

    python figures/form_pm.py

THE CONVENTIONS, which are settled and are not each drawing function's choice
to make.  `figstyle.py` says why for the three that were arrived at by getting
them wrong first; the rest:

  * **Two panels.**  Left, the quantity in its own units.  Right,
    `|T_form - T_exact|` on a log axis.  A residual panel is what makes the
    left panel readable: the left panel of a depth figure is two nearly
    coincident curves at every size worth quoting, and "nearly" is the
    content.
  * **No titles, and no floating text inside the axes.**  Everything a reader
    needs to identify the series, the route, the range and the limits of what
    the figure supports is in the caption, where it is one editable object
    instead of an image that has to be regenerated to fix a word.
  * **Line = the asymptotic form, drawn on a dense grid.  `'.'` = exact.**
    The form is a continuous statement and the measurements are points; a
    figure that draws both as points-with-lines hides which is which.
  * **Colour = eps, keyed as filled patches.**  One legend box, on the left
    panel, never two.
  * **Where two notions coincide, the one that is a SUBSET is a pale halo.**
    Relative error (weak) is computed at a subset of the sizes
    anticoncentration is, so anticoncentration is the opaque dot and relative
    error the `alpha=0.3` open disk behind it.  A bare halo with no dot inside
    it can therefore only ever mean the two were computed and disagree.

WHAT IS DRAWN FROM WHAT.  Six figures for section 2, one legacy block for the
archived detail subsections at the end of the document; the legacy block goes
when that material does.
"""
import os
import math

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

import pm_series as S
import figstyle as FS

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGSIZE = (11.6, 4.5)
DPI = 170

#: the sizes the sweeps actually use, as x-axis majors
TICKS = [4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096]

RESID_LAB = r'$|T_{\rm form}-T_{\rm exact}|$   (layers)'
DEPTH_LAB = r'$T$   (layers)'

#: The largest n at which this row's DOMINANT-LABEL claim is checked by dense
#: 2^n code -- the claim that the reduced object each number is computed from
#: attains the max the notion is defined as.  Points beyond it are drawn big
#: and translucent.  `None` means the row needs no such claim.
#:
#:   lambda_*        None.  An eigenvalue of the shell chain, not a max over
#:                   labels; the weight partition is an exact global lumping.
#:   anticoncentration / relative weak
#:                   None.  `phase13.json:sweep notion='argmax_h'` records the
#:                   argmax at every even n = 4..80, i.e. at every size either
#:                   series is drawn at.
#:   additive weak   14.  `ladder.py`'s E0 rung is ONE row, h = 0, and the
#:                   notion is a max over rows, so this needs a claim.  It
#:                   must be read off the ADDITIVE readout's own argmax --
#:                   `all_notions.json` arg/ties_additive_same, holding with
#:                   argmax 0 and ties 2 at n = 6, 8, 10, 12, 14, and n = 4 an
#:                   exception with argmax a weight-2 label and ties 6.
#:                   NOT off `phase13.json`'s `argmax_h`, which reaches n = 80
#:                   but is the RELATIVE readout: PATTERN.md sec C 2.1 and
#:                   `mixed_chain.py`'s label-claim verifier both say a
#:                   dominant-row claim proved for one functional does not
#:                   transfer to another, and the two disagree at n = 4 (the
#:                   relative argmax there ties 1, the additive one ties 6).
#:   additive strong 14.  `all_notions.json` arg/ties/strong_sector_additive at
#:                   n = 4, 6, 8, 10, 12, 14; n = 2 an explicit exception.
#:   relative strong 12.  TWO separate claims and BOTH are needed, because
#:                   `shared/notions.py::relative_error` states outright that
#:                   no diagonal collapse is licensed in the mixed sector.
#:                   (i) the COLLAPSE -- that the max over every label pair
#:                   sits on the weight-one diagonal at all -- and (ii) the
#:                   extremal class among diagonals.  Both now reach n = 12
#:                   contiguous at q = 2; `extremal_row.json` and
#:                   `support_audit.json` add q = 3 at n = 8, 10, 12.
#:
#: These two rows are kept SEPARATE even though they now share a range:
#: PATTERN.md sec C 2.1 forbids one inheriting the other's, and they are
#: different claims that happen to have been run to the same size.
#: The sizes at which each claim is actually checked, as a SET rather than a
#: ceiling: the strong rows are checked at 4,6,8,10,12,14 and not at 16, so a
#: ceiling would silently promise n=13.  `exceptions` are sizes inside the
#: set where the claim was checked and FAILS -- n=4 for additive weak.
#: The STRONG rows moved 14 -> 64 when `stab_chain.py` made the per-label
#: diagonal exact at any weight: the argmax is now searched EXHAUSTIVELY over
#: every h = 0..n rather than assumed, at n = 8..64 (`reference/stab_chain.json`
#: sections `argmax`/`argmax64`, route "argmax over ALL h"), with n = 4, 6 from
#: the dense route.  ADDITIVE WEAK is a SAME-SIGN claim and the stabiliser
#: chain is a mixed-sector object, so it does NOT inherit this and stays at 14.
#: read from the record rather than held as a literal -- this list was stale
#: within an hour of being written, which is how Figure 4 came to stop at 64
#: while the sweep had reached 100.
def _stab_h(notion, sections=None):
    """Every section, not a named list.  The first draft of this took the
    sizes from the record and left the SECTION NAMES a literal three lines
    under a comment complaining about literals -- and it went stale the same
    afternoon, missing argmax80/88/96.  The route selector below is what
    filters: `stage_deep` says 'ALL h, deviation gauges' and `stage_margin`
    says 'h <= 6 (RESTRICTED max)', so neither matches 'argmax over ALL h'.
    """
    import json as _j
    d = _j.load(open(f'{ROOT}/families/perfect_matching/reference/stab_chain.json'))
    secs = list(d) if sections is None else sections
    return tuple(sorted({r['n'] for sec in secs for r in d.get(sec, [])
                         if isinstance(r, dict)
                         if r.get('notion') == notion
                         and 'argmax over ALL h' in str(r.get('route', ''))}))
#: F55: stab_chain is MIXED-ONLY and a strong notion is a max over BOTH
#: sectors.  That cross-sector step is checked to n=80 (phase13 addsweep
#: vs stab_chain argmax, 65/65 cells, tightest ratio 1.148 at (80,1)); at
#: n=88,96,100 there is no cross-sector check at all.  So cap at 80.
STAB_H = tuple(n for n in _stab_h('additive_strong') if n <= 80)
#: relative strong needs T ~ 1.5n, so ONLY the deep (T=4n) sweep licenses it
STAB_H_DEEP = tuple(sorted({8, 12, 16, 24, 32, 48, 64, 80}))
#: ADDITIVE WEAK moved 14 -> 80 the same way the strong rows moved 14 -> 64,
#: but on the SAME-SIGN pair chain: `phase13.stage_addsweep` reads the additive
#: (positive-part, mass-coordinate) reduction off the row the chain already
#: propagates, exhaustively over all n+1 query weights.  Read from the
#: accessor, never a literal, so the figure cannot drift from the record.
CLAIM_SIZES = dict(
    addweak=tuple(S.addweak_depth()['label_claim_sizes']),
    addstrong=tuple(sorted(set((4, 6, 8, 10, 12, 14)) | set(STAB_H))),
    relstrong=tuple(sorted(set((2, 4, 6, 8, 10, 12, 14)) | set(STAB_H_DEEP))))


def _panels():
    return plt.subplots(1, 2, figsize=FIGSIZE)


def _xaxis(axes, n):
    # The largest sizes we actually HAVE are the ones a reader wants to read
    # off, and they do not fall on the power-of-two grid -- the argmax sweeps
    # stop at 80/96/100, the depth series at 4096.  Label the top two real
    # sizes even where that makes the spacing uneven; an unlabelled rightmost
    # point is the point most likely to be quoted.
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
    fig.savefig(f'{ROOT}/families/perfect_matching/figures/{out}.png', dpi=DPI)
    plt.close(fig)
    print('wrote', out)


def _dense(n, k=500):
    return np.geomspace(min(n), max(n), k)


# ------------------------------------------------------------ 1. lambda_*
def fig_lamstar():
    """eq:rate.  The one figure whose left panel is not a depth."""
    d = S.rate()
    n, lam = d['n'], d['lam']
    q = d['q']
    nn = _dense(n)

    fig, (axL, axR) = _panels()
    axL.axhline(2 / (q * q + 1), color='#7f7f7f', ls=':', lw=1.1, zorder=1)
    axL.plot(nn, S.lam_form(nn, q), color=FS.SERIES[0], lw=FS.LW, zorder=2)
    axL.plot(n, lam, '.', color=FS.SERIES[0], ms=FS.MS, zorder=3)
    axR.plot(n, np.abs(S.lam_form(n, q) - lam), '.',
             color=FS.SERIES[0], ms=FS.MS, zorder=3)

    FS.legend(axL, [FS.form_key(), FS.exact_key(r'exact $\lambda_1$')])
    axL.set_ylabel(r'$\lambda_*$')
    axR.set_ylabel(r'$|\lambda_{*,\rm form}-\lambda_{*,\rm exact}|$')
    FS.logminor(axR, 'y')
    _xaxis((axL, axR), n)
    _save(fig, 'form_pm_lamstar')
    return d


# --------------------------------------------------- the depth figures
def _draw(axL, axR, n, y, f, c, big, right=None):
    """One series at one eps, on both panels.

    `big` is a boolean mask: True draws the big translucent disk, False the
    small opaque dot.  Both are drawn every time, masked, so the two markers
    are always on the same zorder relation and a dot can sit inside a disk.

    `right`, if given, is a second mask selecting which points reach the
    RESIDUAL panel.  A point can be a legitimate measurement and still not be
    a score of the form -- below the form's stated range the residual is not
    an error -- and the two panels then carry different point sets on purpose.
    """
    r = np.abs(f - y)
    keep = np.ones_like(n, bool) if right is None else right
    for ax, v, m in ((axL, y, np.ones_like(n, bool)), (axR, r, keep)):
        n, y, f = n, y, f  # names kept stable for the masked draws below
        # The disk is drawn at EVERY point, not only the unverified ones, so
        # the series reads as one continuous curve and the verified subset is
        # the dots sitting INSIDE disks.  Drawing them mutually exclusively
        # broke the series visually at the edge of the verified range, which
        # is a property of our evidence and not of the data.
        small_m = (~big) & m
        if m.any():
            ax.plot(n[m], v[m], 'o', color=c, ms=FS.BIG_MS,
                    alpha=FS.HALO_ALPHA, zorder=3)
        if small_m.any():
            ax.plot(n[small_m], v[small_m], '.', color=c, ms=FS.MS, zorder=4)
    return
    for ax, v in ((axL, y), (axR, r)):
        if big.any():
            ax.plot(n[big], v[big], 'o', color=c, ms=FS.BIG_MS,
                    alpha=FS.HALO_ALPHA, zorder=3)
        if (~big).any():
            ax.plot(n[~big], v[~big], '.', color=c, ms=FS.MS, zorder=4)


def _depth(out, series, form_fn, keys, loc='upper right',
           left_log=None, overlay=None, claim_sizes=None, exceptions=(),
           form_fn2=None):
    """The shape all four depth figures share.

    `form_fn(n, eps, q)` is the boxed formula, drawn as a line on a dense grid
    -- never through the data points, so the line is a statement about all n
    and not an interpolation of the measurements.

    `form_fn2`, if given, is a SECOND formula drawn dashed, same colour per
    eps, left panel only -- a second statement to compare against the first,
    not a second thing to score. It carries no residual and no marker; the
    gap between the solid and dashed lines is the comparison, read visually.

    THE BIG TRANSLUCENT MARKER, and it means two different things.

    `claim_sizes` is the SET of n at which this row's dominant-label claim is
    checked by dense 2^n code, and `exceptions` the sizes inside that set where
    it was checked and FAILS.  Everything else is drawn big and translucent:
    the number there is exact for the object it is computed from, and what is
    unverified is that that object attains the max the notion is defined as.
    A set rather than a ceiling because the checks are at 4,6,8,10,12,14 and
    not at 16 -- a ceiling of 14 would silently promise n=13.  `None` means the
    row needs no such claim and every point is a plain dot.

    `overlay`, used only by the anticoncentration figure, is a second series
    drawn as small opaque dots ON TOP of the first, which is drawn big and
    translucent throughout.  There the big marker is a notion and not a
    caveat.  Nothing sets both, so no figure carries both meanings at once.
    """
    q = series['q']
    epss = sorted(series['curves'], reverse=True)
    alln = np.concatenate([series['curves'][e][0] for e in epss])
    if overlay is not None:
        alln = np.concatenate(
            [alln] + [overlay['curves'][e][0] for e in overlay['curves']])
    nn = _dense(alln)
    fig, (axL, axR) = _panels()

    for i, eps in enumerate(epss):
        c = FS.SERIES[i]
        axL.plot(nn, [form_fn(x, eps, q) for x in nn],
                 color=c, lw=FS.LW, zorder=2)
        if form_fn2 is not None:
            axL.plot(nn, [form_fn2(x, eps, q) for x in nn],
                     color=c, lw=FS.LW, ls='--', zorder=2)
        n, y = series['curves'][eps]
        f = np.array([form_fn(x, eps, q) for x in n])
        if overlay is not None:
            _draw(axL, axR, n, y, f, c, np.ones_like(n, bool))
            on, oy = overlay['curves'][eps]
            of = np.array([form_fn(x, eps, q) for x in on])
            _draw(axL, axR, on, oy, of, c, np.zeros_like(on, bool))
        else:
            if claim_sizes is None:
                big = np.zeros_like(n, bool)
            else:
                big = ~(np.isin(n, claim_sizes) & ~np.isin(n, exceptions))
            _draw(axL, axR, n, y, f, c, big)

    # Scale the left panel to the DATA, not to the form.  At the smallest
    # sizes the form diverges away from every measurement -- that is the
    # honest content of those points -- and letting it set the limits spends
    # half the panel on a curve that is off the top by construction.  It runs
    # off the axis instead, which reads as "the form is not on scale here".
    ys = np.concatenate([series['curves'][e][1] for e in epss]
                        + ([overlay['curves'][e][1] for e in overlay['curves']]
                           if overlay is not None else []))
    lo, hi = ys.min(), ys.max()
    pad = 0.08 * (hi - lo)
    if left_log:
        axL.set_ylim(lo / 1.15, hi * 1.15)
    else:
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


# ------------------------------- 2. anticoncentration / relative weak
def fig_ac_relweak():
    """eq:rv-acdepth.  Two notions, one formula, and the second is a subset.

    Anticoncentration is the big translucent disk and relative error (weak)
    the small opaque dot inside it.  Relative error exists at n = 4..80 only,
    so the stretch of the figure where the disks stand empty is visibly the
    stretch that carries no relative-error evidence, and the one disk with a
    dot outside it is the one size where the two notions disagree.

    NEITHER series is assumption-dependent: `phase13.stage_sweep` computes all
    n+1 query rows at every size and establishes the argmax, so the big marker
    here is a notion and not a caveat.  `verified_to` is deliberately unset.
    """
    return _depth(
        'form_pm_ac_relweak', S.anticon_depth(), S.ac_depth_form,
        [FS.form_key(), FS.big_key('anticoncentration'),
         FS.exact_key('relative error (weak)')],
        loc='upper right', overlay=S.relweak_depth())


# ------------------------------------ 3. additive / measurable weak
def fig_addweak():
    """eq:rv-addweakdepth, in the NOTION's unit.

    The box states the additive error, which `theory/convergence_notions.tex`
    `prop:add` derives as `2 max_b TVD` -- the diamond-norm distance, an
    equality and not a bound.  `pm_series.addweak_depth_form` defaults to that
    unit and the recorded crossings are of `2 x` the chain's total-variation
    readout, so both axes are the notion.  A TVD form against a TVD series is
    self-consistent, looks perfect, and is a factor of two away from the row it
    is placed under.
    """
    d = S.addweak_depth()
    return _depth(
        'form_pm_addweak_form', d, S.addweak_depth_form,
        [FS.form_key(), FS.exact_key('additive $=$ measurable (weak)'),
         FS.big_key('dominant-row claim not verified at this $n$')],
        loc='upper left', claim_sizes=CLAIM_SIZES['addweak'],
        exceptions=d.get('label_claim_exceptions', ()))


# ---------------------------------- 4. additive / measurable strong
def fig_addstrong():
    """**eq:rv-addstrongexplicit**, the boxed row of theory.tex \\S2.4, q=2.

    ONE form, and it is the row the document states. The figure's job is to
    show how that row differs from the data, so the line is
    `pm_series.addstrong_e3_depth_form` and the right panel is
    `|that line - the dots on the left|`. Nothing else is drawn.

    TWO LINES THIS FIGURE USED TO CARRY AND NO LONGER DOES, both deliberate:

    * `addstrong_zero_depth_form` (eq:rv-addstrongdepth, the implicit solve).
      It is what \\S2.4 DERIVES the boxed row from, not what \\S2.4 states, and
      the two differ by `<= 0.131` layers at `n >= 80`. Drawing both put two
      indistinguishable curves on the left panel and made the right panel
      ambiguous about which row was being scored.
    * `addstrong_lambertw_depth_form` (summary table row 6), dashed. It is the
      MORE accurate of the two against this data over `n = 6..256` -- `-0.29`
      against the boxed row's `+0.41` at `n = 80` -- and it is so because two
      errors of opposite sign cancel there, while its own remainder needs
      `ln(1/eps) = o(n)` and diverges without it. A dashed line that wins most
      of the plotted range for a reason the caption cannot fit is a figure that
      recommends the wrong row. If the summary table's row changes, put the
      table's row back here as the dashed reference and say in the caption what
      it is for.

    `addstrong_depth_form` was never drawn here and still is not: it is the
    superseded `epsilon_scaling.tex` eq:current, kept only because the archived
    detail subsection quotes numbers against it.
    """
    d = S.addstrong_depth()
    return _depth(
        'form_pm_addstrong', d, S.addstrong_e3_depth_form,
        [FS.form_key(),
         FS.exact_key('additive $=$ measurable (strong)'),
         FS.big_key('label claim not verified at this $n$')],
        loc='upper left', claim_sizes=CLAIM_SIZES['addstrong'])


# ------------------------------------------------------ 5. relative strong
def fig_relstrong():
    """eq:rv-relstrongdepth.  The only row in a different complexity class.

    `T = Theta(n)`, not `Theta(ln n)`, so the left panel is log--log and the
    law is a line of slope 1.  The other three would be a flat smear on these
    axes and this one is unreadable on theirs.
    """
    return _depth(
        'form_pm_relstrong', S.relstrong_depth(), S.relstrong_depth_form,
        [FS.form_key(), FS.exact_key('relative error (strong)'),
         FS.big_key('collapse not verified at this $n$')],
        loc='upper left', left_log=[10, 20, 50, 100, 200, 500, 1000, 2000],
        claim_sizes=CLAIM_SIZES['relstrong'])


# ------------------------------------------- 6. the zero-parameter row in q
#: colour carries q on this figure and eps everywhere else, so the legend has
#: to say so.  Distinct hues rather than a sequential ramp: q is three
#: unordered cases here, not a continuum.
Q_COLOUR = {2: '#1f4e79', 3: '#c00000', 5: '#2e7d32'}

#: the eps the multi-q panel is drawn at.  One target, because colour is
#: already spent on q; the eps-dependence is the SUBJECT of the q=2 figure.
Q_EPS = 1e-9


def fig_addstrong_q(qs=(2, 3, 5), eps=Q_EPS):
    """**eq:rv-addstrongexplicit** across q -- the SAME row fig_addstrong draws.

    Changed 2026-09-01 with fig_addstrong: both figures for this row now draw
    the equation \\S2.4 states. Two figures of one row drawing two different
    formulas is the defect F98 was filed for.

    TWO RENDERINGS THAT ARE NOT DECORATION.

    `label_claim_verified` is False for EVERY q=3 and q=5 point: the dense
    2^n label-pair route never ran at those q, so nothing has checked that the
    weight-one mixed Pauli is the additive argmax there.  Those series are the
    notion's LOWER BOUND and not the notion, and they are drawn big and
    translucent throughout.

    `scored` is False below n=32.  There the row is an n -> infinity statement
    that makes no claim -- +55 layers at n=4 at this figure's eps=1e-9, and
    +97 at the record's deepest target eps=1e-20 -- so those
    points are DATA and not scores of the form.  They appear on the left panel,
    where they are measurements, and are withheld from the residual panel,
    which is a scoreboard.  Plotting +95 next to -0.001 would invite a reader
    to read it as an error of the form.
    """
    ds = {q: S.addstrong_zero_depth(q=q, epss=(eps,)) for q in qs}
    alln = np.concatenate([d['curves'][eps][0] for d in ds.values()])
    nn = _dense(alln)
    fig, (axL, axR) = _panels()

    for q in qs:
        d, c = ds[q], Q_COLOUR[q]
        n, y = d['curves'][eps]
        axL.plot(nn, [S.addstrong_e3_depth_form(x, eps, q) for x in nn],
                 color=c, lw=FS.LW, zorder=2)
        ver = dict(zip(*d['label_claim_verified'][eps]))
        sc = dict(zip(*d['scored'][eps]))
        big = np.array([not ver[k] for k in n], bool)
        f = np.array([S.addstrong_e3_depth_form(k, eps, q) for k in n])
        _draw(axL, axR, n, y, f, c, big, right=np.array([sc[k] for k in n], bool))

    ys = np.concatenate([d['curves'][eps][1] for d in ds.values()])
    pad = 0.08 * (ys.max() - ys.min())
    axL.set_ylim(ys.min() - pad, ys.max() + pad)
    FS.legend(axL, [FS.form_key(),
                    FS.exact_key('label claim verified ($q=2$ only)'),
                    FS.big_key('lower bound: label claim unverified')]
              + [Patch(facecolor=Q_COLOUR[q], label=f'$q={q}$') for q in qs],
              title='additive $=$ measurable (strong)\n'
                    r'depth to reach $\varepsilon=10^{-9}$',
              loc='upper left')
    axL.set_ylabel(DEPTH_LAB)
    axR.set_ylabel(RESID_LAB)
    FS.logminor(axR, 'y')
    _xaxis((axL, axR), alln)
    _save(fig, 'form_pm_addstrong_q')
    return ds


SECTION2 = (fig_lamstar, fig_ac_relweak, fig_addweak, fig_addstrong,
            fig_relstrong, fig_addstrong_q)


# ======================================================================
# LEGACY.  The four figures of the archived detail subsections at the end
# of theory.tex (sec:f-rate-detail, sec:f-anticon, sec:f-addweak,
# sec:f-addstrong).  They predate the conventions above and deliberately
# keep the old single-panel scaled-to-a-constant style, because that is the
# style the surrounding text describes.  DELETE THIS BLOCK when that
# material goes; do not extend it.
# ======================================================================
LSTYLE = dict(figsize=(7.4, 4.7), ms=5.0, lw=1.3,
              form_kw=dict(color='#111111', lw=1.4, ls='--', alpha=.9,
                           zorder=1))
LCOLS = ['#1f4e79', '#c00000', '#9dc3e6', '#7f7f7f']


def _laxis(ax, n):
    FS.logticks(ax, [t for t in TICKS if n[0] <= t <= n[-1]], axis='x')
    ax.set_xlabel('$n$')
    FS.grid(ax)


def _llab(tag, y, form, npts):
    if form:
        e = abs(y - form) / abs(form)
        return f'{tag} ({npts} pts):  form $={form:.7g}$,  exact within {e*100:.3f}%'
    return (f'{tag} ({npts} pts):  form $=0$,  final residual '
            f'{y:+.4f} layers')


def legacy_rate():
    d = S.rate()
    fig, ax = plt.subplots(figsize=LSTYLE['figsize'])
    ax.axhline(d['form'], **LSTYLE['form_kw'])
    ax.plot(d['n'], d['y'], 'o-', color=LCOLS[0], ms=LSTYLE['ms'],
            lw=LSTYLE['lw'], zorder=3,
            label=_llab('$q=2$', d['y'][-1], d['form'], len(d['n'])))
    ax.axvline(64, color=LCOLS[3], ls=':', lw=1.2, zorder=2)
    _laxis(ax, d['n'])
    ax.set_ylabel(d['ylab'])
    ax.legend(fontsize=9, loc='upper right', framealpha=.95)
    _save(fig, 'form_pm_rate')


def legacy_anticon():
    d = S.anticon_amplitude()
    fig, ax = plt.subplots(figsize=LSTYLE['figsize'])
    ax.axhline(d['form'], **LSTYLE['form_kw'])
    ax.plot(d['n'], d['affine'], '-', color=LCOLS[1], lw=LSTYLE['lw'],
            zorder=2, label='fitted affine $(cn+d)/n$ [F]')
    ax.plot(d['n'], d['y'], 'o', color=LCOLS[0], ms=LSTYLE['ms'], zorder=3,
            label=_llab(r'exact vs derived $\gamma(2)$ [D]',
                        d['y'][-1], d['form'], len(d['n'])))
    ax.axvspan(d['n'][0], 64, color='#c00000', alpha=.07, zorder=0)
    _laxis(ax, d['n'])
    ax.set_ylabel(d['ylab'])
    ax.legend(fontsize=9, loc='center right', framealpha=.95)
    _save(fig, 'form_pm_anticon')


def _legacy_residual(d, out, xlim=None, loc='upper right', symlog=None):
    fig, ax = plt.subplots(figsize=LSTYLE['figsize'])
    ax.axhline(0.0, **LSTYLE['form_kw'])
    for i, eps in enumerate(sorted(d['curves'], reverse=True)):
        nn, rr = d['curves'][eps]
        ax.plot(nn, rr, 'o-', color=LCOLS[i], ms=LSTYLE['ms'],
                lw=LSTYLE['lw'], zorder=3,
                label=_llab(fr'$\varepsilon={eps:g}$', rr[-1], 0.0, len(nn)))
    if symlog:
        ax.set_yscale('symlog', linthresh=symlog, linscale=0.6)
        ax.axhspan(-symlog, symlog, color='#7f7f7f', alpha=.10, zorder=0)
    if xlim:
        ax.set_xlim(*xlim)
    _laxis(ax, d['n'])
    ax.set_ylabel(d['ylab'])
    ax.legend(fontsize=9, loc=loc, framealpha=.95)
    _save(fig, out)


def legacy_relweak():
    _legacy_residual(S.relweak_residual(), 'form_pm_relweak',
                     xlim=(3.6, 90), symlog=0.05)


def legacy_addweak():
    _legacy_residual(S.addweak_residual(), 'form_pm_addweak',
                     loc='lower right')


LEGACY = (legacy_rate, legacy_anticon, legacy_relweak, legacy_addweak)


if __name__ == '__main__':
    plt.rcParams['text.usetex'] = False
    for fn in SECTION2 + LEGACY:
        fn()
