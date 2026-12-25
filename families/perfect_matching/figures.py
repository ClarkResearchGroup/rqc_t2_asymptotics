#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The deliverable figure: the semi-empirical formula converging to the exact
calculation as system size grows.

    python -m families.perfect_matching.figures ladder

Brief section 1's end product, for `perfect_matching`, same-sign sector, on the
additive readout.  `ladder.py` produces the table; this produces the picture,
and the picture has to make one argument: **each approximation's cost shrinks
as `n` grows, and you can see which approximation costs what.**

THREE PANELS, and each is answering a different question.

  (a) the curves themselves, at one `n`.  What "the formula tracks the exact
      calculation" actually looks like.  Chosen at the largest `n` we compute
      ourselves, so the exact curve on it is ours.
  (b) departure from exact, in LAYERS, against `n`.  The convergence claim.
      This is the panel the brief asks for; everything else is support.
  (c) the per-rung increment -- the cost of the ONE approximation each rung
      adds.  This is the panel that says *which* approximation costs what, and
      it is the ablation, not a decomposition after the fact.

TWO THINGS THAT MUST SURVIVE BEING MADE PRETTY, both easy to lose:

  * **computed here vs inherited.**  Filled markers on a solid line are
    computed by this repo's own chains (`lumped.py`, gated in `phase13.py`).
    Open markers on a dashed line are an earlier implementation's `ablation_results.json`,
    replotted, not recomputed.  The legend says so and so does the axis note.
    The two overlap at `n = 32, 64, 128`, where they agree to `1.1e-13` layers
    -- so on this figure the overlap points sit on top of each other, and if
    they ever visibly separate the figure is wrong.  That is the sanity check
    the figure owes, made visual rather than remembered.
  * **the n = 4 exception.**  The ladder is evaluated at the extremal row, and
      at `n = 4` the extremal row is NOT the argmax -- a weight-2 row wins by
      51.9% on the weak relative readout at T = 16.  So the ladder starts at
      `n = 8` and the exception is annotated rather than silently cropped.  A
      plot that began at 8 with no note would be the single easiest place in
      this project to lose a documented exception.

BINARY POLICY (`CONVENTIONS.md` section 8): the `.png` is a rendered view and
is NOT tracked.  The data series behind it is written beside it as JSON and IS
tracked -- the series is the artifact, the plot is a view of it.
"""

import json
import sys
from pathlib import Path

import numpy as np

from . import cap, ladder as LD

HERE = Path(__file__).resolve().parent
RESULTS = HERE/'results'

#: Sizes we compute ourselves.  Upper end is the shell chain's, not the pair
#: chain's: the ladder is evaluated at the extremal row, which is exactly what
#: the shell chain carries.
#: The sizes run to 1024. The shell chain's real wall is
#: `n = 1024` -- `C(n, n/2)` overflows float64 in `shell_reference` at 1280 --
#: not the `n = 200` that was merely the largest size anyone had run. Five more
#: sizes of OUR OWN exact curve is five more rungs of genuine comparison, and
#: the overlap with the earlier ladder is six points rather than three.
OURS = (8, 16, 24, 32, 40, 64, 96, 128, 160, 200, 256, 384, 512, 768, 1024)

#: The earlier implementation's ladder sizes, replotted only where they go beyond ours. Three of
#: these (256, 512, 1024) moved into the OVERLAP when `OURS` was extended, so
#: they are no longer inherited-only -- and that is the point of the extension.
INHERITED_ONLY = (2048, 4096, 8192)


def collect():
    """ `(ours, inherited)` as `{n: {rung: depth}}`, in layers. """
    ours = {}
    for n in OURS:
        L = LD.ladder(n)
        ours[n] = {r: LD.crossing_depth(list(range(1, LD.TMAX + 1)),
                                        list(L[r]), LD.ETA) for r in LD.RUNGS}
    try:
        up = json.load(open(LD.UPSTREAM))['same']
        up = {int(k): v for k, v in up.items()}
    except OSError:
        print('earlier ablation_results.json not readable -- the inherited '
              'series is omitted. That is a missing artifact, not a '
              'disagreement, and the figure says so by having no open markers.')
        up = {}
    return ours, up


def stage_ladder():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    ours, up = collect()
    overlap = sorted(set(ours) & set(up))
    if not overlap:
        raise AssertionError('no overlap between our sizes and the earlier data\'s; '
                             'the agreement annotation would be vacuous')
    worst, worst_n = max((abs(ours[n][r] - up[n][r]), n) for n in overlap
                         for r in LD.RUNGS)
    # E0 quoted SEPARATELY from the worst rung.  They are two different
    # numbers -- 1.1e-13 on the exact curve, 2.4e-8 driven by n=32 on the
    # approximating rungs -- and the sanity check is against the
    # first.  Collapsing them into one figure caption would quietly restate
    # a weaker claim under the stronger claim's number.
    worst_e0 = max(abs(ours[n][LD.RUNGS[0]] - up[n][LD.RUNGS[0]])
                   for n in overlap)

    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))
    colours = plt.cm.viridis(np.linspace(0.05, 0.85, len(LD.RUNGS) - 1))

    # ---- (a) exact vs the delivered formula, at three sizes
    #
    # THREE sizes rather than one, because the brief's claim is about how the
    # agreement behaves AS n GROWS, and a single panel at one n cannot show
    # that however good the agreement is.  At n=8 the formula is visibly wrong
    # (+1.9 layers); by n=200 the two curves are not separable by eye.  That
    # progression IS the deliverable.
    shown = (8, 32, 1024)
    shades = ('#c44e52', '#8172b2', '#4c72b0')
    T = np.arange(1, LD.TMAX + 1)
    for c, n in zip(shades, shown):
        L = LD.ladder(n)
        ax[0].semilogy(T, L[LD.RUNGS[0]], '-', lw=2.6, color=c, alpha=0.9,
                       label=f'$n={n}$  exact (ours)')
        ax[0].semilogy(T, L[LD.RUNGS[-1]], '--', lw=1.5, color='k', alpha=0.85,
                       label=f'$n={n}$  formula (E5)')
    ax[0].axhline(LD.ETA, color='0.55', ls=':', lw=1)
    ax[0].text(21.6, LD.ETA*1.3, r'$\eta=0.05$', ha='right', fontsize=8,
               color='0.4')
    ax[0].set_xlim(1, 22)
    ax[0].set_ylim(1e-4, 1.4)
    ax[0].set_xlabel('depth $T$ (layers)')
    ax[0].set_ylabel('per-sector TVD')
    ax[0].set_title('(a) exact vs the delivered formula, three sizes',
                    fontsize=10)
    ax[0].legend(fontsize=6.8, loc='lower left', ncol=1, framealpha=0.92)

    # ---- (b) departure from exact, in layers -- THE convergence panel
    for c, r in zip(colours, LD.RUNGS[1:]):
        n1 = [n for n in sorted(ours)]
        ax[1].plot(n1, [ours[n][r] - ours[n][LD.RUNGS[0]] for n in n1],
                   'o-', ms=4.5, color=c, lw=1.4, label=f'{r} (ours)')
        n2 = [n for n in sorted(up) if n in INHERITED_ONLY or n in overlap]
        if n2:
            ax[1].plot(n2, [up[n][r] - up[n][LD.RUNGS[0]] for n in n2],
                       'o--', ms=5.5, mfc='none', color=c, lw=1.0, alpha=0.75)
    ax[1].axhline(0.0, color='k', lw=1.2)
    ax[1].set_xscale('log')
    ax[1].set_xlabel('$n$')
    ax[1].set_ylabel('departure from exact  (layers of depth)')
    ax[1].set_title('(b) every rung converges to the exact curve', fontsize=10)
    ax[1].legend(fontsize=7, ncol=1, loc='lower left', framealpha=0.9)
    ax[1].annotate(f'overlap $n={overlap[0]}$--${overlap[-1]}$ '
                   f'({len(overlap)} sizes):\n'
                   f'E0 exact: {worst_e0:.0e} layers\n'
                   f'worst rung: {worst:.0e} layers (n={worst_n})\n'
                   '(both series coincide at this scale)',
                   xy=(overlap[1], 0.0), xytext=(0.30, 0.80),
                   textcoords='axes fraction', fontsize=7,
                   arrowprops=dict(arrowstyle='->', lw=0.8, color='0.4'),
                   bbox=dict(boxstyle='round', fc='#ffffcc', ec='0.7', lw=0.6))

    # ---- (c) per-rung increment: which approximation costs what
    for i, (c, r) in enumerate(zip(colours, LD.RUNGS[1:])):
        n1 = sorted(ours)
        ax[2].plot(n1, [ours[n][r] - ours[n][LD.RUNGS[i]] for n in n1],
                   'o-', ms=4.5, color=c, lw=1.4, label=r)
        n2 = [n for n in sorted(up) if n in INHERITED_ONLY or n in overlap]
        if n2:
            ax[2].plot(n2, [up[n][r] - up[n][LD.RUNGS[i]] for n in n2],
                       'o--', ms=5.5, mfc='none', color=c, lw=1.0, alpha=0.75)
    ax[2].axhline(0.0, color='k', lw=1.2)
    ax[2].set_xscale('log')
    ax[2].set_xlabel('$n$')
    ax[2].set_ylabel('cost of the ONE approximation added  (layers)')
    ax[2].set_title('(c) the ablation: E3, the fluid closure, dominates',
                    fontsize=10)
    ax[2].legend(fontsize=7, loc='lower right', framealpha=0.9)

    fig.suptitle('perfect matching (PM/PCG), same-sign sector, additive '
                 r'readout, $q=2$, threshold $\eta=0.05$' + '\n'
                 'filled markers + solid = computed here;  '
                 'open markers + dashed = earlier implementation, replotted',
                 fontsize=10.5)
    # subplots_adjust, NOT tight_layout: the annotation boxes and the long
    # legends make tight_layout collapse the axes to slivers here.
    fig.subplots_adjust(left=0.055, right=0.99, top=0.84, bottom=0.21,
                        wspace=0.28)
    # A figure-level footnote, not an in-axes box: it qualifies the whole
    # figure, and inside panel (b) it sat behind the legend, which is how a
    # documented exception gets lost in the pretty version.
    fig.text(0.5, 0.012,
             'EVERY CURVE HERE IS THE EXTREMAL ROW $b=0$. That row is MEASURED '
             'to be the argmax over row weight (tie count 2 -- $h=0$ and $h=n$ '
             'are the same row) for every even $n$ from 6 to 80;\n'
             'the pair chain, the only route that sees every row, does not '
             'reach further. Above $n=80$, calling E0 "additive_weak" (a max '
             'over rows) EXTRAPOLATES that claim -- the ablation in (b) and '
             '(c) is unaffected, since every rung approximates the same row.\n'
             '$n=4$ is the documented exception, where a weight-2 row wins by '
             '51.9% on the weak relative readout at $T=16$; the ladder '
             'therefore starts at $n=8$ rather than cropping the exception '
             'silently.',
             ha='center', va='bottom', fontsize=6.8, color='0.25',
             bbox=dict(boxstyle='round', fc='#ffe8e8', ec='0.75', lw=0.6))
    RESULTS.mkdir(parents=True, exist_ok=True)
    png = RESULTS/'perfect_matching__additive_weak__same.png'
    fig.savefig(png, dpi=160)

    series = dict(
        family='perfect_matching', notion='additive_weak', sector='same', q=2,
        eta=LD.ETA, eps=LD.NOTION_PER_TVD*LD.ETA, rungs=list(LD.RUNGS),
        unit=LD.LAYERS, eps_unit=LD.NOTION_UNIT, rung_unit=LD.TVD_UNIT,
        readout='depth in layers; the RUNGS are TVD and eta=0.05 is a TVD '
                'target, so each depth is equally "TVD reaches 0.05" and '
                '"the NOTION reaches 2*eta = 0.1" -- one number, two readings, '
                'and the second is the notion (prop:add). See ladder.py '
                '"THE UNIT".',
        computed_here={str(n): ours[n] for n in ours},
        inherited_upstream={str(n): up[n] for n in sorted(up)},
        overlap=overlap, overlap_max_disagreement_layers=worst,
        overlap_E0_disagreement_layers=worst_e0,
        provenance=('E0 and E1 computed by families/perfect_matching/'
                    'lumped.py; E2-E5 functional forms inherited from '
                    'an earlier implementation (koenigs.py) and '
                    'regenerated here; the inherited_upstream block is '
                    'replotted from their ablation_results.json, not '
                    'recomputed'),
        exceptions=['n=4: the extremal row is not the argmax (weight-2 row '
                    'wins by 51.9% on relative_weak at T=16), so the ladder '
                    'starts at n=8',
                    'n>80: every curve is the EXTREMAL ROW b=0. That row is '
                    'MEASURED to be the argmax over row weight only for even '
                    'n in 6..80 (phase13.py::sweep); the pair chain, the only '
                    'route that sees every row, does not reach further. Above '
                    'n=80, calling E0 `additive_weak` extrapolates the '
                    'dominant-row claim. The ablation is unaffected -- every '
                    'rung approximates the same row.'],
        dominant_row_claim=dict(
            claim='argmax over row weight h is {0, n}, tie count 2, and h=0 '
                  'and h=n are the same row (the same-sign edge kernel sends '
                  '00 and 11 to the same distribution)',
            kind='curve claim (depth-dependent argmax), not an amplitude claim',
            verified_range='even n in 6..80, T=16, q=2',
            exceptions=['n=4'],
            status='[V]'),
        generated_by='families/perfect_matching/figures.py', code_version=1)
    (RESULTS/'perfect_matching__additive_weak__same.json').write_text(
        json.dumps(series, indent=1, sort_keys=True, default=float) + '\n')
    print(f'wrote {png}')
    print(f'wrote {RESULTS}/perfect_matching__additive_weak__same.json')
    print(f'overlap n={overlap}: E0 {worst_e0:.2e} layers, '
          f'worst rung {worst:.2e} layers')
    print('sanity: the figure and the 1.1e-13 number tell the same story '
          'iff the open and filled markers coincide on the overlap.')


STAGES = {'ladder': stage_ladder}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: figures.py <{"|".join(STAGES)}>')
    cap.hard_cap()
    STAGES[sys.argv[1]]()
