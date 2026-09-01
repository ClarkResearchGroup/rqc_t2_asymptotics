"""Shared axis style for the form figures.

Three conventions live here because they were each arrived at by getting them
wrong first, and a helper is the only place a correction stays corrected.

**A log axis must LOOK logged.**  `ax.minorticks_off()` suppresses the minor
tick LABELS and the minor GRIDLINES together, so an axis styled that way reads
as linear at a glance and a reader mis-sizes every gap on it.  The fix is to
keep the decade minors and silence only their labels, with a `NullFormatter`.
Nothing in this repository should call `minorticks_off()` on a log axis.

**A residual axis is `|.|` on a log scale**, not a signed symlog.  Symlog
keeps the sign but spends most of its height on a linear window around zero
whose width is a free parameter nobody can read off the figure; `|.|` on log
spends its height on the decades, which is what a reader is actually asked to
compare.  The sign is a sentence in the caption, not an axis.

**Colour carries `eps`, and a colour key is a filled patch.**  A short line
segment in a legend is read as "this is the line style for that series", which
is false when every series shares the line style and differs only in colour.
Patches say `colour = eps` and nothing else; the marker key is separate and
drawn in black.
"""
import math

from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import LogLocator, NullFormatter

#: gridline alphas: majors readable, minors present but not competing
MAJOR, MINOR = .28, .18

#: series colours, taken in order of the figure's eps list rather than looked
#: up by eps value -- section 2 does not draw every row at the same targets
#: (the additive-weak row is drawn at 2e-2 and 2e-4, see form_pm.py) and a
#: value-keyed table silently drops a series when a target moves.
SERIES = ['#1f4e79', '#c00000', '#7f7f7f']
INK = '#111111'

#: marker sizes.  `MS` is the small opaque dot; `BIG_MS` is the big translucent
#: disk, which is always drawn BEHIND the dot so a dot can sit inside one.
MS = 9.0
BIG_MS = 7.0
HALO_ALPHA = 0.3
LW = 1.4

DECADE = dict(base=10.0, subs=(2, 3, 4, 5, 6, 7, 8, 9), numticks=100)


def _ax(ax, axis):
    return ax.xaxis if axis == 'x' else ax.yaxis


def _minors(ax, axis):
    a = _ax(ax, axis)
    a.set_minor_locator(LogLocator(**DECADE))
    a.set_minor_formatter(NullFormatter())


def logticks(ax, ticks, axis='x'):
    """Log scale, `ticks` labelled as majors, decade minors unlabelled."""
    if axis == 'x':
        ax.set_xscale('log')
        ax.set_xticks(ticks)
        ax.set_xticklabels([str(t) for t in ticks])
    else:
        ax.set_yscale('log')
        ax.set_yticks(ticks)
        ax.set_yticklabels([str(t) for t in ticks])
    _minors(ax, axis)


def logminor(ax, axis='y'):
    """Log scale with decade minors, majors left to matplotlib.

    For the residual panel, whose range is set by the data and not by a
    tick list anyone should be choosing by hand.
    """
    (ax.set_xscale if axis == 'x' else ax.set_yscale)('log')
    _minors(ax, axis)


def grid(ax):
    ax.grid(which='major', alpha=MAJOR)
    ax.grid(which='minor', alpha=MINOR)
    ax.set_axisbelow(True)


def eps_label(eps):
    k = math.floor(math.log10(eps) + 1e-12)
    m = eps / 10.0 ** k
    if abs(m - 1.0) < 1e-9:
        return rf'$\varepsilon=10^{{{k}}}$'
    return rf'$\varepsilon={m:g}\times10^{{{k}}}$'


def form_key(label='asymptotic form', ls='-'):
    return Line2D([], [], color=INK, lw=LW, ls=ls, label=label)


def exact_key(label):
    return Line2D([], [], color=INK, marker='.', ls='none', ms=MS, label=label)


def big_key(label):
    """The key for the BIG TRANSLUCENT marker.

    That marker carries one of two meanings, and which one is in force is a
    property of the figure, not of the marker: on the anticoncentration /
    relative-weak figure it is anticoncentration, and on the strong figures it
    is a point whose dominant-label claim is not verified at that size.  The
    two never appear together -- the ac figure carries no assumption-dependent
    data and the strong figures carry no anticoncentration overlay -- so each
    figure is unambiguous on its own.  No reader will infer that, so every
    caption using it has to say which meaning it is using.
    """
    return Line2D([], [], color=INK, marker='o', ls='none', ms=BIG_MS,
                  alpha=HALO_ALPHA, label=label)


def eps_keys(epss):
    return [Patch(facecolor=SERIES[i], label=eps_label(e))
            for i, e in enumerate(epss)]


def legend(ax, handles, loc='upper right', title=None):
    """One legend box per figure, on the left panel, never two.

    `title` NAMES THE QUANTITY.  Every other figure here carries the notion in
    a marker key; the multi-q figure repurposed its keys for the claim status
    and was left saying nothing about what is plotted -- a reader could not
    tell the notion or the target from the image at all.  The title is where a
    figure says what it is when the keys are busy.
    """
    ax.legend(handles=handles, fontsize=8.5, loc=loc, framealpha=.95,
              title=title, title_fontsize=8.5)
