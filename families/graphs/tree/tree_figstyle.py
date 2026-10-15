"""Shared style for the tree figures (matches anti_apriori_fig.py).

Colour = series identity (fixed order BLUE, ORANGE, AQUA, YELLOW).
Marker = data source: exact 'o', TTN 's', Monte Carlo '^'.  Lines = predictions.
Text is neutral ink; grid is a recessive solid hairline.
"""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.join(HERE, 'figures')
BLUE, ORANGE, AQUA, YELLOW = '#2a78d6', '#eb6834', '#1baf7a', '#eda100'
CAT = [BLUE, ORANGE, AQUA, YELLOW]
INK, MUTED = '#222222', '#6b6b6b'
MARK = {'exact': 'o', 'ttn': 's', 'mc': '^'}
QCOL = {2: BLUE, 3: ORANGE, 4: AQUA}

plt.rcParams.update({'font.size': 9.5, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK,
                     'xtick.color': INK, 'ytick.color': INK, 'text.color': INK,
                     'axes.titlecolor': INK, 'axes.linewidth': 0.8})


def style(*axes):
    for a in axes:
        a.grid(alpha=0.25, lw=0.6, ls='-')
        a.set_axisbelow(True)
        for sp in ('top', 'right'):
            a.spines[sp].set_visible(False)


def dots(ax, x, y, col, src, label=None, ms=6.5, alpha=1.0, filled=True, **kw):
    """Data markers with a white ring (surface ring)."""
    return ax.plot(x, y, MARK[src], ms=ms, color=col, mec='white', mew=1.0,
                   alpha=alpha, ls='none', label=label, **kw)


def line(ax, x, y, col, label=None, lw=2.0, ls='-', **kw):
    return ax.plot(x, y, ls, color=col, lw=lw, label=label, solid_capstyle='round', **kw)


def note(ax, text, loc='lower right', fs=8):
    xy = {'lower right': (0.99, 0.03, 'right', 'bottom'), 'upper left': (0.01, 0.98, 'left', 'top'),
          'lower left': (0.01, 0.03, 'left', 'bottom'), 'upper right': (0.99, 0.98, 'right', 'top')}[loc]
    ax.text(xy[0], xy[1], text, transform=ax.transAxes, ha=xy[2], va=xy[3], fontsize=fs, color=MUTED)


def save(fig, name):
    p = os.path.join(FIGDIR, name)
    fig.savefig(p, dpi=160, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print('wrote', p)
