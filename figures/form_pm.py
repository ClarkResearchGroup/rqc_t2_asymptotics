"""The perfect_matching form figures: ONE figure per written-out formula.

All the content is in pm_series.py.  This file only renders it, and it is
written to be thrown away and rewritten when the figure conventions settle:
the style lives in STYLE and _axis() below, and every draw function is a
dozen lines that read a series dict and never touch a JSON file.

Convention inherited from figures/formfig.py and the three star figures:
plot the quantity SCALED so the asymptotic form is a HORIZONTAL LINE and the
correction shows as the approach; put the form's value and the final relative
error in the legend, so the figure states HOW good rather than looking good;
one or two q, because varying q is a verification step and not a picture.

Only q=2 appears here, and that is a property of the recorded data rather
than a choice: reference/*.json carries no lambda_*, no amplitude and no
depth curve at q=3 or q=5 above n=16.

    python figures/form_pm.py
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import pm_series as S

ROOT = '/Users/danielbelkin/vibecoding/rqc_t2_asymptotics'
STYLE = dict(figsize=(7.4, 4.7), dpi=170, ms=5.0, lw=1.3,
             form_kw=dict(color='#111111', lw=1.4, ls='--', alpha=.9, zorder=1),
             grid=.25, legend_fs=9, title_fs=10.5)
COLS = ['#1f4e79', '#c00000', '#9dc3e6', '#7f7f7f']


def _axis(ax, n, xlab='$n$'):
    ax.set_xscale('log')
    ticks = [t for t in (4, 8, 16, 32, 64, 128, 256, 512, 1024)
             if n[0] <= t <= n[-1]]
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(t) for t in ticks])
    ax.minorticks_off()
    ax.set_xlabel(xlab)
    ax.grid(alpha=STYLE['grid'])


def _err(y, form):
    """Relative where the form is nonzero; absolute (layers) where it is 0."""
    return (abs(y - form) / abs(form), 'rel') if form else (abs(y - form), 'abs')


def _lab(tag, y, form, npts, unit='%'):
    e, kind = _err(y, form)
    if kind == 'rel':
        return f'{tag} ({npts} pts):  form $={form:.7g}$,  exact within {e*100:.3f}%'
    # signed, never as a bare magnitude: theory.tex's residual convention says
    # the sign is what tells a reader whether the row under-reports the depth
    return (f'{tag} ({npts} pts):  form $=0$,  final residual '
            f'{y:+.4f} layers')


def _lab_fit(tag, y, fit, npts):
    """A fitted curve is not a form, and its legend must not read like one."""
    return (f'{tag} ({npts} pts):  tracks exact to '
            f'{abs(y-fit)/abs(fit)*100:.3f}% at $n=1024$')


# ------------------------------------------------------------------ 1. rate
def fig_rate():
    d = S.rate()
    fig, ax = plt.subplots(figsize=STYLE['figsize'])
    ax.axhline(d['form'], **STYLE['form_kw'])
    ax.plot(d['n'], d['y'], 'o-', color=COLS[0], ms=STYLE['ms'], lw=STYLE['lw'],
            zorder=3, label=_lab('$q=2$', d['y'][-1], d['form'], len(d['n'])))
    ax.axvline(64, color=COLS[3], ls=':', lw=1.2, zorder=2)
    ax.annotate("$n\\geq64$: the range the row is\nverified over here",
                xy=(70, 1.16), fontsize=8.5, color='#5a5a5a', va='center')
    _axis(ax, d['n'])
    ax.set_ylabel(d['ylab'])
    ax.set_title('Exact against the asymptotic form:   '
                 r'$\lambda_*=\frac{2}{q^2+1}+\frac{1}{n-1}+O(n^{-2})$'
                 '\ncircles = exact shell-chain $\\lambda_1$   |   dashed = the '
                 'form   |   perfect_matching, same-sign, $q=2$\n'
                 '[C] as a form, [V] here at $q=2$, '
                 '$n=64$--$1024$', fontsize=STYLE['title_fs'])
    ax.legend(fontsize=STYLE['legend_fs'], loc='upper right', framealpha=.95)
    fig.tight_layout()
    fig.savefig(f'{ROOT}/figures/form_pm_rate.png', dpi=STYLE['dpi'])
    return d


# ------------------------------------------------------------- 2. amplitude
def fig_anticon():
    d = S.anticon_amplitude()
    fig, ax = plt.subplots(figsize=STYLE['figsize'])
    ax.axhline(d['form'], **STYLE['form_kw'])
    ax.plot(d['n'], d['affine'], '-', color=COLS[1], lw=STYLE['lw'], zorder=2,
            label=_lab_fit(r'fitted affine $(cn+d)/n$ [F]',
                           d['y'][-1], d['affine'][-1], len(d['n'])))
    ax.plot(d['n'], d['y'], 'o', color=COLS[0], ms=STYLE['ms'], zorder=3,
            label=_lab(r'exact vs derived $\gamma(2)$ [D]',
                       d['y'][-1], d['form'], len(d['n'])))
    ax.axvspan(d['n'][0], 64, color='#c00000', alpha=.07, zorder=0)
    ax.annotate('$n<64$: the affine amplitude breaks\n'
                'down (4.70% at $n=16$, 2.38% at\n'
                '$n=32$) and must not be quoted here',
                xy=(8.6, 0.72), fontsize=8.5, color='#5a5a5a', va='center')
    _axis(ax, d['n'])
    ax.set_ylabel(d['ylab'])
    ax.set_title('Exact against the asymptotic form:   '
                 r'$\mathrm{AC}(n,T)\simeq\gamma(q)\,n\,\lambda^{T}$'
                 '\ncircles = exact amplitude  |  dashed = derived '
                 '$\\gamma(2)$ [D]  |  solid = fitted affine [F]\n'
                 'perfect_matching, same-sign, $q=2$; quotable range '
                 '$n=64$--$1024$, both [V] here', fontsize=STYLE['title_fs'])
    ax.legend(fontsize=STYLE['legend_fs'], loc='center right', framealpha=.95)
    fig.tight_layout()
    fig.savefig(f'{ROOT}/figures/form_pm_anticon.png', dpi=STYLE['dpi'])
    return d


# ------------------------------------------------- 3, 4. depth residuals
def _fig_residual(d, fname, title, xlim=None, loc='upper right', symlog=None):
    fig, ax = plt.subplots(figsize=STYLE['figsize'])
    ax.axhline(0.0, **STYLE['form_kw'])
    for i, eps in enumerate(sorted(d['curves'], reverse=True)):
        nn, rr = d['curves'][eps]
        ax.plot(nn, rr, 'o-', color=COLS[i], ms=STYLE['ms'], lw=STYLE['lw'],
                zorder=3,
                label=_lab(fr'$\varepsilon={eps:g}$', rr[-1], 0.0, len(nn)))
    if symlog:
        # the residual spans +17 layers at n=4 and 0.02 at n=80.  A linear
        # axis shows only the first, which is the part of the range the row
        # is NOT quoted over; a symlog axis shows both, and the sign.
        ax.set_yscale('symlog', linthresh=symlog, linscale=0.6)
        ax.axhspan(-symlog, symlog, color='#7f7f7f', alpha=.10, zorder=0)
    if xlim:
        ax.set_xlim(*xlim)
    _axis(ax, d['n'])
    ax.set_ylabel(d['ylab'])
    ax.set_title(title, fontsize=STYLE['title_fs'])
    ax.legend(fontsize=STYLE['legend_fs'], loc=loc, framealpha=.95)
    fig.tight_layout()
    fig.savefig(f'{ROOT}/figures/{fname}.png', dpi=STYLE['dpi'])
    return d


def fig_relweak():
    d = S.relweak_residual()
    return _fig_residual(
        d, 'form_pm_relweak',
        'Exact against the asymptotic form:   '
        r'$\varepsilon_r(t)=\exp(\gamma(q)\,n\,\lambda^{t})-1$'
        '\ncircles = exact pair-chain crossing depths   |   dashed = the form '
        '(zero residual)\nperfect_matching, same-sign, $q=2$, $n=4$--$80$, '
        '[D] upstream / [V] here\n'
        r'$y$ symlog, linear inside the shaded band',
        xlim=(3.6, 90), loc='upper right', symlog=0.05)


def fig_addweak():
    d = S.addweak_residual()
    return _fig_residual(
        d, 'form_pm_addweak',
        'Exact against the asymptotic form:   '
        r'$X(n)=\sqrt{\gamma(q)\,n/2\pi}$ in $T_\varepsilon=\ln(X/\varepsilon)'
        r'/\ln(1/\lambda)$'
        '\ncircles = delivered formula against exact, in layers   |   dashed = '
        'the form (zero residual)\nperfect_matching, same-sign, $q=2$, '
        r'$n=8$--$1024$; [D, V], no free parameter',
        loc='lower right')


if __name__ == '__main__':
    plt.rcParams['text.usetex'] = False
    for fn in (fig_rate, fig_anticon, fig_relweak, fig_addweak):
        fn()
        print('wrote', fn.__name__)
