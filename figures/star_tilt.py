"""ONE figure, and the argument for it: the content of the star's eigenvector
form is a RATIO of two functions, and a ratio that is 1 in the bulk and 1.22 at
one end is a shape, not a number.  A table of it would be a table of one curve
sampled -- and the point being made is precisely that the curve is FLAT AT 1
exactly where pi puts its mass, which is why an L2 test cannot see the thing the
amplitude is read from.  That is what the picture shows and a number cannot.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, '/Users/danielbelkin/vibecoding/rqc_t2_asymptotics')
from families.graphs.star import eigenvector as EV

fig, ax = plt.subplots(1, 2, figsize=(11.0, 4.4))
cols = {64: '#9dc3e6', 448: '#1f4e79'}

for k, q in enumerate((2, 4)):
    C = EV.constants(q)
    yb = C['ybar']
    for n in (64, 448):
        _, u, st, _ = EV.exact_u1(n, q, 0)
        y = np.array([(c + w)/n for c, w in st])
        hub = np.array([c for c, w in st])
        lin = np.sqrt(n)*EV.G(y, q, tilt=False)
        m = np.abs(y - yb) > 0.06                 # the node, where it is 0/0
        for h, mk, lb in ((0, 'o', 'hub bit 0'), (1, 'x', 'hub bit 1')):
            sel = m & (hub == h)
            ax[k].plot(y[sel], (u/lin)[sel], mk, ms=3.6, color=cols[n],
                       mew=1.0, label=f'$n={n}$, {lb}')
    yy = np.linspace(0, 1, 400)
    tilt = (1 + C['tilt_slope']*(yy - yb))**(-C['tilt_exp'])
    ax[k].plot(yy, tilt, 'r-', lw=1.8,
               label=r'$\Psi(y)=[1+\frac{2q(y-\bar y)}{q^2-1}]^{-1/q^2}$')
    ax[k].axvline(yb, color='#7f7f7f', ls=':', lw=1.2)
    ax[k].text(yb + .012, 0.80, r'$\bar y$: where $\pi$ lives',
               fontsize=8.5, color='#7f7f7f', rotation=90, va='bottom')
    for x, nm, dx in ((0.0, r'$(0,0)$', 12), (1.0, r'$(0,n{-}1)$', -46)):
        v = (1 + C['tilt_slope']*(x - yb))**(-C['tilt_exp'])
        ax[k].plot([x], [v], 'k*', ms=11, zorder=5)
        ax[k].annotate(f'{nm}\n$\\Psi={v:.4f}$', (x, v),
                       textcoords='offset points', xytext=(dx, 8), fontsize=8.5)
    ax[k].set_ylim(0.78, 1.19)     # COMMON scale: the tilt shrinks with q,
    #                                  and that is the point, not an artefact
    ax[k].set_xlabel(r'$y=|a|/n$')
    ax[k].set_title(f'$q={q}$', fontsize=11)
ax[0].set_ylabel(r'$u_1^{\rm exact}(a)\ /\ $ degree-1 Krawtchouk mode')
ax[0].legend(fontsize=8, loc='lower left', framealpha=.95)
fig.suptitle(r'The star eigenvector is the degree-1 Krawtchouk mode times a '
             r'tilt $\Psi$. $\Psi(\bar y)=1$, so an $L^2$ test is blind to it; '
             r'the amplitudes read $\Psi$ at $y=0$ and $y=1$.', fontsize=10.5)
fig.tight_layout(rect=[0, 0, 1, 0.93])
fig.savefig('/Users/danielbelkin/vibecoding/rqc_t2_asymptotics/figures/'
            'star_tilt.png', dpi=155)
print('written')
