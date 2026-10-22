"""graphs/star, q = 2, strong notions: exact data against the theory.tex boxed laws.

Why: the status chart's strong cells were stale at n = 40 although exact data
exist to n = 256 (full max over all labels) and, at the single row b* =
(hub 1, leaf weight n-2), to n = 480.  This is the plot of that data against
the boxed laws; nothing is fitted.

Data: families/graphs/star/results/strong_reach/n*_{full,bstar}_q2.json
(mixed sector; keys additive_strong@eps, relative_strong@eps, lam1_bstar,
rel_pred@eps, argmax_*).  Full-max file where it exists (n = 24, 40, 44, 48,
56, 64, 80, 96, ..., 256; solid dots), else the b* file (n = 320, 384, 448, 480;
hollow: exact at that row, not a certified max).  Where both exist they agree
to 2e-16, and the full-max argmax is b* at all 18 full n, both notions, all
eps.  Only eps = 0.1, 0.01, 0.001 are in the files (strong_reach.py EPS).  T is
in edge-averaged layers (gates), q = 2.

Forms (theory.tex): additive_strong, boxed eq. at L146-148,
  T = n (K ln n + ln(1/eps)/(1-q^-2)) + O(n),  K = (q^2+2)/(2(q^2-1)) (L140) = 1.00.
Row 1 plots y = T/n - ln(1/eps)/0.75 against ln n (linear axis in ln n) with
the form K ln n; residual = y - K ln n, which the O(n) clause says is O(1).
The constant of the form is not given in theory.tex, so none is drawn; the
slope-1.00 guide is a gray dashed line of slope 1 anchored through the
(n = 256, eps = 1e-3) data point.
relative_strong, boxed eq. at L160-164,
  T = ln(q^2n/((q^2-1) eps)) / ln(1/lambda_1) + O(n).
Row 2 left: T / leading form, leading form = n[2n ln q - ln(q^2-1) + ln(1/eps)]/(1-q^-2)
(ln(1/lambda_1) -> n/(1-q^-2); = rel_pred in the JSON).  Row 2 right:
(T - boxed form)/n with lambda_1 = lam1_bstar (the b* chain's top eigenvalue
from the JSON); the O(n) clause says this is O(1).  Row 2 x axis is n on a
LINEAR axis (T/n is linear in n for this notion).

Verdict rule (stdout): slope of |residual| against ln n over the last 4 points;
|slope| < 0.02 per unit ln n = flat, else growing / shrinking.

Output (copy of stdout, eps = 1e-3 rows only):
  additive_strong: y = T/n - ln(1/eps)/0.75;  form = K ln n;  resid = y - form
     n  kind          T        y    form   resid
    24  full      363.8    5.946   3.178   2.768
    40  full      638.0    6.740   3.689   3.052
    64  full     1061.5    7.375   4.159   3.216
   128  full     2229.9    8.211   4.852   3.359
   256  full     4655.6    8.976   5.545   3.431
   320    b*     5895.6    9.213   5.768   3.445
   384    b*     7148.5    9.406   5.951   3.455
   448    b*     8412.4    9.567   6.105   3.462
   480    b*     9047.9    9.639   6.174   3.466
  resid, last 4 points (n = 320..480): [3.445, 3.455, 3.462, 3.466], slope +0.051
  per ln n -> growing (previous 4: +0.081).  Last 4 full-max (n = 208..256): slope
  +0.081 -> growing (previous 4: +0.111).  eps = 0.01, 0.1: slopes +0.043, +0.036
  (last 4), also growing.  Change per doubling of n, eps = 1e-3: 160->320 +0.058,
  192->384 +0.049, 224->448 +0.042, 240->480 +0.040.
  relative_strong:
     n  kind          T   T/lead  (T-lead)/n  (T-boxed)/n
    24  full     1131.0   0.9044      -4.981       -3.042
    40  full     3022.6   0.9251      -6.115       -4.230
    64  full     7608.1   0.9431      -7.166       -5.320
   128  full    30223.1   0.9664      -8.222       -6.411
   256  full   120776.1   0.9810      -9.153       -7.361
   320    b*   188729.4   0.9842      -9.452       -7.664
   384    b*   271807.6   0.9865      -9.696       -7.911
   448    b*   370013.5   0.9882      -9.902       -8.120
   480    b*   424790.0   0.9888      -9.995       -8.213
  (T-boxed)/n, last 4 points: slope of |.| vs ln n = +1.353 (all three eps) ->
  growing.  Change per doubling, eps = 1e-3: 160->320 -0.945, 192->384 -0.942,
  224->448 -0.940, 240->480 -0.939 (lead form: -0.930 .. -0.929).  Descriptive LS
  slope vs ln n over n >= 128: -1.362 (boxed), -1.341 (lead); -1/(1-q^-2) = -1.333.
"""
import glob
import json
import math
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

RES = f'{ROOT}/families/graphs/star/results/strong_reach'
Q = 2
EPSS = ['0.001', '0.01', '0.1']               # colour order = FS.SERIES order
S = 1 - Q ** -2                                # 1 - q^-2 = 0.75
K = (Q ** 2 + 2) / (2 * (Q ** 2 - 1))          # theory.tex L140; = 1.00 at q=2
FLAT = 0.02                                    # |slope| below this = "flat"
TABLE_N = (24, 40, 64, 128, 256, 320, 384, 448, 480)


def load():
    """{n: dict(rec=..., full=bool)}: the full-max file where it exists, else
    the single-row b* file.  Checks the two agree wherever both exist."""
    by = {}
    for mode in ('bstar', 'full'):             # full overwrites bstar
        for f in glob.glob(f'{RES}/n*_{mode}_q{Q}.json'):
            d = json.load(open(f))
            by.setdefault(d['n'], {})[mode] = d
    out, worst = {}, 0.0
    for n in sorted(by):
        m = by[n]
        if 'full' in m and 'bstar' in m:
            for k in m['full']:
                if k.startswith(('additive_strong@', 'relative_strong@')):
                    worst = max(worst, abs(m['full'][k] / m['bstar'][k] - 1))
        out[n] = dict(rec=m.get('full') or m['bstar'], full='full' in m)
    return out, worst


def forms(n, eps, rec):
    """Boxed laws of theory.tex for q=2 (T in layers)."""
    e = float(eps)
    lead = n * (2 * n * math.log(Q) - math.log(Q ** 2 - 1) + math.log(1 / e)) / S
    assert abs(lead / rec[f'rel_pred@{eps}'] - 1) < 1e-9
    boxed = (2 * n * math.log(Q) - math.log(Q ** 2 - 1) + math.log(1 / e)) / math.log(1 / rec['lam1_bstar'])
    return lead, boxed


def build():
    data, worst = load()
    ns = np.array(sorted(data))
    full = np.array([data[n]['full'] for n in ns])
    rows = {}
    for eps in EPSS:
        L = math.log(1 / float(eps))
        Ta = np.array([data[n]['rec'][f'additive_strong@{eps}'] for n in ns])
        Tr = np.array([data[n]['rec'][f'relative_strong@{eps}'] for n in ns])
        fl = [forms(n, eps, data[n]['rec']) for n in ns]
        lead = np.array([f[0] for f in fl])
        boxed = np.array([f[1] for f in fl])
        lead_term = L / S
        rows[eps] = dict(
            Ta=Ta, y=Ta / ns - lead_term, formv=K * np.log(ns),
            res=Ta / ns - lead_term - K * np.log(ns),
            Tr=Tr, ratio=Tr / lead, rlead=(Tr - lead) / ns,
            rbox=(Tr - boxed) / ns)
    argmax_ok = all(
        data[n]['rec'].get(f'argmax_additive@{e}') == [1, n - 2]
        and data[n]['rec'].get(f'argmax_relative@{e}') == [1, n - 2]
        for n in ns[full] for e in EPSS)
    return ns, full, rows, worst, argmax_ok


def verdict(x, y, absval=True):
    """Slope of |y| (or y) against x over the points given; label by FLAT."""
    s = np.polyfit(x, np.abs(y) if absval else y, 1)[0]
    return s, ('growing' if s > FLAT else 'shrinking' if s < -FLAT else 'flat')


def per_doubling(ns, v):
    out = []
    idx = {int(n): i for i, n in enumerate(ns)}
    for n in ns:
        if 2 * int(n) in idx:
            out.append((int(n), 2 * int(n), v[idx[2 * int(n)]] - v[idx[int(n)]]))
    return out


def tables(ns, full, rows, worst, argmax_ok):
    lines = []
    P = lines.append
    P(f'q=2, mixed sector, K=(q^2+2)/(2(q^2-1))={K:.4f}, 1/(1-q^-2)={1/S:.4f}; '
      f'eps in {{{", ".join(EPSS)}}} (the only eps in the files)')
    P(f'full-max vs b* files agree to {worst:.1e} (relative) at every n where both exist; '
      f'full-max argmax == b*=(1,n-2) at all {int(full.sum())} full n, both notions, all eps: {argmax_ok}')
    P('')
    P('additive_strong: y = T/n - ln(1/eps)/0.75;  form = K ln n;  resid = y - form  (layers/n)')
    P(f'{"eps":>6} {"n":>4} {"kind":>5} {"T":>10} {"y":>8} {"form":>7} {"resid":>7}')
    for eps in EPSS:
        r = rows[eps]
        for i, n in enumerate(ns):
            if n in TABLE_N:
                P(f'{eps:>6} {n:>4} {"full" if full[i] else "b*":>5} {r["Ta"][i]:>10.1f} '
                  f'{r["y"][i]:>8.3f} {r["formv"][i]:>7.3f} {r["res"][i]:>7.3f}')
    P('')
    P(f'additive residual, last 4 points: slope of |resid| vs ln n (flat if |slope|<{FLAT}), '
      'and the same over the 4 points before them')
    for eps in EPSS:
        r = rows[eps]
        for tag, sel in (('all pts      ', np.arange(len(ns))),
                         ('full-max only', np.where(full)[0])):
            x = np.log(ns[sel])
            s1, v1 = verdict(x[-4:], r['res'][sel][-4:])
            s0, v0 = verdict(x[-8:-4], r['res'][sel][-8:-4])
            P(f'  eps={eps:>5} {tag} n={[int(v) for v in ns[sel][-4:]]}: resid {r["res"][sel][-4:].round(3).tolist()} '
              f'slope {s1:+.3f} -> {v1}; previous 4: slope {s0:+.3f}')
    r = rows['0.001']
    P('  resid change per doubling of n, eps=0.001: ' +
      ', '.join(f'{a}->{b}: {d:+.3f}' for a, b, d in per_doubling(ns, r['res'])[-4:]))
    for eps in EPSS:
        m = ns >= 128
        P(f'  eps={eps:>5} descriptive LS slope of resid vs ln n over n>=128: '
          f'{np.polyfit(np.log(ns[m]), rows[eps]["res"][m], 1)[0]:+.3f}')
    P('')
    P('relative_strong: lead = n[2n ln q - ln(q^2-1) + ln(1/eps)]/(1-q^-2);  '
      'boxed = ln(q^2n/((q^2-1)eps))/ln(1/lam1_b*)')
    P(f'{"eps":>6} {"n":>4} {"kind":>5} {"T":>10} {"T/lead":>7} {"(T-lead)/n":>11} {"(T-boxed)/n":>12}')
    for eps in EPSS:
        r = rows[eps]
        for i, n in enumerate(ns):
            if n in TABLE_N:
                P(f'{eps:>6} {n:>4} {"full" if full[i] else "b*":>5} {r["Tr"][i]:>10.1f} '
                  f'{r["ratio"][i]:>7.4f} {r["rlead"][i]:>11.3f} {r["rbox"][i]:>12.3f}')
    P('')
    P('relative residual (T-boxed)/n and (T-lead)/n, last 4 points: slope of |.| vs ln n')
    for eps in EPSS:
        r = rows[eps]
        x = np.log(ns)[-4:]
        sb, vb = verdict(x, r['rbox'][-4:])
        sl, vl = verdict(x, r['rlead'][-4:])
        P(f'  eps={eps:>5} n={[int(v) for v in ns[-4:]]}: boxed slope {sb:+.3f} -> {vb}; lead slope {sl:+.3f} -> {vl}')
    for eps in EPSS:
        m = ns >= 128
        P(f'  eps={eps:>5} descriptive LS slope vs ln n over n>=128: boxed '
          f'{np.polyfit(np.log(ns[m]), rows[eps]["rbox"][m], 1)[0]:+.3f}, lead '
          f'{np.polyfit(np.log(ns[m]), rows[eps]["rlead"][m], 1)[0]:+.3f}   (-1/(1-q^-2) = {-1/S:+.3f})')
    r = rows['0.001']
    P('  (T-boxed)/n change per doubling, eps=0.001: ' +
      ', '.join(f'{a}->{b}: {d:+.3f}' for a, b, d in per_doubling(ns, r['rbox'])[-4:]))
    P('  (T-lead)/n  change per doubling, eps=0.001: ' +
      ', '.join(f'{a}->{b}: {d:+.3f}' for a, b, d in per_doubling(ns, r['rlead'])[-4:]))
    return lines


def lnn_axis(ax):
    t = [24, 48, 96, 192, 384]
    ax.set_xticks([math.log(n) for n in t])
    ax.set_xticklabels([f'{math.log(n):.2f}\n($n$={n})' for n in t])


def scatter(ax, x, y, full, col, ms=5.2):
    ax.plot(x[full], y[full], 'o-', color=col, ms=ms, lw=1.1, zorder=3)
    ax.plot(x[~full], y[~full], 'o', mfc='white', mec=col, mew=1.4, ms=ms + 1.5, zorder=4)
    # thin connector from the last full-max point through the single-row ones
    ax.plot(x[np.where(full)[0][-1:].tolist() + np.where(~full)[0].tolist()],
            y[np.where(full)[0][-1:].tolist() + np.where(~full)[0].tolist()],
            color=col, lw=1.1, ls=(0, (2, 2)), zorder=2)


def main():
    ns, full, rows, worst, argmax_ok = build()
    lines = tables(ns, full, rows, worst, argmax_ok)
    print('\n'.join(lines))

    lx = np.log(ns)
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.8))

    # ---------------- row 1: additive_strong ----------------
    ax = axes[0, 0]
    xg = np.linspace(lx[0] - .05, lx[-1] + .05, 50)
    ax.plot(xg, K * xg, color=FS.INK, lw=FS.LW, zorder=5)
    i256 = int(np.where(ns == 256)[0][0])
    ax.plot(xg, rows['0.001']['y'][i256] + 1.0 * (xg - lx[i256]), color='#7f7f7f',
            lw=1.2, ls='--', zorder=1)
    for eps, col in zip(EPSS, FS.SERIES):
        scatter(ax, lx, rows[eps]['y'], full, col)
    lnn_axis(ax)
    ax.set_xlabel(r'$\ln n$')
    ax.set_ylabel(r'$T/n-\ln(1/\varepsilon)/0.75$   (layers per site)')
    ax.set_title(r'additive_strong: $T/n-\ln(1/\varepsilon)/(1-q^{-2})$ against $\ln n$',
                 fontsize=10)
    FS.grid(ax)
    hollow = Line2D([], [], color=FS.INK, marker='o', mfc='white', mec=FS.INK,
                    mew=1.4, ls='none', ms=6.5,
                    label='single row $b^*$, $n\\geq320$: exact at that\nrow, not a certified max')
    guide = Line2D([], [], color='#7f7f7f', lw=1.2, ls='--',
                   label='slope-1.00 guide (through $n=256$, $\\varepsilon=10^{-3}$)')
    handles = FS.eps_keys([float(e) for e in EPSS]) + [
        FS.exact_key('full max over all labels (exact), $n=24$--$256$'), hollow,
        FS.form_key(f'theory.tex form (row 1: $K\\ln n$, $K={K:.2f}$, constant is $O(1)$, unset;\nrow 2: ratio 1, residual 0)'),
        guide]

    ax = axes[0, 1]
    ax.axhline(0.0, color=FS.INK, lw=FS.LW, zorder=5)
    for eps, col in zip(EPSS, FS.SERIES):
        scatter(ax, lx, rows[eps]['res'], full, col)
    r = rows['0.001']
    pd = per_doubling(ns, r['res'])[-3:]
    ax.text(0.97, 0.05, '$\\varepsilon=10^{-3}$ change per doubling of $n$:\n' +
            '\n'.join(f'  $n={a}\\to{b}$: {d:+.3f}' for a, b, d in pd),
            transform=ax.transAxes, ha='right', va='bottom', fontsize=8.5, color='#444444')
    lnn_axis(ax)
    ax.set_xlabel(r'$\ln n$')
    ax.set_ylabel(r'$T/n-\ln(1/\varepsilon)/0.75-K\ln n$   (layers per site)')
    ax.set_title('residual = data minus form (a constant means slope $K$ holds)', fontsize=10)
    FS.grid(ax)

    # ---------------- row 2: relative_strong ----------------
    ax = axes[1, 0]
    ax.axhline(1.0, color=FS.INK, lw=FS.LW, zorder=5)
    for eps, col in zip(EPSS, FS.SERIES):
        scatter(ax, ns.astype(float), rows[eps]['ratio'], full, col)
    ax.set_xlim(0, 500)
    ax.set_xlabel('$n$ (linear axis: $T/n\\propto n$)')
    ax.set_ylabel(r'$T_{\rm rel}\,/\,$leading form')
    ax.set_title(r'relative_strong: $T$ over leading form '
                 r'$n[2n\ln q-\ln(q^2-1)+\ln(1/\varepsilon)]/(1-q^{-2})$', fontsize=10)
    FS.grid(ax)

    ax = axes[1, 1]
    ax.axhline(0.0, color=FS.INK, lw=FS.LW, zorder=5)
    for eps, col in zip(EPSS, FS.SERIES):
        scatter(ax, ns.astype(float), rows[eps]['rbox'], full, col)
    r = rows['0.001']
    pd = per_doubling(ns, r['rbox'])[-3:]
    ax.text(0.97, 0.95, '$\\varepsilon=10^{-3}$ change per doubling of $n$:\n' +
            '\n'.join(f'  $n={a}\\to{b}$: {d:+.3f}' for a, b, d in pd),
            transform=ax.transAxes, ha='right', va='top', fontsize=8.5, color='#444444')
    ax.set_xlim(0, 500)
    ax.set_xlabel('$n$ (linear axis)')
    ax.set_ylabel(r'$(T_{\rm rel}-T_{\rm form})/n$   (layers per site)')
    ax.set_title(r'residual against theory.tex form '
                 r'$\ln[q^{2n}/((q^2-1)\varepsilon)]\,/\,\ln(1/\lambda_1)$', fontsize=10)
    FS.grid(ax)

    fig.suptitle('graphs/star, strong notions, exact: data against the theory.tex boxed laws '
                 '(nothing fitted)\nfilled = full max over all labels; hollow = single row '
                 '$b^*$ (argmax at every checked $n\\leq256$), exact at that row',
                 fontsize=10.5)
    fig.tight_layout(rect=[0, 0, 1, 0.84])
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, 0.905), ncol=3,
               fontsize=8.5, framealpha=.95, title='$q=2$, mixed sector, edge-averaged layers',
               title_fontsize=8.5)
    fig.savefig(f'{HERE}/star_strong.png', dpi=150)
    print(f'-> {HERE}/star_strong.png')


if __name__ == '__main__':
    main()
