"""Brickwork (q = 2): exact crossing depths T(eps) against the asymptotic forms.

One figure per boundary condition -- brickwork_forms_open.png, brickwork_forms_periodic.png --
one row per notion, two panels per row:
  left  : T (layers) vs n at eps = 1e-3 and 1e-6; dots = exact data; solid line =
          the boxed finite-n form of theory.tex; dashed line = the Section-1
          leading form.
  right : residual = exact crossing depth - boxed form (layers), zero line, value
          at the largest n written next to the last point.  The exact - Section-1 residual is
          not drawn (it is 2-25 layers at small n and swamps the box residual);
          its value at the largest n is the last table column.
Strong notions use a linear n axis cropped to the data; weak notions and
anticoncentration use log n (extended to n = 1536 where MPS points exist).
The residual axis is signed and linear (zero line), not |.| on log as in the
other form figures.

DATA (all exact, q = 2, 'additive' = 2*TVD = L1; files in
families/brickwork/exact_results/compressed/):
  * merged_{cell}_n*_{same,mixed}.json: eps(T) at EVERY integer depth T = 1..Tmax,
    max over ALL 2^n labels.  'relative' = max |d/H|, 'additive' = L1.  The
    files store curves, not crossings; the crossing depth is read here with
    shared.solvers.depth_to_reach (first depth with eps(T) <= eps, linear in
    log eps between the bracketing depths of the allowed parity).
      same sector  -> weak notions: relative_weak ('relative'), additive_weak =
                      measurable_weak ('additive').
      mixed sector -> strong notions: relative_strong ('relative'),
                      additive_strong = measurable_strong ('additive').
    The merged files carry NO anticoncentration readout (the label-0 diagonal),
    so the open-chain anticoncentration row has no all-label exact points; it
    shows single-label exact points and MPS only.  On the periodic chain
    anticoncentration = relative_weak (argmax label 0), one row.
  * single_{cell}_n{44,48,52}.json: exact rows for chosen labels (open: label 0
    and leader b* = 10..01; periodic: label 0).  NOT a max over labels.  Hollow
    markers.  The curves stop at eps_stop = 5e-4, so only eps = 1e-3 exists
    for them.  open: ac = 'diag0' (label 0), relative_weak = 'relative' at b*,
    additive_weak = 'additive' at b*.  periodic: label 0 for all.
  * results/overnight_2026-10-07/brick_open/q2_n*.json (MPS, approximate,
    n = 64..1536 (rtol 1e-13 at n=64-256 as at n=320); continuous T, stated within 0.006 layers at eps = 1e-6):
    T_anti = anticoncentration, T_leader = relative_weak.  Small crosses.

DEPTH PARITY.  The compressed files list every layer T = 1, 2, ...  The open
family's forms hold at ODD depth only (theory.tex, 'Dominant eigenspace': at even
depth the one-wall sum misses the data), so open crossings use odd T only
(interpolating between odd depths 2 apart).  Periodic weak notions hold at every
depth (theory.tex), so they use all integer T; periodic strong notions use odd T
(the walk evaluator wall_pair.bhat_strong and the theory's checks are odd-T).

FORMS (depth in layers, r = ln(5/4), 1/r = 4.4814).  Boxed forms are the
library functions, not re-derived: open = families/brickwork/open_boundary/
wall_band.py (T_paper_banded-style box for anticoncentration/relative_weak,
T_rs_W, T_as_fp), periodic = periodic_boundary/wall_pair.py (T_ac_box,
T_aw_box, T_rs_W, T_as_fp).  The open anticoncentration box is T_paper_banded
with the 'anti' amplitude (a 3-line wrapper checked against T_paper_banded for
'leader'); the open additive-weak box is the theory.tex formula
(1 + T_rw(pi/2 eps^2))/2 (no library function).  Section-1 constants are read
from reference/asymptotics.json.  A few theory.tex equations are re-coded
literally in selfcheck() and compared with the library.

TABLE (printed to stdout; a run is pasted at the end of this
docstring).  Residual = exact - boxed form in layers.  'trend' compares |res| at
the first and last of the last 4 points of the series: shrinking if |res| fell
by more than both 0.02 layers and 25% of max(|first|, 0.02), growing if it rose
by more than that, else flat (fewer than 4 points: the points available,
minimum 3).

    python figures/brickwork_forms.py

Output of a run (exact-S1 = exact - Section-1 form at the largest n of the series):

[open]  residual = exact crossing depth - boxed form, layers
notion                   eps series    n range #pts  res@n_min  res@n_max    trend: |res| first->last of last 4  exact-S1@n_max
ac anticoncentration   1e-03 single      44-52    3    -0.0230    -0.0229            flat 0.023->0.023 (last 3)         -1.0592
ac anticoncentration   1e-03 MPS       64-1536   12    -0.0210    +0.0006                     flat 0.002->0.001         -0.0350
ac anticoncentration   1e-06 MPS       64-1536   12    -0.0143    -0.0013                     flat 0.003->0.001         -0.0454
rw relative_weak       1e-03 exact        6-36   16    -0.1481    +0.0355                     flat 0.026->0.036         -1.5052
rw relative_weak       1e-06 exact        6-36   16    -0.1481    +0.0110                     flat 0.002->0.011         -2.0862
rw relative_weak       1e-03 single      44-52    3    +0.0411    +0.0423            flat 0.041->0.042 (last 3)         -1.0271
rw relative_weak       1e-03 MPS       64-1536   12    +0.0509    +0.0049                     flat 0.009->0.005         -0.0348
rw relative_weak       1e-06 MPS       64-1536   12    +0.0264    +0.0023                     flat 0.005->0.002         -0.0451
aw additive_weak       1e-03 exact        6-36   16    +0.2243    +0.0672                     flat 0.078->0.067         -0.8803
aw additive_weak       1e-06 exact        6-36   16    +0.2243    +0.0668                     flat 0.081->0.067         -1.4256
aw additive_weak       1e-03 single      44-52    3    +0.0572    +0.0503            flat 0.057->0.050 (last 3)         -0.5821
rs relative_strong     1e-03 exact        6-34   15    -9.0909    -0.2198                     flat 0.278->0.220         -0.0234
rs relative_strong     1e-06 exact        6-34   15   -17.8253    -0.2011                shrinking 0.282->0.201         -0.9233
as additive_strong     1e-03 exact        6-34   15    -6.2571    -1.7762                     flat 1.914->1.776         +6.4285
as additive_strong     1e-06 exact        6-34   15   -14.8925    -2.5181                     flat 2.814->2.518        +24.3907


[periodic]  residual = exact crossing depth - boxed form, layers
notion                   eps series    n range #pts  res@n_min  res@n_max    trend: |res| first->last of last 4  exact-S1@n_max
ac anticoncentration   1e-03 exact        6-40   18    +0.0000    -0.0002                     flat 0.000->0.000         -0.7437
ac anticoncentration   1e-06 exact        6-40   18    +0.0000    -0.0000                     flat 0.000->0.000         -0.9935
ac anticoncentration   1e-03 single      44-52    3    -0.0002    -0.0003            flat 0.000->0.000 (last 3)         -0.5655
aw additive_weak       1e-03 exact        6-40   18    +0.5157    +0.0823                     flat 0.096->0.082         -0.4013
aw additive_weak       1e-06 exact        6-40   18    +0.5157    +0.0755                     flat 0.091->0.076         -0.6335
aw additive_weak       1e-03 single      44-52    3    +0.0743    +0.0621            flat 0.074->0.062 (last 3)         -0.2975
rs relative_strong     1e-03 exact        6-40   18    -4.1912    -0.1859                     flat 0.217->0.186         +0.0891
rs relative_strong     1e-06 exact        6-40   18    -7.9357    -0.1671                     flat 0.195->0.167         -0.4312
as additive_strong     1e-03 exact        6-40   18    -3.3044    -1.9942                     flat 1.969->1.994         +2.6361
as additive_strong     1e-06 exact        6-40   18    -7.6221    -2.3553                     flat 2.403->2.355        +11.5391
"""
import glob
import json
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BW = f'{ROOT}/families/brickwork'
sys.path[:0] = [HERE, ROOT, f'{BW}/open_boundary', f'{BW}/periodic_boundary']
import figstyle as FS
import wall_band as WB
import wall_pair as WP
from shared.solvers import depth_to_reach

Q = 2
EPS = [1e-3, 1e-6]
CMP = f'{BW}/exact_results/compressed'
MPS_DIR = f'{ROOT}/results/overnight_2026-10-07/brick_open'
MPS_KEY = {1e-3: '0.001', 1e-6: '1e-06'}
CONST = {c: json.load(open(f'{BW}/{c}_boundary/reference/asymptotics.json'))[str(Q)]
         for c in ('open', 'periodic')}


# ------------------------------------------------------------------ data
def load_merged(cell, sector):
    out = {}
    for f in glob.glob(f'{CMP}/merged_{cell}_n*_{sector}.json'):
        d = json.load(open(f))
        c = d['curve']
        out[d['n']] = dict(T=np.array([r['T'] for r in c]),
                           relative=np.array([r['relative'] for r in c]),
                           additive=np.array([r['additive'] for r in c]))
    return dict(sorted(out.items()))


def load_single(cell):
    out = {}
    for f in glob.glob(f'{CMP}/single_{cell}_n*.json'):
        d = json.load(open(f))
        c = d['curve']
        out[d['n']] = dict(T=np.array([r['T'] for r in c]),
                           diag0=np.array([r['diag0'] for r in c]),
                           relative=np.array([r['relative'] for r in c]),
                           additive=np.array([r['additive'] for r in c]))
    return dict(sorted(out.items()))


def load_mps():
    out = {}
    for f in glob.glob(f'{MPS_DIR}/q2_n*.json'):
        d = json.load(open(f))
        if d['q'] == Q:
            out[d['n']] = d
    return dict(sorted(out.items()))


def crossing(T, E, eps, odd):
    T, E = np.asarray(T), np.asarray(E)
    if odd:
        m = T % 2 == 1
        T, E = T[m], E[m]
    return depth_to_reach(T.astype(float), E, eps)


def series_merged(data, readout, odd):
    """{eps: (n array, T array)} from max-over-labels curves."""
    out = {}
    for e in EPS:
        pts = [(n, crossing(d['T'], d[readout], e, odd)) for n, d in data.items()]
        pts = [(n, t) for n, t in pts if t is not None]
        out[e] = (np.array([p[0] for p in pts], float), np.array([p[1] for p in pts]))
    return out


def series_single(data, readout, idx, odd):
    out = {}
    for e in EPS:
        pts = []
        for n, d in data.items():
            E = d[readout] if idx is None else d[readout][:, idx]
            if E.min() > e:                      # curve stopped (5e-4) before reaching eps
                continue
            t = crossing(d['T'], E, e, odd)
            if t is not None:
                pts.append((n, t))
        out[e] = (np.array([p[0] for p in pts], float), np.array([p[1] for p in pts]))
    return out


def series_mps(mps, key):
    return {e: (np.array(list(mps), float), np.array([d[key][MPS_KEY[e]] for d in mps.values()]))
            for e in EPS}


# ------------------------------------------------------------------ forms
def T_open_box(n, eps, label):
    """wall_band.T_paper_banded with a choice of amplitude ('leader' = relative_weak,
    'anti' = anticoncentration): T_1 + ln B_n(T_1)/ln(1/mu_1)."""
    A, mu = WB.amps_closed(n, Q, label)
    with np.errstate(divide='ignore'):               # T_band's upper bracket underflows
        f = WB.T_band(A[:1], mu[:1], eps)
    j = np.arange(1, n // 2, 2)
    B = np.sum((np.cos(np.pi * j / n) / np.cos(np.pi / n)) ** (f - 1) / j ** 2)
    return f - np.log(B) / np.log(mu[0])


def T_open_aw(n, eps):
    """theory.tex eq:addweakdepth: (1 + T_rw(n, pi/2 eps^2)) / 2."""
    return 0.5 * (1 + T_open_box(n, np.pi / 2 * eps ** 2, 'leader'))


def sec1_open(kind, n, eps):
    c = CONST['open']
    C = c['C_layers']
    if kind == 'ac':
        return C * np.log(c['K_anti_rel'] * n / eps)
    if kind == 'rw':
        return sec1_open('ac', n, eps) + c['rel_minus_anti_coef'] / (n * np.sqrt(np.log(c['K_anti_rel'] * n / eps)))
    if kind == 'aw':
        return C * np.log(c['K_add'] * np.sqrt(n) / eps)
    if kind == 'rs':
        return C * (np.log(c['K_rs']) + n * np.log(Q ** 2) - 1.5 * np.log(n) - np.log(eps))
    if kind == 'as':
        return c['as_slope_layers_per_site'] * n + c['as_sqrt_coef'] * norm.isf(eps / 2) * np.sqrt(n)


def sec1_periodic(kind, n, eps):
    c = CONST['periodic']
    C = c['C_layers']
    if kind == 'ac':
        return C * np.log(c['K_ac_rw'] * n ** 2 / eps)
    if kind == 'aw':
        return C * np.log(c['K_aw'] * n / eps)
    if kind == 'rs':
        return C * (np.log(c['K_rs']) + n * np.log(Q ** 2) - 2 * np.log(n) - np.log(eps))
    if kind == 'as':
        return c['as_slope_layers_per_site'] * n + c['as_sqrt_coef'] * norm.isf(eps / 2) * np.sqrt(n)


def selfcheck():
    """theory.tex equations re-coded literally vs the library (printed, not asserted)."""
    print('selfcheck (theory.tex literal vs library; max relative difference)')
    d = []
    for n in (18, 64, 512):
        th = 2 * np.pi / n
        D = n ** 2 * (Q ** 4 - 1) * (Q ** 4 - 2 * Q ** 2 * np.cos(th) + 1) - 8 * Q ** 4 * n * np.sin(th) ** 2
        for lab, num in (('anti', (Q ** 2 - 1) ** 4), ('leader', ((Q ** 2 + 1) ** 2 - 4 * Q ** 2 * np.cos(th)) ** 2)):
            lit = 4 * num / np.tan(np.pi / n) ** 2 / D * n
            d.append(abs(lit / WB.amps_closed(n, Q, lab)[0][0] - 1))
    print(f'  open A_ac, A_rw (eq:antidepth, eq:relweakdepth) vs wall_band.amps_closed: {max(d):.1e}')
    d = [abs(T_open_box(n, e, 'leader') - WB.T_paper_banded(n, Q, e)) for n in (18, 64, 512) for e in (1e-2, 1e-6)]
    print(f'  open box wrapper (leader) vs wall_band.T_paper_banded, max |dT| layers: {max(d):.1e}')
    d = []
    for n in (18, 64, 512):
        C1 = (Q ** 2 - 1) ** 2 / (4 * Q ** 2 * np.sin(np.pi / n) ** 2)
        d.append(abs(C1 / WP.band(n, Q)[0][0] - 1))
    print(f'  periodic C_1 (eq:ringband) vs wall_pair.band: {max(d):.1e}')
    d = []
    for n in (18, 64, 512):
        for e in (1e-2, 1e-6):
            mu = lambda j: 2 * Q / (Q * Q + 1) * np.cos(j * np.pi / n)
            C1 = (Q ** 2 - 1) ** 2 / (4 * Q ** 2 * np.sin(np.pi / n) ** 2)
            T1 = np.log(C1 / e) / (2 * np.log(1 / mu(1)))
            j = np.arange(1, n // 2, 2)
            B = np.sum(np.sin(np.pi / n) ** 2 / np.sin(j * np.pi / n) ** 2 * (np.cos(j * np.pi / n) / np.cos(np.pi / n)) ** (2 * T1))
            d.append(abs(T1 + np.log(B) / (2 * np.log(1 / mu(1))) - WP.T_ac_box(n, Q, e)))
    print(f'  periodic eq:ringanti vs wall_pair.T_ac_box, max |dT| layers: {max(d):.1e}')
    d = []
    for n in (18, 64, 512):
        for e in (1e-2, 1e-6):
            r = np.log((Q * Q + 1) / (2 * Q))
            from scipy.special import lambertw
            Ao = 8 * np.sqrt(2 / np.pi) * Q ** 4 / ((Q * Q + 1) * (Q * Q - 1) ** 3)
            To = 1 + 3 / (2 * r) * np.real(lambertw(2 * r / 3 * np.exp(2 / 3 * (np.log(Ao) + 2 * n * np.log(Q) - np.log(e)))))
            Ap = 8 * Q ** 4 / (np.pi * (Q * Q - 1) ** 4)
            Tp = 1 + np.real(lambertw(r * np.exp(0.5 * (np.log(Ap) + 2 * n * np.log(Q) - np.log(e))))) / r
            d += [abs(To - WB.T_rs_W(n, Q, e)), abs(Tp - WP.T_rs_W(n, Q, e))]
    print(f'  eq:relstrongdepth (open, periodic) vs T_rs_W, max |dT| layers: {max(d):.1e}')
    # Section-1 vs box, to compare with the 'How accurate' tables of theory.tex
    es = 10.0 ** -np.arange(2, 11)
    print('  Section-1 minus boxed form, eps=1e-2..1e-10 (open rs: ..1e-20, as in theory.tex) (min..max layers); theory.tex quotes in brackets')
    rows = [('open ac', lambda n, e: sec1_open('ac', n, e) - T_open_box(n, e, 'anti'), (256,), '[+0.16..+0.31 at 256, S1 without sqrt(T)/n term]'),
            ('open rs', lambda n, e: sec1_open('rs', n, e) - WB.T_rs_W(n, Q, e), (64, 256), '[-0.36..+2.3; -0.13..+0.62]'),
            ('per ac', lambda n, e: sec1_periodic('ac', n, e) - WP.T_ac_box(n, Q, e), (64, 256, 1024), '[+0.41..0.74; +0.11..0.17; +0.03 (vs eq:ringband)]'),
            ('per aw', lambda n, e: sec1_periodic('aw', n, e) - WP.T_aw_box(n, Q, e), (64, 256, 1024), '[+0.24..0.53; +0.06..0.11; +0.02]'),
            ('per rs', lambda n, e: sec1_periodic('rs', n, e) - WP.T_rs_W(n, Q, e), (64, 256), '[-0.34..+0.55; -0.12..+0.11]')]
    for name, f, ns, quote in rows:
        ee = 10.0 ** -np.arange(2, 21) if name == 'open rs' else es
        s = '; '.join(f'n={n}: {min(f(n, e) for e in ee):+.2f}..{max(f(n, e) for e in ee):+.2f}' for n in ns)
        print(f'    {name}: {s}   {quote}')
    print()


# ------------------------------------------------------------------ rows
def grid(lo, hi, n=90, log=True):
    g = np.geomspace(lo, hi, n) if log else np.linspace(lo, hi, n)
    return np.unique(2 * np.round(g / 2)).astype(int)


def build(cell):
    S, M = load_single(cell), load_mps()
    if cell == 'open':
        same, mixed = load_merged('open', 'same'), load_merged('open', 'mixed')
        odd_w = odd_s = True
        sec1 = sec1_open
        mp = M
        rows = [
            dict(key='ac', name='anticoncentration (label-0 diagonal)', xs='log', merged=None,
                 single=series_single(S, 'diag0', None, True), mps=series_mps(mp, 'T_anti'),
                 box=lambda n, e: T_open_box(n, e, 'anti'), src='exact: single label 0 only (no all-label readout in merged files)'),
            dict(key='rw', name='relative_weak (b* = 10..01)', xs='log', merged=series_merged(same, 'relative', odd_w),
                 single=series_single(S, 'relative', 1, True), mps=series_mps(mp, 'T_leader'),
                 box=lambda n, e: T_open_box(n, e, 'leader'), src='exact: same sector, max over all labels'),
            dict(key='aw', name='additive_weak = measurable_weak', xs='log', merged=series_merged(same, 'additive', odd_w),
                 single=series_single(S, 'additive', 1, True), mps=None,
                 box=T_open_aw, src='exact: same sector, max over all labels'),
            dict(key='rs', name='relative_strong', xs='lin', merged=series_merged(mixed, 'relative', odd_s),
                 single=None, mps=None, box=lambda n, e: WB.T_rs_W(n, Q, e), src='exact: mixed sector, max over all labels'),
            dict(key='as', name='additive_strong = measurable_strong', xs='lin', merged=series_merged(mixed, 'additive', odd_s),
                 single=None, mps=None, box=lambda n, e: WB.T_as_fp(n, Q, e), src='exact: mixed sector, max over all labels'),
        ]
    else:
        same, mixed = load_merged('periodic', 'same'), load_merged('periodic', 'mixed')
        sec1 = sec1_periodic
        rows = [
            dict(key='ac', name='anticoncentration = relative_weak (label 0)', xs='log',
                 merged=series_merged(same, 'relative', False), single=series_single(S, 'relative', 0, False), mps=None,
                 box=lambda n, e: WP.T_ac_box(n, Q, e), src='exact: same sector, max over all labels'),
            dict(key='aw', name='additive_weak = measurable_weak', xs='log',
                 merged=series_merged(same, 'additive', False), single=series_single(S, 'additive', 0, False), mps=None,
                 box=lambda n, e: WP.T_aw_box(n, Q, e), src='exact: same sector, max over all labels'),
            dict(key='rs', name='relative_strong', xs='lin', merged=series_merged(mixed, 'relative', True),
                 single=None, mps=None, box=lambda n, e: WP.T_rs_W(n, Q, e), src='exact: mixed sector, max over all labels, odd T'),
            dict(key='as', name='additive_strong = measurable_strong', xs='lin', merged=series_merged(mixed, 'additive', True),
                 single=None, mps=None, box=lambda n, e: WP.T_as_fp(n, Q, e), src='exact: mixed sector, max over all labels, odd T'),
        ]
    for r in rows:
        r['sec1'] = (lambda k: (lambda n, e: sec1(k, n, e)))(r['key'])
    return rows


# ------------------------------------------------------------------ analysis
def residuals(r):
    """for each series name -> {eps: (n, T, res_box, res_sec1)}."""
    out = {}
    for sname in ('merged', 'single', 'mps'):
        s = r[sname]
        if s is None:
            continue
        out[sname] = {}
        for e in EPS:
            n, T = s[e]
            if len(n) == 0:
                continue
            rb = np.array([t - r['box'](int(round(k)), e) for k, t in zip(n, T)])
            r1 = np.array([t - r['sec1'](k, e) for k, t in zip(n, T)])
            out[sname][e] = (n, T, rb, r1)
    return out


def trend(res):
    k = min(4, len(res))
    if k < 3:
        return 'n/a (<3 pts)'
    a, b = abs(res[-k]), abs(res[-1])
    d = b - a
    big = abs(d) > max(0.25 * max(a, 0.02), 0.02)
    word = 'shrinking' if (big and d < 0) else 'growing' if (big and d > 0) else 'flat'
    return f'{word} {abs(res[-k]):.3f}->{b:.3f}' + ('' if k == 4 else f' (last {k})')


def table(cell, rows):
    hdr = (f'{"notion":<22}{"eps":>6} {"series":<7}{"n range":>10}{"#pts":>5}{"res@n_min":>11}{"res@n_max":>11}'
           f'{"trend: |res| first->last of last 4":>38}{"exact-S1@n_max":>16}')
    lines = [f'[{cell}]  residual = exact crossing depth - boxed form, layers', hdr]
    for r in rows:
        for sname, byeps in residuals(r).items():
            for e, (n, T, rb, r1) in byeps.items():
                lab = {'merged': 'exact', 'single': 'single', 'mps': 'MPS'}[sname]
                lines.append(f'{r["key"] + " " + r["name"].split(" (")[0].split(" =")[0]:<22}{e:>6.0e} {lab:<7}'
                             f'{f"{int(n[0])}-{int(n[-1])}":>10}{len(n):>5}{rb[0]:>+11.4f}{rb[-1]:>+11.4f}'
                             f'{trend(rb):>38}{r1[-1]:>+16.4f}')
    return '\n'.join(lines)


# ------------------------------------------------------------------ plot
def plot(cell, rows, fname):
    nr = len(rows)
    fig, axes = plt.subplots(nr, 2, figsize=(13, 3.35 * nr + 0.9), squeeze=False)
    mark = dict(merged=dict(marker='.', ms=FS.MS, mfc=None, mew=0, ls='none'),
                single=dict(marker='o', ms=6.5, mfc='none', mew=1.4, ls='none'),
                mps=dict(marker='x', ms=4.5, mfc=None, mew=1.1, ls='none'))
    for i, r in enumerate(rows):
        axL, axR = axes[i]
        res = residuals(r)
        npts = [n for s in res.values() for (n, *_ ) in s.values()]
        nlo = min(n.min() for n in npts)
        nhi = max(n.max() for n in npts)
        log = r['xs'] == 'log'
        if log:
            n0 = min(nlo, 16)                     # form lines start at 16, or at the smallest exact n if lower
            lo, hi = (0.85 * n0 if n0 < 16 else 14), (1.9 * nhi if nhi > 100 else 1.5 * nhi)
            ng = grid(max(n0, 0.9 * nlo if nlo > 100 else n0), nhi * (1.0 if nhi > 100 else 1.2), 110)
        else:
            lo, hi = 0, 42
            ng = grid(6, 42, 60, log=False)
        for k, e in enumerate(EPS):
            col = FS.SERIES[k]
            tb = np.array([r['box'](int(n), e) for n in ng])
            t1 = np.array([r['sec1'](n, e) for n in ng])
            axL.plot(ng, t1, ls='--', color=col, lw=FS.LW, alpha=.9, zorder=2)
            axL.plot(ng, tb, ls='-', color=col, lw=FS.LW, zorder=3)
            for sname, byeps in res.items():
                if e not in byeps:
                    continue
                n, T, rb, r1 = byeps[e]
                kw = dict(mark[sname])
                if kw['mfc'] is None:
                    kw['mfc'] = col
                axL.plot(n, T, color=col, zorder=5, **kw)
                axR.plot(n, rb, color=col, zorder=5, **kw)
                if sname in ('merged', 'mps'):
                    axR.annotate(f'{rb[-1]:+.3f}' if abs(rb[-1]) >= 0.01 else f'{rb[-1]:+.1e}', xy=(n[-1], rb[-1]), xytext=(5, 5 if k == 0 else -11),
                                 textcoords='offset points', fontsize=7.5, color=col, alpha=.8)
        axR.axhline(0, color=FS.INK, lw=.8, zorder=1)
        for ax in (axL, axR):
            if log:
                ticks = [16, 20, 24, 32, 40, 48, 64] if hi < 100 else [16, 32, 64, 128, 256, 512, 1024]
                if lo < 14:
                    ticks = ([6, 8, 10, 12] if hi < 100 else [8]) + ticks
                FS.logticks(ax, ticks)
                ax.set_xlim(lo, hi)
            else:
                ax.set_xlim(lo, hi)
                ax.grid(alpha=FS.MAJOR)
            if log:
                FS.grid(ax)
            ax.tick_params(labelsize=8.5)
        if not log:
            axL.set_ylim(bottom=0)
        axL.set_title(f'{r["name"]}\n{r["src"]}', fontsize=9.5, loc='left')
        axR.set_title('residual = exact - boxed form (layers)', fontsize=9.5, loc='left')
        axL.set_ylabel('T (layers)', fontsize=9)
        axR.set_ylabel('exact - box (layers)', fontsize=9)
        if i == nr - 1:
            axL.set_xlabel('n' + (' (log)' if log else ''), fontsize=9)
            axR.set_xlabel('n' + (' (log)' if log else ''), fontsize=9)
    from matplotlib.lines import Line2D
    handles = FS.eps_keys(EPS) + [
        FS.form_key('boxed finite-n form', '-'), FS.form_key('Section-1 leading form', '--'),
        FS.exact_key('exact, max over all labels'),
        Line2D([], [], color=FS.INK, marker='o', mfc='none', mew=1.4, ms=6.5, ls='none', label='single label, exact'),
    ]
    if cell == 'open':
        handles.append(Line2D([], [], color=FS.INK, marker='x', mew=1.1, ms=4.5, ls='none',
                              label='MPS (approx, within 0.006 layers)'))
    fig.legend(handles=handles, loc='upper center', ncol=len(handles), fontsize=8.5, framealpha=.95,
               bbox_to_anchor=(0.5, 0.995))
    par = ('odd depth only (all notions)' if cell == 'open'
           else 'weak/ac: all depths; strong: odd depth')
    fig.suptitle(f'brickwork, {cell} boundary, q = 2: exact crossing depth vs asymptotic forms; {par}.  '
                 'Single-label curves stop at eps = 5e-4, so they appear at eps = 1e-3 only.',
                 fontsize=9, y=0.005, va='bottom')
    fig.tight_layout(rect=(0, 0.015, 1, 1 - 0.45 / (3.35 * nr + 0.9)))
    os.makedirs(os.path.dirname(fname) or '.', exist_ok=True)
    fig.savefig(fname, dpi=130)
    plt.close(fig)


if __name__ == '__main__':
    with np.errstate(divide='ignore'):
        selfcheck()
    for cell in ('open', 'periodic'):
        rows = build(cell)
        print(table(cell, rows))
        print()
        plot(cell, rows, f'{HERE}/brickwork_forms_{cell}.png')
        print(f'wrote {HERE}/brickwork_forms_{cell}.png\n')
