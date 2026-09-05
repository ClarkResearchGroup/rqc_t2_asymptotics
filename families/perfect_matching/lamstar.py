#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`lambda_*`'s finite-`n` residual coefficient, MEASURED HERE rather than imported.

WHY THIS FILE EXISTS.  `docs/theory/theory.tex` section "which `1/N` to use" once cited an
upstream residual pair (`1.57` at `n=64`, `1.37` at `n=256`) as the evidence for
`lambda_* = 2/(q^2+1) + 1/(N-1)`.  The Archivist found that pair is `~3x` the
two other upstream statements of the same quantity and *decreasing* in `n`,
which no genuine `c/N^2` residual does; it was discarded (docs/theory/theory.tex, Correction
2026-08-29).  What replaced it were the OTHER TWO UPSTREAM NUMBERS -- `+0.53`
from `pcg_notes.tex` and `a_2 - 1 = 0.524` from the eigenstructure note.  Better
evidence, still imported.  `PATTERN.md` section 0.8 item 2 is explicit that a
correct number under a stale provenance label is the failure that survives
longest, so the repair is not finished while the supporting figure is somebody
else's.  This file measures it on our own shell chain.

WHAT IS MEASURED, and it is two coefficients not one:

    lambda_1(n, q=2) = 2/5 + a_1/n + a_2/n^2 + a_3/n^3 + ...

`a_2` is the coefficient of the `1/n` expansion; the residual left after
subtracting the `1/(N-1)` form is `a_2 - 1`, because
`1/(N-1) = 1/N + 1/N^2 + O(N^-3)` absorbs exactly one of it.  Both are reported,
because the two upstream sources quote different ones and conflating them is how
the 3x error entered.

INDEXING.  `lambda_1` here is `PATTERN.md` section 0.6 item 7's -- the
SUBDOMINANT eigenvalue, with `lambda_0 = 1` the Haar mode.  The same number is
called `lambda_2` in this family's older working notes and in `anticon.py`,
which predate the convention sweep.  The VALUES are unchanged.

THE GAUGE, AND WHY THE PRODUCTION ROUTE IS THE STOCHASTIC ONE.  `PATTERN.md`
section 0.6 item 4: the symmetrised gauge `D^{1/2} L D^{-1/2}` has condition
number `sqrt(pi_max/pi_min)`, which for this chain is `1e153` at `n = 512`, and
past the crossover a dense solve returns plausible noise in the tails rather
than erroring.  The measured crossover for this chain is `N ~ 200`.  The
EIGENVALUE, though, is not a tail quantity: `lambda_1` is isolated (`0.40`
against a next level at `0.17`) and well conditioned, so `stage_gate` measures
the disagreement between three routes instead of assuming the ceiling applies.
It comes out at `3e-15` up to `n = 1024`.  Do not read this as licence for the
symmetrised gauge generally -- it is licence for ONE isolated eigenvalue.
"""

import json
import sys
import time
from math import comb
from pathlib import Path

import numpy as np

from . import cap
from . import lumped as LU

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'lamstar.json'
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/lamstar.py'


#: The `unit` house field, per quantity this file records.  Nothing here is in
#: layers, so every one of them is dimensionless -- which is exactly why the
#: field is worth writing out: "dimensionless" and "no unit recorded" look the
#: same in the data and mean different things.  THE `gate` AND `parity_split`
#: SECTIONS ON DISK PREDATE THE FIELD and will acquire it when they are next
#: regenerated; only `residual` was re-run on 2026-08-31.
LAMBDA_UNIT = ('dimensionless: the SUBDOMINANT eigenvalue of the shell chain, '
               'lambda_0 = 1 being the Haar mode (PATTERN.md 0.6 item 7 '
               'indexing; the same number is lambda_2 in this family\'s older '
               'notes)')
RESID_UNIT = ('dimensionless: n^2 times the residual of lambda_1 after the '
              'two-term form 2/(q^2+1) + 1/N, with the route naming which N')
COEFF_UNIT = ('dimensionless: a_{k}, the coefficient of n^-{k} in the '
              'expansion lambda_1(n) = 2/(q^2+1) + a_1/n + a_2/n^2 + ...')
SPLIT_UNIT = ('dimensionless: lambda_1(even parity block) - lambda_1(odd '
              'parity block), i.e. the mixed sector\'s top-pair splitting')
EXPONENT_UNIT = ('dimensionless: L/ln q, the splitting\'s decay exponent per '
                 'site in units of ln q, so 1.0 means the splitting falls '
                 'like q^-n')


def record(rows, **kw):
    row = dict(family='perfect_matching', notion='spectral_gap_weak',
               sector='same', q=2, n=None, value=None, route=None,
               status='[V]', tolerance=None, cost_seconds=None,
               generated_by=GENERATED_BY, code_version=CODE_VERSION)
    row.update(kw)
    rows.append(row)


def write(rows, stage):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    blob = json.loads(OUT.read_text()) if OUT.exists() else {}
    blob[stage] = rows
    OUT.write_text(json.dumps(blob, indent=1, sort_keys=True,
                              default=float) + '\n')
    print(f'wrote {len(rows)} rows to {OUT} under stage {stage!r}')


def even_block(n, q=2):
    """ `(L, Pi)`: the shell chain restricted to the even-parity weights.

    `A7`: `b = 0` has `|b| = 0`, so its Haar reference is the EVEN block's
    stationary measure and the odd block is a different chain with a different
    one.  Restricting is not an optimisation.
    """
    W = LU.shell_layer_matrix(n, q)
    Pi = LU.shell_reference(n, q)
    keep = Pi > 0
    return W[np.ix_(keep, keep)], Pi[keep]


def parity_block(n, q, parity):
    """ `L` restricted to one parity block of the same-sign weight chain.

    `even_block` above is `parity=0` with its reference; this is the pair of
    them, and the ODD block is what the closing-gap measurement needs.  `A7`:
    these are two closed classes with two different stationary measures, so
    "the" subdominant eigenvalue does not denote until the block is fixed.
    """
    W = LU.shell_layer_matrix(n, q)
    pi = LU.pi_label(n, q, parity)
    keep = pi > 0
    return W[np.ix_(keep, keep)], pi[keep]


def block_subdominant(n, q, parity):
    """ `lambda_1` of one parity block, stochastic gauge. """
    L, _ = parity_block(n, q, parity)
    w = np.sort(np.abs(np.linalg.eigvals(L)))[::-1]
    if abs(w[0] - 1.0) > 1e-9:
        raise AssertionError(
            f'the {"even" if parity == 0 else "odd"} parity block at n={n}, '
            f'q={q} has top eigenvalue {w[0]!r}, not 1 -- it is not stochastic '
            f'and nothing below is a Markov spectrum.')
    return float(w[1])


def subdominant(n, q=2, route='stochastic'):
    """ `lambda_1` of the shell chain, in the requested gauge.

    `'stochastic'`   `L` itself, non-symmetric `dgeev`.  The production route.
    `'symmetrised'`  `D^{1/2} L D^{-1/2}`, `eigh`.  Faster and, past this
                     chain's measured `N ~ 200` gauge ceiling, not to be
                     trusted for anything read off an eigenVECTOR.
    `'power'`        deflated power iteration on the deviation in the ratio
                     gauge, `numpy.longdouble`, reprojected every step.  Shares
                     no LAPACK path with either of the above.
    """
    L, Pi = even_block(n, q)
    if route == 'stochastic':
        w = np.sort(np.abs(np.linalg.eigvals(L)))[::-1]
    elif route == 'symmetrised':
        s = np.sqrt(Pi)
        S = s[:, None]*L/s[None, :]
        w = np.sort(np.abs(np.linalg.eigvalsh(0.5*(S + S.T))))[::-1]
    elif route == 'power':
        Ld = np.asarray(L, dtype=np.longdouble)
        P = np.asarray(Pi/Pi.sum(), dtype=np.longdouble)
        u = np.zeros(Ld.shape[0], dtype=np.longdouble)
        u[0] = 1.0
        u -= P.dot(u)
        rate = 0.0
        for _ in range(400):
            v = Ld @ u
            v -= P.dot(v)                     # PATTERN.md 0.6 item 6
            nv = float(np.sqrt((v*v).sum()))
            if nv == 0.0:
                break
            rate = nv/float(np.sqrt((u*u).sum()))
            u = v/nv
        return rate
    else:
        raise ValueError(route)
    if abs(w[0] - 1.0) > 1e-10:
        raise AssertionError(
            f'the shell chain\'s top eigenvalue is {w[0]!r}, not 1 at n={n}: '
            f'the restriction to the even block is not stochastic, so nothing '
            f'below is a Markov spectrum.')
    return float(w[1])


# --------------------------------------------------------------- the stages
def stage_gate(sizes=(64, 200, 512, 1024), q=2):
    """ Three routes to one eigenvalue, and the disagreement is the error bar.

    `PATTERN.md` section 0.1: a bug in the object is a bug in every readout at
    once, so the gate has to be against something that shares as little as
    possible.  These three share `shell_layer_matrix` -- which is itself a
    second derivation, cross-checked against the pair chain in
    `phase13.py::shell` -- and nothing else: two different LAPACK drivers in
    two different gauges, and one iteration in extended precision that calls
    neither.
    """
    tok = cap.predict('lamstar.gate: 3 routes x 4 sizes to n=1024', 45.0,
                      ns=max(sizes))
    out = []
    for n in sizes:
        t0 = time.time()
        vals = {r: subdominant(n, q, r)
                for r in ('stochastic', 'symmetrised', 'power')}
        ref = vals['stochastic']
        worst = max(abs(v/ref - 1.0) for v in vals.values())
        for r, v in vals.items():
            record(out, n=n, q=q, value=v, route=f'shell_chain/{r}',
                   unit=LAMBDA_UNIT, tolerance=worst,
                   cost_seconds=round(time.time() - t0, 3))
        print(f'n={n:5d}  ' + '  '.join(f'{r}={v:.13f}' for r, v in vals.items())
              + f'   worst relative spread {worst:.1e}')
        if worst > 1e-12:
            raise AssertionError(
                f'the three routes to lambda_1 disagree by {worst:.3e} at '
                f'n={n}. An isolated eigenvalue is not a tail quantity and '
                f'should not care about the gauge; if it does, the ceiling of '
                f'PATTERN.md 0.6 item 4 has reached the eigenvalue and no '
                f'residual coefficient below is meaningful.')
    cap.check(tok)
    write(out, 'gate')


#: Sizes carried for the `lambda_*` PANEL but deliberately kept OUT of the
#: Richardson extrapolation below.  Added 2026-08-31 at the user's request:
#: `n <= 12` is where the dense `2^n` route can check anything, so the panel
#: wants them -- but a two-point `a_2 + a_3/n` fit run on `n = 4, 6` is an
#: asymptotic extrapolation evaluated where the asymptotics do not hold, and
#: it would land in the same `residual` section as the real fits.  So they are
#: recorded as `lambda_1` values and as nothing else.
#:
#: `n = 14` JOINED THE LIST ON THE EVENING OF 2026-08-31, and the reason it was
#: missing is the finding.  Every other PM series had `n = 14` added that day
#: under `ensemble.assert_series_covers_label_claim`, which is keyed on a
#: series' dominant-LABEL claim.  `lambda_*` has no label claim -- it is an
#: eigenvalue of the shell chain, not a max over labels -- so that guard has
#: nothing to key on and never looked here.  The guard is correct and this is
#: exactly the series it cannot see; `ensemble.assert_series_covers_small_n_core`
#: is the second, weaker invariant that does cover it.  `n = 8, 12, 16, 24` on
#: the same panel come from `anticon.py`'s curve, which is why the union looked
#: dense while missing one point.
SMALL_SIZES = (4, 6, 10, 14)


def stage_residual(sizes=(64, 128, 200, 256, 400, 512, 800, 1024), q=2,
                   small=SMALL_SIZES):
    """ The residual coefficient, both conventions, ours.

    Reports, at each `n`:
      `a2_eff(1/N)`     `(lambda_1 - 2/(q^2+1) - 1/n) * n^2`      -> `a_2`
      `a2_eff(1/(N-1))` `(lambda_1 - 2/(q^2+1) - 1/(n-1)) * n^2`  -> `a_2 - 1`
    and a two-point Richardson `a_2 + a_3/n` fit on consecutive sizes.

    The two columns differ by exactly `1 + O(1/n)` at every `n` BY
    CONSTRUCTION, which is the point: the 3x-off figure that used to be cited
    here is consistent with the `1/N` column having been labelled `1/(N-1)`,
    and the two columns printed side by side is what makes that visible.
    """
    tok = cap.predict('lamstar.residual: 8 sizes to n=1024', 35.0,
                      ns=max(sizes))
    mu2 = 2.0/(q*q + 1.0)
    out, seen = [], []
    print(f'{"n":>5} {"lambda_1":>16} {"a2_eff(1/N)":>13} '
          f'{"a2_eff(1/(N-1))":>16}')
    # The small sizes first, as `lambda_1` ONLY -- they are panel points, not
    # extrapolation points, and `seen` (which drives the Richardson pairs
    # below) deliberately never sees them.
    for n in sorted(small):
        t0 = time.time()
        # The panel points are cheap enough to carry `stage_gate`'s three-route
        # check individually, so they do: a value recorded with `tolerance =
        # None` is a number nobody checked, and these are the sizes a reader
        # checks `eq:rate` against by hand.
        vals = {r: subdominant(n, q, r)
                for r in ('stochastic', 'symmetrised', 'power')}
        lam = vals['stochastic']
        spread = max(abs(v/lam - 1.0) for v in vals.values())
        if spread > 1e-12:
            raise AssertionError(
                f'the three routes to lambda_1 disagree by {spread:.3e} at '
                f'n={n} -- see stage_gate, which raises for the same reason.')
        record(out, n=n, q=q, value=lam, route='shell_chain/stochastic',
               unit=LAMBDA_UNIT, tolerance=spread,
               cost_seconds=round(time.time() - t0, 3),
               note='panel point; EXCLUDED from the Richardson extrapolation '
                    '-- a 1/n asymptotic fit run at n=4 is not a measurement. '
                    '`tolerance` is the worst relative spread over the three '
                    'routes of stage_gate, taken at this n')
        print(f'{n:5d} {lam:16.13f} {"(panel only)":>13} {"":>16}'
              f'   3-route spread {spread:.1e}')
    for n in sizes:
        t0 = time.time()
        lam = subdominant(n, q)
        e_n = (lam - mu2 - 1.0/n)*n*n
        e_n1 = (lam - mu2 - 1.0/(n - 1))*n*n
        seen.append((n, e_n))
        record(out, n=n, q=q, value=lam, route='shell_chain/stochastic',
               unit=LAMBDA_UNIT, cost_seconds=round(time.time() - t0, 3))
        record(out, n=n, q=q, value=e_n, route='residual_x_n2 vs 1/N',
               unit=RESID_UNIT)
        record(out, n=n, q=q, value=e_n1, route='residual_x_n2 vs 1/(N-1)',
               unit=RESID_UNIT)
        print(f'{n:5d} {lam:16.13f} {e_n:13.6f} {e_n1:16.6f}')
    cap.check(tok)
    print(f'\n{"pair":>13} {"a_2":>10} {"a_3":>9}')
    for (n1, x1), (n2, x2) in zip(seen[:-1], seen[1:]):
        a2 = (x2*n2 - x1*n1)/(n2 - n1)
        a3 = (x1 - x2)*n1*n2/(n2 - n1)
        record(out, n=n2, q=q, value=a2, route=f'richardson a_2 on {n1},{n2}',
               unit=COEFF_UNIT.format(k=2))
        record(out, n=n2, q=q, value=a3, route=f'richardson a_3 on {n1},{n2}',
               unit=COEFF_UNIT.format(k=3))
        print(f'{n1:5d},{n2:5d} {a2:10.6f} {a3:9.4f}')
    write(out, 'residual')


#: The exact-rational splittings the Theorist measured at 80 digits
#: (`_agents/theorist/t20/splitting.py`), by `q` then by `n = 16,24,32,40,48`.
#: Held here as the object `stage_parity_split` GATES OUR OWN ROUTE AGAINST --
#: not as a source of numbers.  Where float64 cannot reach them, the stage says
#: so and refuses to use them, rather than reporting agreement it cannot see.
EXACT_SPLITTING = {
    2: (1.482e-2, 3.410e-4, 3.958e-6, 3.428e-8, 2.510e-10, None, None),
    3: (6.905e-4, 8.096e-7, 4.721e-10, 1.955e-13, 6.604e-17, None, None),
    5: (8.279e-6, 3.188e-10, 5.102e-15, 5.176e-20, 3.976e-25, None, None),
}
SPLIT_SIZES = (16, 24, 32, 40, 48, 56, 64)

#: Smallest splitting a WINDOW may contain and still have its fit reported.
#: This is NOT the resolution floor of a single splitting, which is `~5e-15`
#: (`stage_parity_split`) -- it is three orders above it, and the gap between
#: the two numbers is the finding.  The three-parameter fit is a linear
#: functional `L = c . y` of `y_i = -ln(split_i)` whose coefficients GROW with
#: the window: `max|c|` is `0.74, 0.99, 1.24, 1.49, 1.74` on the five triples,
#: so a `1%` relative error in one splitting moves `L/ln q` by `0.011` rising to
#: `0.025`.  At the top window the quantity being measured, `L/ln q - 1`, is
#: itself only `0.010`.  **A difference-based extrapolation needs headroom above
#: the floor, not merely to clear it.**  Demonstrated ON TWO INDEPENDENTLY BUILT
#: CHAINS AT ONCE: at `q=2, n=64` the exact splitting is `1.0023e-14`, our shell
#: chain reads `8.60e-15` (`-14.2%`) and the Theorist's weight chain `9.21e-15`
#: (`-8.1%`).  Both are sign-correct, both CLEAR the `5e-15` value floor, and
#: both are wrong; substituted into the `[48,56,64]` fit with the other two
#: entries held fixed they give `1.2163`, `1.1246`, `1.0105` against the
#: full-precision `1.0100`.  The attribution is exact rather than plausible --
#: the fit's coefficient on that entry is `0.9345`, and
#: `0.9345*ln(1/0.858)/ln 2 = 0.206` is the observed gap.
FIT_FLOOR = 1e-12

#: The resolution floor of a SINGLE splitting on this chain in float64,
#: measured (`stage_parity_split`): below it the difference of two eigenvalues
#: equal to all 16 digits returns first noise and then NEGATIVE values.  Used
#: where there is no exact value to gate against -- absent a reference we cannot
#: check accuracy, so the floor is the only thing left.  Without this, `q=5`
#: `n=56` (`+2.6e-16`, a floor value that merely happens to be positive) enters
#: the usable set and forms a nonsense triple with `n=24, 32`.
#: **THE SIGN TEST IS NEAR A COIN FLIP ON THE FLOOR, AND THIS CONSTANT IS THE
#: GATE, NOT THAT.**  Floor noise is a few ulps of an eigenvalue of size `~0.1`
#: and lands positive about as often as negative.  Measured independently by the
#: Theorist over `q = 2,3,5` and `n = 32..64`: the sign test catches **three of
#: seven** real failures, and the worst row it PASSES is `q=5, n=64` -- float64
#: `+8.3e-17` against a truth of `1.4e-35`, wrong by `5.9e18` relative, with the
#: correct sign.
#:
#:     A fired sign test is proof.  A passed sign test is not evidence.
#:     Detector, never a gate.
VALUE_FLOOR = 5e-15


def stage_parity_split(sizes=SPLIT_SIZES, qs=(2, 3, 5), agree=0.02):
    """ The two parity blocks' subdominant eigenvalues, and how fast they close.

    THE MIXED DOUBLET IS THIS DIFFERENCE (`docs/theory/theory.tex`, "the mixed sector's top
    pair"): `lambda_1(mixed) = lambda_1(same, even)` and
    `lambda_2(mixed) = lambda_1(same, odd)`, so the doublet's closing gap is a
    same-sign quantity and this chain can measure it.

    **WHAT THIS STAGE IS FOR IS THE FLOOR, NOT THE RATE.**  The rate is settled
    in exact rational arithmetic elsewhere; float64 on this chain cannot see it
    past a splitting of `~5e-15`, and past that it returns first noise and then
    NEGATIVE values -- at `q=5, n=40,48` the difference of two eigenvalues that
    are equal to all 16 digits comes back as `-1.4e-17` and `-1.2e-16`.  So what
    this stage contributes is the RANGE over which our own route can gate an
    exact-arithmetic claim, measured rather than assumed, and a live instance of
    the failure mode `PATTERN.md` calls dynamic range arriving early and quietly.
    A sign flip in a quantity that is positive by construction is the tell.

    **AND IT CONFIRMS THE PARITY IDENTIFICATION AT FOUR SIZES, NOT ONE.**  The
    identification was made at `n=16` because that is where the ASSIGNMENT
    (which member is which block) resolves.  The SPLITTING is a different test
    and does not go vacuous: matching `2.51e-10` at `n=48` between the mixed
    size chain (upstream, exact) and this chain's two parity blocks is not
    something a wrong pairing produces.

    The reported exponent is a **three-parameter** fit
    `-ln(split) = n L - a ln n - ln C`, because a plain `1/n` Richardson on
    `-ln(split)/n` mis-models the `ln n / n` term and converges to `L` from
    BELOW while this one converges from ABOVE.  Both are reported: they bracket,
    and neither approach direction is a fact about the family.
    """
    from math import log
    tok = cap.predict('lamstar.parity_split: both blocks, 3 q, 7 sizes', 1.0,
                      ns=max(sizes))
    out = []
    for q in qs:
        print(f'--- q={q}, ln q = {log(q):.6f}')
        usable = []
        for n, exact in zip(sizes, EXACT_SPLITTING[q]):
            t0 = time.time()
            ev = block_subdominant(n, q, 0)
            od = block_subdominant(n, q, 1)
            sp = ev - od
            ok = sp > 0 and (abs(sp/exact - 1.0) < agree if exact is not None
                             else sp >= VALUE_FLOOR)
            if ok:
                usable.append((float(n), sp))
            record(out, n=n, q=q, value=sp, sector='same', unit=SPLIT_UNIT,
                   route='lambda_1(even) - lambda_1(odd), float64',
                   tolerance=(abs(sp/exact - 1.0)
                              if (sp > 0 and exact is not None) else None),
                   status='[V]' if ok else '[FLOOR]',
                   cost_seconds=round(time.time() - t0, 3))
            ex = 'n/a  ' if exact is None else f'{exact:.4e}'
            rel = ('SIGN FLIP' if sp <= 0 else
                   ('no exact value; %s VALUE_FLOOR'
                    % ('above' if sp >= VALUE_FLOOR else 'BELOW'))
                   if exact is None else 'rel %.1e' % abs(sp/exact - 1.0))
            print(f'  n={n:3d} even={ev:.12f} odd={od:.12f} '
                  f'split={sp:12.4e} exact={ex} {rel}'
                  + ('' if ok else '   <- float64 floor, not used'))
        if len(usable) < 3:
            print(f'  fewer than 3 usable sizes at q={q}: no exponent reported')
            continue
        y = [-log(s) for _, s in usable]
        nn = [n for n, _ in usable]
        for i in range(len(nn) - 2):
            A = np.array([[nn[i+j], -np.log(nn[i+j]), -1.0] for j in range(3)])
            L, a, lnC = np.linalg.solve(A, np.array(y[i:i+3]))
            sens = float(np.abs(np.linalg.inv(A)[0]).max())
            small = min(usable[i+j][1] for j in range(3))
            ok = small >= FIT_FLOOR
            record(out, n=nn[i+2], q=q, value=L/log(q), sector='same',
                   unit=EXPONENT_UNIT,
                   status='[V]' if ok else '[BELOW FIT_FLOOR]',
                   route=f'3-param fit L/ln q on n={nn[i]:.0f},{nn[i+1]:.0f},'
                         f'{nn[i+2]:.0f}', tolerance=a)
            print(f'    fit on n={nn[i]:.0f},{nn[i+1]:.0f},{nn[i+2]:.0f}: '
                  f'L/ln q = {L/log(q):.4f},  a = {a:.3f} '
                  f'(a NOT settled -- do not quote); sensitivity max|c|='
                  f'{sens:.2f}, so 1% on one split moves L/ln q by '
                  f'{sens*0.01/log(q):.4f}'
                  + ('' if ok else f'   <- REFUSED: smallest split {small:.1e} '
                                   f'< FIT_FLOOR {FIT_FLOOR:.0e}'))
        raw = -log(usable[-1][1])/usable[-1][0]
        record(out, n=usable[-1][0], q=q, value=raw/log(q), sector='same',
               unit=EXPONENT_UNIT,
               route='RAW -ln(split)/n as a fraction of ln q')
        print(f'    raw -ln(split)/n at n={usable[-1][0]:.0f} is {raw:.4f} = '
              f'{raw/log(q)*100:.1f}% of ln q -- quoting it is a third low')
    cap.check(tok)
    write(out, 'parity_split')


STAGES = {'gate': stage_gate, 'residual': stage_residual,
          'parity_split': stage_parity_split}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: lamstar.py <{"|".join(STAGES)}>')
    cap.hard_cap()
    STAGES[sys.argv[1]]()
