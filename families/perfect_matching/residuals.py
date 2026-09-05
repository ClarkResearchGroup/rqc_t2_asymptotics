#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Depth residuals AT TWO TARGETS, with their sign, and the handover depth between.

TWO WRITEUP CONVENTIONS, BOTH DECIDED AFTER `docs/theory/theory.tex` WAS WRITTEN, AND THIS
IS THE FILE THAT SUPPLIES THE NUMBERS FOR THEM.

**1. A one-signed residual belongs with the formula, not in an error bar.**  An
error bar says "could be either way".  A residual measured negative at every
`n` cannot be, and rendering it as `+-` makes a claim we have measured to be
false.  Sign matters here for a reason that is not bookkeeping: on this notion
the depth residual `T_formula - T_exact` is NEGATIVE, so the formula reaches any
target sooner than the truth and **under-reports the depth a design needs.**  A
reader who trusts it stops the circuit early and certifies a design that is not
one.  (First stated on `graphs/complete`; the same sign holds here, and the
mechanism is section 0.4's: on a quadratic readout no truncation can exceed the
truth, so the estimated error curve sits BELOW the exact one and crosses `eps`
EARLIER.  `anticon.py::stage_ladder` already asserts that direction rung by
rung; this file quotes what it costs.)

**THE SIGN IS A PROPERTY OF THE FITTED FORM, NOT OF THE FAMILY, AND THE TWO
AMPLITUDES DIFFER.**  With the fitted affine amplitude `A(n) = c n + d` the
residual is one-signed negative at every `n` from 16 to 1024 and at both
targets.  With the DERIVED amplitude `gamma(q) n` it is not: it is positive at
`n = 64..256` and crosses zero between `n = 256` and `n = 512` in band.  Both
are measured below and both are reported, because "the residual is one-signed"
is a claim about a specific formula and does not transfer between two forms of
the same row.

**2. Quote the residual at two targets: one inside the deliverable's `eps`
band, one above the handover depth.**  Quoting only the in-band number blames
the fits for the elbow; quoting only the deep number advertises an accuracy
nobody can use.  The gap between them IS the elbow, reported rather than
argued about.  Targets used here: `eps = 1e-2` (the middle of `PATTERN.md`
1.1's `[1e-3, 1e-1]` band) and `eps = 1e-8`.

`stage_handover` is what makes the second target legitimate rather than
arbitrary: it measures the depth at which a rank-1 model is within 1% of the
exact curve, DIRECTLY FROM THE CURVE.  That is deliberate.  The section 0.3
formula `ln(R_1/eta)/ln(lambda_1/lambda_2)` needs `R_1 = sum_{i>1} c_i / c_1`,
and `c_1` here is the squared eigenvector component at `k = 0`, the extreme
tail of `pi` -- exactly the pointwise amplitude that section 0.3 says an
`L2`-accurate eigenvector cannot certify.  Measured from the eigensolve it
comes out at `1e13` (`n=128`) and `1e22` (`n=200`), where the accessible
precision at the tail component is a few digits.  The curve does not have that
problem: it is one number per depth, computed in the ratio gauge whose floor is
`~eps_mach` independent of `n`.

THE NOTION.  Anticoncentration, `q = 2`, same-sign, the `k = 0` (all-zeros)
label; which is also relative weak above `T*` (docs/theory/theory.tex section 2).  This is
the one row of this family that is `[V] here` over a wide `n` range, so it is
the row on which a convention about how to quote residuals can be exercised on
our own numbers rather than on imported ones.
"""

import json
import sys
import time
from math import log
from pathlib import Path

import numpy as np

from . import cap
from . import lumped as LU

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'residuals.json'
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/residuals.py'

#: The fitted affine amplitude of `docs/theory/theory.tex` section 2, `A(n) = c n + d`.
#: `c` recovers `gamma(2) = 2.159339733` to `1.3e-4` relative, so it is
#: `gamma` and not an independent parameter; `d` is the one new constant.
AFFINE_C, AFFINE_D = 2.159056, -4.0911
#: The derived amplitude of the same row, with nothing fitted.
GAMMA2 = 2.159339733
#: In band (PATTERN.md 1.1 asks for `[1e-3, 1e-1]`) and above the handover.
TARGETS = (1e-2, 1e-8)


def record(rows, **kw):
    row = dict(family='perfect_matching', notion='anticoncentration',
               sector='same', q=2, n=None, eps=None, value=None, route=None,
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


def exact_curve(n, q=2, Tmax=200):
    """ The exact anticoncentration curve, ratio gauge, reprojected each step.

    Identical construction to `anticon.shell_curve`; repeated here only so this
    file can ask for a fixed depth window without going through that module's
    plateau search.
    """
    W = LU.shell_layer_matrix(n, q)
    Pi = LU.shell_reference(n, q)
    keep = Pi > 0
    u, drift = LU.run(W[np.ix_(keep, keep)], Pi[keep], 0,
                      list(range(1, Tmax + 1)))
    return np.array([float(u[T][0]) for T in range(1, Tmax + 1)]), drift


def depth_to_reach(v, eps):
    """ The exact crossing depth, log-linearly interpolated between layers.

    A crossing depth read as an integer layer count quantises the residual at
    `+-0.5` layers, which is 70x the numbers this file reports.  Interpolation
    in `ln` is exact for a single exponential and is the only reason a `0.006`
    layer residual means anything.
    """
    T = np.arange(1, len(v) + 1)
    below = np.flatnonzero(v <= eps)
    if below.size == 0 or below[0] == 0:
        raise ValueError(f'the curve does not cross eps={eps:.0e} inside the '
                         f'depth window (v[0]={v[0]:.3e}, v[-1]={v[-1]:.3e})')
    i = int(below[0])
    return float(T[i-1] + (log(eps) - log(v[i-1]))/(log(v[i]) - log(v[i-1])))


# --------------------------------------------------------------- the stages
def stage_two_targets(sizes=(16, 32, 64, 128, 256, 512, 1024), q=2):
    """ `T_formula - T_exact` at both targets, for both amplitudes.

    Prints the sign column explicitly rather than leaving it to be read off,
    because the whole convention turns on it.
    """
    tok = cap.predict('residuals.two_targets: 7 sizes to n=1024', 40.0,
                      ns=max(sizes))
    out = []
    print(f'{"n":>5} | {"affine A(n)=cn+d":>25} | {"derived gamma(q) n":>25}')
    print(f'{"":>5} | {"eps=1e-2":>12} {"eps=1e-8":>12} | '
          f'{"eps=1e-2":>12} {"eps=1e-8":>12}')
    signs = {'affine': set(), 'gamma': set()}
    for n in sizes:
        t0 = time.time()
        v, _ = exact_curve(n, q)
        lam = 2.0/(q*q + 1.0) + 1.0/(n - 1)
        amps = {'affine': AFFINE_C*n + AFFINE_D, 'gamma': GAMMA2*n}
        got = {}
        for name, A in amps.items():
            for eps in TARGETS:
                r = log(A/eps)/log(1/lam) - depth_to_reach(v, eps)
                got[(name, eps)] = r
                signs[name].add(r < 0)
                record(out, n=n, q=q, eps=eps, value=r,
                       route=f'depth residual, {name} amplitude',
                       cost_seconds=round(time.time() - t0, 3))
        print(f'{n:5d} | {got[("affine", 1e-2)]:+12.4f} '
              f'{got[("affine", 1e-8)]:+12.4f} | '
              f'{got[("gamma", 1e-2)]:+12.4f} {got[("gamma", 1e-8)]:+12.4f}')
    cap.check(tok)
    for name, s in signs.items():
        verdict = ('one-signed NEGATIVE -- quote it with the formula, never '
                   'as +-' if s == {True} else
                   'one-signed POSITIVE' if s == {False} else
                   'NOT one-signed -- it changes sign inside the range, so an '
                   'error bar is the honest rendering here')
        print(f'  {name:7s}: {verdict}')
        record(out, route=f'sign verdict, {name} amplitude', value=None,
               tolerance=verdict, status='[V]')
    write(out, 'two_targets')


def stage_handover(sizes=(64, 128, 256, 512, 1024), q=2, eta=0.01):
    """ The depth above which a rank-1 model is within `eta` of exact.

    Reported so the deep target can be stated as "above the handover" rather
    than as "large depth" -- `PATTERN.md` section 0.3 is explicit that an
    unquantified "large depth" is how a fit gets taken inside the elbow.

    The rank-1 model is fitted at the far end of the curve (the last depth
    above the ratio gauge's `1e-13` floor) and then walked BACKWARDS, so the
    handover is where the model stops working rather than where the fit was
    made.  `PATTERN.md` section 0.6 item 6: the floor is quoted with the
    plateau, never alone.
    """
    tok = cap.predict('residuals.handover: 5 sizes to n=1024', 35.0,
                      ns=max(sizes))
    out = []
    print(f'{"n":>5} {"T_h(1%)":>8} {"T_h(0.1%)":>10} {"eps at T_h(1%)":>15} '
          f'{"T(1e-2)":>9} {"T(1e-8)":>9}')
    for n in sizes:
        t0 = time.time()
        v, _ = exact_curve(n, q)
        T = np.arange(1, len(v) + 1)
        i = int(np.flatnonzero(v > 1e-13)[-1])
        lam = v[i]/v[i-1]
        A = v[i]/lam**T[i]
        rel = np.abs(A*lam**T/v - 1.0)

        def first(tol):
            ok = np.flatnonzero(rel < tol)
            return int(T[ok[0]]) if ok.size else None

        th1, th2 = first(eta), first(eta/10)
        t_in, t_deep = depth_to_reach(v, 1e-2), depth_to_reach(v, 1e-8)
        record(out, n=n, q=q, value=th1, tolerance=eta,
               route='handover depth, rank 1, from the curve',
               cost_seconds=round(time.time() - t0, 3))
        record(out, n=n, q=q, value=th2, tolerance=eta/10,
               route='handover depth, rank 1, from the curve')
        record(out, n=n, q=q, eps=1e-2, value=t_in, route='exact depth to reach')
        record(out, n=n, q=q, eps=1e-8, value=t_deep, route='exact depth to reach')
        print(f'{n:5d} {th1:8d} {th2:10d} {v[th1-1]:15.3e} '
              f'{t_in:9.2f} {t_deep:9.2f}')
        if not t_deep > th1:
            raise AssertionError(
                f'at n={n} the deep target eps=1e-8 is reached at depth '
                f'{t_deep:.2f}, which is NOT above the handover depth {th1}. '
                f'The second of the two quoted residuals is then inside the '
                f'elbow too and the pair says nothing about the elbow\'s size.')
    cap.check(tok)
    write(out, 'handover')


def stage_additive(sizes=(8, 32, 128, 200, 512, 1024), q=2):
    """ The same two targets on the ADDITIVE/MEASURABLE WEAK row of `docs/theory/theory.tex`
    section 3, so that row is quoted under the convention too.

    The delivered formula is `ladder.py`'s top rung E5 (the erf readout on the
    Koenigs amplitude at `lam_*`); the exact curve is its bottom rung E0 (the
    shell chain's own TVD).  The residual is `T(E5) - T(E0)` in layers.  Both
    come from `ladder.ladder`, so this stage adds no new modelling -- it reads
    the existing ladder at a second `eta`, which is exactly what was missing:
    `stage_table` reports one target (`eta = 0.05`) and the convention wants
    two, one in band and one above the handover.

    `eta = 0.05` is kept as the third column because it is the target the
    upstream ablation is quoted at and the overlap comparison lives there.

    **THE UNIT (2026-08-31).**  `ladder()`'s rungs are TVD and the notion is
    `2 TVD` (`prop:add`), so this stage used to cross TVD curves at a target it
    labelled `additive_weak`.  It now crosses `ladder_notion()`'s curves --
    `NOTION_PER_TVD` applied in `ladder.py`, once, and never here.

    **How much the numbers move, MEASURED rather than argued.**  The residual
    is a DIFFERENCE of two depths at the same target, and doubling both curves
    shifts both crossings by `ln2` over their own local rates.  Those rates are
    close but not equal (E5 is a clean exponential, E0 is not), so the residual
    does move: worst `0.1124` layers, **at `n = 8`**, falling to `0.0008` at
    `n = 1024, eps = 1e-2` and `0.0000` at `n >= 200, eps = 1e-8`.  It is
    largest at `eta = 0.05`, where it is still `0.0063` at `n = 1024`.  Do not read "it is a difference, so the unit cancels" as a
    licence to skip the correction -- the cancellation is asymptotic and the
    smallest size is where the residual itself is largest, so the correction is
    biggest exactly where the number is.  The old values are kept under
    `additive_tvd`.

    `previous_value` is on every corrected row, so the size of the move is
    readable from the record rather than from this paragraph.
    """
    from . import ladder as LD
    stored = {(r['n'], r['eps']): r['value']
              for r in (json.loads(OUT.read_text()).get('additive', ())
                        if OUT.exists() else ())
              if r.get('n') is not None}
    tok = cap.predict('residuals.additive: 6 sizes to n=1024', 45.0,
                      ns=max(sizes))
    out, tvd_out = [], []
    etas = (1e-2, 1e-8, 0.05)
    print(f'{"n":>5} ' + ' '.join(f'{"eps=%g" % e:>12}' for e in etas)
          + f' {"vs TVD unit":>12}')
    signs, moved = set(), 0.0
    for n in sizes:
        t0 = time.time()
        L = LD.ladder(n, q)                       # TVD, for the kept rows
        # NOT `ladder_notion(n, q)`: that would rebuild the same chain a
        # second time and this stage is the one nearest the 120 s cap (55 s).
        LN = {r: LD.NOTION_PER_TVD*v for r, v in L.items()}
        Ts = list(range(1, LD.TMAX + 1))
        row = []
        for eta in etas:
            d0 = LD.crossing_depth(Ts, list(LN[LD.RUNGS[0]]), eta)
            d5 = LD.crossing_depth(Ts, list(LN[LD.RUNGS[-1]]), eta)
            r = None if (d0 is None or d5 is None) else d5 - d0
            t0v = LD.crossing_depth(Ts, list(L[LD.RUNGS[0]]), eta)
            t5v = LD.crossing_depth(Ts, list(L[LD.RUNGS[-1]]), eta)
            rt = None if (t0v is None or t5v is None) else t5v - t0v
            row.append(r)
            if r is not None and rt is not None:
                moved = max(moved, abs(r - rt))
            if r is not None and eta in (1e-2, 1e-8):
                signs.add(r < 0)
            record(out, n=n, q=q, eps=eta, value=r,
                   notion='additive_weak', unit=LD.LAYERS,
                   eps_unit=LD.NOTION_UNIT,
                   route='depth residual, E5 - E0, both in notion units',
                   previous_value=stored.get((n, eta)),
                   previous_eps_unit=LD.TVD_UNIT,
                   cost_seconds=round(time.time() - t0, 3))
            record(tvd_out, n=n, q=q, eps=eta, value=rt,
                   notion='additive_weak_tvd', unit=LD.LAYERS,
                   eps_unit=LD.TVD_UNIT,
                   route='depth residual, E5 - E0, both in TVD units',
                   note='the values this stage recorded under '
                        'notion="additive_weak" before 2026-08-31, kept with '
                        'the unit made explicit. The NOTION is 2*TVD; see the '
                        '"additive" section.',
                   cost_seconds=round(time.time() - t0, 3))
        print(f'{n:5d} ' + ' '.join(
            ('%12s' % 'n/a') if r is None else f'{r:+12.4f}' for r in row)
            + f' {moved:12.2e}')
    cap.check(tok)
    verdict = ('one-signed NEGATIVE' if signs == {True} else
               'one-signed POSITIVE' if signs == {False} else
               'NOT one-signed over the two in-convention targets')
    print(f'  additive weak: {verdict}')
    print(f'  worst |notion-unit residual - TVD-unit residual|: {moved:.2e} '
          f'layers -- the residual is a difference of two depths, so the unit '
          f'nearly cancels out of it. The LABEL did not.')
    record(out, notion='additive_weak', unit=None,
           eps_unit=LD.NOTION_UNIT,
           route='sign verdict, E5 - E0', value=None, tolerance=verdict)
    write(out, 'additive')
    write(tvd_out, 'additive_tvd')


STAGES = {'two_targets': stage_two_targets, 'handover': stage_handover,
          'additive': stage_additive}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: residuals.py <{"|".join(STAGES)}>')
    cap.hard_cap()
    STAGES[sys.argv[1]]()
