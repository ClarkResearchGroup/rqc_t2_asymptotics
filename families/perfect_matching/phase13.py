#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 1.3 for `perfect_matching`, weak relative error: gate the
lumped routes, then use them.

    python -m families.perfect_matching.phase13 gate     # first, always
    python -m families.perfect_matching.phase13 teeth
    python -m families.perfect_matching.phase13 shell
    python -m families.perfect_matching.phase13 plateau
    python -m families.perfect_matching.phase13 sweep
    python -m families.perfect_matching.phase13 deep

**Still no approximation.**  Phase 1.3 replaces an exact `2^n` computation with
an exact `O(n^2)`-state one; the reduction is Kemeny--Snell strong lumpability
under the ensemble's own site-permutation symmetry, not a closure.  The whole
risk is in getting the bookkeeping right, which is what `gate` and `teeth` are
for -- see `lumped.py`'s docstring for the trap and the four guards.

ORDER, and it is not arbitrary.  `gate` runs before any number is kept:
`PATTERN.md` section 1.3 says the reduced route is done when it agrees with 1.1
on a NON-EMPTY overlap, and section 0.8 rule 4 says a gate never seen to fail
has not been shown to be a gate.  `teeth` is that second half, and it is **not
optional** -- no upper-bound assertion can catch a dropped multiplicity, so
these guards are the only thing between this route and a plausible wrong number.

WHY NO ASSERTION CATCHES IT -- re-grounded after audit F39 (registered `WC1` in
`_agents/withdrawn-claims.md`).  This docstring used to give the reason as a
DIRECTION: "the auditor's Class 1 proof says a dropped multiplicity always
under-reports, so the direction that would let an upper-bound assertion catch it
is exactly the direction it never takes".  That reason is withdrawn, for two
reasons that are worth keeping apart:

  * the cited proof (`convergence_reductions.tex`) is about a DIFFERENT
    corruption -- density coordinates, every class term divided by `m(C)` --
    and this file works in mass coordinates.  One phrase, two corruptions;
  * a direction is an empirical observation at some depth, not a bound, and
    nothing here established it uniformly in `T`.

The conclusion is unchanged and its real reason needs no direction at all: the
bridge `TVD <= 0.5 sqrt(chi^2)` is Cauchy--Schwarz between two quantities formed
from the **same `(P, Pi)` pair**, so it holds for every normalised `Pi > 0` and
never uses the fact that `Pi` is the *correct* reference.  Measured on `C3` at
`n=8`, `T` in {2,4,8}, every `h`: the bridge passes **27 of 27**, worst ratio
0.72.  That is the same mechanism `PATTERN.md` section C gives for a wrong
reference row, so the two collapse into one reason.

WHAT THE DIRECTION ACTUALLY IS, since it was asked and is now measured.  On the
corruption **as this route builds it** -- propagating with the corrupt reference,
which breaks detailed balance by 0.25 and so is not a re-scoring of a correct
run -- both readouts UNDER-report, 21/21 at `q=2`, same-sign, `T=4`,
`n = 4, 6, 8`, every query row: `TVD` to 0.107--0.667 of truth and `eps_r` to
0.102--1.000.  So under-reporting is the live hazard here and `C3` reaches the
`1e-2` threshold 2.35 layers early.  Recorded as a measured hazard over that
range, **not** as the reason the assertion cannot catch it.
"""

import json
import os
import sys
import time
from math import comb
from pathlib import Path

import numpy as np

from shared import kernels as K_

from . import cap
from . import dense, deviation as D, ensemble as E, lumped as LU
from .ladder import LAYERS as LAYERS_UNIT
from .ladder import NOTION_PER_TVD, NOTION_UNIT
from .phase1 import crossing_depth

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'phase13.json'
#: Overnight/side runs write to their own file instead of the tracked reference
#: record (set `PM_PHASE13_OUT`); sections are then merged by hand.
if os.environ.get('PM_PHASE13_OUT'):
    OUT = Path(os.environ['PM_PHASE13_OUT'])
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/phase13.py'

LEVELS = (1e-1, 1e-2, 1e-3)
SECTOR = 'same'

#: The overlap window with Phase 1.1's full `2^n` route.  Asserted non-empty
#: below; `PATTERN.md` section 1.3, "agreement on an empty overlap is not
#: agreement".  `n = 10` is in 1.1's reach but its full-route deviation run is
#: 13 s, so the structural comparison stops at 8 and `shell` carries 10.
OVERLAP_N = (4, 6, 8)
OVERLAP_T = tuple(range(1, 25))


def record(rows, **kw):
    row = dict(family='perfect_matching', notion='relative_weak',
               sector=SECTOR, q=2, n=None, T=None, value=None, route=None,
               status='[V]', tolerance=None, cost_seconds=None,
               generated_by=GENERATED_BY, code_version=CODE_VERSION)
    row.update(kw)
    rows.append(row)


def write(rows, stage):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    blob = json.loads(OUT.read_text()) if OUT.exists() else {}
    blob[stage] = rows
    OUT.write_text(json.dumps(blob, indent=1, sort_keys=True) + '\n')
    print(f'wrote {len(rows)} rows to {OUT} under stage {stage!r}')


#: The tie tolerance on the additive argmax over query weight `h`.  RELATIVE,
#: and that is not a style choice.  The TVD curve runs to `1e-36` by `T = 96`,
#: so an ABSOLUTE `top - 1e-12` declares every `h` tied from `T = 48` at
#: `n = 4` -- measured, on the first draft of this stage, which duly reported
#: "all n+1 weights attain the maximum".  That is a statement about the
#: constant, not about the family.  Same form and same value as
#: `stage_sweep`'s relative-readout tie test, deliberately: two tie counts on
#: one chain differing by their tolerance would be unreadable.
ADD_TIE_REL = 1e-10

#: The band `assert_tie_gap` REFUSES, so that no reported tie count is a
#: property of `ADD_TIE_REL`.  Above the band the runner-up is separated by
#: physics; below it the two weights agree to roundoff and the tie is real.
#: Inside it the answer would be decided by the constant.
#:
#: Measured, `q = 2`, `n = 4..80` even, `T = 1..96`, all `n+1` weights: the
#: TIGHTEST genuine separation is `6.99e-3` (`n = 80`, `T = 1`) and the
#: LARGEST genuine tie residual is `1.0e-14` (`n = 80`, the `h = 0` / `h = n`
#: pair).  The band is empty by five orders on one side and one on the other.
#: Asserted rather than remembered -- the separation at `T = 1` has been
#: closing steadily in `n` (`1.53` at `n = 8`, `1.031` at `64`, `1.007` at
#: `80`), so this is a band that a larger `n` may genuinely enter, and when it
#: does the right outcome is a refusal and not a tie count.
TIE_GAP_BAND = (1e-13, 1e-6)


def assert_tie_gap(col, hs, what, band=TIE_GAP_BAND):
    """ Refuse an argmax whose tie count `ADD_TIE_REL` decided.

    `col` is the value per weight, `hs` the weights the tie test selected.
    Two numbers have to be clear of the band: `1 - second/top` among the
    weights NOT selected (they must be genuinely below), and `1 - min/max`
    within the selected set (they must be genuinely equal).
    """
    col = np.asarray(col, float)
    top = float(col.max())
    if top <= 0.0:
        raise AssertionError(f'{what}: the additive readout is <= 0 at every '
                             f'weight; there is no argmax to report')
    inside = col[list(hs)]
    spread = 1.0 - float(inside.min())/top
    rest = [float(col[h]) for h in range(len(col)) if h not in hs]
    sep = 1.0 - max(rest)/top if rest else 1.0
    lo, hi = band
    for name, x in (('tie spread', spread), ('separation', sep)):
        if lo < x < hi:
            raise AssertionError(
                f'{what}: the additive argmax {name} is {x:.3e}, inside the '
                f'refused band {lo:.0e}..{hi:.0e}. The tie count would be a '
                f'property of ADD_TIE_REL={ADD_TIE_REL:.0e} rather than of '
                f'the family. Report the refusal; do not widen the band.')
    return spread, sep


def pair_readouts(n, q, h, depths, dp=None, reproject=True, check=True, **kw):
    """ ONE chain, TWO readouts: `(relative, tvd, drift, guards)`.

    `relative[i] = max_C |P[C]/Pi[C] - 1|` at `depths[i]` -- the weak relative
    error of row `b`, `|b| = h`, over ALL labels `a`.
    `tvd[i] = sum_C (P[C] - Pi[C])^+`, in **MASS coordinates** -- the weak
    additive readout of the SAME row.  The notion is `2 max_b tvd`
    (`prop:add`); the factor is applied by the caller, once, and this function
    never applies it.

    **The additive readout costs one extra `O(|C|)` reduction on a propagation
    that already happened.**  It is not a second route and there is nothing to
    gate it against separately: `stage_addgate` gates the number, the four
    lumping guards below gate the chain, and they are the same chain.

    WHY THE LUMPED SUM IS THE LABEL-SPACE TVD, EXACTLY -- and this step is the
    one that is not free.  The definition is
    `TVD_b = sum_a (R_b(a) - pi_b(a))^+`, a sum over `2^n` labels.  `R_b` is
    constant on each class `C`, because `Stab(b) = S_h x S_{n-h}` acts
    transitively on `C` and `R_b` is `Stab(b)`-invariant; `pi_b` is constant on
    `C` because it depends on `a` only through `|a|`.  So the SIGN of
    `R_b(a) - pi_b(a)` is constant on `C`, and

        sum_{a in C} (R_b(a) - pi_b(a))^+  =  (P[C] - Pi[C])^+

    with `P`, `Pi` the mass coordinates.  The positive part therefore commutes
    with the lumping and no term is lost or double counted.

    **That is the INVARIANCE OF THE ROW, used a second time, not the kernel's
    lumpability** -- the same second fact `lumped.py`'s docstring needs beside
    lumpability for the relative readout ("both facts are needed").  On a route
    whose propagated vector were not constant on classes,
    `sum_C (P-Pi)^+ != sum_a (R-pi)^+`, and the discrepancy would be positive,
    plausible and geometric in depth.  `stage_addgate` is what turns this
    paragraph into a measurement.

    THE COORDINATE, named in the same sentence as the quantity
    (`PATTERN.md` 0.6 item 3): `Pi @ max(u, 0)` is `sum_C Pi[C] u[C]^+` with
    `u = P/Pi - 1`, i.e. `sum_C (P[C] - Pi[C])^+`.  MASS.  The multiplicity
    `m(C)` enters exactly once, inside `lumped.reference`, and appears nowhere
    in this reduction -- so writing `sum_C m(C) (P-Pi)^+` here would count it
    twice, which is `PATTERN.md` 0.6 item 3's worked example in this file's own
    coordinate.

    NO CANCELLATION, TWICE OVER.  `PATTERN.md` section C Phase 1 asks for the
    positive part rather than `(1/2) sum |.|` so that the sum cannot cancel;
    `Pi >= 0` and `max(u, 0) >= 0`, so this is a sum of non-negative terms and
    the ratio gauge's own floor (`~eps_mach` relative, no additive floor --
    `lumped.py` GAUGE) carries straight through.  The amplification from the
    gauge to this readout is `max|u| / tvd`, reported by the stages as
    `ratio_gauge_amplification`; it is `2.5` at `n = 4` and `33` at `n = 80`,
    so the additive readout's relative floor is `~1e-14` and the curve is
    clean to `1e-36`.
    """
    drop = kw.pop('drop', None)
    L = LU.pair_layer_matrix(n, q, h, dp, drop=drop, **kw.pop('L_kw', {}))
    Pi = LU.reference(n, q, h, drop=drop, **kw.pop('pi_kw', {}))
    js, ks, mult = LU.classes(n, h, drop=drop)
    guards = LU.lumping_residuals(L, Pi, mult, n)
    start = int(np.where((js == h) & (ks == 0))[0][0])
    u, drift = LU.run(L, Pi, start, depths, reproject=reproject)
    curve = [float(np.abs(u[T]).max()) for T in depths]
    tvd = [float(Pi @ np.maximum(u[T], 0.0)) for T in depths]
    guards['drift_abs'], guards['drift_rel'] = LU.drift_residuals(
        drift, curve, depths)
    if check:
        LU.assert_no_drift(drift, curve, depths,
                           what=f'pair chain (n={n}, h={h})')
    return curve, tvd, [drift[T] for T in depths], guards


def pair_curve(n, q, h, depths, dp=None, reproject=True, check=True, **kw):
    """ `(curve, drift, guards)` for one query-row weight, from the pair chain.

    `curve[i]` is `max_C |P[C]/Pi[C] - 1|` at `depths[i]` -- the weak relative
    error of row `b`, `|b| = h`, over ALL labels `a`, not only the diagonal.
    The lumping gives the whole row for free, so this route never needs the
    diagonal collapse of `PATTERN.md` section 0.2 as a licence; it computes the
    pair max directly.

    `check=True` runs `lumped.assert_no_drift` on the PRE-projection drift.  It
    defaults on because before audit C18 this function RETURNED that number and
    all four call sites unpacked it as `_` -- the guard was computed, correct,
    documented, and had no effect on anything.  `check=False` is for
    `stage_teeth`, which wants the residual rather than the exception.
    """
    curve, _tvd, drift, guards = pair_readouts(
        n, q, h, depths, dp=dp, reproject=reproject, check=check, **kw)
    return curve, drift, guards


# ---------------------------------------------------------------------- gate
def stage_gate():
    """ The overlap gate: does the lumped route reproduce the full `2^n` one?

    Three comparisons, deliberately at three different levels, because the
    outermost one alone would let a wrong `L` and a wrong `Pi` cancel:

      1. `pi_label` (closed form, exact integers) against
         `shared.kernels.stationary` entrywise.  The reference, on its own.
      2. `pair_layer_matrix` (the `O(n^4)` DP) against a BRUTE LUMPING of the
         full `2^n` layer kernel -- literally `sum_{a' in C'} K(a, a')` for a
         representative `a`.  The lumped operator, on its own, every row weight.
      3. the weak relative error curve, lumped against `deviation.run` on the
         full space, every row weight, `T = 1..24`.  The number that ships.

    The overlap is asserted non-empty rather than assumed: an empty loop here
    would print nothing and pass.
    """
    rows = []
    if not OVERLAP_N or not OVERLAP_T:
        raise AssertionError('the overlap with Phase 1.1 is empty; agreement '
                             'on an empty overlap is not agreement')
    checked = 0
    for n in OVERLAP_N:
        t0 = time.time()
        mask = (1 << n) - 1
        for par in (0, 1):
            d = float(np.abs(LU.pi_label(n, 2, par)[
                np.bitwise_count(np.arange(1 << n, dtype=np.int64))]
                - K_.stationary(n, 2, SECTOR, par)).max())
            record(rows, n=n, notion=f'pi_label_residual_parity{par}',
                   value=d, route='closed_form_vs_shared')
            if d > 1e-15:
                raise AssertionError(f'pi_label disagrees with '
                                     f'shared.kernels.stationary by {d:.3e}')

        gs = E.layers(n)
        K = dense.layer_matrix(n, 2, SECTOR, gs)
        dp = LU.matching_dp(n, 2)
        worstL = 0.0
        for h in range(n + 1):
            b = (1 << h) - 1
            js, ks, mult = LU.classes(n, h)
            idx = {(int(j), int(k)): i for i, (j, k) in enumerate(zip(js, ks))}
            Lb = np.zeros((len(js), len(js)))
            for i, (j, k) in enumerate(zip(js, ks)):
                a = ((1 << int(j)) - 1) | (((1 << int(k)) - 1) << h)
                for ap in range(1 << n):
                    t = idx.get((bin(ap & b).count('1'),
                                 bin(ap & ~b & mask).count('1')))
                    if t is not None:
                        Lb[i, t] += K[a, ap]
            L = LU.pair_layer_matrix(n, 2, h, dp)
            worstL = max(worstL, float(np.abs(L - Lb).max()))
            LU.assert_lumping(L, LU.reference(n, 2, h), mult, n)
        record(rows, n=n, notion='layer_matrix_residual', value=worstL,
               route='dp_vs_brute_lumping')
        if worstL > 1e-13:
            raise AssertionError(f'the DP lumped layer disagrees with the '
                                 f'brute lumping at n={n} by {worstL:.3e}')

        reps = [(1 << h) - 1 for h in range(n + 1)]
        uf = D.run(n, 2, SECTOR, gs, list(OVERLAP_T), rows=reps)
        worstC = 0.0
        for h in range(n + 1):
            curve, _, _ = pair_curve(n, 2, h, OVERLAP_T, dp)
            for i, T in enumerate(OVERLAP_T):
                full = float(np.abs(uf[T][:, h]).max())
                worstC = max(worstC, abs(curve[i] - full)/max(full, 1e-300))
                checked += 1
        cost = round(time.time() - t0, 3)
        record(rows, n=n, notion='eps_r_relative_residual', value=worstC,
               route='pair_chain_vs_full_2n', cost_seconds=cost,
               tolerance=1e-12)
        print(f'n={n}: pi {0.0:.1e} | L vs brute-lump {worstL:.2e} | '
              f'eps_r rel {worstC:.2e} over {n+1} rows x {len(OVERLAP_T)} '
              f'depths  ({cost:.1f}s)')
        if worstC > 1e-12:
            raise AssertionError(f'lumped eps_r disagrees with the full 2^n '
                                 f'route at n={n} by relative {worstC:.3e}')
    record(rows, notion='overlap_points_checked', value=checked,
           route='pair_chain_vs_full_2n')
    print(f'overlap: n in {OVERLAP_N}, T in 1..{OVERLAP_T[-1]}, every row '
          f'weight -- {checked} (n, h, T) points, non-empty')
    write(rows, 'gate')


# --------------------------------------------------------------------- teeth
def stage_teeth():
    """ Corrupt the lumping on purpose; confirm the guards reject it.

    `PATTERN.md` section 0.8 rule 4 and `CONVENTIONS.md`: the same commit that
    adds a guard either demonstrates it firing or marks it unvalidated.  Three
    corruptions, chosen so that each is caught by a DIFFERENT guard and the
    third is caught by none of the cheap ones:

      C1  reference without the multiplicity            -> `sum_C Pi[C]`
      C2  per-class DENSITY transition, not mass        -> row sums of `L`
      C3  reference without the multiplicity, then
          RENORMALISED to sum to 1                      -> detailed balance
                                                           and the full gate
      C4  one orbit dropped from the class list         -> `sum_C m(C)`

    Since audit C18 the table also carries `drift_abs` / `drift_rel`, the
    PRE-projection propagated-mass sum.  It fires on ALL FOUR, C3 included, so
    the old printed conclusion ("the two cheap guards pass on it") understated
    the case: C3 is a three-guard case.  Taken AFTER the reprojection the same
    sum is `(sum_C Pi[C] - 1)(1 - <Pi,u>)` and reads `1.0000000000000000` on
    C3 at every depth -- one guard disarming another, which is why the
    placement is named here and in `lumped.assert_no_drift`.

    C3 is the one that matters.  The auditor's Class-1 note says the
    normalisation guard does not cover a ratio route, because the
    multiplicities cancel between `P[C]` and `Pi[C]`; C3 is that case built
    deliberately.  It passes guards 1--3 and is caught only by stationarity /
    detailed balance and by the overlap gate.  Its error is also reported in
    layers of depth, because "wrong by 2.3e-1 relative" and "wrong by 1.4
    layers" are different sentences to a reader deciding whether to care.
    """
    rows = []
    n, depths = 8, list(range(1, 25))
    gs = E.layers(n)
    dp = LU.matching_dp(n, 2)
    reps = [(1 << h) - 1 for h in range(n + 1)]
    uf = D.run(n, 2, SECTOR, gs, depths, rows=reps)
    truth = [max(float(np.abs(uf[T][:, h]).max()) for h in range(n + 1))
             for T in depths]
    t_reach = {lv: crossing_depth(depths, truth, lv) for lv in LEVELS}

    cases = {'C0_clean': dict(),
             'C1_pi_no_multiplicity': dict(pi_kw=dict(multiplicity=False)),
             'C2_density_transition': dict(L_kw=dict(per_class_density=True)),
             'C3_pi_no_multiplicity_renormalised':
                 dict(pi_kw=dict(multiplicity=False, renormalise=True)),
             'C4_dropped_orbit': dict(drop=(0, 2))}
    for name, kw in cases.items():
        curves, worst = [], {k: 0.0 for k in
                             ('cover', 'rowsum', 'pisum', 'stationary',
                              'balance', 'drift_abs', 'drift_rel')}
        for h in range(n + 1):
            c, _, g = pair_curve(n, 2, h, depths, dp, check=False, **kw)
            curves.append(c)
            for k in worst:
                worst[k] = max(worst[k], abs(g[k]))
        got = [max(c[i] for c in curves) for i in range(len(depths))]
        rel = max(abs(a - b)/b for a, b in zip(got, truth))
        d = crossing_depth(depths, got, 1e-2)
        dlayers = None if d is None or t_reach[1e-2] is None \
            else d - t_reach[1e-2]
        fired = [k for k, v in worst.items() if v > 1e-12]
        record(rows, n=n, notion=f'teeth_{name}', value=rel,
               route='pair_chain', tolerance=1e-12,
               generated_by=GENERATED_BY)
        rows[-1]['guards'] = {k: float(v) for k, v in worst.items()}
        rows[-1]['guards_fired'] = fired
        rows[-1]['depth_error_layers_at_1e-2'] = dlayers
        print(f'{name:36s} eps_r rel err {rel:9.3e}  '
              f'depth err {("n/a" if dlayers is None else f"{dlayers:+.4f}")} '
              f'layers  guards fired: {fired or "NONE"}')
        for k, v in worst.items():
            print(f'{"":38s}{k:12s} {v:.3e}')
    print('\nread the C3 row twice: it is wrong by a plausible amount, it '
          'under-reports\nnowhere an upper bound could see, and the two cheap '
          'REFERENCE guards pass on it -- what catches it is detailed balance '
          'and\nthe PRE-projection drift. Post-projection the same sum is an '
          'identity (C18).')
    write(rows, 'teeth')


# --------------------------------------------------------------------- shell
def stage_shell():
    """ The `O(n)` shell chain: gate it, then say what it costs.

    Two gates, and they are not the same gate:

      * against the pair chain at `h = 0`, `n = 4..40`.  This compares two
        DERIVATIONS -- a DP over matching structure against a closed-form
        matching count times a binomial -- that share only `gate_weights`.
      * against the full `2^n` route, `n = 4..10`, row `b = 0`.  This is the
        one that reaches outside the lumped world at all.

    The shell chain is the extremal row only, so on its own it is a LOWER
    BOUND on `eps_r`.  It equals `eps_r` exactly where the argmax over `h` is
    the extremal row -- which is measured, not assumed, in `sweep`.  The `n = 4`
    exception (`h = 2` wins) is the case where it is strictly below, and
    reproducing that gap by the documented `34%` is a stronger check than
    agreement would be.
    """
    rows = []
    depths = list(range(1, 41))
    worst2 = 0.0
    for n in range(4, 41, 2):
        dp = LU.matching_dp(n, 2)
        L0 = LU.pair_layer_matrix(n, 2, 0, dp)
        W = LU.shell_layer_matrix(n, 2)
        ev = list(range(0, n + 1, 2))
        d = float(np.abs(L0 - W[np.ix_(ev, ev)]).max())
        worst2 = max(worst2, d)
    record(rows, notion='shell_vs_pair_h0', value=worst2,
           route='closed_form_vs_dp', tolerance=1e-13)
    print(f'shell chain vs pair chain at h=0, n=4..40: {worst2:.3e}')
    if worst2 > 1e-13:
        raise AssertionError('the two shell derivations disagree')

    for n in (4, 6, 8, 10):
        gs = E.layers(n)
        uf = D.run(n, 2, SECTOR, gs, depths, rows=[0])
        full0 = [float(np.abs(uf[T][:, 0]).max()) for T in depths]
        W = LU.shell_layer_matrix(n, 2)
        ev = list(range(0, n + 1, 2))
        Pi = LU.shell_reference(n, 2)[ev]
        u, _ = LU.run(W[np.ix_(ev, ev)], Pi, 0, depths)
        got = [float(np.abs(u[T]).max()) for T in depths]
        rel = max(abs(a - b)/b for a, b in zip(got, full0))
        record(rows, n=n, notion='shell_vs_full_row0', value=rel,
               route='shell_chain_vs_full_2n', tolerance=1e-12)
        reps = [(1 << h) - 1 for h in range(n + 1)]
        ua = D.run(n, 2, SECTOR, gs, [16], rows=reps)
        allrows = float(np.abs(ua[16]).max())
        deficit = got[15]/allrows - 1.0
        record(rows, n=n, notion='shell_deficit_vs_max_over_h_T16',
               value=deficit, route='shell_chain')
        print(f'n={n}: shell vs full row 0: {rel:.2e} | shell/eps_r at T=16: '
              f'{1+deficit:.6f}')
        if rel > 1e-12:
            raise AssertionError(f'the shell chain misses row 0 of the full '
                                 f'route at n={n} by {rel:.3e}')
    write(rows, 'shell')


# ------------------------------------------------------------------- plateau
def stage_plateau():
    """ Floor-and-plateau for the lumped routes -- `PATTERN.md` section 1.1.

    Exact data that has not passed this is not exact data, whatever the route
    is labelled.  Three things are reported per `n`:

      * the local rate `rho(T) = eps(T+1)/eps(T)` over a late window.  Flat to
        `1e-12` means the curve is a single decaying exponential and not noise.
      * the PRE-projection drift `<Pi, u>`.  After the projection this is
        identically zero and the auditor's `sum_C P[C] = 1` guard is vacuous,
        so the drift is where that guard still has content.
      * the reprojection ABLATION: the same curve with the guard off.  Reported
        as a measurement whichever way it comes out; `PATTERN.md` warns that a
        surviving stationary component makes the plateau look BETTER, so
        "the ablation showed nothing" is a fact about the sizes reached, not a
        licence to drop the guard.
    """
    rows = []
    depths = list(range(1, 81))
    for n in (8, 16, 24, 40):
        W = LU.shell_layer_matrix(n, 2)
        ev = list(range(0, n + 1, 2))
        Pi = LU.shell_reference(n, 2)[ev]
        out = {}
        for rp in (True, False):
            u, drift = LU.run(W[np.ix_(ev, ev)], Pi, 0, depths, reproject=rp)
            out[rp] = ([float(np.abs(u[T]).max()) for T in depths], drift)
        c, drift = out[True]
        rho = [c[i+1]/c[i] for i in range(len(c) - 1)]
        w = rho[49:74]
        flat = (max(w) - min(w))/np.mean(w)
        dmax = max(abs(v) for v in drift.values())
        ab = max(abs(a - b)/b for a, b in zip(out[False][0], c))
        pratio = float(Pi.max()/Pi[Pi > 0].min())
        record(rows, n=n, notion='rho_plateau_spread_T50_74', value=flat,
               route='shell_chain')
        record(rows, n=n, notion='rho_asymptotic', value=float(np.mean(w)),
               route='shell_chain')
        record(rows, n=n, notion='max_preprojection_drift', value=dmax,
               route='shell_chain')
        record(rows, n=n, notion='reprojection_ablation_max_rel', value=ab,
               route='shell_chain')
        record(rows, n=n, notion='additive_gauge_floor_not_taken',
               value=float(np.finfo(float).eps*pratio), route='shell_chain')
        print(f'n={n:3d}: rho={np.mean(w):.9f} flat to {flat:.2e} over '
              f'T=50..74 | drift {dmax:.2e} | no-reproject differs by {ab:.2e}'
              f' | additive-gauge floor would be {np.finfo(float).eps*pratio:.1e}')
    write(rows, 'plateau')


# --------------------------------------------------------------------- sweep
#: The depths `stage_sweep` records the RELATIVE argmax metadata at, out of
#: the `T = 1..40` it propagates.
#:
#: **`1, 2, 3` are in it because the claim is FALSE at two of them**, and that
#: is exactly why one depth was not enough.  Until this pass every `argmax_h`
#: / `argmax_h_ties` / `extremal_row_share` row in this section carried
#: `T = 16` and the table row it fed said "same-sign worst row is `h = n`,
#: tied with `h = 0`" with no depth at all -- while at `T = 1` the argmax is
#: `h = n/2`, beating the `h = 0` row by `4.96x` at `n = 8` rising to
#: `115.97x` at `n = 32`, and at `T = 2` it is `h in {1, n-1}` (audit F59).
#: The values were never wrong -- `relative_weak` is the max over `h` at every
#: depth -- only the metadata claim was, and it was unfalsifiable because it
#: was recorded at one depth.
SWEEP_REPORT_T = (1, 2, 3, 4, 8, 16, 24, 32, 40)


def stage_sweep(lo=4, hi=80):
    """ The pair chain across `n`: exact `eps_r`, its argmax over `h`, ties.

    This is the step that extends the dominant-row claim past `n = 10`.  Every
    argmax carries a tie count (`PATTERN.md` section 2.1) and the curve is
    above the floor everywhere reported.  Cheapest-first and checkpointed, so a
    120 s window always yields rows.

    **THE ARGMAX IS RECORDED AT NINE DEPTHS AND ITS SET IS COUNTED OVER ALL
    FORTY**, in `addsweep`'s shape (`argmax_h_sets_seen`), because one depth
    could not falsify the claim it was supporting -- see `SWEEP_REPORT_T`.
    The extra cost is one `argmax` per column of a propagation that already
    happens.

    `lo`/`hi` let a 120 s window take a slice; the section is MERGED, not
    replaced, so two windows compose.  The whole sweep is ~185 s measured
    (`23.7 s` at `n = 80` alone, growing like `n^4.6`), so it does not fit in
    one and never did -- it was previously written as a single run that
    happened to be launched under the overnight cap.
    """
    rows = _load_section('sweep')
    deadline = cap.hard_cap(float(os.environ.get("PM_PHASE13_CAP", 120)))
    depths = list(range(1, 41))
    # Upper limit is MEMORY, not time: the DP holds every count vector at
    # level n, C(n+3,3) of them, each an array of up to (n/2+1)^2 floats.
    # Measured on the pinned interpreter: 0.66 GB at n=64, 1.15 at n=72,
    # 1.89 at n=80, growing like n^4.  Time at n=80 is 24 s, well inside the
    # cap, so quoting a time-based reach here would name the wrong constraint.
    for n in range(lo, hi + 1, 2):
        # measured anchor, not a formula: 23.7 s at n = 80, scaling n^4.6.
        pred = 23.7*(n/80.0)**4.6
        if cap.remaining(deadline) < pred + 5.0:
            print(f'stopping before n={n}: {cap.remaining(deadline):.0f}s '
                  f'left against a {pred:.0f}s estimate. Resume with '
                  f'`sweep {n} {hi}`.')
            break
        t0 = time.time()
        dp = LU.matching_dp(n, 2)
        curves = []
        for h in range(n + 1):
            c, _, _ = pair_curve(n, 2, h, depths, dp)
            curves.append(c)
        A = np.array(curves)
        eps = A.max(axis=0)
        cost = round(time.time() - t0, 3)
        rows = [r for r in rows if r['n'] != n]
        for i, T in enumerate(depths):
            record(rows, n=n, T=T, value=float(eps[i]),
                   route='pair_chain', cost_seconds=cost)

        def _arg(k):
            """ `(argmax weight set, tie count, h=0 share)` at depth index
            `k`.  Same relative tie tolerance as `ADD_TIE_REL` on the additive
            side; an ABSOLUTE one declares every weight tied once the curve
            has decayed, which is a statement about the constant. """
            col = A[:, k]
            top = col.max()
            hs = [h for h in range(n + 1) if col[h] >= top*(1 - 1e-10)]
            return hs, len(hs), float(col[0]/top)

        sets = [tuple(_arg(k)[0]) for k in range(len(depths))]
        uniq = sorted(set(sets))
        for T in SWEEP_REPORT_T:
            k = depths.index(T)
            arg_T, ties_T, share_T = _arg(k)
            record(rows, n=n, T=T, notion='argmax_h', value=arg_T,
                   route='pair_chain',
                   unit='query-row Hamming weight, RELATIVE readout')
            record(rows, n=n, T=T, notion='argmax_h_ties', value=ties_T,
                   route='pair_chain', unit='count of WEIGHTS')
            record(rows, n=n, T=T, notion='extremal_row_share',
                   value=share_T, route='pair_chain',
                   unit='ratio, the h=0 row over the max over h')
        # THE FIELD THAT MAKES THE CLAIM FALSIFIABLE (F59), `addsweep`'s
        # shape: how many distinct argmax sets occurred over T = 1..40.  `1`
        # is the claim; anything else means the argmax moves with depth and
        # a single-depth record was never entitled to state it.
        record(rows, n=n, T=None, notion='argmax_h_sets_seen',
               value=len(uniq), route='pair_chain',
               unit=f'count of distinct argmax sets over T={depths[0]}..'
                    f'{depths[-1]}')
        record(rows, n=n, T=None, notion='argmax_h_sets', value=
               [list(u) for u in uniq], route='pair_chain',
               unit='the distinct argmax weight sets themselves')
        record(rows, n=n, T=None, notion='argmax_h_first_stable_T',
               value=next((depths[k] for k in range(len(depths))
                           if all(s == sets[-1] for s in sets[k:])), None),
               route='pair_chain',
               unit='smallest T from which the argmax set no longer moves')
        arg, ties, shell_share = _arg(depths.index(16))
        line = []
        for lv in LEVELS:
            d = crossing_depth(depths, list(eps), lv)
            record(rows, n=n, notion=f'depth_to_reach_{lv:g}', value=d,
                   route='pair_chain', cost_seconds=cost)
            line.append('n/a' if d is None else f'{d:8.4f}')
        print(f'n={n:3d}  depths {" ".join(line)}  argmax@16 h={arg} '
              f'ties={ties} sets seen {len(uniq)} stable from T='
              f'{next((depths[k] for k in range(len(depths)) if all(s == sets[-1] for s in sets[k:])), None)}'
              f'  h=0 share {shell_share:.6f}  ({cost:.1f}s)')
        write(rows, 'sweep')


# ---------------------------------------------------------------------- deep
def stage_deep():
    """ The shell chain alone, to `n` the pair chain cannot reach.

    Valid as `eps_r` only where `sweep` measured the argmax to be the extremal
    row.  Outside that range it is a LOWER BOUND, and the rows say so in
    `status`/`route` rather than in a comment -- `PATTERN.md` section 0.5:
    a shared route that silently defaults a label claim is making an
    unrecorded family claim.
    """
    rows = []
    depths = list(range(1, 61))
    for n in (40, 56, 72, 96, 128, 160, 200):
        t0 = time.time()
        W = LU.shell_layer_matrix(n, 2)
        ev = list(range(0, n + 1, 2))
        Pi = LU.shell_reference(n, 2)[ev]
        u, drift = LU.run(W[np.ix_(ev, ev)], Pi, 0, depths)
        c = [float(np.abs(u[T]).max()) for T in depths]
        cost = round(time.time() - t0, 3)
        rho = [c[i+1]/c[i] for i in range(len(c) - 1)]
        w = rho[39:59]
        flat = (max(w) - min(w))/np.mean(w)
        line = []
        for lv in LEVELS:
            d = crossing_depth(depths, c, lv)
            record(rows, n=n, notion=f'depth_to_reach_{lv:g}', value=d,
                   route='shell_chain_extremal_row_only', cost_seconds=cost)
            line.append('n/a' if d is None else f'{d:8.4f}')
        record(rows, n=n, notion='rho_asymptotic', value=float(np.mean(w)),
               route='shell_chain_extremal_row_only')
        record(rows, n=n, notion='rho_plateau_spread', value=float(flat),
               route='shell_chain_extremal_row_only')
        print(f'n={n:4d}  depths {" ".join(line)}  rho={np.mean(w):.9f} '
              f'(flat {flat:.1e})  ({cost:.1f}s)')
        write(rows, 'deep')


# ------------------------------------------------- the additive-weak sweep
#: Every depth the additive argmax is SCANNED at.  The argmax and its tie count
#: are checked at all of these; only `REPORT_T` are written out, because a row
#: per `(n, T)` at 39 sizes is 4 000 records for a fact that is constant in `T`.
DEPTHS_ADD = tuple(range(1, 97))

#: The depths written to disk.  Chosen to bracket the two things a reader wants
#: to place: `T <= 12`, which is the whole range the dense `2^n` route ever
#: reached, and the tail, where the margin settles.
REPORT_T = (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96)

#: The `n` at which `h = 0` is NOT the additive-weak argmax.  Measured, not
#: assumed -- `stage_addsweep` recomputes this set and `stage_addgate` checks
#: it against the dense route.  `n = 4` is the whole of it: there the argmax is
#: the weight-2 class, all `C(4,2) = 6` of it.
ADD_ROW_EXCEPTIONS = (4,)


def _add_record(rows, **kw):
    """ `record` with the additive notion's units filled in.

    TWO unit fields, never one (`ladder.py`): `unit` is the unit of `value`
    and `eps_unit` the unit any target on the row is in.  A depth-to-reach row
    has `value` in layers and `eps` in the notion, and one field cannot say
    both -- which is the confusion that reached a reported number in this
    family on 2026-08-31.
    """
    kw.setdefault('notion', 'additive_weak')
    kw.setdefault('unit', NOTION_UNIT)
    kw.setdefault('eps_unit', NOTION_UNIT)
    record(rows, **kw)


def _add_scan(n, q, depths, dp=None, check=True, **kw):
    """ `(tvd, rel, guards)` -- the `(n+1) x len(depths)` additive table.

    `tvd[h, i]` is `sum_C (P[C]-Pi[C])^+` for the query row of weight `h` at
    `depths[i]`, MASS coordinates; `rel[h, i]` the relative readout of the same
    propagation.  The DP is built once and serves every `h`
    (`lumped.matching_dp`), so the additive readout costs one dot product per
    `(h, T)` on top of a sweep that already happens.
    """
    if dp is None:
        dp = LU.matching_dp(n, q)
    tvd = np.zeros((n + 1, len(depths)))
    rel = np.zeros((n + 1, len(depths)))
    worst = {}
    for h in range(n + 1):
        c, t, _, g = pair_readouts(n, q, h, depths, dp, check=check, **kw)
        rel[h], tvd[h] = c, t
        for k, v in g.items():
            worst[k] = max(worst.get(k, 0.0), abs(v))
    return tvd, rel, worst


def _add_argmax(col, n, tie=ADD_TIE_REL):
    """ `(hs, label_ties, margin, runner_up)` for one depth's column.

    `hs` is the set of query WEIGHTS attaining the max; `label_ties` the number
    of LABELS, `sum_{h in hs} C(n, h)`.

    **Two tie counts, and they are different numbers** -- audit F49 is this
    mistake made on the relative-strong row, where a column count was quoted as
    a label-pair count.  At `n = 4` the weight count is `1` and the label count
    is `6`; the dense route's `ties_additive_same` is the LABEL count, so that
    is the one the gate compares.  Both are recorded.
    """
    top = float(col.max())
    hs = tuple(h for h in range(n + 1) if col[h] >= top*(1.0 - tie))
    rest = [(float(col[h]), h) for h in range(n + 1) if h not in hs]
    if rest:
        v, ru = max(rest)
        margin = top/v if v > 0 else float('inf')
    else:
        ru, margin = None, float('inf')
    return hs, sum(comb(n, h) for h in hs), margin, ru


def stage_addgate():
    """ **The gate on the additive readout: does it reproduce the dense `2^n`
    route's `additive_weak`, argmax AND tie count, at `n = 4..14`?**

    This is the whole verification.  `pair_readouts` claims that the same
    propagation the relative sweep already runs also carries the additive row
    functional exactly, because the positive part commutes with the lumping
    (see its docstring).  That claim is an equality between a sum over `2^n`
    labels and a sum over `O(n^2)` classes, and this stage is where it is a
    measurement rather than a paragraph.

    THREE COMPARISONS, because the value alone would not catch a swapped
    argmax and the argmax alone would not catch a wrong value:

      value       `2 max_h tvd` against `all_notions.json:additive_weak`,
                  inside the DENSE route's own recorded floor.  That floor is
                  `row_functional_floor(n) = 2^n eps_mach` and it is in TVD
                  units, so the window on the notion is `2x` it -- the same
                  factor, in the same place, as everywhere else in this family.
      argmax      the weight of `arg_additive_same` must lie in this route's
                  tie set.  NOT equality of a bare index: the dense route
                  reports one representative label of a tied class.
      tie count   `ties_additive_same` against `sum_{h in hs} C(n, h)`, the
                  LABEL count.  This is the comparison that would fail if the
                  class multiplicities were wrong, and it is the only one of
                  the three that reads `m(C)` on both sides.

    **`n = 4` MUST come out as the exception.**  Its argmax is the weight-2
    class with `6` tied labels, where `h = 0` is not the argmax at all.  A
    route that reported `h = 0` there would be agreeing with the claim and
    disagreeing with the family; the assertion is written so that losing the
    exception is a failure, not a silent improvement.

    THE OVERLAP IS ASSERTED NON-EMPTY (`PATTERN.md` 1.3).  `q = 2` only: the
    dense route was never run at `q = 3` for this notion (audit F48), so a
    `q = 3` comparison would be agreement on an empty overlap.
    """
    rows = []
    dense_rows = []
    blob = json.loads((HERE/'reference'/'all_notions.json').read_text())
    for sec in ('sweep', 'sweep_fast'):
        dense_rows += blob.get(sec, [])
    ref = {}
    for r in dense_rows:
        if r['q'] == 2 and r['notion'] in ('additive_weak', 'arg_additive_same',
                                           'ties_additive_same'):
            ref.setdefault((r['n'], r['T']), {})[r['notion']] = r
    ns = sorted({n for n, _ in ref if n >= 4})
    depths = sorted({T for _, T in ref})
    if not ns or not depths:
        raise AssertionError(
            'no dense additive_weak rows in all_notions.json -- the gate '
            'cannot fire and must not be reported as passed')
    print(f'overlap: n={ns}, T={depths[0]}..{depths[-1]}, q=2')
    worst_abs, worst_rel, checked, excepts = 0.0, 0.0, 0, []
    for n in ns:
        t0 = time.time()
        tvd, rel, guards = _add_scan(n, 2, depths)
        cost = round(time.time() - t0, 3)
        for i, T in enumerate(depths):
            got = float(tvd[:, i].max())
            hs, labties, margin, ru = _add_argmax(tvd[:, i], n)
            assert_tie_gap(tvd[:, i], hs, f'addgate n={n} T={T}')
            d = ref.get((n, T))
            if d is None or 'additive_weak' not in d:
                continue
            want = float(d['additive_weak']['value'])
            # the dense route's floor is a TVD; the notion is 2x it, so is the
            # window.  Same factor, same place, once.
            win = NOTION_PER_TVD*float(d['additive_weak']['tolerance'])
            eps = NOTION_PER_TVD*got
            da = abs(eps - want)
            worst_abs, worst_rel = max(worst_abs, da), max(
                worst_rel, da/abs(want))
            if da > win:
                raise AssertionError(
                    f'additive_weak disagrees with the dense 2^n route at '
                    f'n={n}, T={T}: pair chain {eps!r} vs dense {want!r}, '
                    f'|d|={da:.3e} against the dense route\'s own recorded '
                    f'floor {win:.3e}. The lumped positive part is not the '
                    f'label-space one.')
            wlab = int(d['arg_additive_same']['value'])
            ww = bin(wlab).count('1')
            if ww not in hs:
                raise AssertionError(
                    f'the dense argmax label {wlab} has weight {ww}, which is '
                    f'not in the pair chain\'s tie set {hs} at n={n}, T={T}')
            wties = int(d['ties_additive_same']['value'])
            if wties != labties:
                raise AssertionError(
                    f'tie count disagrees at n={n}, T={T}: dense reports '
                    f'{wties} labels, the pair chain {labties} = sum_h C(n,h) '
                    f'over {hs}. One of the two is counting classes where the '
                    f'other counts labels, or a multiplicity is wrong.')
            if 0 not in hs:
                excepts.append(n)
            checked += 1
            _add_record(rows, n=n, T=T, value=eps, route='pair_chain',
                        tolerance=win, cost_seconds=cost,
                        dense_value=want, abs_diff=da,
                        argmax_h=list(hs), argmax_label_ties=labties,
                        dense_arg_label=wlab, dense_arg_weight=ww,
                        dense_ties=wties, margin=margin, runner_up_h=ru)
        print(f'n={n:3d}  {len(depths)} depths agree; argmax weights '
              f'{sorted(set(h for T in depths for h in _add_argmax(tvd[:, depths.index(T)], n)[0]))}'
              f'  ({cost:.2f}s)')
    excepts = sorted(set(excepts))
    if tuple(excepts) != ADD_ROW_EXCEPTIONS:
        raise AssertionError(
            f'the sizes at which h=0 is NOT the additive argmax came out as '
            f'{excepts}, against the recorded {list(ADD_ROW_EXCEPTIONS)}. '
            f'n=4 is a MEASURED exception of this family and a route that '
            f'loses it is wrong, not improved (PATTERN.md 2.2).')
    _add_record(rows, n=None, T=None, notion='addgate_points_checked',
                value=checked, route='pair_chain vs dense_2n', unit='count',
                eps_unit=None)
    _add_record(rows, n=None, T=None, notion='addgate_worst_abs_diff',
                value=worst_abs, route='pair_chain vs dense_2n')
    _add_record(rows, n=None, T=None, notion='addgate_worst_rel_diff',
                value=worst_rel, route='pair_chain vs dense_2n', unit='relative',
                eps_unit=None)
    _add_record(rows, n=None, T=None, notion='addgate_row_exceptions',
                value=list(ADD_ROW_EXCEPTIONS), route='pair_chain vs dense_2n',
                unit='n', eps_unit=None)
    print(f'\n{checked} (n,T) cells checked, worst |d| {worst_abs:.3e} '
          f'(relative {worst_rel:.3e}); h=0 is NOT the argmax at n='
          f'{excepts} -- the recorded exception, reproduced')
    write(rows, 'addgate')


def stage_addteeth():
    """ The additive readout against the four lumping corruptions.

    `stage_teeth` did this for the relative readout and the guards are shared,
    so what is new here is only the SECOND question: does the additive number
    move, and does the ARGMAX move.  Both matter and they are not the same --
    a corruption that shifts every row equally leaves the argmax alone.

    Reported per corruption: the relative error of `2 max_h tvd` against the
    clean route, and the argmax weight set.  `PATTERN.md` 0.8 rule 4: a gate
    never shown to fail is worth what no gate is worth, and `stage_addgate`
    passed first time.
    """
    rows = []
    n, depths = 8, list(range(1, 25))
    cases = {'C0_clean': dict(),
             'C1_pi_no_multiplicity': dict(pi_kw=dict(multiplicity=False)),
             'C2_density_transition': dict(L_kw=dict(per_class_density=True)),
             'C3_pi_no_multiplicity_renormalised':
                 dict(pi_kw=dict(multiplicity=False, renormalise=True)),
             'C4_dropped_orbit': dict(drop=(0, 2))}
    dp = LU.matching_dp(n, 2)
    truth = None
    for name, kw in cases.items():
        tvd, rel, guards = _add_scan(n, 2, depths, dp, check=False, **kw)
        got = [NOTION_PER_TVD*float(tvd[:, i].max()) for i in range(len(depths))]
        if truth is None:
            truth = got
        err = max(abs(a - b)/b for a, b in zip(got, truth))
        args = sorted({h for i in range(len(depths))
                       for h in _add_argmax(tvd[:, i], n)[0]})
        fired = [k for k, v in guards.items() if v > 1e-12]
        _add_record(rows, n=n, notion=f'addteeth_{name}', value=err,
                    route='pair_chain', tolerance=1e-12, unit='relative',
                    eps_unit=None)
        rows[-1]['guards'] = {k: float(v) for k, v in guards.items()}
        rows[-1]['guards_fired'] = fired
        rows[-1]['argmax_h'] = args
        rows[-1]['additive_weak_at_T12'] = got[11]
        print(f'{name:36s} additive rel err {err:9.3e}  argmax h={args}  '
              f'guards fired: {fired or "NONE"}')
    write(rows, 'addteeth')


def stage_addsweep(lo=4, hi=80):
    """ **The additive-weak dominant row, exhaustive over all `n+1` query
    weights, `n = 4..80`, `T = 1..96`, `q = 2`.**

    What this replaces.  Until now `additive_weak` / `measurable_weak` were
    computed at the extremal row `h = 0` (`ladder.py`) and the claim that that
    row attains `2 max_b TVD` was identified only where the dense `2^n` route
    reaches -- `n <= 14` -- while the curve was plotted to `n = 1024`.  This
    stage is the same all-`h` propagation `stage_sweep` already runs, read with
    the additive reduction instead of the relative one, so the search over rows
    is exhaustive wherever the pair chain reaches.

    **It is a different claim from `stage_sweep`'s and does not inherit it.**
    `PATTERN.md` section C 2.1: the additive argmax is empirically a different
    label from the relative one, and a dominant-label claim proved for
    `relative_weak` does not transfer.  They happen to coincide on this family
    -- `{0, n}` for `n >= 6`, the weight-2 class at `n = 4` -- and that
    coincidence is a measurement made here, not a licence taken from there.

    WHAT IS RECORDED, per `n`:

      `additive_weak`                   `2 max_h tvd` at each `REPORT_T`
      `additive_argmax_margin`          `d(argmax)/d(runner-up)`, per depth.
                                        An argmax without a margin does not
                                        extrapolate.
      `argmax_h` / `argmax_h_ties`      the WEIGHT set and its size
      `argmax_label_ties`               the LABEL count, `sum_h C(n,h)` --
                                        the number the dense route reports
      `argmax_h_sets_seen`              how many distinct argmax sets occurred
                                        over `T = 1..96`.  `1` is the claim;
                                        anything else means the argmax moves
                                        with depth and the row is not a row
      `complement_residual`             `max |tvd_h - tvd_{n-h}| / max tvd`
      `ratio_gauge_amplification`       `max|u| / tvd`, which is the additive
                                        readout's roundoff floor in units of
                                        `eps_mach` (`pair_readouts`)
      `rho_plateau_spread`              the `h = 0` curve's local decay rate
                                        over the last 20 depths, flat or not

    THE BINDING CONSTRAINT IS MEMORY.  `lumped.matching_dp` holds every count
    vector at level `n`: measured 0.66 GB at `n = 64`, 1.15 at 72, 1.89 at 80,
    growing like `n^4.7`.  Time at `n = 80` is 24 s.  `budget.predict_bytes`
    refuses by size before allocating, because the wall-clock cap structurally
    cannot -- one huge allocation is one bytecode.

    Checkpointed and cheapest-first: `write` after every `n`, and the loop
    stops at a size boundary when the cap is close rather than being killed
    mid-write.  `lo`/`hi` let a 120 s window take a slice; the section is
    MERGED, not replaced, so two windows compose.
    """
    rows = _load_section('addsweep')
    # The PROJECT cap is 120 s; `shared.budget.CAP_SECONDS` is still carrying
    # the temporary overnight 600 s (`CONVENTIONS.md`).  This stage installs
    # its own, smaller, deadline rather than inheriting the larger one --
    # `hard_cap` permits only downward.
    deadline = cap.hard_cap(float(os.environ.get("PM_PHASE13_CAP", 120)))
    for n in range(lo, hi + 1, 2):
        # measured anchors, not a formula: 1.89 GB and 24.4 s at n = 80,
        # scaling n^4.7 / n^4.6 (both fit the 64/72/80 triple to 1%).
        cap.predict_bytes(f'matching_dp level-n table, n={n}',
                          int(1.89*2**30*(n/80.0)**4.7), ns=n)
        pred = 24.4*(n/80.0)**4.6
        if cap.remaining(deadline) < pred + 5.0:
            print(f'stopping before n={n}: {cap.remaining(deadline):.0f}s '
                  f'left against a {pred:.0f}s estimate. Resume with '
                  f'`addsweep {n} {hi}`.')
            break
        tok = cap.predict(f'additive all-h sweep, n={n}', pred, ns=n)
        t0 = time.time()
        tvd, rel, guards = _add_scan(n, 2, DEPTHS_ADD)
        cost = round(time.time() - t0, 3)
        sets, margins, spreads, seps = [], {}, 0.0, 1.0
        for i, T in enumerate(DEPTHS_ADD):
            hs, labties, margin, ru = _add_argmax(tvd[:, i], n)
            sp, se = assert_tie_gap(tvd[:, i], hs, f'addsweep n={n} T={T}')
            spreads, seps = max(spreads, sp), min(seps, se)
            sets.append(hs)
            margins[T] = (margin, ru)
        uniq = sorted(set(sets))
        hs = uniq[0]
        labties = sum(comb(n, h) for h in hs)
        comp = float(np.abs(tvd - tvd[::-1]).max()/tvd.max())
        # THE AMPLIFICATION IS A PROPERTY OF THE REPORTED MAX, not of the
        # worst individual entry.  `max_h tvd` is a sum of non-negative terms
        # `Pi[C] u[C]^+` with `sum_C Pi[C] = 1`, so its absolute roundoff is
        # bounded by `eps_mach * max_h max_C |u|` -- hence the ratio that
        # matters is column-wise, `max_h rel / max_h tvd`.  Taken ENTRYWISE it
        # is `5e10` at n=64 and reads as a route about to lose its digits;
        # what that number is measuring is a row whose own TVD is tiny and
        # which is nowhere near the max.  First draft recorded the entrywise
        # one; it is a floor for a quantity nobody reports.
        col_amp = [float(rel[:, i].max()/tvd[:, i].max())
                   for i in range(len(DEPTHS_ADD))]
        amp = max(col_amp)
        c0 = tvd[0]
        rho = c0[1:]/np.maximum(c0[:-1], 1e-300)
        w = rho[-20:]
        eps = [NOTION_PER_TVD*float(tvd[:, i].max())
               for i in range(len(DEPTHS_ADD))]
        # The FLOOR, as headroom rather than as a threshold: how many times
        # above its own roundoff bound each reported value sits.  Worst at
        # T = 1, where the deepest classes are furthest from stationarity and
        # `max|u|` is largest, and it is `T = 1` that sets this number at
        # every n -- so quoting a single headroom without its depth would
        # quote the tail's and hide the head's.
        head = [eps[i]/(NOTION_PER_TVD*np.finfo(float).eps
                        * float(rel[:, i].max()))
                for i in range(len(DEPTHS_ADD))]
        hmin = int(np.argmin(head))
        rows = [r for r in rows if r['n'] != n]
        for T in REPORT_T:
            i = DEPTHS_ADD.index(T)
            _add_record(rows, n=n, T=T, value=eps[i], route='pair_chain',
                        cost_seconds=cost,
                        tolerance=NOTION_PER_TVD*np.finfo(float).eps
                        * float(rel[:, i].max()),
                        headroom=eps[i]/(NOTION_PER_TVD*np.finfo(float).eps
                                         * float(rel[:, i].max())))
            _add_record(rows, n=n, T=T, notion='additive_argmax_margin',
                        value=margins[T][0], route='pair_chain',
                        unit='ratio d(argmax)/d(runner-up), TVD', eps_unit=None,
                        runner_up_h=margins[T][1], argmax_h=list(
                            _add_argmax(tvd[:, i], n)[0]))
        for name, val, unit in (
                ('argmax_h', list(hs), 'query-row Hamming weight'),
                ('argmax_h_ties', len(hs), 'count of WEIGHTS'),
                ('argmax_label_ties', labties, 'count of LABELS, sum_h C(n,h)'),
                ('argmax_h_sets_seen', len(uniq), 'count over T=1..96'),
                ('complement_residual', comp, 'relative'),
                ('ratio_gauge_amplification', amp,
                 'max_h max|u| / max_h tvd, worst depth'),
                ('tie_spread_max', spreads, 'relative'),
                ('separation_min', seps, 'relative'),
                ('rho_asymptotic', float(np.mean(w)), 'per layer'),
                ('rho_plateau_spread',
                 float((w.max() - w.min())/np.mean(w)), 'relative'),
                ('headroom_min', float(head[hmin]),
                 'value / (2 eps_mach max_h max|u|), worst depth'),
                ('headroom_min_T', DEPTHS_ADD[hmin], 'depth'),
                ('label_claim_holds', int(0 in hs), 'bool: h=0 attains it')):
            _add_record(rows, n=n, T=None, notion=name, value=val,
                        route='pair_chain', unit=unit, eps_unit=None,
                        cost_seconds=cost)
        for lv in LEVELS:
            d = crossing_depth(list(DEPTHS_ADD), eps, lv)
            _add_record(rows, n=n, notion=f'depth_to_reach_{lv:g}', value=d,
                        route='pair_chain', unit=LAYERS_UNIT, eps=lv,
                        eps_unit=NOTION_UNIT, cost_seconds=cost)
        cap.check(tok)
        print(f'n={n:3d}  argmax h={list(hs)} (sets seen {len(uniq)}) '
              f'weights {len(hs)} labels {labties}  margin '
              f'{min(m for m, _ in margins.values()):.4f}..'
              f'{max(m for m, _ in margins.values() if m < np.inf):.4f}  '
              f'comp {comp:.1e} headroom {head[hmin]:.1e}@T={DEPTHS_ADD[hmin]}'
              f'  ({cost:.1f}s)')
        write(rows, 'addsweep')


def _load_section(stage):
    blob = json.loads(OUT.read_text()) if OUT.exists() else {}
    return list(blob.get(stage, []))


STAGES = {'gate': stage_gate, 'teeth': stage_teeth, 'shell': stage_shell,
          'plateau': stage_plateau, 'sweep': stage_sweep, 'deep': stage_deep,
          'addgate': stage_addgate, 'addteeth': stage_addteeth,
          'addsweep': stage_addsweep}

if __name__ == '__main__':
    if len(sys.argv) < 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: phase13.py <{"|".join(STAGES)}> [lo hi]')
    args = [int(a) for a in sys.argv[2:]]
    # The 120s cap, enforced by the machine (`cap.py`).  There is no
    # `timeout` binary on this machine, so the shell wrapper the rule
    # implies does not exist and the cap has to be installed in-process.
    # `addsweep` installs its own (smaller) cap and polls the deadline, so
    # it is not wrapped here: a second `hard_cap` would restart the clock.
    if sys.argv[1] != 'addsweep':
        cap.hard_cap()
    STAGES[sys.argv[1]](*args)
