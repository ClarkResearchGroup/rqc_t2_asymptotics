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
import sys
import time
from pathlib import Path

import numpy as np

from shared import kernels as K_

from . import cap
from . import dense, deviation as D, ensemble as E, lumped as LU
from .phase1 import crossing_depth

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'phase13.json'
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
    drop = kw.pop('drop', None)
    L = LU.pair_layer_matrix(n, q, h, dp, drop=drop, **kw.pop('L_kw', {}))
    Pi = LU.reference(n, q, h, drop=drop, **kw.pop('pi_kw', {}))
    js, ks, mult = LU.classes(n, h, drop=drop)
    guards = LU.lumping_residuals(L, Pi, mult, n)
    start = int(np.where((js == h) & (ks == 0))[0][0])
    u, drift = LU.run(L, Pi, start, depths, reproject=reproject)
    curve = [float(np.abs(u[T]).max()) for T in depths]
    guards['drift_abs'], guards['drift_rel'] = LU.drift_residuals(
        drift, curve, depths)
    if check:
        LU.assert_no_drift(drift, curve, depths,
                           what=f'pair chain (n={n}, h={h})')
    return curve, [drift[T] for T in depths], guards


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
def stage_sweep():
    """ The pair chain across `n`: exact `eps_r`, its argmax over `h`, ties.

    This is the step that extends the dominant-row claim past `n = 10`.  Every
    argmax carries a tie count (`PATTERN.md` section 2.1) and the curve is
    above the floor everywhere reported.  Cheapest-first and checkpointed, so a
    120 s window always yields rows.
    """
    rows = []
    depths = list(range(1, 41))
    # Upper limit is MEMORY, not time: the DP holds every count vector at
    # level n, C(n+3,3) of them, each an array of up to (n/2+1)^2 floats.
    # Measured on the pinned interpreter: 0.66 GB at n=64, 1.15 at n=72,
    # 1.89 at n=80, growing like n^4.  Time at n=80 is 24 s, well inside the
    # cap, so quoting a time-based reach here would name the wrong constraint.
    for n in range(4, 81, 2):
        t0 = time.time()
        dp = LU.matching_dp(n, 2)
        curves = []
        for h in range(n + 1):
            c, _, _ = pair_curve(n, 2, h, depths, dp)
            curves.append(c)
        A = np.array(curves)
        eps = A.max(axis=0)
        cost = round(time.time() - t0, 3)
        for i, T in enumerate(depths):
            record(rows, n=n, T=T, value=float(eps[i]),
                   route='pair_chain', cost_seconds=cost)
        best = A[:, 15]
        ties = int(np.sum(best >= best.max()*(1 - 1e-10)))
        arg = [h for h in range(n + 1) if best[h] >= best.max()*(1 - 1e-10)]
        record(rows, n=n, T=16, notion='argmax_h', value=arg,
               route='pair_chain')
        record(rows, n=n, T=16, notion='argmax_h_ties', value=ties,
               route='pair_chain')
        shell_share = best[0]/best.max()
        record(rows, n=n, T=16, notion='extremal_row_share', value=
               float(shell_share), route='pair_chain')
        line = []
        for lv in LEVELS:
            d = crossing_depth(depths, list(eps), lv)
            record(rows, n=n, notion=f'depth_to_reach_{lv:g}', value=d,
                   route='pair_chain', cost_seconds=cost)
            line.append('n/a' if d is None else f'{d:8.4f}')
        print(f'n={n:3d}  depths {" ".join(line)}  argmax h={arg} ties={ties}'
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


STAGES = {'gate': stage_gate, 'teeth': stage_teeth, 'shell': stage_shell,
          'plateau': stage_plateau, 'sweep': stage_sweep, 'deep': stage_deep}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: phase13.py <{"|".join(STAGES)}>')
    # The 120s cap, enforced by the machine (`cap.py`).  There is no
    # `timeout` binary on this machine, so the shell wrapper the rule
    # implies does not exist and the cap has to be installed in-process.
    cap.hard_cap()
    STAGES[sys.argv[1]]()
