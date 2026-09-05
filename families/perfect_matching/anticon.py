#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`anticoncentration` for `perfect_matching`: Phase 1, the ablation ladder, and
the semi-empirical formula.

    python -m families.perfect_matching.anticon gate
    python -m families.perfect_matching.anticon curve
    python -m families.perfect_matching.anticon regime
    python -m families.perfect_matching.anticon ladder

`PATTERN.md` section B: **the relative-error playbook with the label step
deleted.**  The query label is all-zeros by definition, so 2.1, 2.2 and 2.3
are gone -- there is no argmax to measure and no dominant-label claim to
record.  What is left is 2.4 (the rank), 2.5 (the amplitude, which under `A6`
and `A7` is `u_1(0)^2` and nothing more), 2.6 (the eigenvalue), and 2.7-2.9.

    anticoncentration(T)  =  K^T(0, 0) / pi_0(0)  -  1,   same-sign sector

THE ROUTE IS ALREADY BUILT AND THAT IS THE POINT.  In the shell chain
(`lumped.shell_layer_matrix`) the state is the Hamming-weight class of `a` for
the query row `b = 0`, and the class `k = 0` is the single label `a = 0`, with
multiplicity `C(n,0) = 1`.  So `u[0] = P[0]/Pi[0] - 1` in the ratio gauge is
*exactly* this notion, with no multiplicity in it anywhere -- the one place in
this family where a lumped route reads a single label rather than a class.  The
notion therefore inherits the shell chain's reach for free, which is why
`ORDERING.md` puts it first: it reaches further than `relative_weak` because it
never needs the whole row.

**THIS IS A LOWER BOUND ON `relative_weak`, NEVER AN UPPER ONE.**
`|R_0(0)/pi_0(0) - 1| <= eps_r` unconditionally -- anticoncentration is one of
the `4^n` pairs the relative error maximises over -- and **the size of that gap
IS the dominant-label question**.  Do not transport `relative_weak`'s formula
onto this notion on the strength of the measured equality; the equality is the
argmax coinciding inside a regime, which `stage_regime` below measures.

WHAT LICENSES *EVALUATING* IT is `A5` and `A3` and nothing else -- not `A1`,
not `A1''`, not `A2`.  What licenses the *scheme* below is `A2` (so the depth
curve is a power), `A6` + `A7` (so the amplitude is `u_1(0)^2`) and `A1''` (so
the truncation is a lower bound and section 0.4's free check applies).  All
five hold for this family; they are listed apart because this is the notion
where the two lists differ most, and a reader carrying this file to
`brickwork/*` at even depth can compute the number and cannot approximate it.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np

from shared import kernels as K_
from shared import notions as NO

from . import cap
from . import lumped as LU
from . import recursion, rows as RW
from .phase1 import crossing_depth

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'anticoncentration.json'
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/anticon.py'


def record(rows, **kw):
    row = dict(family='perfect_matching', notion='anticoncentration',
               sector='same', q=2, n=None, T=None, value=None, route=None,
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


def shell_curve(n, q, depths):
    """ `{T: anticoncentration(T)}` from the shell chain, ratio gauge.

    The deviation is carried and reprojected every step (`PATTERN.md` section
    0.6 item 6); `lumped.run` does both, and the pre-projection drift it
    returns is the guard.  The state space is restricted to the even-parity
    weights, which is `A7`: `b = 0` has `|b| = 0`, so its Haar reference is the
    EVEN block's stationary measure and the odd block is a different chain with
    a different reference.
    """
    from math import comb
    W = LU.shell_layer_matrix(n, q)
    Pi = LU.shell_reference(n, q)
    keep = Pi > 0
    L = W[np.ix_(keep, keep)]
    P = Pi[keep]
    # `mult[C] = C(n, k)` on the even weights, and it is the multiplicity that
    # `assert_lumping`'s cover check wants -- NOT ones.  The class this notion
    # reads, `k = 0`, is the one class whose multiplicity is 1, which is
    # exactly why the notion is a single label and needs no multiplicity in
    # its readout; every other class does, and the guard is what says so.
    mult = np.array([comb(n, k) for k in range(0, n + 1, 2)], dtype=float)
    LU.assert_lumping(L, P, mult, n, what='shell chain')
    u, drift = LU.run(L, P, 0, depths)
    return {T: float(u[T][0]) for T in depths}, drift


def rate_and_amplitude(n, q, target=1e-13, window=4, Tcap=200):
    """ `(lambda_1, A, plateau_drift, Tmax)` from the exact curve.

    2.5's amplitude WITHOUT reading an eigenvector, and after measurement that
    is the RIGHT way round here rather than a convenience -- see
    `amplitude_from_eigenvector`, which is the gate and not the production
    route.  `PATTERN.md` section 0.3 warns that an `L2`-accurate eigenvector
    does not pin a pointwise amplitude at a label in the tail of `pi`, and
    `k = 0` is the extreme tail; the plateau is a property of the curve and has
    no eigenvector in it.

    **`Tmax` IS CHOSEN, NOT FIXED, AND THAT IS THE WHOLE ACCURACY QUESTION.**
    The plateau still carries the second mode, decaying like
    `(lambda_2/lambda_1)^T`, so the amplitude wants `T` as large as possible --
    and the ratio gauge's roundoff floor is `~20 eps_mach`, INDEPENDENT of `n`
    (`docs/working_notes.md`, Phase 1.3), so "as large as possible" means running the
    curve down to `target` and stopping. A fixed `Tmax = 40` leaves a `4e-7`
    residual at `n = 16` and is wasteful at `n = 512`. The returned
    `plateau_drift` is the amplitude's error bar and must be quoted with it.

    FLOOR AND PLATEAU, BOTH, always (section 0.6 item 6). `target` is the floor
    half; `plateau_drift` is the plateau half. A *too-clean* plateau is a
    symptom rather than a reassurance -- the reprojection is on in
    `lumped.run`, and its pre-projection drift is the guard that says so.
    """
    lam = 1.0/(1.0 + 1.0)                       # provisional, replaced below
    Tmax = 40
    for _ in range(3):
        depths = list(range(1, Tmax + 1))
        c, _ = shell_curve(n, q, depths)
        v = np.array([c[T] for T in depths])
        ok = np.flatnonzero(v > target)
        if ok.size < window + 2:
            Tmax = max(window + 3, int(ok.size))
            depths = list(range(1, Tmax + 1))
            v = v[:Tmax]
            break
        top = int(ok[-1]) + 1                   # last depth above the target
        if top == Tmax and Tmax < Tcap:
            Tmax = min(Tcap, 2*Tmax)
            continue
        Tmax = top
        v = v[:Tmax]
        break
    lam = v[-1]/v[-2]
    A = v[-1]/lam**Tmax
    A0 = v[-1 - window]/lam**(Tmax - window)
    return lam, A, abs(A/A0 - 1.0), Tmax


def amplitude_from_eigenvector(n, q):
    """ `(lambda_1, u_1(0)^2)` from a dense symmetric solve on the shell chain.

    2.5's identity in its literal form, and it is here ONLY as a gate on the
    plateau route, at `n <= 14`.  Two reasons it is not the production route:

      * `PATTERN.md` section 0.3 -- an `L2`-accurate eigenvector does not pin a
        POINTWISE amplitude at a label in the tail of `pi`, and `k = 0` is the
        extreme tail (`Pi[0] ~ 2 (3/4)^n`);
      * `PATTERN.md` section 0.6 item 4 -- this symmetrises, and the shell
        chain's measured gauge ceiling is `N ~ 200`, past which a dense solve
        returns plausible noise in exactly these tails rather than erroring.

    So the gate runs where the eigenvector is trustworthy and the plateau
    carries the large-`n` numbers. `u_1(0)^2 = v_1(0)^2 / Pi[0]` with `v_1` the
    unit-norm eigenvector of `D^{1/2} L D^{-1/2}`, which is the L2(Pi)
    normalisation `anticoncentration(T) = sum_{i>=1} u_i(0)^2 lambda_i^T`
    wants.
    """
    from math import comb
    W = LU.shell_layer_matrix(n, q)
    Pi = LU.shell_reference(n, q)
    keep = Pi > 0
    L = W[np.ix_(keep, keep)]
    P = Pi[keep]
    mult = np.array([comb(n, k) for k in range(0, n + 1, 2)], dtype=float)
    LU.assert_lumping(L, P, mult, n, what='shell chain')
    s = np.sqrt(P)
    S = s[:, None]*L/s[None, :]
    resid = float(np.abs(S - S.T).max())
    if resid > 1e-12:
        raise AssertionError(
            f'the gauged shell chain is not self-adjoint ({resid:.3e}); the '
            f'measure and the chain do not match.')
    w, V = np.linalg.eigh(0.5*(S + S.T))
    order = np.argsort(-np.abs(w))
    w, V = w[order], V[:, order]
    if abs(w[0] - 1.0) > 1e-10:
        raise AssertionError(f'the top eigenvalue is {w[0]!r}, not 1')
    return float(abs(w[1])), float(V[0, 1]**2/P[0])


# --------------------------------------------------------------- the stages
def stage_gate(sizes=(4, 6, 8, 10, 12, 14), depths=(1, 2, 4, 8, 12), q=2):
    """ The shell chain's `k = 0` entry IS this notion: gate it on the overlap.

    Against `shared.notions.anticoncentration` on the full `2^n` kernel, which
    shares with the shell chain only `gate_weights` -- not the layer, not the
    lumping, not the reference.  Non-empty overlap asserted by construction
    (the sizes are the full route's whole reach).

    Also gates 2.5's identity `A = u_1(0)^2` against the plateau amplitude at
    the sizes where an eigenvector is trustworthy, so the cheaper plateau route
    used at large `n` is not resting on itself.
    """
    out = []
    for n in sizes:
        c, _ = shell_curve(n, q, depths)
        L = recursion.layer_matrix_recursive(n, q, 'same')
        reps = RW.representative_rows(n)
        H = RW.haar_block(n, q, 'same', reps)
        blocks = RW.propagate(L, reps, depths)
        worst = 0.0
        for T in depths:
            full = NO.anticoncentration(blocks[T][0:1], H[0:1])
            worst = max(worst, abs(full - c[T])/max(1.0, abs(full)))
            record(out, n=n, T=T, value=c[T], route='shell_chain',
                   tolerance=abs(full - c[T]))
        # 2.5's identity, checked rather than assumed: A = u_1(0)^2.
        lam_p, A_p, drift_p, _ = rate_and_amplitude(n, q)
        lam_v, A_v = amplitude_from_eigenvector(n, q)
        dl = abs(lam_p - lam_v)/lam_v
        da = abs(A_p - A_v)/A_v
        print(f'n={n:2d}: shell chain vs the full 2^n route, worst relative '
              f'over T={list(depths)}: {worst:.2e} | plateau vs eigenvector: '
              f'lambda_1 {dl:.1e}, A = u_1(0)^2 {da:.1e} (drift {drift_p:.1e})')
        record(out, n=n, notion='amplitude_plateau_vs_eigenvector',
               value=da, route='shell_chain plateau vs eigh')
        record(out, n=n, notion='lambda_plateau_vs_eigenvector',
               value=dl, route='shell_chain plateau vs eigh')
        if worst > 64*NO.row_functional_floor(n):
            raise AssertionError(
                f'the shell chain\'s k=0 entry is not this notion at n={n}: '
                f'{worst:.3e}. The two share only `gate_weights`, so a '
                f'disagreement is the lumping or the reference, not roundoff.')
        # THE TOLERANCE IS THE MEASURED PLATEAU DRIFT, not a constant. The
        # plateau still carries the second mode; the eigenvector does not. So
        # the two agree only to the drift, and a fixed tolerance here would
        # either pass vacuously or fail on a correct pair -- it did the second
        # at n=14 with a 1e-8 constant, on a 3.8e-7 drift.
        if max(dl, da) > max(20*drift_p, 1e-12):
            raise AssertionError(
                f'the plateau amplitude and u_1(0)^2 disagree at n={n} by '
                f'{da:.3e}, against a plateau drift of {drift_p:.3e}. 2.5 says '
                f'they are the same object under A6+A7; a disagreement well '
                f'above the drift means the rank is not 1 or the reference is '
                f'wrong.')
    write(out, 'gate')


def stage_curve(q=2):
    """ Phase 1: the exact curve, its rate and its amplitude, as far as the
    route goes.

    **The shell chain's reach is `n = 1024`, and it is a REPRESENTATION wall,
    not a time one.**  `shell_reference` builds `C(n, k)` as a Python int and
    converts to float; `C(1280, 640)` exceeds `float64`'s range and raises
    `OverflowError`.  Recorded as measured, because the previous entry for this
    route said "n = 200 tested, no wall hit" and a reach quoted without the
    resource that binds it is how this family's wall moved twice already.
    """
    out, sizes = [], (8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512,
                      768, 1024)
    tok = cap.predict('anticoncentration rate + amplitude, n<=1024', 45.0)
    print(f'{"n":>5} {"lambda_1":>14} {"A":>16} {"A/n":>10} '
          f'{"drift":>14} {"Tmax":>4}  slope')
    prev = None
    for n in sizes:
        t0 = time.time()
        lam, A, drift, Tmax = rate_and_amplitude(n, q)
        slope = '' if prev is None else f'{(A - prev[1])/(n - prev[0]):.7f}'
        print(f'{n:5d} {lam:14.10f} {A:16.6f} {A/n:10.6f} {drift:14.1e} '
              f'{Tmax:5d}  {slope}')
        for name, v in (('lambda_1', lam), ('amplitude', A),
                        ('plateau_drift', drift)):
            record(out, n=n, notion=f'anticoncentration_{name}', value=v,
                   route='shell_chain', cost_seconds=round(time.time() - t0, 3),
                   tolerance=None if name != 'amplitude' else drift)
        if drift > 1e-5:
            raise AssertionError(
                f'the amplitude plateau at n={n} has not settled: it moves '
                f'{drift:.2e} over the last {4} layers, so the second mode is '
                f'still in it and the number is not an amplitude.')
        prev = (n, A)
    cap.check(tok)
    write(out, 'curve')


def stage_regime(q=2):
    """ **Settle the regime.**  `PATTERN.md` section B records it in two
    unreconciled currencies and says the argmax table is what settles it.

    The two currencies:
      * a DEPTH condition -- the argmax is all-zeros only for `T >= 3`;
      * a SIZE-AND-GATE-COUNT condition -- all-zeros takes over for `n >= 7`
        and at least 2 gates per site, with no general pattern below that.
    One PM layer applies exactly one gate per site, so "2 gates per site" is
    `T >= 2` in this family's currency and the two conditions are `T >= 3` and
    `T >= 2`.  Section B says to quote the conjunction meanwhile.

    What is measured here is `T*(n)`, the first depth at which the exact
    anticoncentration equals the exact `relative_weak` -- i.e. at which the
    all-zeros diagonal entry attains the pair max.  Both sides are exact and
    both come from routes gated in this family: the full `2^n` route at
    `n <= 14`, and the pair chain (max over every query-row weight and every
    label class) at larger `n`.
    """
    out = []
    print(f'{"n":>4} {"T*":>4}   anticoncentration vs relative_weak, by depth')
    for n in (4, 6, 8, 10, 12, 14):
        depths = list(range(1, 13))
        L = {s: recursion.layer_matrix_recursive(n, q, s)
             for s in K_.SECTORS}
        reps = RW.representative_rows(n)
        H = {s: RW.haar_block(n, q, s, reps) for s in K_.SECTORS}
        blk = {s: RW.propagate(L[s], reps, depths) for s in K_.SECTORS}
        star, marks = None, []
        for T in depths:
            v = RW.notions_from_rows({s: blk[s][T] for s in K_.SECTORS}, H,
                                     reps, n, q, sector_collapse_licensed=True)
            a, r = v['anticoncentration'], v['relative_weak']
            eq = abs(a - r) <= 1e-12*max(1.0, abs(r))
            marks.append('=' if eq else '.')
            if eq and star is None:
                star = T
            elif not eq:
                star = None
            record(out, n=n, T=T, notion='anticoncentration_over_relative_weak',
                   value=a/r, route='dense_2n_recursive + sn_rows')
        # T* is the first depth from which equality holds for EVERY depth
        # above it, not merely the first depth at which it holds.  A single
        # coincidence low down is not a regime boundary.
        run = [i for i in range(len(depths))
               if all(m == '=' for m in marks[i:])]
        star = depths[run[0]] if run else None
        print(f'{n:4d} {str(star):>4}   ' + ''.join(marks))
        record(out, n=n, notion='anticoncentration_handover_depth',
               value=star, route='dense_2n_recursive + sn_rows')
    print()
    print(f'{"n":>4} {"T*":>4}   pair chain (every query-row weight)')
    from . import phase13
    for n in (16, 24, 32, 48, 64):
        depths = list(range(1, 17))
        dp = LU.matching_dp(n, q)
        rel = np.zeros(len(depths))
        for h in range(n + 1):
            cur, _, _ = phase13.pair_curve(n, q, h, depths, dp=dp)
            rel = np.maximum(rel, np.array(cur))
        anti, _ = shell_curve(n, q, depths)
        marks = ['=' if abs(anti[T] - rel[i]) <= 1e-10*max(1.0, rel[i])
                 else '.' for i, T in enumerate(depths)]
        run = [i for i in range(len(depths))
               if all(m == '=' for m in marks[i:])]
        star = depths[run[0]] if run else None
        print(f'{n:4d} {str(star):>4}   ' + ''.join(marks))
        record(out, n=n, notion='anticoncentration_handover_depth',
               value=star, route='pair_chain vs shell_chain')
    write(out, 'regime')


#: The fitted amplitude, `q = 2`: `A(n) = c n + d`.  Least squares on
#: `stage_curve`'s exact amplitudes over `n = 128..1024`.  TWO constants, both
#: fitted, introduced LAST -- rule 2, ablate before fitting; `stage_ladder`
#: turns the two approximations on one at a time before this appears.
#:
#: THE BOX, and nothing is validated outside it: `q = 2`, `n = 64..1024`,
#: `eps` in `[1e-3, 1e-1]`. Relative error of the amplitude itself: `<= 3.9e-4`
#: for `n >= 128`, `3.6e-3` at `n = 64`, and it breaks down below that --
#: `2.4e-2` at `n = 32` and `4.7e-2` at `n = 16`, so the two-constant form is
#: NOT adequate at small `n` and must not be quoted there. Stability of the
#: constants (2.9, checked rather than assumed): refitting on `n >= 256`
#: instead of `n >= 128` moves `c` by `6.1e-5` relative and `d` by `0.10`.
#:
#: **The linear-in-`n` form is measured, not derived, and its `q`-law is
#: OPEN.** `c` is `2.159`, `5.156`, `14.29` at `q = 2, 3, 5`, so `c/q^2` is
#: `0.540, 0.573, 0.575` -- not a constant, and no closed form has been found.
#: Escalated to the Theorist rather than fitted around.
AMP_FIT_Q2 = (2.159056, -4.0911)


def lam_star(n, q):
    """ The semi-empirical eigenvalue, `2/(q^2+1) + 1/(N-1)`.

    The `1/(N-1)` variant, not `1/N`: measured on this family's own shell chain
    the two give ratios `1.000384` and `1.00098` at `n = 64` against the exact
    `lambda_1`, and the `1/(N-1)` form's error improves like `N^-2`, which is
    the conjecture's own stated error bar.  `PATTERN.md` 2.6 names this
    near-tie as a standing hazard; the choice is recorded with the evidence
    rather than inherited (`docs/working_notes.md`, 2026-08-29).
    """
    return 2.0/(q*q + 1.0) + 1.0/(n - 1.0)


def stage_ladder(q=2, epss=(1e-1, 1e-2, 1e-3)):
    """ 2.8's ablation, then 2.9's fit -- **in that order, which is the rule.**

    Four rungs, each turning on exactly one approximation, measured in LAYERS
    of depth-to-reach, which is the deliverable's own currency:

      E0  exact                          the shell-chain curve
      E1  rank-1 truncation              A exact (plateau), lambda_1 exact
      E2  + semi-empirical eigenvalue    A exact, lambda = lam_star(n, q)
      E3  + fitted amplitude             A = c n + d, lambda = lam_star

    E1's sign is a free correctness proof and not a diagnostic (section 0.4):
    anticoncentration is a quadratic readout, so a truncation **cannot exceed
    the exact answer at any depth**.  An E1 curve above E0 would be a bug in
    the applier direction, the reference row or the sign convention -- not a
    residual to be fitted.  Asserted below.
    """
    out = []
    c, d = AMP_FIT_Q2
    sizes = (16, 32, 64, 128, 256, 512, 1024)
    tok = cap.predict('anticoncentration ablation ladder', 45.0)
    # ONE curve per `n`, not one per (n, eps).  The shell chain at n=1024 costs
    # ~13 s to build, so rebuilding it inside the eps loop is 3x the work and
    # took this stage over the cap -- measured, at the last cell.
    tab = {}
    for n in sizes:
        lam, A, drift, _ = rate_and_amplitude(n, q)
        cur, _ = shell_curve(n, q, list(range(1, 61)))
        v = np.array([cur[T] for T in range(1, 61)])
        tab[n] = (lam, A, v)
    print('depth-to-reach, in layers; residual is the rung minus E0')
    for eps in epss:
        print(f'\neps = {eps:g}')
        print(f'{"n":>5} {"E0 exact":>10} {"E1 rank1":>10} {"E2 lam*":>10} '
              f'{"E3 fitted":>10} | {"E1-E0":>8} {"E2-E0":>8} {"E3-E0":>8}')
        for n in sizes:
            lam, A, v = tab[n]
            # E0: linear interpolation in log(eps) between bracketing depths,
            # the same convention `phase13` uses, so the numbers compose.
            i = int(np.argmax(v < eps))
            t0 = i + (np.log(v[i - 1]) - np.log(eps))/(np.log(v[i - 1])
                                                       - np.log(v[i]))
            t1 = np.log(A/eps)/np.log(1.0/lam)
            t2 = np.log(A/eps)/np.log(1.0/lam_star(n, q))
            t3 = np.log((c*n + d)/eps)/np.log(1.0/lam_star(n, q))
            print(f'{n:5d} {t0:10.4f} {t1:10.4f} {t2:10.4f} {t3:10.4f} | '
                  f'{t1 - t0:8.4f} {t2 - t0:8.4f} {t3 - t0:8.4f}')
            for name, val in (('E0_exact', t0), ('E1_rank1', t1),
                              ('E2_lam_star', t2), ('E3_fitted', t3)):
                record(out, n=n, notion=f'depth_to_reach_{name}', value=val,
                       route='shell_chain', tolerance=eps,
                       status='[V]' if name == 'E0_exact' else '[F]')
            # SECTION 0.4'S SIGN RULE, AND IT INVERTS IN DEPTH CURRENCY.
            # `anticoncentration(T) = sum_{i>=1} u_i(0)^2 lambda_i^T` has
            # non-negative coefficients unconditionally (they are squares) and
            # non-negative eigenvalues under A1'', so a rank-1 truncation is
            # <= exact AT EVERY DEPTH. A curve that is everywhere lower
            # crosses `eps` EARLIER, so the depth-to-reach comes in SHORT, not
            # long: the correct direction is `t1 <= t0`.
            #
            # I wrote this check the other way round first and it fired on
            # correct output at n=16 (7.7191 against 7.7706), which is the
            # cheapest possible demonstration that the rule has to be
            # re-derived in whatever currency you are quoting -- "the estimate
            # cannot exceed the truth" and "the estimate cannot exceed the
            # truth's depth" are opposite inequalities. Under-reporting the
            # depth is also the dangerous direction: it manufactures a design
            # certificate.
            if t1 > t0 + 1e-6:
                raise AssertionError(
                    f'the rank-1 estimate exceeds exact at n={n}, eps={eps}: '
                    f'E1 needs {t1:.4f} layers against exact {t0:.4f}, i.e. '
                    f'the estimated ERROR curve sits above the exact one. On a '
                    f'quadratic readout that is a type error, not a residual '
                    f'-- look at the applier direction, the reference row and '
                    f'the sign convention.')
    cap.check(tok)
    write(out, 'ladder')


#: The 43 sizes the depth-to-reach figure is drawn on.  Split in two on
#: purpose: `DEPTH_SIZES_LARGE` is this route's own, and the small half is
#: read out of `phase13.json:sweep` at run time so that the anticoncentration
#: series and the `relative_weak` series it is overlaid on are on **the same
#: grid by construction**, not by two lists that were once typed to match.
#: `sec:rv-ac`'s figure makes an agreement claim size by size, and a claim of
#: that shape is only checkable where both series have a point.
DEPTH_SIZES_LARGE = (128, 256, 512, 1024)


def depth_sizes():
    """ The 43 sizes: the `relative_weak` sizes of `phase13.json:sweep`
    (`n = 4..80` even, 39 of them) plus `DEPTH_SIZES_LARGE`.

    Reads the sweep rather than restating it, and RAISES if the file is
    missing.  A fallback list here would let the two series silently drift
    onto different grids, which is the one failure this function exists to
    make impossible.
    """
    p = HERE/'reference'/'phase13.json'
    rows = json.loads(p.read_text())['sweep']
    small = sorted({r['n'] for r in rows
                    if r['notion'] == 'relative_weak' and r['T'] is not None})
    if len(small) != 39:
        raise AssertionError(
            f'phase13.json:sweep carries {len(small)} relative_weak sizes, '
            f'not the 39 the figure is drawn on: {small}. The grid moved; '
            f'fix the figure caption before regenerating this stage.')
    return sorted(set(small) | set(DEPTH_SIZES_LARGE))


def stage_depth(q=2, epss=(1e-2, 1e-4), Tmax=60):
    """ **Depth-to-reach `eps`, exact, on all 43 sizes** -- the data behind
    `theory_revised.tex` `sec:rv-ac`'s figure.

    Not a new quantity: it is `stage_ladder`'s `E0 exact` rung, on 43 sizes
    instead of 7 and at `eps = 1e-4` as well as `1e-2`.  It is a separate
    stage rather than a widening of `ladder` because `ladder` is an ABLATION
    -- four rungs at three targets, whose content is the increments between
    rungs -- and this is one rung on a different grid.  Merging them would put
    36 sizes' worth of `[F]` rungs into the file that nobody asked for, or
    else leave a ragged table.  `CONVENTIONS.md` section 7: append.

    THE CROSSING IS `phase1.crossing_depth`, the same function `ladder.py` and
    `stage_ladder` use, so the numbers compose with everything already
    recorded rather than merely agreeing with them.

    THE GATE is the 7-size overlap with `anticoncentration.json:ladder`'s
    `depth_to_reach_E0_exact` at `eps = 1e-2`, asserted here.  See
    `docs/working_notes.md` (2026-08-31) for what it found: 6 of 7 reproduce
    BITWISE and `n = 64` is one ULP away, because `lumped.py` changed after
    those records were written.  The assertion is therefore at `1e-9` layers,
    with the bitwise count printed -- a bitwise assert would be a gate that
    fails on a `7e-16` relative drift in a number recorded to `0.1`.
    """
    sizes = depth_sizes()
    depths = list(range(1, Tmax + 1))
    stored = {}
    for r in json.loads(OUT.read_text())['ladder']:
        if r['notion'] == 'depth_to_reach_E0_exact':
            stored.setdefault(r['tolerance'], {})[r['n']] = r['value']
    tok = cap.predict(f'anticoncentration depth-to-reach, {len(sizes)} sizes',
                      50.0, ns=sizes[-1])
    out, tab, bitwise, worst = [], {}, 0, 0.0
    print(f'{"n":>5} ' + ' '.join(f'{f"eps={e:g}":>14}' for e in epss)
          + f' {"vs ladder":>12}')
    for n in sizes:
        t0 = time.time()
        cur, drift = shell_curve(n, q, depths)
        cost = round(time.time() - t0, 3)
        # `lumped.run`'s PRE-projection drift is the auditor's
        # `sum_C P[C] = 1` guard, and it is only informative before the
        # reprojection (after it, it is identically zero).  Recorded as the
        # worst over the depths, beside the value it belongs to.
        worst_drift = max(abs(x) for x in drift.values())
        v = [cur[T] for T in depths]
        d = {}
        for eps in epss:
            t = crossing_depth(depths, v, eps)
            if t is None:
                raise AssertionError(
                    f'anticoncentration at n={n} never reaches eps={eps:g} '
                    f'within T={Tmax}: the curve ends at {v[-1]:.3e}. Raise '
                    f'Tmax rather than recording a refusal here -- this notion '
                    f'has no floor in the way `relative_strong` does.')
            d[eps] = t
            record(out, n=n, notion='anticoncentration', value=t, eps=eps,
                   route='shell_chain', tolerance=eps, cost_seconds=cost,
                   readout='depth_to_reach_exact', Tmax=Tmax,
                   pre_projection_drift=worst_drift)
        tab[n] = d
        ref = stored.get(0.01, {}).get(n)
        mark = ''
        if ref is not None:
            gap = abs(d[1e-2] - ref)
            worst = max(worst, gap)
            bitwise += (d[1e-2] == ref)
            mark = 'bitwise' if d[1e-2] == ref else f'{gap:12.2e}'
        print(f'{n:5d} ' + ' '.join(f'{d[e]:14.10f}' for e in epss)
              + f' {mark:>12}')
    # THE GATE.  Named for what it verifies: the 43-size sweep and the 7-size
    # ablation are the SAME curve read at the same target, so on the overlap
    # they must be the same number.  A disagreement above roundoff would mean
    # the two stages are not reading one object -- and that is exactly the
    # kind of defect a figure drawn from one and captioned from the other
    # would carry invisibly.
    over = sorted(set(stored.get(0.01, {})) & set(sizes))
    if not over:
        raise AssertionError('no overlap with the recorded ladder; the gate '
                             'cannot fire and must not be reported as passed')
    print(f'\ngate: {len(over)} overlapping sizes with '
          f'anticoncentration.json:ladder at eps=1e-2 -- {bitwise} bitwise '
          f'identical, worst gap {worst:.2e} layers')
    if worst > 1e-9:
        raise AssertionError(
            f'the 43-size sweep disagrees with the recorded 7-size ablation '
            f'by {worst:.2e} layers at eps=1e-2. They are the same curve at '
            f'the same target, so this is a change in the route, not a '
            f'tolerance question -- diagnose before writing.')
    cap.check(tok)
    write(out, 'depth')


STAGES = {'gate': stage_gate, 'curve': stage_curve,
          'regime': stage_regime, 'ladder': stage_ladder,
          'depth': stage_depth}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: anticon.py <{"|".join(STAGES)}>')
    cap.hard_cap()
    STAGES[sys.argv[1]]()
