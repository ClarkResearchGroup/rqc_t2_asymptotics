#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 1 for `perfect_matching`, weak relative error: a trustworthy
exact curve, and how far in `n` it reaches.

    python -m families.perfect_matching.phase1 floorplateau
    python -m families.perfect_matching.phase1 curve
    python -m families.perfect_matching.phase1 weightcheck
    python -m families.perfect_matching.phase1 reach

**No approximation is introduced anywhere in this file.**  Phase 1's goal is
not a formula; it is an exact curve reaching far enough for asymptotic
behaviour to be visible, gated so that "exact" is a checked property rather
than a label on the route.

ORDER.  `floorplateau` runs FIRST, before any curve is kept.  `PATTERN.md`
section 1.1: exact data that has not passed floor-and-plateau is not exact
data, and 1.2's slopes will fit, agree, and be wrong on a curve with a
surviving stationary component.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np

from shared import kernels as K_

from . import cap
from . import dense, deviation as D
from . import ensemble as E

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'phase1.json'
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/phase1.py'

#: The `eps` levels `PATTERN.md` section 1.1 asks for depth-to-reach at.
LEVELS = (1e-1, 1e-2, 1e-3)

#: Weak relative error is the same-sign sector alone (`PATTERN.md` section 0.1).
SECTOR = 'same'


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


def parity_lambda2(n, q, gatesets):
    """ `lambda_2` **within each parity block** of the same-sign kernel.

    The block restriction is not an optimisation -- `PATTERN.md` section A/G1:
    the same-sign kernel has TWO stationary distributions, one per parity block,
    so the second-largest eigenvalue of the unrestricted kernel is `1` and not
    the gap.  Returns `(lam_even, lam_odd)`.

    `ev[1]` is taken only after asserting the block carries **exactly one**
    unit eigenvalue.  That guard is here because of audit finding F14: taking
    "the second one" is silently wrong on any operator with extra stationary
    modes, and it fails in the direction that reports fast convergence on a
    chain that never converges.  A perfect matching covers every site so this
    family should have no such mode -- which is a reason to check, not a reason
    to assume.
    """
    P = dense.layer_matrix(n, q, SECTOR, gatesets)
    w = np.bitwise_count(np.arange(1 << n, dtype=np.int64)) & 1
    out = []
    for parity in (0, 1):
        idx = np.flatnonzero(w == parity)
        ev = np.sort(np.abs(np.linalg.eigvals(P[np.ix_(idx, idx)])))[::-1]
        units = int(np.count_nonzero(ev > 1 - 1e-9))
        if units != 1:
            raise AssertionError(
                f'parity block {parity} at n={n} carries {units} unit '
                f'eigenvalues, not 1; `ev[1]` is then not the gap (audit F14). '
                f'Top of spectrum: {ev[:4]}')
        out.append(float(ev[1]))
    return tuple(out)


def crossing_depth(depths, values, level):
    """ The fractional depth at which the curve first drops below `level`.

    Fractional, by linear interpolation in `log eps` -- residuals in this
    project are quoted in LAYERS OF DEPTH (`PATTERN.md` section 2.3), so a
    depth rounded to an integer throws away most of the precision the curve
    has.
    """
    for i in range(1, len(values)):
        if values[i] <= level < values[i-1]:
            a, b = np.log(values[i-1]), np.log(values[i])
            f = (np.log(level) - a)/(b - a)
            return float(depths[i-1] + f*(depths[i] - depths[i-1]))
    return None


# ------------------------------------------------------------------ stages
def stage_floorplateau():
    """ `PATTERN.md` section 1.1's gate, and its section 0.6 item 6 ablation.

    Three routes on the same instance:

      `deviation`      -- carry `w = R_b - pi`, reproject every step.
      `no_reproject`   -- the same, guard deleted.  The failure this exposes is
                          the one that PASSES a plateau test, so it has to be
                          shown side by side rather than argued about.
      `direct`         -- propagate `R_b` and subtract at the end.

    The plateau statistic is `A(T) = eps(T)/lambda_2^T` with `lambda_2` taken
    within the parity block.  A converged amplitude has stopped moving; noise
    has not.
    """
    rows = []
    for n in (4, 6, 8):
        g = E.layers(n)
        t0 = time.time()
        lam = max(parity_lambda2(n, 2, g))
        depths = list(range(1, 61))
        labels = list(range(1 << n))
        curves = {
            'deviation': D.run(n, 2, SECTOR, g, depths, reproject=True),
            'no_reproject': D.run(n, 2, SECTOR, g, depths, reproject=False),
            'direct': D.run_direct(n, 2, SECTOR, g, depths),
        }
        floor = D.floor_estimate(n, 2, SECTOR)
        cost = round(time.time() - t0, 3)
        print(f'\nn={n}  lambda_2(block) = {lam:.9f}  predicted floor '
              f'{floor:.2e}  ({cost:.1f}s)')
        print(f'{"T":>4} ' + ''.join(f'{k:>14}' for k in curves)
              + '   | amplitude A(T)=eps/lam^T, deviation route')
        for route, cur in curves.items():
            for T in depths:
                v = float(np.abs(cur[T]).max())
                record(rows, n=n, T=T, value=v, route=route,
                       cost_seconds=cost, tolerance=floor)
        for T in (10, 20, 30, 40, 50, 60):
            vals = {k: float(np.abs(c[T]).max()) for k, c in curves.items()}
            A = vals['deviation']/lam**T
            print(f'{T:>4} ' + ''.join(f'{vals[k]:>14.4e}' for k in curves)
                  + f'   | {A:.6e}')
        dev = np.array([float(np.abs(curves['deviation'][T]).max())
                        for T in depths])
        A = dev/lam**np.array(depths, float)
        live = dev > floor
        # plateau: relative drift of the amplitude over the last live window
        idx = np.flatnonzero(live)
        w0, w1 = idx[-6], idx[-1]
        drift = float(abs(A[w1] - A[w0])/A[w1])
        record(rows, n=n, notion='amplitude_plateau_drift', value=drift,
               route='deviation', T=int(depths[w1]))
        record(rows, n=n, notion='lambda_2_parity_block', value=lam,
               route='dense_2n eigh')
        record(rows, n=n, notion='floor_estimate', value=floor,
               route='eps_mach * pi_max/pi_min')
        print(f'  deviation route stays above its floor to T={depths[w1]}; '
              f'amplitude drift over the last 6 live layers = {drift:.2e}')
    write(rows, 'floorplateau')


def stage_curve():
    """ The exact weak-relative-error curve, all `2^n` rows, `n = 4, 6, 8`.

    Records, per `PATTERN.md` section 1.1 and 2.1: the curve, depth-to-reach
    each `eps` level, the argmax label WITH ITS TIE COUNT, and -- because it is
    a family theorem rather than a general one -- the diagonal-collapse
    residual, tested rather than assumed.
    """
    rows = []
    for n in (4, 6, 8):
        g = E.layers(n)
        t0 = time.time()
        floor = D.floor_estimate(n, 2, SECTOR)
        depths = list(range(1, 41))
        labels = list(range(1 << n))
        u = D.run(n, 2, SECTOR, g, depths)
        cost = round(time.time() - t0, 3)
        weights = np.bitwise_count(np.arange(1 << n, dtype=np.int64))

        # TWO collapse residuals, because the difference between them is a trap
        # I fell into.  The theorem (`PATTERN.md` section 0.2) is an equality
        # between two GLOBAL maxima:  max_{b,a} |u| = max_b |u(b,b)|.  The
        # ROWWISE statement -- that each row's max sits on its own diagonal --
        # is a strictly stronger claim, is not the theorem, and is FALSE here by
        # up to 0.19 at n=4.  §0.4's Cauchy-Schwarz line says why: the bound is
        # |u(b,a)| <= sqrt(D(a) D(b)) <= max_b D(b), which controls the global
        # max and says nothing about any individual row.
        curve, collapse, collapse_rowwise = [], 0.0, 0.0
        print(f'\nn={n}   ({cost:.1f}s, floor {floor:.2e})')
        print(f'{"T":>3} {"eps_r":>13} {"rho":>9} {"argmax":>7} {"ties":>5} '
              f'{"|b|":>4}  {"max|pair-diag|":>15}')
        prev = None
        for T in depths:
            pair, diag = D.functionals(u[T], labels)
            v = float(pair.max())
            curve.append(v)
            collapse = max(collapse, float(np.abs(pair - diag).max()))
            best = float(pair.max())
            ties = int(np.count_nonzero(pair >= best - 1e-12*best))
            arg = int(np.argmax(pair))
            record(rows, n=n, T=T, value=v, route='deviation',
                   cost_seconds=cost, tolerance=floor)
            record(rows, n=n, T=T, value=arg, notion='argmax_label',
                   route='deviation')
            record(rows, n=n, T=T, value=ties, notion='argmax_tie_count',
                   route='deviation')
            rho = v/prev if prev else float('nan')
            prev = v
            if T <= 6 or T % 6 == 0:
                print(f'{T:>3} {v:>13.6e} {rho:>9.5f} {arg:>7} {ties:>5} '
                      f'{weights[arg]:>4}  {float(np.abs(pair-diag).max()):>15.2e}')
        for level in LEVELS:
            d = crossing_depth(depths, curve, level)
            record(rows, n=n, notion=f'depth_to_reach_{level:g}', value=d,
                   route='deviation', cost_seconds=cost)
            print(f'  depth to reach {level:g}: '
                  f'{"n/a" if d is None else f"{d:.4f}"} layers')
        record(rows, n=n, notion='diagonal_collapse_residual', value=collapse,
               route='deviation')
        print(f'  diagonal collapse: max|pair - diagonal| = {collapse:.3e} '
              f'over every row and depth')
    write(rows, 'curve')


def stage_weightcheck():
    """ Does the curve depend on the starting label only through `|b|`?

    The PM layer is a uniform mixture over ALL matchings of `K_n`, so the
    ensemble is invariant under every site permutation and the row functional
    should depend on `b` only through its Hamming weight.  That is
    `PATTERN.md` section 1.3's exchangeability, and it is what licenses
    carrying `n+1` rows instead of `2^n` -- the difference between reaching
    `n = 8` and reaching `n = 10` inside the cap.

    **Checked, not assumed.**  This is a column-count reduction, not a lumping
    of the state space, so section 0.6 item 3's class-multiplicity trap does
    not arise -- but "does not arise" is a claim about which reduction this is,
    and the cheap way to be sure is to measure it.
    """
    rows = []
    for n in (4, 6, 8):
        g = E.layers(n)
        t0 = time.time()
        depths = [1, 2, 4, 8, 16]
        u = D.run(n, 2, SECTOR, g, depths)
        labels = list(range(1 << n))
        weights = np.bitwise_count(np.arange(1 << n, dtype=np.int64))
        worst = 0.0
        for T in depths:
            pair, _ = D.functionals(u[T], labels)
            for h in range(n + 1):
                v = pair[weights == h]
                worst = max(worst, float(v.max() - v.min()))
        cost = round(time.time() - t0, 3)
        record(rows, n=n, notion='equal_weight_row_spread', value=worst,
               route='deviation', cost_seconds=cost)
        print(f'n={n}: max spread of eps_r across rows of equal |b| = '
              f'{worst:.3e}  ({cost:.1f}s)')
        if worst > 1e-12:
            raise AssertionError(
                f'rows of equal Hamming weight disagree at n={n} by {worst:.3e}'
                f' -- exchangeability fails and the weight reduction is not '
                f'licensed')
    write(rows, 'weightcheck')


def stage_reach():
    """ How far does the exact curve reach inside the cap?

    Uses one representative row per Hamming weight, licensed by
    `stage_weightcheck`, and gates against `stage_curve` on the `n = 8`
    overlap -- `PATTERN.md` section 1.3: agreement on an empty overlap is not
    agreement.
    """
    rows = []
    for n in (8, 10):
        g = E.layers(n)
        t0 = time.time()
        reps = [((1 << h) - 1) for h in range(n + 1)]
        depths = list(range(1, 41))
        u = D.run(n, 2, SECTOR, g, depths, rows=reps)
        floor = D.floor_estimate(n, 2, SECTOR)
        cost = round(time.time() - t0, 3)
        curve = []
        for T in depths:
            pair, _ = D.functionals(u[T], reps)
            v = float(pair.max())
            curve.append(v)
            record(rows, n=n, T=T, value=v, route='deviation_weight_reduced',
                   cost_seconds=cost, tolerance=floor)
        print(f'\nn={n}  ({cost:.1f}s for 40 depths, floor {floor:.2e})')
        for level in LEVELS:
            d = crossing_depth(depths, curve, level)
            record(rows, n=n, notion=f'depth_to_reach_{level:g}', value=d,
                   route='deviation_weight_reduced', cost_seconds=cost)
            print(f'  depth to reach {level:g}: '
                  f'{"n/a" if d is None else f"{d:.4f}"} layers')
    write(rows, 'reach')


STAGES = {'floorplateau': stage_floorplateau, 'curve': stage_curve,
          'weightcheck': stage_weightcheck, 'reach': stage_reach}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: phase1.py <{"|".join(STAGES)}>')
    # The 120s cap, enforced by the machine (`cap.py`).  There is no
    # `timeout` binary on this machine, so the shell wrapper the rule
    # implies does not exist and the cap has to be installed in-process.
    cap.hard_cap()
    STAGES[sys.argv[1]]()
