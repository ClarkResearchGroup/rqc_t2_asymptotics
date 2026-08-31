#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
All nine convergence notions for `perfect_matching`, exactly, at small `n`.

    python -m families.perfect_matching.all_notions sweep

BREADTH BEFORE DEPTH, and deliberately UNOPTIMISED.  `phase1.py` and
`phase13.py` drive ONE notion (weak relative error) as far in `n` as this
family will go; this file does the opposite -- every notion, both sectors,
depth-resolved, on the dense `2^n` route with no reduction of any kind.  The
point is to find out which notions are worth optimising before any of them is
optimised.  If a notion dies at `n = 6`, that is recorded as a result rather
than worked around.

WHAT IT COSTS AND WHAT IS FREE.  Every number here comes from the same object:
the depth-`T` label kernel in both sectors.  Once those exist, eight of the
nine notions are `O(4^n)` reductions on them and are free relative to building
them; `spectral_gap_*` is the exception and needs an eigensolve of the ONE-
PERIOD kernel, which is a different object and is priced separately below.  So
the honest cost model is per-KERNEL, not per-notion, and `sweep` reports it
that way -- `cost_kernels`, `cost_notions`, `cost_gap`.

THE LICENCE, and why it is an argument.  The four STRONG notions collapse the
sixteen orientation words onto two sectors, which needs `A1` (transposition
invariance) as well as `A4`.  `A1` is TRUE here because PM's layers are i.i.d.
across depth, so the reversed layer word is equal in distribution to the
forward one; it is measured FALSE at even brickwork depth.  It is therefore
declared per call (`sector_collapse_licensed`), with no default, and the
`False` path is exercised below so the withheld-notions branch is not dead
code -- a licence gate that has only ever run on its `True` branch has not been
shown to withhold anything.

READOUTS DIFFER, and the numbers must not be compared across them without
saying so (`PATTERN.md` section 0.8 rule 1).  `anticoncentration` and
`relative_*` are ratio readouts; `additive_*` and `measurable_*` are `l1`
readouts on the same rows; `spectral_gap_*` has no readout at all and is a
property of the one-period operator.  A depth-to-reach taken on one says
nothing about another.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse.linalg as SLA

from shared import kernels as K_
from shared import budget
from shared import notions as NO

from . import cap
from . import dense, ensemble as E
from . import recursion, rows as RW, spectral as SPEC

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'all_notions.json'
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/all_notions.py'

#: `A1` holds for this family: PM layers are i.i.d. across depth, so the
#: reversed word is equal in distribution to the forward one (`README.md`).
A1_LICENSED = True

DEPTHS = tuple(range(1, 13))
SIZES = (2, 4, 6, 8)


def _dfact(k):
    """ `k!!` for odd `k`; the number of perfect matchings of `K_(k+1)`. """
    out = 1
    for i in range(k, 0, -2):
        out *= i
    return out


def write(blob):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    old.update(blob)
    OUT.write_text(json.dumps(old, indent=1, sort_keys=True,
                              default=float) + '\n')


def stage_sweep(sizes=SIZES, depths=DEPTHS, q=2):
    """ The exact depth-resolved table: nine notions, both sectors, per `n`.

    Cheapest-first and written to disk after every `n`, so a 120 s window
    always yields rows (`CONVENTIONS.md` section 4).  The reach is whatever
    finished, and the first `n` that does not finish is recorded as the reach
    boundary rather than silently absent.
    """
    rows, reach = [], {}
    for n in sizes:
        gs = E.layers(n)
        # Predict BEFORE running (`PATTERN.md` Phase 0), and compare after.
        # The cost model is the one the reach table is built on: one layer is
        # a mixture over (n-1)!! matchings, each n/2 simultaneous edge
        # applications on a 2^n x 2^n array, times depths times sectors.  It
        # is the (n-1)!! that binds, not 2^n, and it is why one size step is
        # 145x rather than 2x -- the exact shape of growth where an off-by-one
        # in `sizes` turns a 30 s job into an hour.
        # `C` is calibrated on the n=8 measurement, not fitted.
        C = 1.7e-9
        pred = C*_dfact(n - 1)*(n//2)*(4.0**n)*len(depths)*len(K_.SECTORS)
        tok = cap.predict(f'all nine notions, n={n}', max(pred, 0.01), ns=n)
        t0 = time.time()
        Ks = {s: dense.kernel_at_depths(n, q, s, gs, depths)
              for s in K_.SECTORS}
        P = {s: dense.layer_matrix(n, q, s, gs) for s in K_.SECTORS}
        t1 = time.time()
        # THE GAP IS HOISTED, and `cost_gap` is now every eigensolve performed
        # for this `n` rather than 1/13 of them (SF2).  `notions_at_depth`
        # recomputes `subdominant_modulus(P[s])` on every call it is given
        # `period_kernels` for, which inside a depth loop is 26 dense
        # nonsymmetric eigensolves per `n` where 2 are needed -- profiled at
        # 3.145 s of 3.476 s (90%) at n=10.  The gap is a property of ONE
        # PERIOD and does not depend on T, which is exactly why
        # `period_kernels` is a separate argument in the first place; passing
        # it per depth is the convenience that costs the run.  Do not re-add
        # it.  The recorded `cost_gap` naming 1/13 of its own cost is the same
        # class of defect as the reach that said n=40 and meant n=72: a cost
        # record naming the wrong resource.
        gaps = {s: NO.subdominant_modulus(P[s]) for s in K_.SECTORS}
        gapv = RW.gap_notions(gaps, A1_LICENSED)
        t2 = time.time()
        per_depth = {}
        for T in depths:
            v = NO.notions_at_depth({s: Ks[s][T] for s in K_.SECTORS}, n, q,
                                    sector_collapse_licensed=A1_LICENSED)
            v.update(gapv)
            per_depth[T] = v
        t3 = time.time()

        # the withheld branch, run once per n so it is not dead code
        wv = NO.notions_at_depth({s: Ks[s][depths[0]] for s in K_.SECTORS},
                                 n, q, sector_collapse_licensed=False)
        wv.update(RW.gap_notions(gaps, False))
        withheld = sorted(set(NO.NOTIONS) - set(wv))

        budget = cap.check(tok)
        cost = dict(cost_kernels=round(t1 - t0, 3),
                    cost_gap=round(t2 - t1, 3),
                    cost_notions=round(t3 - t2, 3))
        reach[n] = dict(cost, n=n, depths=len(depths),
                        withheld_without_A1=withheld, budget=budget)
        for T in depths:
            v = per_depth[T]
            for name in NO.NOTIONS:
                if name not in v:
                    continue
                rows.append(dict(
                    family='perfect_matching', notion=name, sector=(
                        'same' if name.endswith('weak')
                        or name == 'anticoncentration' else 'both'),
                    q=q, n=n, T=T, value=v[name], route='dense_2n',
                    status='[V]', tolerance=v['floor'],
                    cost_seconds=cost['cost_kernels'],
                    generated_by=GENERATED_BY, code_version=CODE_VERSION))
            # `pi_at_arg_*` and the column argmax travel WITH the labels, not
            # separately: `PATTERN.md` 0.6 item 6 asks for the attainment in
            # the reference measure beside every reported max, and a label
            # recorded without it cannot be placed later without re-running.
            for k in ('arg_relative_same', 'ties_relative_same',
                      'arg_relative_col_same', 'ties_relative_col_same',
                      'pi_at_arg_relative_same', 'pi_at_arg_additive_same',
                      'arg_additive_same', 'ties_additive_same',
                      'arg_relative_mixed', 'ties_relative_mixed',
                      'arg_relative_col_mixed', 'ties_relative_col_mixed',
                      'pi_at_arg_relative_mixed', 'pi_at_arg_additive_mixed',
                      'arg_additive_mixed', 'ties_additive_mixed',
                      'strong_sector_additive', 'strong_sector_relative'):
                if k in v:
                    rows.append(dict(
                        family='perfect_matching', notion=k, sector='both',
                        q=q, n=n, T=T, value=v[k], route='dense_2n',
                        status='[V]', tolerance=None, cost_seconds=None,
                        generated_by=GENERATED_BY, code_version=CODE_VERSION))
        write({'sweep': rows, 'reach': reach})

        print(f'\nn={n}  kernels {cost["cost_kernels"]:6.2f}s | gap '
              f'{cost["cost_gap"]:5.2f}s | nine notions x {len(depths)} '
              f'depths {cost["cost_notions"]:5.2f}s | floor '
              f'{per_depth[depths[0]]["floor"]:.1e}')
        print(f'  lambda_2 (one period): same {gaps["same"]:.9f}  '
              f'mixed {gaps["mixed"]:.9f}')
        print(f'  withheld if A1 were false: {withheld}')
        hdr = ('    T ' + ' '.join(f'{x:>11}' for x in
               ('anticonc', 'rel_weak', 'rel_strong', 'add_weak',
                'add_strong', 'meas_weak', 'meas_strong')))
        print(hdr)
        for T in depths:
            v = per_depth[T]
            print(f'  {T:3d} ' + ' '.join(
                f'{v[k]:11.4e}' for k in
                ('anticoncentration', 'relative_weak', 'relative_strong',
                 'additive_weak', 'additive_strong', 'measurable_weak',
                 'measurable_strong')))
        w = per_depth[depths[-1]]
        print(f'  at T={depths[-1]}: strong sector wins -- additive '
              f'{w.get("strong_sector_additive")}, relative '
              f'{w.get("strong_sector_relative")}; '
              f'arg/ties rel same {w["arg_relative_same"]}/'
              f'{w["ties_relative_same"]}, mixed {w["arg_relative_mixed"]}/'
              f'{w["ties_relative_mixed"]}')
    print(f'\nwrote {len(rows)} rows to {OUT}')


# --------------------------------------------------------- SF2/SF3/SF4 stages
def _reach_row(**kw):
    row = dict(family='perfect_matching', q=2, n=None, sector=None,
               notion=None, T=None, value=None, route=None, status='[V]',
               tolerance=None, cost_seconds=None, generated_by=GENERATED_BY,
               code_version=CODE_VERSION)
    row.update(kw)
    return row


def stage_gap_gate(sizes=(4, 6, 8, 10), q=2):
    """ SF3's gate: the reversible-gauge gap against the dense `dgeev` one.

    Both routes run on the SAME kernel, so this tests the eigensolver and the
    class decomposition and nothing else -- which is the point.  The overlap is
    where `np.linalg.eigvals` still fits in the cap.
    """
    out = []
    for n in sizes:
        for sector in K_.SECTORS:
            K = recursion.layer_matrix_recursive(n, q, sector)
            t0 = time.time()
            fast, detail = SPEC.subdominant_modulus_reversible(
                K, n, q, sector, detail=True)
            t1 = time.time()
            slow = NO.subdominant_modulus(K)
            t2 = time.time()
            d = abs(fast - slow)
            out.append(_reach_row(
                n=n, sector=sector, notion='subdominant_modulus_reversible',
                value=fast, route='reversible gauge + ARPACK',
                cost_seconds=round(t1 - t0, 4), tolerance=d))
            out.append(_reach_row(
                n=n, sector=sector, notion='subdominant_modulus',
                value=slow, route='dense eigvals (dgeev)',
                cost_seconds=round(t2 - t1, 4), tolerance=d))
            print(f'n={n:2d} {sector:5s}: {fast:.12f} vs {slow:.12f}  '
                  f'|d|={d:.2e}  {t2 - t1:7.3f}s -> {t1 - t0:6.3f}s '
                  f'({(t2 - t1)/max(t1 - t0, 1e-9):6.1f}x)')
            for c in detail:
                print(f'      {c["cls"]:14s} size {c["size"]:6d}  '
                      f'lam {c["lam"]!s:20s} self-adj {c["resid"]:.1e}  '
                      f'unit modes {c["unit_modes"]}  {c["route"]}')
            if d > 1e-10:
                raise AssertionError(
                    f'the two gap routes disagree at n={n} {sector}: '
                    f'{d:.3e}. They ran on the same kernel, so this is the '
                    f'class decomposition or the gauge, not the physics.')
    write({'gap_gate': out})


def stage_gap_gate_n12(q=2):
    """ The `n = 12` half of SF3's gate, in its own script.

    SF7: `dgeev` at `N = 4096` is ONE LAPACK CALL of 26.9 s (same) / 35.4 s
    (mixed), and `budget.hard_cap` cannot interrupt it -- the alarm is
    delivered between bytecodes, so it arrives when the call returns.  62 s of
    the 120 s therefore has no enforcement behind it, and this is the LAST size
    at which the slow side of the gate can be run at all: `N -> 4N` makes
    `n = 14` a 1700-2200 s single call, 15-18x the cap, needing a manual kill.
    Separate stage so that is a stated boundary rather than a surprise.
    """
    stage_gap_gate(sizes=(12,), q=q)
    write({'gap_gate_n12': json.loads(OUT.read_text())['gap_gate']})


def stage_gap_teeth(n=10, q=2):
    """ Teeth for SF3's guards -- and the point is that NO ONE OF THEM SUFFICES.

    Four corruptions of the same-sign parity-0 class, against the truth from
    the clean route.  Which guard catches which is the whole content:

      A  the gauge applied to the wrong index (a bug the speed auditor wrote):
         every entry of `sqrt(pi)` is a legitimate value attached to the wrong
         label, so the array is positive, normalised and the right length.
      B  a measure of the right STRUCTURE and the wrong `q` -- the Class-3
         shape, a nearly-right reference.
      C  the mixed sector's measure used for a same-sign class, which is the
         corruption the speed auditor reported.
      D  the two parity blocks merged into one class, gauged by the trace
         measure that genuinely reverses the merged kernel.

    A and B are caught by the self-adjointness residual and are invisible to
    the unit-mode count.  D is the reverse: the merged operator is *perfectly*
    self-adjoint -- the trace measure really does reverse the whole same-sign
    kernel -- and only the unit-mode count sees it.  C is caught earlier still,
    by the support check inside `_gauge`, and the reason is worth recording
    rather than engineering around: at even `n` the all-ones label has EVEN
    parity, so it lies in the parity-0 class, and the mixed measure is exactly
    zero there.  Three guards, three different corruptions, no ordering
    between them.
    """
    out = []
    K = recursion.layer_matrix_recursive(n, q, 'same')
    classes = SPEC.closed_classes(n, q, 'same')
    idx0, pi0 = classes[0][1], classes[0][2]
    truth = SPEC._class_spectrum(K, idx0, pi0, SPEC.DEFAULT_K,
                                 SPEC.STATIONARY_TOL)[0]

    w = np.bitwise_count(np.arange(1 << n, dtype=np.int64)).astype(float)
    trace = (float(q)**n)*((q + 1)/2.0)**(n - w)*((q - 1)/2.0)**w
    trace = trace/trace.sum()

    wrong_index = np.zeros(1 << n)
    wrong_index[idx0] = np.asarray(pi0)[idx0][::-1]

    # E: a layer that does not cover every site.  A DIFFERENT KERNEL, not a
    # different gauge -- the one corruption here where the count guard stands
    # between us and a number that is not merely wrong but reassuring.
    frozen = dense.layer_matrix(n, q, 'same', [[(0, 1)]])

    cases = [('clean', idx0, pi0, 1),
             ('A_gauge_wrong_index', idx0, wrong_index, 1),
             ('B_measure_from_wrong_q', idx0,
              K_.stationary(n, q + 1, 'same', 0), 1),
             ('C_other_sectors_measure', idx0,
              K_.stationary(n, q, 'mixed'), 1),
             ('D_classes_merged', np.arange(1 << n), trace, 1),
             ('E_layer_misses_sites', idx0, pi0, 1)]
    for name, idx, pi, want in cases:
        # EVERY GUARD IS RUN AND REPORTED, and the unguarded eigenvalue is
        # computed alongside them.  Short-circuiting on the first failure
        # would hide which guards are blind to which corruption, and the
        # unguarded number is the thing the guards exist to stop being
        # believed -- "how wrong, and how plausibly" is the column that makes
        # this a measurement rather than a pass/fail.
        support, adj, resid, cnt, lam_s, err = 'PASS', '-', None, '-', 'n/a', None
        M = frozen if name == 'E_layer_misses_sites' else K
        try:
            op, sq = SPEC._gauge(M, idx, pi)
        except AssertionError:
            support = 'CAUGHT'
            op = None
        if op is not None:
            try:
                resid = SPEC.assert_gauge_self_adjoint(op)
                adj = 'PASS'
            except AssertionError as e:
                resid = float(str(e).split('residual ')[1].split()[0])
                adj = 'CAUGHT'
            # A FIXED `v0`, because on a corrupted (non-self-adjoint)
            # operator ARPACK's symmetric mode is not solving the problem it
            # thinks it is and the number it returns depends on the random
            # start vector: an earlier run of this stage reported 0.5485 for
            # case B and this one 0.9962.  That non-reproducibility is itself
            # part of the finding, and pinning `v0` is what makes the recorded
            # value quotable.
            v0 = np.ones(op.shape[0])/np.sqrt(op.shape[0])
            ev = np.sort(np.abs(SLA.eigsh(op, k=SPEC.DEFAULT_K, which='LM',
                                          return_eigenvectors=False,
                                          v0=v0, tol=0.0)))[::-1]
            nunit = int(np.count_nonzero(
                np.abs(ev - 1.0) <= SPEC.STATIONARY_TOL))
            cnt = f'{nunit} unit mode(s): ' + ('PASS' if nunit == want
                                               else 'CAUGHT')
            below = ev[ev < 1 - SPEC.STATIONARY_TOL]
            if below.size:
                err = abs(float(below.max()) - truth)
                lam_s = f'{below.max():.9f}'
        print(f'{name:24s} support {support:6s} | self-adj '
              f'{"    n/a" if resid is None else f"{resid:7.1e}"} {adj:6s} | '
              f'{cnt:24s} | lam {lam_s:11s}'
              + ('' if err is None else f'  (off by {err:.1e})'))
        out.append(_reach_row(n=n, sector='same', notion=f'teeth_{name}',
                              value=resid, route='deliberate corruption',
                              tolerance=err))
    print(f'\ntruth lam = {truth:.12f}')
    print('Read the last two columns together. No guard dominates: A is seen '
          'only by self-adjointness, C only by the support check, D and E '
          'only by the unit-mode count. And the guard that fires is not the '
          'one that predicts how wrong the number is -- A and D fire loudly '
          'on a number that is right to 1e-15, while E is silent in the '
          'residual and returns no decay mode at all in the top-8 window '
          '-- the honest form of the "1e-16, converges in one layer" failure '
          '`subdominant_modulus` was written against.')
    write({'gap_teeth': out})



def _tie_count_for(key, a, b):
    """ The tie count that governs `key`, worst over the two routes, or 0.

    An argmax and anything read off it (`pi_at_arg_*`) are single-valued only
    when the max is attained once.  This says which tie count to consult:

      `arg_additive_S`, `pi_at_arg_additive_S`   -> `ties_additive_S`
      `arg_relative_S`                           -> `ties_relative_S`
      `arg_relative_col_S`, `pi_at_arg_relative_S` -> `ties_relative_col_S`

    The last line is the one that is easy to get wrong: `pi_at_arg_relative_*`
    places the winning COLUMN in the reference measure, so it is governed by
    the column tie count and not by the row one.
    """
    for pre, tie in (('arg_relative_col_', 'ties_relative_col_'),
                     ('pi_at_arg_relative_', 'ties_relative_col_'),
                     ('arg_relative_', 'ties_relative_'),
                     ('arg_additive_', 'ties_additive_'),
                     ('pi_at_arg_additive_', 'ties_additive_')):
        if key.startswith(pre):
            t = tie + key[len(pre):]
            return max(int(a.get(t, 0) or 0), int(b.get(t, 0) or 0))
    return 0


def stage_rows_gate(sizes=(6, 8, 10), depths=(1, 4, 8, 12), q=2):
    """ SF4's gate: the `n+1`-row route against the full `2^n` route, key by
    key, plus the `S_n` licence it rests on.

    Two things are checked and they are different claims.  The LICENCE --
    both row functionals constant on Hamming-weight classes -- is a statement
    about the ensemble, and it is measured on the full kernel.  The ROUTE
    agreeing key-for-key is a statement about this implementation.  A route
    that agreed while the licence failed would mean the reduction is right by
    accident at these sizes.
    """
    out = []
    for n in sizes:
        rows = RW.representative_rows(n)
        layers = {s: recursion.layer_matrix_recursive(n, q, s)
                  for s in K_.SECTORS}
        H = {s: RW.haar_block(n, q, s, rows) for s in K_.SECTORS}
        for s in K_.SECTORS:
            spread = RW.assert_row_functionals_constant_on_weight(
                n, q, s, layers[s], depths)
            fp = RW.assert_reference_is_the_layers_fixed_point(H[s],
                                                               layers[s])
            print(f'n={n:2d} {s:5s}: S_n licence worst within-class spread '
                  f'{spread:.2e}; reference is the layer\'s fixed point to '
                  f'{fp:.2e}')
            out.append(_reach_row(n=n, sector=s, notion='sn_class_spread',
                                  value=spread, route='full 2^n kernel'))
            out.append(_reach_row(n=n, sector=s,
                                  notion='haar_reference_fixed_point_residual',
                                  value=fp, route='h K - h'))
        blocks_by_T = {s: RW.propagate(layers[s], rows, depths)
                       for s in K_.SECTORS}
        # The full-route side is `matrix_power` of the SAME layer, not a
        # re-application of the gate mixture.  What this stage gates is the ROW
        # REDUCTION; the layer itself is gated by `phase0.recursion_gate` and
        # the powering by the n=6 check just below.  Re-enumerating the
        # mixture here costs 12 x 16 s at n=10 and would push the stage over
        # the cap while testing something already tested.
        full = {s: {T: np.linalg.matrix_power(layers[s], T) for T in depths}
                for s in K_.SECTORS}
        if n == 6:
            ref = {s: dense.kernel_at_depths(n, q, s, E.layers(n), depths)
                   for s in K_.SECTORS}
            dp = max(float(np.abs(full[s][T] - ref[s][T]).max())
                     for s in K_.SECTORS for T in depths)
            print(f'         (powering the layer == applying the mixture T '
                  f'times, to {dp:.2e} at n=6)')
            out.append(_reach_row(n=n, notion='matrix_power_vs_apply_layer',
                                  value=dp, route='dense_2n_recursive^T vs '
                                  'dense_2n'))
            assert dp < 1e-12
        gaps = {s: NO.subdominant_modulus(layers[s]) for s in K_.SECTORS}
        for T in depths:
            a = RW.notions_from_rows({s: blocks_by_T[s][T] for s in layers},
                                     H, rows, n, q, gaps=gaps,
                                     sector_collapse_licensed=A1_LICENSED)
            b = NO.notions_at_depth({s: full[s][T] for s in K_.SECTORS}, n, q,
                                    period_kernels=layers,
                                    sector_collapse_licensed=A1_LICENSED)
            worst, where = 0.0, None
            for k in sorted(set(a) | set(b)):
                if k not in a or k not in b:
                    raise AssertionError(f'key {k!r} missing from one route '
                                         f'at n={n}, T={T}')
                x, y = a[k], b[k]
                # RELATIVE, not absolute.  `relative_mixed` is ~4.2e3 at
                # n=8, T=1, so an absolute 6.4e-12 there is 1.5e-15 relative --
                # comparing the two on one absolute scale would fail a correct
                # route on the largest-valued notion and pass a wrong one on
                # the smallest.
                def _rel(u, v):
                    return abs(u - v)/max(1.0, abs(u), abs(v))
                if isinstance(x, dict):
                    d = max(_rel(x[i], y[i]) for i in x)
                elif isinstance(x, str):
                    d = 0.0 if x == y else 1.0
                elif _tie_count_for(k, a, b) > 1:
                    # AN ARGMAX INSIDE A TIE IS NOT A REPRODUCIBLE NUMBER, and
                    # neither is anything read off it.  `PATTERN.md` 0.6 item 6:
                    # a bare argmax under a tie reports index order as a
                    # finding.  Measured here, same-sign n=8 T=4: the winning
                    # row is b=0 on both routes, and its pair max is attained
                    # at an EXACT 2-fold tie between a=0 and a=255 -- the
                    # all-zeros and all-ones labels, which this family's
                    # same-sign edge kernel treats alike.  The two routes hit
                    # different members, so the column index differs (0 vs 255),
                    # their WEIGHTS differ (0 vs 8, so the weight comparison
                    # below does not rescue it either), and
                    # `pi_at_arg_relative_same` differs with them (1.0 vs
                    # 1.5e-4) because the two tied labels sit at opposite ends
                    # of the reference measure.  Nothing is wrong; the quantity
                    # is not single-valued.  THE TIE COUNTS THEMSELVES ARE
                    # COMPARED, as ordinary integer keys, so what is checked is
                    # that both routes see the same tie -- which is the
                    # reproducible half.
                    d = 0.0
                elif k.startswith('arg_'):
                    # THE ARGMAX LABEL IS NOT WELL DEFINED HERE AND THE WEIGHT
                    # IS.  Every row functional is exactly constant on Hamming-
                    # weight classes, so the full-space `argmax` is choosing
                    # among C(n, w) values that differ only in the last ulp,
                    # and which index wins is roundoff: at n=6, T=1, mixed, the
                    # full route reports label 59 and this route reports 31 --
                    # both weight 5, both in the same 6-fold tie the tie count
                    # already reports.  Comparing the labels would be comparing
                    # rounding, so the comparison is on the weight, which is
                    # the physical content.  `PATTERN.md` rule 11 asks for a
                    # tie count beside every argmax; this family is the case
                    # where the count is the ONLY reproducible half.
                    d = 0.0 if (bin(int(x)).count('1')
                                == bin(int(y)).count('1')) else float('inf')
                elif isinstance(y, (int, np.integer)) and not isinstance(
                        y, bool):
                    d = 0.0 if int(x) == int(y) else float('inf')
                else:
                    d = _rel(float(x), float(y))
                if d > worst:
                    worst, where = d, k
            print(f'         T={T:2d}: worst key disagreement {worst:.2e}'
                  + (f' at {where}' if worst else ''))
            out.append(_reach_row(n=n, T=T, notion='rows_vs_full_worst_key',
                                  value=worst, route='rows vs dense_2n'))
            if worst > 64*NO.row_functional_floor(n):
                raise AssertionError(
                    f'the n+1-row route disagrees with the full route at '
                    f'n={n}, T={T}: {worst:.3e} at key {where!r}.')
    write({'rows_gate': out})


def _merge_fast(rows_out, reach):
    """ Merge this run's `sweep_fast` rows into what is already stored, rather
    than replacing the section.

    **THIS WAS A LATENT DESTRUCTIVE BUG AND IT HAD ALREADY FIRED.**  `write`
    does `old.update(blob)`, which replaces a whole top-level key, and
    `STAGES['sweep_fast']` runs `sizes=(10, 12)` while
    `STAGES['sweep_fast_n14']` runs `sizes=(14,)`.  Whichever ran last left
    only its own sizes in the file -- which is exactly why `sweep_fast` held
    `n = 14` alone and the `n = 10, 12` argmax evidence, the evidence that
    licenses the mixed-sector label claim, was missing.  It was not that the
    stage had never been run; it was that running the other one erased it.

    Merging is keyed on `(notion, n, T, q)`.  Rows THIS RUN produced win, so
    re-running a size refreshes it; sizes this run did not touch are kept
    untouched, and the count of each is printed rather than assumed.
    """
    p = OUT
    old = json.loads(p.read_text()) if p.exists() else {}
    prev = old.get('sweep_fast', [])
    key = lambda r: (r['notion'], r['n'], r['T'], r['q'])   # noqa: E731
    mine = {key(r) for r in rows_out}
    kept = [r for r in prev if key(r) not in mine]
    reach_all = dict(old.get('reach_fast', {}))
    reach_all.update({str(k): v for k, v in reach.items()})
    print(f'  sweep_fast: {len(rows_out)} rows from this run at '
          f'n={sorted({r["n"] for r in rows_out})}, {len(kept)} kept at '
          f'n={sorted({r["n"] for r in kept})}')
    return {'sweep_fast': kept + rows_out, 'reach_fast': reach_all}


def stage_sweep_fast(sizes=(10, 12, 14), depths=DEPTHS, q=2):
    """ The nine notions at `n = 14`: SF1 + SF2 + SF3 + SF4 together.

    ONE SECTOR RESIDENT AT A TIME.  The peak is `8 * 4^n` bytes for the layer,
    2.00 GiB at `n = 14`; holding both sectors at once is 4.35 GB, and the
    machine's measured AVAILABILITY mid-session was 5.60 GiB against 24 GiB
    physical, with 12.93 of 14.34 GB of swap already in use (SF5).  A job in
    the 5.6-8.0 GiB band is admitted by `budget`'s physical-RAM ceiling AND
    swaps, which silently turns a wall-time measurement into a swap
    measurement.  So the sectors are processed one at a time and their row
    functionals combined afterwards.

    WHICH STAGE IS CAP-GUARDED, because they are not the same (SF7).  The
    kernel build is `(m-1) * |nz(ek)|` strided adds of `4^(m-2)` elements --
    granularity ~0.1 s at `n = 14`, so `hard_cap` bounds it tightly.  The depth
    propagation is a sequence of `(n+1, 2^n) x (2^n, 2^n)` GEMMs, likewise
    bounded.  The gap is ARPACK over matrix-free matvecs, likewise.  **No stage
    here is a single large LAPACK call**, which is exactly what the old route's
    `eigvals` was and why it could overrun the cap by 15-18x.

    `n = 16` is a memory wall and not a time one: `8 * 4^16` = 32.0 GiB, 16x
    this size, against 24 GiB physical.  No memory fraction moves it -- any
    fraction that admits `n = 14` refuses `n = 16`.
    """
    rows_out, reach = [], {}
    for n in sizes:
        reps = RW.representative_rows(n)
        nbytes = budget.dense_bytes((1 << n, 1 << n), float)
        # THE COST MODEL IS PER STAGE, because the stages have different
        # exponents and the previous single-`n` reach statement is exactly how
        # this family's wall moved without anyone noticing.  All three
        # constants are calibrated on the n=12 measurement, not fitted:
        #   build       (n-1) * |nz(ek)| * 4^(n-2) strided adds, per sector
        #   propagate   depths * (n+1) * 4^n       GEMM, per sector
        #   gap         ~ARPACK matvecs * 4^n      per closed class
        # The old model here was `0.02 * 4^n / 4^10`, which is 5 s at n=14
        # against ~50 s measured -- an order out, and out in the direction
        # that starts a job that will not fit.
        C_BUILD, C_PROP, C_GAP = 1.2e-9, 1.1e-10, 2.6e-9
        pred = 2*(C_BUILD*(n - 1)*(4.0**n)
                  + C_PROP*len(depths)*(n + 1)*(4.0**n)
                  + C_GAP*(4.0**n))
        tok = cap.predict(f'nine notions (fast route), n={n}',
                          max(pred, 0.05), ns=n)
        # The peak, stated as what is actually resident: ONE sector-layer
        # (`4^n` doubles) plus the recursion's previous level (`4^(n-2)`, a
        # sixteenth of it) plus the row blocks (`depths * (n+1) * 2^n` per
        # sector, 24 MB at n=14 and negligible).  Holding both sectors at once
        # would be 4.35 GB, which the 8.0 GB ceiling admits and this machine's
        # measured 5.60 GiB AVAILABILITY does not (SF5) -- so the loop below
        # frees each layer before building the next, and this number is the
        # one it plans against.
        blk = 2*len(depths)*(n + 1)*(1 << n)*8
        budget.predict_bytes(f'peak resident at n={n} (one sector-layer + '
                             f'sub-level + row blocks)',
                             nbytes + nbytes//16 + blk, ns=n)
        t0 = time.time()
        tvd, pair, gaps, H = {}, {}, {}, {}
        cost_build = cost_prop = cost_gap = 0.0
        blocks = {}
        for s in K_.SECTORS:
            u = time.time()
            L = recursion.layer_matrix_recursive(n, q, s)
            cost_build += time.time() - u
            u = time.time()
            gaps[s] = SPEC.subdominant_modulus_reversible(L, n, q, s)
            cost_gap += time.time() - u
            H[s] = RW.haar_block(n, q, s, reps)
            RW.assert_reference_is_the_layers_fixed_point(H[s], L)
            u = time.time()
            blocks[s] = RW.propagate(L, reps, depths)
            cost_prop += time.time() - u
            del L                       # the 2 GiB goes before the next sector
        t1 = time.time()
        per_depth = {}
        for T in depths:
            per_depth[T] = RW.notions_from_rows(
                {s: blocks[s][T] for s in K_.SECTORS}, H, reps, n, q,
                gaps=gaps, sector_collapse_licensed=A1_LICENSED)
        wv = RW.notions_from_rows({s: blocks[s][depths[0]]
                                   for s in K_.SECTORS}, H, reps, n, q,
                                  gaps=gaps, sector_collapse_licensed=False)
        withheld = sorted(set(NO.NOTIONS) - set(wv))
        budget_used = cap.check(tok)
        cost = dict(cost_kernels=round(cost_build, 3),
                    cost_gap=round(cost_gap, 3),
                    cost_depths=round(cost_prop, 3),
                    cost_notions=round(time.time() - t1, 3))
        reach[n] = dict(cost, n=n, depths=len(depths), rows=int(len(reps)),
                        layer_bytes=int(nbytes),
                        withheld_without_A1=withheld, budget=budget_used,
                        cap_guarded='strided adds + GEMM + ARPACK matvecs; no '
                                    'single LAPACK call (SF7)')
        for T in depths:
            v = per_depth[T]
            for name in NO.NOTIONS:
                if name in v:
                    rows_out.append(dict(
                        family='perfect_matching', notion=name, sector=(
                            'same' if name.endswith('weak')
                            or name == 'anticoncentration' else 'both'),
                        q=q, n=n, T=T, value=v[name],
                        route='dense_2n_recursive + sn_rows',
                        status='[V]', tolerance=v['floor'],
                        cost_seconds=cost['cost_kernels'],
                        generated_by=GENERATED_BY,
                        code_version=CODE_VERSION))
            # `pi_at_arg_*` and the column argmax travel WITH the labels, not
            # separately: `PATTERN.md` 0.6 item 6 asks for the attainment in
            # the reference measure beside every reported max, and a label
            # recorded without it cannot be placed later without re-running.
            for k in ('arg_relative_same', 'ties_relative_same',
                      'arg_relative_col_same', 'ties_relative_col_same',
                      'pi_at_arg_relative_same', 'pi_at_arg_additive_same',
                      'arg_additive_same', 'ties_additive_same',
                      'arg_relative_mixed', 'ties_relative_mixed',
                      'arg_relative_col_mixed', 'ties_relative_col_mixed',
                      'pi_at_arg_relative_mixed', 'pi_at_arg_additive_mixed',
                      'arg_additive_mixed', 'ties_additive_mixed',
                      'strong_sector_additive', 'strong_sector_relative'):
                if k in v:
                    rows_out.append(dict(
                        family='perfect_matching', notion=k, sector='both',
                        q=q, n=n, T=T, value=v[k],
                        route='dense_2n_recursive + sn_rows', status='[V]',
                        tolerance=None, cost_seconds=None,
                        generated_by=GENERATED_BY,
                        code_version=CODE_VERSION))
        write(_merge_fast(rows_out, reach))
        print(f'\nn={n}  build {cost["cost_kernels"]:6.2f}s | gap '
              f'{cost["cost_gap"]:6.2f}s | {len(depths)} depths x '
              f'{len(reps)} rows x 2 sectors {cost["cost_depths"]:6.2f}s | '
              f'nine notions {cost["cost_notions"]:5.2f}s | floor '
              f'{per_depth[depths[0]]["floor"]:.2e}')
        print(f'  lambda_1 (one period, project indexing): same '
              f'{gaps["same"]:.12f}  mixed {gaps["mixed"]:.12f}')
        hdr = ('    T ' + ' '.join(f'{x:>11}' for x in
               ('anticonc', 'rel_weak', 'rel_strong', 'add_weak',
                'add_strong', 'meas_weak', 'meas_strong')))
        print(hdr)
        for T in depths:
            v = per_depth[T]
            print(f'  {T:3d} ' + ' '.join(
                f'{v[k]:11.4e}' for k in
                ('anticoncentration', 'relative_weak', 'relative_strong',
                 'additive_weak', 'additive_strong', 'measurable_weak',
                 'measurable_strong')))
        w = per_depth[depths[-1]]
        print(f'  at T={depths[-1]}: arg/ties rel same '
              f'{w["arg_relative_same"]}/{w["ties_relative_same"]}, mixed '
              f'{w["arg_relative_mixed"]}/{w["ties_relative_mixed"]}; add '
              f'same {w["arg_additive_same"]}/{w["ties_additive_same"]}')
    print(f'\nwrote {len(rows_out)} rows to {OUT}')


STAGES = {'sweep': stage_sweep,
          'gap_gate': stage_gap_gate,
          'gap_gate_n12': stage_gap_gate_n12,
          'gap_teeth': stage_gap_teeth,
          'rows_gate': stage_rows_gate,
          'sweep_fast': lambda: stage_sweep_fast(sizes=(10, 12)),
          'sweep_fast_n14': lambda: stage_sweep_fast(sizes=(14,))}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: all_notions.py <{"|".join(STAGES)}>')
    # The 120s cap, enforced by the machine (`cap.py`).  There is no
    # `timeout` binary on this machine, so the shell wrapper the rule
    # implies does not exist and the cap has to be installed in-process.
    cap.hard_cap()
    STAGES[sys.argv[1]]()
