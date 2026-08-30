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
            for k in ('arg_relative_same', 'ties_relative_same',
                      'arg_additive_same', 'ties_additive_same',
                      'arg_relative_mixed', 'ties_relative_mixed',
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
    """ Teeth for SF3's two guards -- and the point is that NEITHER SUFFICES.

    Three corruptions, on the same-sign parity-0 class, against the truth from
    the clean route:

      A  the gauge applied to the wrong index (a bug the speed auditor wrote)
      B  the mixed sector's measure used for a same-sign class
      C  the two parity blocks merged into one class, with the trace measure
         that reverses the merged kernel

    A and B are caught by the self-adjointness residual and are invisible to
    the unit-mode count.  C is the reverse: the merged operator is *perfectly*
    self-adjoint, because the trace measure really does reverse the whole
    same-sign kernel, and only the unit-mode count sees it.  B is the dangerous
    one -- it moves the answer by ~1e-6, which is a plausible number.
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

    cases = [('clean', idx0, pi0, 1),
             ('A_gauge_wrong_index', idx0, None, 1),
             ('B_other_sectors_measure', idx0, K_.stationary(n, q, 'mixed'), 1),
             ('C_classes_merged', np.arange(1 << n), trace, 1)]
    for name, idx, pi, want in cases:
        if name == 'A_gauge_wrong_index':
            # `s` reversed: every entry is a legitimate sqrt(pi) value, just
            # attached to the wrong label.  Nothing about the array announces
            # it -- it is positive, normalised, and the right length.
            pi = np.zeros(1 << n)
            pi[idx] = np.asarray(pi0)[idx][::-1]
        op, _ = SPEC._gauge(K, idx, pi)
        try:
            resid = SPEC.assert_gauge_self_adjoint(op)
            adj = 'PASS'
        except AssertionError as e:
            resid = float(str(e).split('residual ')[1].split()[0])
            adj = 'CAUGHT'
        try:
            lam, _, nunit, _ = SPEC._class_spectrum(
                K, idx, pi, SPEC.DEFAULT_K, SPEC.STATIONARY_TOL,
                unit_modes_expected=want)
            cnt, lam_s = 'PASS', f'{lam:.9f}'
            err = abs(lam - truth)
        except AssertionError as e:
            cnt, lam_s, err = 'CAUGHT', 'n/a', None
            if 'self-adjoint' in str(e):
                cnt = 'n/a (self-adjointness fired first)'
        print(f'{name:26s} self-adjointness {resid:8.1e} {adj:6s} | '
              f'unit-mode count {cnt:32s} | lam {lam_s}'
              + ('' if err is None else f'  (err {err:.1e})'))
        out.append(_reach_row(n=n, sector='same', notion=f'teeth_{name}',
                              value=resid, route='deliberate corruption',
                              tolerance=None))
    print(f'\ntruth lam = {truth:.12f}')
    print('A and B are caught ONLY by self-adjointness; C ONLY by the '
          'unit-mode count. Complementary, not ranked.')
    write({'gap_teeth': out})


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
        full = {s: dense.kernel_at_depths(n, q, s, E.layers(n), depths)
                for s in K_.SECTORS}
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
                if isinstance(x, dict):
                    d = max(abs(x[i] - y[i]) for i in x)
                elif isinstance(x, str):
                    d = 0.0 if x == y else 1.0
                else:
                    d = abs(float(x) - float(y))
                    if isinstance(y, (int, np.integer)) and not isinstance(
                            y, bool):
                        d = 0.0 if int(x) == int(y) else float('inf')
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
        tok = cap.predict(f'nine notions (fast route), n={n}',
                          max(0.02*(4.0**n)/4.0**10, 0.05), ns=n)
        budget.predict_bytes(f'one sector-layer at n={n}',
                             2*nbytes, ns=n)      # layer + the next level's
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
            for k in ('arg_relative_same', 'ties_relative_same',
                      'arg_additive_same', 'ties_additive_same',
                      'arg_relative_mixed', 'ties_relative_mixed',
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
        write({'sweep_fast': rows_out, 'reach_fast': reach})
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
          'sweep_fast': stage_sweep_fast}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: all_notions.py <{"|".join(STAGES)}>')
    # The 120s cap, enforced by the machine (`cap.py`).  There is no
    # `timeout` binary on this machine, so the shell wrapper the rule
    # implies does not exist and the cap has to be installed in-process.
    cap.hard_cap()
    STAGES[sys.argv[1]]()
