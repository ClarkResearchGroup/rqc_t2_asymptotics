#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 0 for `perfect_matching`: gate the dense route and all nine
notions against the definitions-only oracle at small `n`.

    python -m families.perfect_matching.phase0 asserts
    python -m families.perfect_matching.phase0 kernels
    python -m families.perfect_matching.phase0 notions
    python -m families.perfect_matching.phase0 haar
    python -m families.perfect_matching.phase0 n6

One stage per invocation, each well inside the 120 s cap, results appended to
`reference/phase0.json` as they land (`CONVENTIONS.md` section 4: a 120 s window
always yields usable rows).

WHY THIS IS NOT CEREMONY.  `PATTERN.md` section 0.1: a bug in `K` corrupts all
nine notions *correlatedly*, so agreement among notions certifies nothing and
this is the only place such a bug is visible.  The comparison is therefore
against `oracle.py`, which shares neither the closed-form 4x4 kernels, nor the
factorisation of a layer over its edges, nor the Haar reference.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np

from shared import kernels as K_
from shared import notions as NO

from . import cap
from . import dense, oracle, recursion
from . import ensemble as E

HERE = Path(__file__).resolve().parent
OUT = HERE/'reference'/'phase0.json'

#: `CONVENTIONS.md` section 7 requires it on every recorded value.
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/phase0.py'

#: `tests/conftest.py`'s `TOL['exact']`.  Not re-invented here -- one place for
#: tolerances is the point of that fixture.
EXACT = 1e-12


def record(rows, **kw):
    row = dict(family='perfect_matching', q=None, n=None, sector=None,
               notion=None, T=None, value=None, route=None, status='[V]',
               tolerance=EXACT, cost_seconds=None, generated_by=GENERATED_BY,
               code_version=CODE_VERSION)
    row.update(kw)
    rows.append(row)


def write(rows, stage):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    blob = json.loads(OUT.read_text()) if OUT.exists() else {}
    blob[stage] = rows
    OUT.write_text(json.dumps(blob, indent=1, sort_keys=True) + '\n')
    print(f'wrote {len(rows)} rows to {OUT} under stage {stage!r}')


# --------------------------------------------------------------- the stages
def stage_asserts():
    """ `PATTERN.md` Phase 0, second half: the kernel's assert-oracles pass.

    These are properties of the gate ensemble, so they are checked rather than
    assumed, and they are what licenses the sector loop being a genuine
    supremum and the symmetrised routes being valid at all.
    """
    rows = []
    for q in (2, 3):
        t0 = time.time()
        r = K_.assert_conjugation_invariance(q)
        K_.assert_sectors_complete(q)
        record(rows, q=q, notion='conjugation_residual', value=float(r),
               route='moment_tensor', cost_seconds=round(time.time() - t0, 3))
        print(f'q={q}  (0,2)==(2,0) residual {r:.3e}')
        for sector in K_.SECTORS:
            t0 = time.time()
            left, right = K_.assert_inter_layer_local_invariance(q, sector)
            record(rows, q=q, sector=sector, notion='local_twirl_residual',
                   value=float(max(left, right)), route='moment_tensor',
                   cost_seconds=round(time.time() - t0, 3))
            parities = (0, 1) if sector == 'same' else (0,)
            for p in parities:
                res = K_.assert_reversible(q, sector, p)
                record(rows, q=q, sector=sector,
                       notion=f'reversibility_residual_parity{p}',
                       value=float(res), route='edge_kernel')
            print(f'  {sector}: local twirl {max(left, right):.3e}, '
                  f'reversible {res:.3e}')
    write(rows, 'asserts')


def stage_kernels():
    """ The gate itself: dense route vs definitions oracle, entrywise.

    `n=2` at `q=2,3`; `n=4` at `q=2` only -- the oracle's state is `q^{4n}`
    reals, which is 344 MB per operator at `n=4, q=3` and out of reach.
    """
    rows = []
    cases = [(2, 2, [1, 2, 3, 4]), (2, 3, [1, 2, 3]), (4, 2, [1, 2, 3, 4, 5, 6])]
    for n, q, depths in cases:
        g = E.layers(n)
        for sector in K_.SECTORS:
            t0 = time.time()
            A = dense.kernel_at_depths(n, q, sector, g, depths)
            B = oracle.kernel_rows(n, q, sector, g, depths)
            cost = round(time.time() - t0, 3)
            for T in depths:
                O = np.stack([B[T][b] for b in range(1 << n)])
                d = float(np.abs(A[T] - O).max())
                record(rows, n=n, q=q, sector=sector, T=T,
                       notion='kernel_max_abs_diff', value=d,
                       route='dense_2n vs definitions_oracle',
                       cost_seconds=cost)
                flag = 'OK ' if d < EXACT else 'FAIL'
                print(f'{flag} n={n} q={q} {sector:5s} T={T}  '
                      f'max|K_dense - K_oracle| = {d:.3e}')
                if d >= EXACT:
                    raise AssertionError(
                        f'Phase 0 gate FAILED at n={n} q={q} {sector} T={T}: '
                        f'{d:.3e}. PATTERN.md Phase 0: stop. Everything '
                        f'downstream inherits this and no later check catches '
                        f'it, because a kernel bug corrupts all nine notions '
                        f'correlatedly. This is a shared-layer bug.')
    write(rows, 'kernels')


def stage_notions():
    """ All nine notions, from each route, compared.

    The kernels having been gated entrywise, this is strictly weaker as a test
    -- but it is what Phase 0 asks for, it exercises the readouts (which the
    kernel comparison does not), and the numbers are the family's first
    reference values.
    """
    rows = []
    for n, q, depths in [(2, 2, [1, 2, 3]), (4, 2, [1, 2, 3, 4, 5, 6])]:
        g = E.layers(n)
        t0 = time.time()
        A = {s: dense.kernel_at_depths(n, q, s, g, depths) for s in K_.SECTORS}
        B = {s: oracle.kernel_rows(n, q, s, g, depths) for s in K_.SECTORS}
        P = {s: dense.layer_matrix(n, q, s, g) for s in K_.SECTORS}
        cost = round(time.time() - t0, 3)
        for T in depths:
            # `sector_collapse_licensed` has no default (audit F15) because
            # A1 -- the reversed layer word having the same law -- is FALSE at
            # even depth for brickwork, both boundary conditions.  It is True
            # here for a reason specific to this family and stated in
            # `README.md`: PM layers are i.i.d. across depth, so the reversed
            # word is equal in distribution to the forward one.  A default
            # would have carried brickwork's answer into PM's call.
            va = NO.notions_at_depth({s: A[s][T] for s in K_.SECTORS}, n, q,
                                     period_kernels=P,
                                     sector_collapse_licensed=True)
            vb = NO.notions_at_depth(
                {s: np.stack([B[s][T][b] for b in range(1 << n)])
                 for s in K_.SECTORS}, n, q, period_kernels=P,
                sector_collapse_licensed=True)
            for name in NO.NOTIONS:
                if name not in va:
                    continue
                d = abs(va[name] - vb[name])
                record(rows, n=n, q=q, T=T, notion=name,
                       value=float(va[name]), route='dense_2n',
                       cost_seconds=cost)
                record(rows, n=n, q=q, T=T, notion=name,
                       value=float(vb[name]), route='definitions_oracle',
                       cost_seconds=cost)
                if d >= EXACT*max(1.0, abs(va[name])):
                    raise AssertionError(
                        f'notion {name} disagrees between routes at n={n} '
                        f'T={T}: {va[name]!r} vs {vb[name]!r}')
            if T == depths[-1]:
                print(f'n={n} T={T}: ' + '  '.join(
                    f'{k}={va[k]:.6g}' for k in NO.NOTIONS if k in va))
        print(f'n={n}: all nine notions agree across routes at every depth')
    write(rows, 'notions')


def stage_haar():
    """ Gate `kernels.haar_kernel` against the oracle's own fixed point.

    The Haar reference is the third thing `PATTERN.md` section 0.1 says the
    independent construction must not share, and it is the single most
    error-prone object in the material this repo inherited -- three separate
    recorded incidents, all returning plausible numbers.  Running the oracle's
    chain to its fixed point gives the 2-design limit without ever calling
    `haar_row` or `stationary`.
    """
    rows = []
    T = 60
    for n, q in [(2, 2), (2, 3), (4, 2)]:
        g = E.layers(n)
        for sector in K_.SECTORS:
            t0 = time.time()
            B = oracle.kernel_rows(n, q, sector, g, [T])[T]
            O = np.stack([B[b] for b in range(1 << n)])
            H = K_.haar_kernel(n, q, sector)
            valid = K_.valid_rows(n, sector)
            d = float(np.abs(O[valid] - H[valid]).max())
            allrows = float(np.abs(O - H).max())
            record(rows, n=n, q=q, sector=sector, T=T,
                   notion='haar_reference_max_abs_diff', value=d,
                   route='definitions_oracle fixed point',
                   cost_seconds=round(time.time() - t0, 3))
            print(f'n={n} q={q} {sector:5s}: |K^{T} - H| = {d:.3e} on '
                  f'valid_rows, {allrows:.3e} on all rows')
            if d > 1e-9:
                raise AssertionError(
                    f'the oracle chain does not converge to haar_kernel at '
                    f'n={n} q={q} {sector}: {d:.3e}')
    write(rows, 'haar')


def stage_n6(sector):
    """ Three rows at `n=6`, depth 1, `q=2`: the stretch case.

    Worth its own stage because `n=4`'s layer is two simultaneous gates over
    three matchings, and `n=6` is three over fifteen -- so this is the first
    instance where the simultaneity and the mixture are both non-trivial.  The
    full `n=6` sweep is far outside the cap (the oracle state is 134 MB and one
    label costs ~45 gate applications per depth), so this checks the rows that
    matter: all-zeros, all-ones, and one weight-one label.

    **ONE SECTOR PER INVOCATION, and that is a measured constraint, not
    caution.**  Both sectors in one process took 170 s and broke the 120 s cap;
    the sectors are 82 s and 87 s alone.  `CONVENTIONS.md` section 4: chaining
    short scripts is allowed, one long one is not.
    """
    rows, n, q = [], 6, 2
    g = E.layers(n)
    probes = [0, (1 << n) - 1, 1]
    t0 = time.time()
    A = dense.kernel(n, q, sector, g, 1)
    B = oracle.kernel_rows(n, q, sector, g, [1], rows=probes)[1]
    cost = round(time.time() - t0, 3)
    for b in probes:
        d = float(np.abs(A[b] - B[b]).max())
        record(rows, n=n, q=q, sector=sector, T=1,
               notion=f'row_{b}_max_abs_diff', value=d,
               route='dense_2n vs definitions_oracle', cost_seconds=cost)
        print(f'n=6 {sector:5s} row b={b:2d}: max|diff| = {d:.3e}  '
              f'({cost:.1f}s for the sector)')
        if d >= EXACT:
            raise AssertionError(f'n=6 row {b} disagrees: {d:.3e}')
    write(rows, f'n6_{sector}')


def stage_teeth():
    """ Does the gate have teeth?  A Phase 0 that passes first time proves
    nothing unless the oracle can also FAIL.

    Two deliberate corruptions, each a bug this project has actually shipped
    or guarded against, fed to the same comparison the gate runs:

      F3, the wrong layer rule -- the edge-averaged mixture over the same six
      edges.  `PATTERN.md` and `shared/kernels.py` both record that this is
      numerically silent: row-stochastic, non-negative, same Haar limit, every
      assert-oracle passes.  The oracle must reject it.

      A transposed applier -- `PATTERN.md` section 0.6 item 1.  Blind to every
      diagonal readout, so it must be caught on the full kernel and NOT on
      `anticoncentration`, and this stage checks both halves of that.
    """
    rows, n, q, T = [], 4, 2, 4
    g = E.layers(n)
    mixture = [[e] for m in g for e in m]
    for sector in K_.SECTORS:
        good = dense.kernel(n, q, sector, g, T)
        O = oracle.kernel(n, q, sector, g, T)
        wrong_rule = dense.kernel(n, q, sector, mixture, T)
        transposed = good.T

        d_rule = float(np.abs(wrong_rule - O).max())
        d_trans = float(np.abs(transposed - O).max())
        diag_rule = abs(wrong_rule[0, 0] - O[0, 0])
        diag_trans = abs(transposed[0, 0] - O[0, 0])
        for name, v in [('wrong_layer_rule_max_abs_diff', d_rule),
                        ('transposed_applier_max_abs_diff', d_trans),
                        ('wrong_layer_rule_diag_diff', diag_rule),
                        ('transposed_applier_diag_diff', diag_trans)]:
            record(rows, n=n, q=q, sector=sector, T=T, notion=name, value=v,
                   route='deliberate corruption vs definitions_oracle')
        print(f'{sector:5s} T={T}: wrong rule caught at {d_rule:.3e} '
              f'(diagonal alone: {diag_rule:.3e}); transposed applier caught '
              f'at {d_trans:.3e} (diagonal alone: {diag_trans:.3e})')
        assert d_rule > 1e-3, 'the gate does not catch the F3 layer-rule bug'
        assert d_trans > 1e-3, 'the gate does not catch a transposed applier'
        assert diag_trans < EXACT, (
            'a transposed applier moved a diagonal entry -- the premise that '
            'diag(M^t) = diag((M^T)^t) is what makes this bug silent')
    write(rows, 'teeth')


def stage_crosscheck():
    """ Three constructions, not two: gate this family's kernel against the
    correctness auditor's Weingarten-free oracle as well as ours.

    `tests/test_independent_kernel.py` landed mid-Phase-0 and is a SECOND
    independent construction, and a strictly more independent one: it takes the
    two-fold twirl from invariant theory (the image is two-dimensional, so the
    map is fixed by `(Tr X, Tr BX)` and a 2x2 Gram matrix) and never touches
    `moment_tensor` or `weingarten_s2`.  `oracle.py` DOES share those with the
    production path -- defensibly, since they are the definition, but it is the
    one shared surface that could in principle hide a common-mode error.

    Running the two against each other retires that concern instead of arguing
    about it, which is why this is a stage and not a paragraph.  Duplicating
    physics deliberately and saying so is what `CONVENTIONS.md` section 9
    licenses; duplicating a utility is not.

    Imported by path insertion, not by `exec`: `tests/` has no `__init__.py`,
    so it is an ordinary top-level module once `tests/` is on `sys.path`.
    `CONVENTIONS.md` section 7 forbids `exec`-ing a source file to import it.
    """
    sys.path.insert(0, str(HERE.parent.parent/'tests'))
    import test_independent_kernel as IK

    rows = []
    for n, q in [(2, 2), (2, 3), (4, 2)]:
        g = E.layers(n)
        for sector in K_.SECTORS:
            for T in (1, 2, 3):
                t0 = time.time()
                B = IK.kernel(n, q, sector, g, depth=T)
                d_mine = float(np.abs(oracle.kernel(n, q, sector, g, T)
                                      - B).max())
                d_prod = float(np.abs(dense.kernel(n, q, sector, g, T)
                                      - B).max())
                cost = round(time.time() - t0, 3)
                record(rows, n=n, q=q, sector=sector, T=T,
                       notion='oracle_vs_weingarten_free_max_abs_diff',
                       value=d_mine, route='definitions_oracle vs '
                       'tests/test_independent_kernel', cost_seconds=cost)
                record(rows, n=n, q=q, sector=sector, T=T,
                       notion='dense_vs_weingarten_free_max_abs_diff',
                       value=d_prod, route='dense_2n vs '
                       'tests/test_independent_kernel', cost_seconds=cost)
                if max(d_mine, d_prod) >= EXACT:
                    raise AssertionError(
                        f'three-way disagreement at n={n} q={q} {sector} '
                        f'T={T}: {d_mine:.3e}, {d_prod:.3e}')
        print(f'n={n} q={q}: production, moment-tensor oracle and '
              f'Weingarten-free oracle all agree')
    print(f'worst over all cases: '
          f'{max(r["value"] for r in rows):.3e}')
    write(rows, 'crosscheck')


def _recursion_gate(cases, stage):
    """ SF1's gate: the recursion against the route it replaces, entrywise.

    KEEPING `dense_2n` AND GATING AGAINST IT IS THE WHOLE POINT.  The recursion
    changes what is computed from "average this explicit list of `(n-1)!!`
    matchings" to "assume the conditional law of a uniform matching", and the
    only thing standing between *we removed the enumeration* and *we replaced
    the ensemble* is a comparison against a route that still enumerates.  So
    `ensemble.layers` and `dense.layer_matrix` stay, and this stage is the
    reason they stay.

    Two columns are recorded, not one: the entrywise difference (the gate) and
    each route's own row-sum error (the conditioning claim in
    `recursion.py`'s docstring).  A speed claim that also claims better
    conditioning has to show the second column.
    """
    rows = []
    for n, q in cases:
        for sector in K_.SECTORS:
            t0 = time.time()
            R = recursion.layer_matrix_recursive(n, q, sector)
            t_rec = time.time() - t0
            t0 = time.time()
            D = dense.layer_matrix(n, q, sector, E.layers(n))
            t_enum = time.time() - t0
            d = float(np.abs(R - D).max())
            rs_r = float(np.abs(R.sum(axis=1) - 1.0).max())
            rs_d = float(np.abs(D.sum(axis=1) - 1.0).max())
            record(rows, n=n, q=q, sector=sector, T=1,
                   notion='recursive_vs_enumerating_max_abs_diff', value=d,
                   route='dense_2n_recursive vs dense_2n',
                   cost_seconds=round(t_rec, 4))
            record(rows, n=n, q=q, sector=sector, T=1,
                   notion='rowsum_error_recursive', value=rs_r,
                   route='dense_2n_recursive', cost_seconds=round(t_rec, 4))
            record(rows, n=n, q=q, sector=sector, T=1,
                   notion='rowsum_error_enumerating', value=rs_d,
                   route='dense_2n', cost_seconds=round(t_enum, 4))
            print(f'n={n:2d} q={q} {sector:5s}: max|dK| {d:.2e} | rowsum '
                  f'rec {rs_r:.2e} enum {rs_d:.2e} | {t_enum:8.3f}s -> '
                  f'{t_rec:7.4f}s  ({t_enum/max(t_rec, 1e-9):7.1f}x)')
            # The tolerance scales with the object (`PATTERN.md` Phase 0): a
            # fixed 1e-12 starts firing around n=12 for pure accumulation.
            tol = 64*NO.row_functional_floor(n)
            if d > tol:
                raise AssertionError(
                    f'recursion disagrees with the enumerating route at '
                    f'n={n} q={q} {sector}: {d:.3e} > {tol:.3e}. This is the '
                    f'gate that separates "removed the enumeration" from '
                    f'"replaced the ensemble" -- do not widen it.')
    write(rows, stage)


def stage_recursion_gate():
    """ `n = 2..8`, `q = 2, 3, 5`: the cheap half of SF1's gate. """
    _recursion_gate([(2, 2), (2, 3), (2, 5), (4, 2), (4, 3), (4, 5),
                     (6, 2), (6, 3), (8, 2)], 'recursion_gate')


def stage_recursion_gate_n10():
    """ `n = 10, q = 2`: the expensive half, its own stage because the
    enumerating side is ~16 s per sector and the cap is per script. """
    _recursion_gate([(10, 2)], 'recursion_gate_n10')


def stage_recursion_teeth():
    """ Teeth for the measure guard: reject a non-uniform mixture, and MEASURE
    what accepting one would have cost.

    `PATTERN.md` section 0.8 rule 4 and `CONVENTIONS.md`'s house rule: the
    commit that adds a guard either demonstrates it firing or marks it
    unvalidated.  This is exactly the case that rule exists for, because the
    wrong answer here is invisible to everything else we own.

    The corruption is a plausible neighbouring family rather than a random
    perturbation: the same `(n-1)!!` matchings weighted by `exp(-beta * span)`,
    `span = sum |i - j|`, which is what a geometry-biased matching ensemble
    would look like.  Four things are recorded:

      1. the guard rejects it, by NAME and by VALUE;
      2. how far the uniform kernel is from the weighted one -- the cost of the
         substitution the guard prevents;
      3. that every structural oracle we own passes on the WRONG kernel:
         row-stochastic, non-negative, same Haar rows in the `T -> infinity`
         limit.  This is the column that makes the guard necessary rather than
         decorative;
      4. that the guard is not vacuous -- handing it the genuinely uniform
         `probs` vector is accepted and reproduces the plain call bitwise.
    """
    rows, n, q, beta = 8, 8, 2, 1.0
    rows = []
    g = E.layers(n)
    span = np.array([sum(abs(i - j) for i, j in m) for m in g], float)
    w = np.exp(-beta*span)
    w = w/w.sum()
    uni = np.full(len(g), 1.0/len(g))

    # (1) rejected by name, and by value
    for what, kw in [('by_name', dict(measure='exp(-beta*span)')),
                     ('by_value', dict(probs=w))]:
        try:
            recursion.layer_matrix_recursive(n, q, 'same', **kw)
        except recursion.NonUniformMeasure as e:
            print(f'guard rejected {what}: {type(e).__name__}')
            record(rows, n=n, q=q, sector='same', T=1,
                   notion=f'measure_guard_rejects_{what}', value=1.0,
                   route='dense_2n_recursive')
        else:
            raise AssertionError(
                f'the measure guard did NOT reject the weighted mixture '
                f'({what}). It is the only thing between this route and a '
                f'silently different ensemble.')

    # (4) not vacuous: the uniform probs vector is accepted, bitwise identical
    same_as_plain = float(np.abs(
        recursion.layer_matrix_recursive(n, q, 'same', probs=uni)
        - recursion.layer_matrix_recursive(n, q, 'same')).max())
    record(rows, n=n, q=q, sector='same', T=1,
           notion='measure_guard_accepts_uniform_probs_max_abs_diff',
           value=same_as_plain, route='dense_2n_recursive')
    assert same_as_plain == 0.0

    for sector in K_.SECTORS:
        R = recursion.layer_matrix_recursive(n, q, sector)
        W = dense.layer_matrix(n, q, sector, g, probs=w)
        d = float(np.abs(R - W).max())
        scale = float(np.abs(W).max())
        # (3) every structural oracle passes on the WRONG kernel
        rowsum = float(np.abs(W.sum(axis=1) - 1.0).max())
        neg = float(min(0.0, W.min()))
        H = K_.haar_kernel(n, q, sector)
        # T=512, not 64: the span-weighted mixture mixes more slowly than the
        # uniform one (1.8e-5 from Haar at T=64, same-sign), and the claim
        # being made is about the LIMIT, not about the rate.  Reading a
        # not-yet-converged number as "it fails the Haar oracle" would be the
        # opposite of this stage's point.
        haar = float(np.abs(np.linalg.matrix_power(W, 512) - H).max())
        for name, v in [('weighted_vs_uniform_max_abs_diff', d),
                        ('weighted_kernel_scale_max_abs', scale),
                        ('weighted_kernel_rowsum_error', rowsum),
                        ('weighted_kernel_most_negative_entry', neg),
                        ('weighted_kernel_distance_to_haar_at_T512', haar)]:
            record(rows, n=n, q=q, sector=sector, T=1, notion=name, value=v,
                   route='weighted exp(-beta*span) mixture, dense_2n')
        print(f'{sector:5s}: uniform vs weighted max|dK| {d:.3e} on a '
              f'max|K| = {scale:.3e} scale; the WRONG kernel still has '
              f'rowsum error {rowsum:.1e}, min entry {W.min():.1e}, and '
              f'reaches the SAME Haar rows to {haar:.1e} at T=512')
        assert d > 1e-2, 'the corruption is too small to be a test'
        assert rowsum < EXACT and neg == 0.0 and haar < 1e-9, (
            'the weighted kernel was supposed to pass every structural oracle '
            '-- if it does not, this stage is measuring something else')
    write(rows, 'recursion_teeth')


STAGES = {'asserts': stage_asserts, 'kernels': stage_kernels,
          'notions': stage_notions, 'haar': stage_haar,
          'n6_same': lambda: stage_n6('same'),
          'n6_mixed': lambda: stage_n6('mixed'),
          'teeth': stage_teeth, 'crosscheck': stage_crosscheck,
          'recursion_gate': stage_recursion_gate,
          'recursion_gate_n10': stage_recursion_gate_n10,
          'recursion_teeth': stage_recursion_teeth}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: phase0.py <{"|".join(STAGES)}>')
    # The 120s cap, enforced by the machine (`cap.py`).  There is no
    # `timeout` binary on this machine, so the shell wrapper the rule
    # implies does not exist and the cap has to be installed in-process.
    cap.hard_cap()
    STAGES[sys.argv[1]]()
