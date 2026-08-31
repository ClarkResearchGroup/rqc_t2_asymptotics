"""
THE UNIT OF THE ADDITIVE NOTION, tied down at the one place it can be checked.

WHY THIS FILE EXISTS.  `families/perfect_matching/ladder.py` computed a TVD and
recorded it under `notion='additive_weak'` for a week.  The notion is
`2 max_b TVD` -- `theory/convergence_notions.tex` `prop:add` DERIVES
`(1/2)||Phi_E - Phi_Haar||_diamond = max_b TVD`, so the additive error is the
diamond-norm distance and `shared/notions.py::additive_error` multiplies by 2
exactly once.  The recorded depths were therefore short by `ln2` over the
curve's local rate: `1.25` layers at `n = 8`, `0.76` at `n = 1024`, `q = 2`.

**No check in the family could fire on it.**  `residuals.py::stage_additive`
reports `E5 - E0`, a TVD against a TVD, and that residual is correct.  Every
internal consistency check compared the family against itself, and the family
was internally consistent -- in the wrong unit.  The only object that could
have caught it is the SHARED definition, which is not a curve and so was never
in any of those comparisons.

So this file does one thing: it evaluates `shared.notions.additive_error` on
the full `2^n` route and asserts that the family's rung stands in the ratio
`2` to it -- and it asserts BOTH directions, because a test that only checked
"the family agrees with itself times some constant" is what was missing.

`CONVENTIONS.md` section 6, tier 1 (exact oracle, small `n`) and tier 3
(negative tests).  `n = 8` at `q = 2`; the whole file is under a second.
"""

import json
from pathlib import Path

import numpy as np
import pytest

from families.perfect_matching import ladder as LD
from families.perfect_matching import recursion, rows as RW
from shared import kernels as K_
from shared import notions as NO   # noqa: F401 -- the definition under test

ROOT = Path(__file__).resolve().parent.parent
REF = ROOT/'families'/'perfect_matching'/'reference'

N, Q, DEPTHS = 8, 2, (1, 2, 3, 4, 5, 6)


@pytest.fixture(scope='module')
def shared_additive_weak():
    """ `additive_weak(T)` at `n = 8`, `q = 2`, from `shared/notions.py`.

    Built from the full `2^n` route (`recursion.layer_matrix_recursive` +
    `rows.propagate`), which shares with `ladder.py` neither the shell chain,
    the lumping, nor the reference -- the only shared thing is the definition
    of the object, which `PATTERN.md` 0.1 says is exactly the surface an
    independent construction is allowed to share.

    `rows.notions_from_rows` calls `shared.notions.additive_error` directly
    (`rows.py` line 295), so the `2` in this fixture's numbers is the one in
    `shared/notions.py` and not a second copy -- which is the whole point:
    the family is being checked against the DEFINITION, not against itself.
    The assertion below re-derives it a second way as a tripwire.
    """
    reps = RW.representative_rows(N)
    blocks, H = {}, {}
    for s in K_.SECTORS:
        L = recursion.layer_matrix_recursive(N, Q, s)
        H[s] = RW.haar_block(N, Q, s, reps)
        blocks[s] = RW.propagate(L, reps, DEPTHS)
        del L
    out = {}
    for T in DEPTHS:
        v = RW.notions_from_rows({s: blocks[s][T] for s in K_.SECTORS}, H,
                                 reps, N, Q, sector_collapse_licensed=True)
        out[T] = v['additive_weak']
    return out


def test_the_ladder_rung_is_a_tvd_and_the_notion_is_twice_it(
        shared_additive_weak):
    """ THE CHECK THAT WAS MISSING.  `ladder()['E0 exact']` is a TVD;
    `shared.notions.additive_error` is `2 max_b TVD`.  The ratio is exactly 2.
    """
    # The tripwire: `additive_error` applied to a hand-built TVD must be 2x
    # it.  If someone edits the `2.0` out of `shared/notions.py`, the fixture
    # above moves WITH the family and this line is what still fails.
    probe = NO.additive_error({'same': np.array([0.25, 0.1])},
                              {'same': np.array([True, True])}, strong=False)
    assert probe == 0.5, (
        f'shared.notions.additive_error returned {probe!r} on a max TVD of '
        f'0.25. `prop:add` makes the additive error 2*max_b TVD; if that '
        f'factor has been removed, every number in this family that calls '
        f'itself the notion is now half of one.')
    e0 = LD.ladder(N, Q, tmax=max(DEPTHS))['E0 exact']
    for T in DEPTHS:
        want = shared_additive_weak[T]
        got = float(e0[T - 1])
        assert abs(2.0*got - want)/want < 1e-12, (
            f'T={T}: shared/notions.py says additive_weak = {want!r} and '
            f'2 * ladder E0 = {2.0*got!r}. These are the same object by '
            f'prop:add; a disagreement is a wrong number in one of them, not '
            f'a tolerance.')


def test_the_factor_is_two_and_not_one(shared_additive_weak):
    """ THE NEGATIVE DIRECTION, and it is the half that was absent.

    A test asserting only `2*E0 == additive_error` passes if someone later
    "simplifies" both sides by dropping the 2 in `additive_error` -- so assert
    the rung itself is NOT the notion, and by how much.  The measured ratio is
    `2.000000000000` at every depth, and the depth-to-reach consequence at
    `eta = 1e-2` is `1.25` layers at `n = 8`.
    """
    e0 = LD.ladder(N, Q, tmax=max(DEPTHS))['E0 exact']
    for T in DEPTHS:
        want, got = shared_additive_weak[T], float(e0[T - 1])
        ratio = want/got
        assert abs(ratio - 2.0) < 1e-11, f'T={T}: ratio is {ratio!r}, not 2'
        assert abs(ratio - 1.0) > 0.5, (
            f'T={T}: the ladder rung now EQUALS the notion. Either the rung '
            f'gained the factor 2 or `additive_error` lost it; both are '
            f'wrong, and this assertion is here so that "the family agrees '
            f'with itself" cannot stand in for the definition.')


def test_ladder_notion_is_the_only_place_the_factor_is_applied(
        shared_additive_weak):
    """ `ladder_notion()` must BE the notion, and `ladder()` must not.

    The factor lives in exactly one function so that `grep NOTION_PER_TVD`
    finds every site.  If a second site appears, one of these two fails.
    """
    lt = LD.ladder(N, Q, tmax=max(DEPTHS))
    ln = LD.ladder_notion(N, Q, tmax=max(DEPTHS))
    assert set(lt) == set(ln)
    for T in DEPTHS:
        want = shared_additive_weak[T]
        assert abs(float(ln['E0 exact'][T - 1]) - want)/want < 1e-12
        assert abs(float(lt['E0 exact'][T - 1]) - want)/want > 0.4
    for r in LD.RUNGS:
        assert np.allclose(np.asarray(ln[r]), LD.NOTION_PER_TVD*np.asarray(lt[r]),
                           rtol=0, atol=0), (
            f'rung {r!r}: ladder_notion is not exactly NOTION_PER_TVD times '
            f'ladder. The factor is being applied somewhere else as well.')


def test_the_depth_cost_of_the_unit_is_what_the_records_say():
    """ The correction is `ln2` over the curve's LOCAL rate, not over
    `ln(1/lam_*)`, and the difference is half a layer at small `n`.

    Recorded on every corrected row as `correction_layers`; this pins that the
    field means what the docstrings say, and pins the ASYMPTOTIC value as a
    separate, weaker statement so that a reader who takes `0.7565` at `n = 8`
    is contradicted by a test rather than by a paragraph.
    """
    rows = [r for r in json.loads((REF/'ladder.json').read_text())
            ['additive_weak_depth']
            if r['notion'] == 'additive_weak' and r['eps'] == 1e-2]
    by = {r['n']: r for r in rows}
    assert abs(by[8]['correction_layers'] - 1.247) < 5e-3
    assert abs(by[1024]['correction_layers'] - 0.759) < 5e-3
    asym = np.log(2.0)/np.log(1.0/LD.lam_star(1024, 2))
    assert abs(asym - 0.7585) < 1e-3
    assert by[8]['correction_layers'] - asym > 0.4, (
        'the correction at n=8 is no longer well above its asymptotic value. '
        'The point of recording it per row is that the asymptotic number is '
        'the wrong one to use at small n.')


def test_no_additive_row_in_this_family_is_a_tvd_under_the_notion_name():
    """ The repository-level statement, over every reference file this
    family's additive stages write.

    THE SCOPE IS ROWS THAT CARRY A TARGET, and the scoping is the point rather
    than a convenience.  A row with `eps = None` is a diagnostic -- a
    detailed-balance residual, a `chi^2` slack, a Koenigs gate -- recorded
    under a notion name to say WHICH notion it is evidence about, not to be a
    value of it.  Those have no target and so no target unit, and demanding
    one would push a meaningless string onto them.  What must never happen is
    the row this file exists for: a row with a THRESHOLD whose unit is not
    written down.

    Two clauses, and the second is what makes the first meaningful:

    * every row whose `notion` is one of the four additive/measurable names
      AND which carries an `eps` target has an explicit `eps_unit`, and that
      unit names the DIAMOND norm;
    * every row whose notion ends `_tvd` carries a TVD `eps_unit`, so the
      kept-as-recorded half is labelled too and cannot drift back.

    `eps_unit` rather than `unit` on purpose: on a depth-to-reach row the
    VALUE is layers and the TARGET is the notion, and it is the target's unit
    that was wrong.  A single `unit` field cannot express the distinction,
    which is part of why nothing caught this.
    """
    notion_names = {'additive_weak', 'additive_strong',
                    'measurable_weak', 'measurable_strong'}
    checked, diagnostics = 0, 0
    for fname in ('ladder', 'residuals', 'mixed_chain', 'addstrong_deep'):
        blob = json.loads((REF/f'{fname}.json').read_text())
        for section, rows in blob.items():
            if not isinstance(rows, list):
                continue
            for r in rows:
                if not isinstance(r, dict) or 'notion' not in r:
                    continue
                nm = r['notion']
                if nm in notion_names:
                    if r.get('eps') is None:
                        assert 'unit' in r, (
                            f'{fname}:{section} has an {nm} diagnostic row '
                            f'with no `unit` on its own value: {r}')
                        diagnostics += 1
                        continue
                    assert 'eps_unit' in r, (
                        f'{fname}:{section} has an {nm} row with a target and '
                        f'no `eps_unit`. A target without its unit is exactly '
                        f'the row this test exists for: {r}')
                    assert 'diamond' in (r['eps_unit'] or ''), (
                        f'{fname}:{section} records {nm} at eps={r["eps"]!r} '
                        f'with eps_unit={r["eps_unit"]!r}. The notion is the '
                        f'diamond-norm distance, 2*max_b TVD (prop:add); a '
                        f'TVD must not be recorded under the notion name.')
                    checked += 1
                elif nm.endswith('_tvd'):
                    assert 'TVD' in (r.get('eps_unit') or ''), (
                        f'{fname}:{section} has a *_tvd row whose eps_unit is '
                        f'{r.get("eps_unit")!r}: {r}')
                    checked += 1
    assert checked > 1000 and diagnostics > 0, (
        f'{checked} targeted rows and {diagnostics} diagnostics were '
        f'examined; a zero on either side means a section is missing and this '
        f'test is passing vacuously')
