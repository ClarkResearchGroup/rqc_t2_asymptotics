"""
THE ADDITIVE-WEAK DOMINANT **ROW** CLAIM, and the reduction that widened it.

WHAT MOVED.  `families/perfect_matching/ladder.py` evaluates `additive_weak` /
`measurable_weak` at the extremal row `h = 0`.  The notion is `2 max_b TVD`
over ALL same-sign rows (`prop:add`), so that row's dominance is a
dominant-label claim like any other -- and until 2026-08-31 its only evidence
was the dense `2^n` route, `n <= 14`, while the curve was plotted to
`n = 1024`.

The same-sign pair chain (`lumped.pair_layer_matrix` + `lumped.reference`,
driven by `phase13.pair_curve`) already propagates the WHOLE row from every
query weight `h`; it was only ever reduced with the RELATIVE readout
`max_C |P/Pi - 1|`.  The additive readout is the same propagation with a
different reduction, `sum_C (P[C] - Pi[C])^+` in MASS coordinates, so the
search over rows becomes exhaustive over all `n+1` weights wherever the chain
reaches -- `n = 80` today.

THE ONE FACT THAT IS NOT FREE, and the first test is about exactly it.  The
definition sums over `2^n` labels:

    TVD_b = sum_a (R_b(a) - pi_b(a))^+ .

`R_b` is constant on each `Stab(b)`-orbit and so is `pi_b`, so the SIGN of the
difference is constant on the orbit and the positive part commutes with the
lumping.  If it did not, `sum_C (P-Pi)^+` would differ from `sum_a (R-pi)^+`
by an amount that is positive, plausible and geometric in depth -- the
signature failure of this project.  `test_the_positive_part_commutes_...`
checks it PER WEIGHT, not only at the max, against a full `2^n` route that
shares neither the lumping, the reference, nor the reduction.

`CONVENTIONS.md` section 6: tier 1 (exact oracle at small `n`), tier 2
(cross-route agreement on a non-empty overlap), tier 3 (negative tests -- the
`n = 4` exception is pinned in the REFUTED direction, and the relative tie
tolerance is pinned against the absolute one that manufactured a tie).
"""

import json
from math import comb
from pathlib import Path

import numpy as np
import pytest

from families.perfect_matching import ladder as LD
from families.perfect_matching import lumped as LU
from families.perfect_matching import phase13 as P13
from families.perfect_matching import recursion, rows as RW
from shared import kernels as K_

ROOT = Path(__file__).resolve().parent.parent
REF = ROOT/'families'/'perfect_matching'/'reference'

Q = 2
GATE_N = (4, 6, 8)          # where the full 2^n route is affordable in a test
GATE_T = (1, 2, 3, 4, 8, 12)


def _blob(name, section):
    return json.loads((REF/f'{name}.json').read_text())[section]


@pytest.fixture(scope='module')
def dense_tvd_by_weight():
    """ `{n: {T: array of TVD per query WEIGHT}}` from the full `2^n` route.

    `rows.propagate` on `recursion.layer_matrix_recursive`, reduced by
    `rows.row_functionals`, which calls `shared.notions.row_functionals` --
    `sum_a max(K - H, 0)` over all `2^n` columns.  It shares with the pair
    chain the DEFINITION of the object and nothing built on it: no lumping, no
    class multiplicities, no `pi_label` closed form, no ratio gauge
    (`PATTERN.md` 0.1 on what an independent construction may share).

    One representative row per weight is enough because the row functional is
    constant on weight classes for this family -- `rows.py` asserts that
    separately and this file does not assume it, it only needs the
    representative to be a legitimate `b` of that weight, which it is.
    """
    out = {}
    for n in GATE_N:
        reps = RW.representative_rows(n)
        L = recursion.layer_matrix_recursive(n, Q, 'same')
        H = RW.haar_block(n, Q, 'same', reps)
        blocks = RW.propagate(L, reps, GATE_T)
        del L
        out[n] = {T: RW.row_functionals(blocks[T], H, reps)[0]
                  for T in GATE_T}
    return out


def _pair_tvd(n, depths):
    """ `(n+1, len(depths))` of `sum_C (P-Pi)^+` from the pair chain. """
    dp = LU.matching_dp(n, Q)
    out = np.zeros((n + 1, len(depths)))
    for h in range(n + 1):
        _, tvd, _, _ = P13.pair_readouts(n, Q, h, list(depths), dp)
        out[h] = tvd
    return out


# ----------------------------------------------- 1. the reduction is exact
def test_the_positive_part_commutes_with_the_lumping_per_weight(
        dense_tvd_by_weight):
    """ **The claim `pair_readouts` rests on, checked row by row.**

    Not "the maxima agree" -- that is the weaker statement and it survives a
    reduction that is wrong on the rows which do not win.  Every one of the
    `n+1` weights has to agree, at every depth, to the dense route's own
    roundoff floor `2^n eps_mach` (`shared.notions.row_functional_floor`).
    """
    floor_ok = 0
    for n in GATE_N:
        got = _pair_tvd(n, GATE_T)
        floor = (1 << n)*np.finfo(float).eps
        for i, T in enumerate(GATE_T):
            want = np.asarray(dense_tvd_by_weight[n][T], float)
            d = np.abs(got[:, i] - want)
            assert d.max() <= floor, (
                f'n={n}, T={T}: the lumped positive part differs from the '
                f'label-space one by {d.max():.3e} at weight '
                f'{int(d.argmax())}, against the dense route\'s floor '
                f'{floor:.3e}. The positive part does NOT commute with the '
                f'lumping, and every additive number from the pair chain is '
                f'wrong by an amount that decays geometrically and looks '
                f'like a good approximation.')
            floor_ok += 1
    assert floor_ok == len(GATE_N)*len(GATE_T)


def test_the_lumped_route_is_not_trivially_the_dense_one():
    """ TIER 3: the overlap is non-empty AND the two routes are different.

    A cross-route test whose two sides are the same code is not a cross-route
    test.  The pair chain at `n = 8` carries at most `(h+1)(n-h+1)` states
    against the dense route's `2^n = 256` columns, and the state counts differ
    at every weight -- asserted, so that a future refactor which quietly
    routes one through the other fails here rather than passing everywhere.
    """
    n = 8
    sizes = [len(LU.classes(n, h)[0]) for h in range(n + 1)]
    assert max(sizes) < (1 << n)
    assert min(sizes) >= 1
    assert len(set(sizes)) > 1


# ------------------------------------------- 2. the gate against the record
def test_addgate_reproduces_the_dense_notion_argmax_and_tie_count():
    """ TIER 2, on the recorded artifact: `phase13.json:addgate` against
    `all_notions.json`.

    Three comparisons, because each catches something the others do not: the
    VALUE (a wrong reduction), the ARGMAX WEIGHT (a swapped row), and the
    LABEL TIE COUNT (a wrong class multiplicity -- the only one of the three
    that reads `m(C)` on both sides).
    """
    rows = [r for r in _blob('phase13', 'addgate') if r['n'] is not None]
    assert rows, 'addgate has no cells; the gate cannot fire'
    dense = {}
    an = json.loads((REF/'all_notions.json').read_text())
    for sec in ('sweep', 'sweep_fast'):
        for r in an.get(sec, ()):
            if r['q'] == 2:
                dense.setdefault((r['n'], r['T']), {})[r['notion']] = r
    seen = set()
    for r in rows:
        d = dense[(r['n'], r['T'])]
        assert abs(r['value'] - d['additive_weak']['value']) <= r['tolerance']
        assert d['arg_additive_same']['value'] == r['dense_arg_label']
        assert bin(r['dense_arg_label']).count('1') in r['argmax_h']
        assert d['ties_additive_same']['value'] == r['argmax_label_ties']
        seen.add(r['n'])
    assert seen == {4, 6, 8, 10, 12, 14}, (
        f'the gate covers {sorted(seen)}; the dense route reaches '
        f'{{4,6,8,10,12,14}} and agreement on a shrunken overlap is not '
        f'agreement (PATTERN.md 1.3).')


def test_n4_is_the_exception_and_stays_one():
    """ **THE REFUTED DIRECTION.**  `n = 4` is where `h = 0` is NOT the
    additive argmax: the winner is the weight-2 class, all `C(4,2) = 6` of it,
    and `h = 0` is the runner-up.

    Pinned as a failure so that a route which "improves" it into `h = 0` fails
    here.  `PATTERN.md` 2.2: an exception silently cropped stops being an
    exception and becomes a shorter range.
    """
    got = _pair_tvd(4, (1, 2, 4, 8, 12))
    for i in range(got.shape[1]):
        hs, ties, margin, ru = P13._add_argmax(got[:, i], 4)
        assert hs == (2,), f'the n=4 additive argmax is {hs}, not (2,)'
        assert ties == 6, f'{ties} tied labels at n=4, not C(4,2)=6'
        assert 0 not in hs
        assert margin > 1.0
    assert LD.DOMINANT_ROW_EXCEPTIONS == (4,)
    ok, bad = LD.add_row_claim()
    assert bad == (4,) and 4 not in ok


# ------------------------------------------------ 3. the sweep's own claims
def test_the_sweep_argmax_is_one_set_at_every_depth():
    """ `argmax_h_sets_seen == 1`: the argmax does not move with depth.

    An argmax that moved would make "the extremal row" a depth-dependent
    object and `ladder.py`'s single curve would not be the notion at any
    depth but one.  Recorded over `T = 1..96`.
    """
    rows = _blob('phase13', 'addsweep')
    by = {}
    for r in rows:
        by.setdefault(r['n'], {})[r['notion']] = r['value']
    assert len(by) >= 20, f'the sweep covers only {sorted(by)}'
    for n, d in sorted(by.items()):
        assert d['argmax_h_sets_seen'] == 1, (
            f'n={n}: {d["argmax_h_sets_seen"]} distinct argmax sets over '
            f'T=1..96. The dominant row moves with depth.')
        if n == 4:
            assert d['argmax_h'] == [2] and d['argmax_label_ties'] == 6
        else:
            assert d['argmax_h'] == [0, n], (
                f'n={n}: argmax weights {d["argmax_h"]}, not [0, {n}]')
            assert d['argmax_h_ties'] == 2
            assert d['argmax_label_ties'] == 2, (
                f'n={n}: {d["argmax_label_ties"]} tied LABELS. The two tied '
                f'weights are 0 and n, each a single label, so the label '
                f'count is 2 -- audit F49 is this number quoted as a class '
                f'count and vice versa.')
            assert d['argmax_label_ties'] == comb(n, 0) + comb(n, n)


def test_every_reported_argmax_carries_a_margin_above_one():
    """ **An argmax without a margin does not extrapolate.**

    Every `(n, T)` cell records `d(argmax)/d(runner-up)`.  The assertion is
    that it exists, exceeds 1, and -- the part that matters -- that the
    closest call is recorded rather than smoothed: the tightest margin on the
    whole grid is at `T = 1` and is `1.0048` at `n = 70`.
    """
    rows = [r for r in _blob('phase13', 'addsweep')
            if r['notion'] == 'additive_argmax_margin']
    assert rows
    worst = min(rows, key=lambda r: r['value'])
    for r in rows:
        assert r['value'] > 1.0, (
            f'n={r["n"]}, T={r["T"]}: margin {r["value"]}, so the recorded '
            f'argmax is not strictly the argmax')
        assert r['runner_up_h'] is not None
    assert worst['T'] == 1, (
        f'the tightest margin is now at T={worst["T"]}, not T=1. The claim '
        f'that the head of the curve is the hard case has changed and the '
        f'reported range should say so.')
    assert 1.0 < worst['value'] < 1.02, (
        f'the tightest margin on the grid is {worst["value"]} at n='
        f'{worst["n"]}; recorded as 1.0048 at n=70. A move here is the '
        f'closing of the claim, not noise.')


def test_the_complement_symmetry_is_measured_not_assumed():
    """ `tvd_h == tvd_{n-h}`, because `R_b = R_{b^c}`: the same-sign edge
    kernel sends `00` and `11` to the same distribution and leaves a
    disagreeing pair disagreeing, so complementing `b` changes nothing.

    It is what makes the argmax `{0, n}` a two-LABEL tie rather than two
    independent winners, and it is checked rather than used.
    """
    rows = [r for r in _blob('phase13', 'addsweep')
            if r['notion'] == 'complement_residual']
    assert rows
    assert max(r['value'] for r in rows) < 1e-13
    got = _pair_tvd(8, (1, 4, 12))
    assert np.abs(got - got[::-1]).max()/got.max() < 1e-14


def test_the_curve_is_above_its_roundoff_floor_everywhere_reported():
    """ Floor AND plateau, both, per `PATTERN.md` 0.6 item 6.

    Floor: `max_h tvd` is a sum of non-negative terms `Pi[C] u[C]^+` with
    `sum_C Pi[C] = 1`, so its absolute roundoff is at most
    `eps_mach max_h max_C |u|`; `headroom_min` is the reported value over that
    bound, at its worst depth.  Plateau: the `h = 0` curve's local decay rate
    over the last 20 depths.  The floor alone is insufficient -- upstream has
    an `n = 4` curve that drifted back ABOVE its floor while being noise.
    """
    by = {}
    for r in _blob('phase13', 'addsweep'):
        by.setdefault(r['n'], {})[r['notion']] = r['value']
    for n, d in sorted(by.items()):
        assert d['headroom_min'] > 100.0, (
            f'n={n}: the worst-depth headroom is {d["headroom_min"]:.2e}. '
            f'The additive readout is approaching its own roundoff bound and '
            f'the reach of this route is set by that, not by memory.')
        assert d['headroom_min_T'] == 1
        assert d['rho_plateau_spread'] < 1e-11, (
            f'n={n}: the local decay rate is not flat over the last 20 '
            f'depths (spread {d["rho_plateau_spread"]:.2e})')


# ---------------------------------------------- 4. the tolerance, pinned
def test_the_tie_tolerance_must_be_relative_and_the_absolute_one_is_refuted():
    """ TIER 3, on a defect this pass actually made.

    The TVD curve reaches `1e-26` by `T = 96` at `n = 4`.  An ABSOLUTE tie
    test `col >= top - 1e-12` therefore declares every weight tied from about
    `T = 48` -- a statement about the constant, not about the family.  Both
    directions are pinned: the relative test must give `(2,)` there, and the
    absolute one must give the full set, so that "use a relative tolerance"
    cannot be un-learned silently.
    """
    got = _pair_tvd(4, (48,))[:, 0]
    hs, ties, _, _ = P13._add_argmax(got, 4)
    assert hs == (2,) and ties == 6
    top = got.max()
    absolute = tuple(h for h in range(5) if got[h] >= top - 1e-12)
    assert absolute == (0, 1, 2, 3, 4), (
        'the absolute tolerance no longer manufactures a tie at n=4, T=48. '
        'Either the curve moved or the values did; re-measure before '
        'relaxing the relative test.')


def test_assert_tie_gap_refuses_a_column_the_constant_would_decide():
    """ A guard never shown to fire is worth what no guard is worth.

    Planted: a runner-up `1e-9` below the top -- above `ADD_TIE_REL` so the
    tie test excludes it, but far too close for that exclusion to mean
    anything.  `assert_tie_gap` must refuse; and it must NOT refuse the real
    columns, which is the other half.
    """
    col = np.array([1.0, 1.0 - 1e-9, 0.5, 0.4, 0.3])
    hs, _, _, _ = P13._add_argmax(col, 4)
    assert hs == (0,)
    with pytest.raises(AssertionError, match='refused band'):
        P13.assert_tie_gap(col, hs, 'planted')
    for n in (4, 8):
        got = _pair_tvd(n, (1, 4, 12))
        for i in range(got.shape[1]):
            hs, _, _, _ = P13._add_argmax(got[:, i], n)
            P13.assert_tie_gap(got[:, i], hs, f'n={n}')


def test_addteeth_fired_and_the_dropped_orbit_is_caught_by_the_TIE_COUNT():
    """ The four lumping corruptions, read on the ADDITIVE output.

    The finding worth pinning: `C4` (a dropped orbit) leaves the reported
    VALUE unchanged to `1.3e-15` -- the corrupted `h = 0` chain falls below
    the clean `h = n` one, which then attains the same maximum -- and shows up
    only as a change of ARGMAX SET, from `[0, 8]` to `[8]`.  A route that
    recorded the value and not the tie count would see nothing.
    """
    rows = {r['notion']: r for r in _blob('phase13', 'addteeth')}
    assert rows['addteeth_C0_clean']['value'] == 0.0
    assert rows['addteeth_C0_clean']['argmax_h'] == [0, 8]
    assert not rows['addteeth_C0_clean']['guards_fired']
    for name in ('C1_pi_no_multiplicity', 'C2_density_transition',
                 'C3_pi_no_multiplicity_renormalised'):
        r = rows[f'addteeth_{name}']
        assert r['value'] > 0.5, f'{name} moves the value by only {r["value"]}'
        assert r['guards_fired']
    c4 = rows['addteeth_C4_dropped_orbit']
    assert c4['value'] < 1e-12, (
        'C4 now moves the additive VALUE. That is a stronger result than the '
        'one recorded and the comment above should be re-measured, not '
        'quietly kept.')
    assert c4['argmax_h'] == [8], (
        'C4 no longer moves the argmax either, which would leave the dropped '
        'orbit invisible to both halves of this readout.')
    assert 'cover' in c4['guards_fired']


# --------------------------------------- 5. what the figure layer consumes
def test_the_series_carries_the_widened_claim_and_reads_it_from_the_data():
    """ `figures/pm_series.py::addweak_depth` must expose
    `label_claim_sizes`, and it must come FROM the reference rather than from
    a literal -- `figures/form_pm.py` hard-coded `(4, 6, 8, 10, 12, 14)` and a
    hard-coded range is how a claim outlives its evidence.
    """
    from figures import pm_series as S
    d = S.addweak_depth()
    sizes = d['label_claim_sizes']
    assert 4 not in sizes and d['label_claim_exceptions'] == [4]
    assert min(sizes) == 6 and max(sizes) == 80
    assert set(sizes) == set(range(6, 81, 2))
    assert 'addsweep' in d['label_claim_route']
    ok, _ = LD.add_row_claim()
    assert tuple(sizes) == ok


def test_rows_past_the_verified_range_are_not_labelled_as_holding():
    """ Past `n = 80` the dominant-ROW claim is UNCHECKED, and `None` is the
    honest value -- not `True`.

    Before this pass every row said `label_claim_holds=True` up to `n = 1024`
    while the figure drew those points as unverified.  Two artifacts
    disagreeing, neither asserting.
    """
    rows = [r for r in _blob('ladder', 'additive_weak_depth')
            if r['notion'] == 'additive_weak']
    assert rows
    for r in rows:
        if r['n'] == 4:
            assert r['label_claim_holds'] is False
            assert r['label_claim_verified'] is True
            assert 'LOWER BOUND' in r['status']
        elif r['n'] <= 80:
            assert r['label_claim_holds'] is True
            assert r['label_claim_verified'] is True
        else:
            assert r['label_claim_holds'] is None, (
                f'n={r["n"]} is past the verified range and still claims the '
                f'dominant row holds')
            assert r['label_claim_verified'] is False
            assert 'LOWER BOUND' in r['status']
        assert r['label_claim_route']


def test_the_units_are_on_every_additive_row():
    """ TWO unit fields, never one: `unit` for `value`, `eps_unit` for the
    target.  The half that was wrong on 2026-08-31 was the target's.
    """
    for section in ('addgate', 'addsweep'):
        for r in _blob('phase13', section):
            assert 'unit' in r and r['unit'], (section, r['notion'])
            if r.get('eps') is not None:
                assert r['eps_unit'] == LD.NOTION_UNIT
    depth = [r for r in _blob('phase13', 'addsweep')
             if str(r['notion']).startswith('depth_to_reach')]
    assert depth
    for r in depth:
        assert r['unit'] == LD.LAYERS
        assert r['eps_unit'] == LD.NOTION_UNIT
