"""
The four depth-to-reach series behind `theory_revised.tex` section 2, and the
negative tests that show their gates can fire.

WHY THIS FILE EXISTS.  Two of the four series existed only as scratch scripts
until 2026-08-31: the document referenced figures the repo could not rebuild.
Persisting them fixes the reproducibility hole, but a persisted number is only
as good as the check that it is the right number -- and every failure mode here
is of this project's characteristic kind, a plausible wrong answer:

  * `mixed_chain.diagonal_curve` takes the ROW kernel `W`, not `W.T`.  The
    transpose returns 225.0 layers at `n = 128` where the truth is 191.212 --
    smooth, monotone in `n`, and **below its own round-off floor**, so the
    floor guard does not catch it.  Pinned below, in both directions: the
    corruption separates, AND the floor guard is shown NOT to be what catches
    it.  A guard credited with a catch it cannot make is worse than no guard.
  * past `floored_from` the curve is a flat constant and the crossing it
    reports is round-off, not a depth.  Every recorded value must be strictly
    below its own floor, or be `null`.
  * `anticoncentration` and `relative_weak` are claimed to have the same
    depth-to-reach.  The claim is true to 1.4e-14 layers on 38 of 39 shared
    sizes and FALSE by 1.39 layers at `n = 4`.  Both halves are pinned; a test
    of only the first half would license a caption that is wrong at one size.

`CONVENTIONS.md` section 6, tier 3.  Nothing here recomputes a large sweep --
the sweeps are the stages' job and they are capped; this file re-derives the
single `n = 128` cell (0.02 s) and otherwise reads what the stages wrote.
"""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

from families.perfect_matching import mixed_chain as MC

ROOT = Path(__file__).resolve().parent.parent
REF = ROOT/'families'/'perfect_matching'/'reference'
sys.path.insert(0, str(ROOT/'figures'))
import pm_series as S                                        # noqa: E402


def _section(fname, name):
    return json.loads((REF/f'{fname}.json').read_text())[name]


HOUSE = ('family', 'sector', 'notion', 'n', 'q', 'T', 'value', 'route',
         'generated_by', 'code_version', 'status', 'tolerance', 'cost_seconds')

SECTIONS = (('anticoncentration', 'depth', 43*2),
            ('ladder', 'additive_weak_depth', 15*2*2),
            ('mixed_chain', 'relative_strong', 15*3*2 + 1))


# ------------------------------------------------------------------ tier 1
@pytest.mark.parametrize('fname,name,count', SECTIONS)
def test_house_fields_present(fname, name, count):
    """ `CONVENTIONS.md` section 7: every record carries every field. """
    rows = _section(fname, name)
    assert len(rows) == count
    for r in rows:
        missing = [k for k in HOUSE if k not in r]
        assert not missing, f'{fname}:{name} row {r} is missing {missing}'
        assert r['family'] == 'perfect_matching'
        assert 'eps' in r, 'the target belongs on the row, not in its position'


@pytest.mark.parametrize('fname,name,count', SECTIONS)
def test_appended_not_rewritten(fname, name, count):
    """ The pre-existing sections of each file are still there.  Appending a
    stage must not disturb what other work already depends on. """
    blob = json.loads((REF/f'{fname}.json').read_text())
    prior = {'anticoncentration': ('curve', 'gate', 'ladder', 'regime'),
             'ladder': ('same_sign_ladder',),
             'mixed_chain': ()}[fname]
    for k in prior:
        assert k in blob and blob[k], f'{fname}:{k} lost'


def test_relative_strong_matches_the_written_numbers():
    """ `sec:f-relstrong` quotes four measured `eps=1` crossings.  They are the
    only external statement of this route's answer, so they are the gate. """
    quoted = MC.RELSTRONG_QUOTED
    got = {r['n']: r['value'] for r in _section('mixed_chain', 'relative_strong')
           if r['eps'] == 1.0 and r['coordinate'] == 'class'
           and r.get('corruption') is None}
    for n, ref in quoted.items():
        assert abs(got[n] - ref) < 5e-4, (
            f'n={n}: recorded {got[n]}, document {ref}. CHECK THE APPLIER '
            f'DIRECTION FIRST -- diagonal_curve takes W, not W.T.')


def test_no_crossing_is_recorded_at_or_past_its_floor():
    """ Past `floored_from` the ratio gauge returns a flat, plausible, wrong
    constant.  A value there must be `null`, never a number. """
    for r in _section('mixed_chain', 'relative_strong'):
        if r.get('corruption') is not None:
            continue
        fl = r['floored_from']
        if r['value'] is not None and fl is not None:
            assert r['value'] < fl, (
                f"n={r['n']} eps={r['eps']} coordinate={r['coordinate']}: "
                f"crossing {r['value']} at or past the floor {fl}")


def test_both_mixed_coordinates_agree_where_the_claim_says_they_do():
    """ Class mass and per-label mass differ by `m(1) = n`; `sec:f-relstrong`
    says it cancels.  TRUE for `n >= 24`; at `n = 8` the two differ by 5.1e-3
    layers at eps=1, so the range is part of the claim and is pinned here in
    BOTH directions. """
    rows = [r for r in _section('mixed_chain', 'relative_strong')
            if r.get('corruption') is None]
    v = {}
    for r in rows:
        v[(r['coordinate'], r['n'], r['eps'])] = r['value']
    ns = sorted({r['n'] for r in rows})
    for n in ns:
        for eps in MC.RELSTRONG_EPSS:
            a, b = v[('class', n, eps)], v[('label', n, eps)]
            if a is None or b is None:
                continue
            if n >= 24:
                assert abs(a - b) < 1e-8, f'n={n} eps={eps}: {a} vs {b}'
    # the refuted direction: they are NOT equal to that tolerance at n=8.
    assert abs(v[('class', 8, 1.0)] - v[('label', 8, 1.0)]) > 1e-4, (
        'the two coordinates now agree at n=8 to better than 1e-4 layers. '
        'That would be good news, but it means the range on the claim is '
        'stale -- remeasure it rather than widening this test.')


def test_anticoncentration_equals_relative_weak_except_at_n4():
    """ Both halves of `sec:rv-ac`'s figure caption. """
    d = S.relweak_depth()
    for eps, gap in d['agrees_to'].items():
        assert gap < 1e-9, f'eps={eps}: worst gap {gap} layers over n>=6'
    for eps, gap in d['n4_gap'].items():
        assert 1.3 < gap < 1.5, (
            f'n=4 at eps={eps} now differs by {gap} layers, not ~1.39. n=4 is '
            f'the documented exception (its argmax label is never (0,0)); a '
            f'change here is a change to the exception, not to a tolerance.')


def test_accessors_carry_the_sizes_the_captions_claim():
    assert len(S.anticon_depth()['n']) == 43
    assert len(S.relweak_depth()['n']) == 39
    assert len(S.addweak_depth()['n']) == 15
    rs = S.relstrong_depth()
    assert len(rs['n']) == 15
    assert rs['refusals'] == [], (
        'a crossing is now refused; the sec:rv-relstrong caption says "every '
        'crossing is below its round-off floor" and would no longer be true')


def test_measurable_weak_is_the_same_rows_not_a_second_computation():
    """ `prop:meas` is an equality at k=2.  Two curves here would be one
    number computed twice, and a figure showing them "agree" would be
    evidence about nothing. """
    rows = _section('ladder', 'additive_weak_depth')
    by = {}
    for r in rows:
        by.setdefault(r['notion'], {})[(r['n'], r['eps'])] = r['value']
    assert set(by) == {'additive_weak', 'measurable_weak'}
    a, m = by['additive_weak'], by['measurable_weak']
    assert a.keys() == m.keys()
    for k in a:
        assert a[k] == m[k], f'{k}: {a[k]} != {m[k]} -- bitwise, or not at all'


# ------------------------------------------------- tier 3, the negative tests
def test_the_transposed_applier_separates_and_the_floor_does_not_catch_it():
    """ The trap that shipped 225.0 for 191.212, and the guard that would NOT
    have stopped it.  Both clauses matter: the second is why the written-number
    gate exists at all. """
    n, q = 128, 2
    W = MC.weight_layer_matrix(n, q)
    Pi, lg = MC.weight_reference(n, q)
    smax = MC.relstrong_smax(n)
    good, _ = MC.diagonal_curve(W, Pi, lg, 1, smax)
    bad, bad_floor = MC.diagonal_curve(W.T, Pi, lg, 1, smax)
    tg = MC.crossing_log10(good, 1.0)
    tb = MC.crossing_log10(bad, 1.0)
    assert abs(tg - 191.212) < 5e-4
    assert tb is not None and abs(tb - tg) > 30, (
        f'the transposed applier returned {tb} against {tg}; the corruption '
        f'no longer separates, so this suite is not testing the direction')
    # THE SECOND CLAUSE, and it is the point: the wrong answer is BELOW its
    # own floor, so `floored_from` reports it as usable.
    assert bad_floor is not None and tb < bad_floor, (
        f'the transposed crossing {tb} is now at or past its floor '
        f'{bad_floor}. If that became true the floor guard WOULD catch this '
        f'corruption -- good, but the docstring above and the stage comment '
        f'that says it does not are then wrong and must be corrected.')


def test_the_marked_chain_transpose_also_separates():
    """ Same trap in the other coordinate; it was the one actually hit. """
    n, q = 128, 2
    M = MC.marked_layer_matrix(n, q)
    Pi, lg = MC.marked_reference(n, q)
    i11 = MC.marked_states(n).index((1, 1))
    smax = MC.relstrong_smax(n)
    good, _ = MC.diagonal_curve(M, Pi, lg, i11, smax)
    bad, _ = MC.diagonal_curve(M.T, Pi, lg, i11, smax)
    tg, tb = MC.crossing_log10(good, 1.0), MC.crossing_log10(bad, 1.0)
    assert abs(tg - 191.212) < 5e-4
    assert abs(tb - tg) > 30


def test_the_control_row_is_marked_and_cannot_reach_a_figure():
    """ The deliberate corruption is IN the reference file on purpose.  It must
    carry a status that no reader mistakes for a result, and every accessor
    must filter it. """
    rows = [r for r in _section('mixed_chain', 'relative_strong')
            if r.get('corruption') is not None]
    assert len(rows) == 1
    assert rows[0]['status'].startswith('[X]')
    for coord in ('class', 'label'):
        got = S.relstrong_depth(coordinate=coord)
        for eps, (n, y) in got['curves'].items():
            assert not np.isclose(y[n == 128], rows[0]['value']).any()
