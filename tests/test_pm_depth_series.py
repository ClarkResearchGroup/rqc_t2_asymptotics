"""
The four depth-to-reach series behind `theory.tex`'s "Asymptotic forms in full", and the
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

EPS9 = tuple(10.0**-k for k in range(1, 10))


def _section(fname, name):
    return json.loads((REF/f'{fname}.json').read_text())[name]


HOUSE = ('family', 'sector', 'notion', 'n', 'q', 'T', 'value', 'route',
         'generated_by', 'code_version', 'status', 'tolerance', 'cost_seconds')

# Counts, not ranges.  A count is what catches a stage that half-ran; an
# inequality is what lets one quietly shrink.  The 2026-08-31 pass added
# n = 4, 6, 10, 12 to three sweeps (they are where the dense 2^n route can
# check the label claims) and split the additive-weak rows into a NOTION
# section and a kept TVD one, so every count here moved -- deliberately.
#
# The 2026-08-31 EVENING pass added `n = 14` to all four series.  It is the
# LARGEST size in the dominant-label claim's verified window and it was absent
# from three of the four -- each grid jumped `12 -> 16`, so the series looked
# complete on its own grid while missing the one point that carries no
# assumption.  `ensemble.assert_series_covers_label_claim` is now the guard
# and `test_pm_stab_chain.py` runs it on all four grids; these counts are the
# consequence.
#
# The 2026-08-31 NIGHT pass added `n = 80` -- the TOP of the verified range,
# and on three of these series the grid stepped straight over it (`64 -> 96`,
# `64 -> 128`), so the largest point drawable as the notion was `64` for a
# grid reason and not a verification one.  `ladder` also gained `72, 76`, so
# the top of the verified band is visible rather than inferred from one point.
SECTIONS = (('anticoncentration', 'depth', 43*2),
            ('ladder', 'additive_weak_depth', 23*2*2),
            ('ladder', 'additive_weak_depth_tvd', 23*2*2),
            ('mixed_chain', 'relative_strong', 20*3*2 + 1),
            # 22 sizes x 2 targets x 2 notions, + 2 multiplicity controls,
            # + 4 chi^2-bridge slack rows, + 1 floor probe, + 2 transposed
            ('mixed_chain', 'additive_strong', 22*2*2 + 2 + 4 + 1 + 2),
            ('mixed_chain', 'additive_strong_eps', 3*9*2),
            # 16 sizes x 20 targets x 2 notions, per q
            ('addstrong_deep', 'deep_q2', 16*20*2),
            ('addstrong_deep', 'deep_q3', 16*20*2),
            ('addstrong_deep', 'deep_q5', 16*20*2))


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
             # `additive_weak_depth_tvd` is the notion-unit correction's
             # receipt: the values `additive_weak_depth` held before
             # 2026-08-31, kept so nothing that cites one finds it gone.
             'ladder': ('same_sign_ladder', 'additive_weak_depth_tvd'),
             'mixed_chain': ('relative_strong',),
             'addstrong_deep': ('gates',)}[fname]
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
    assert len(S.addweak_depth()['n']) == 23
    assert len(S.addweak_depth(unit='tvd')['n']) == 23
    assert len(S.addstrong_depth()['n']) == 22
    assert len(S.addstrong_depth(epss=EPS9,
                                 section='additive_strong_eps')['n']) == 3
    for q in (2, 3, 5):
        assert len(S.addstrong_zero_depth(q)['n']) == 16
    rs = S.relstrong_depth()
    assert len(rs['n']) == 20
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


# ------------------------------------------------ the additive-strong series
def test_additive_strong_matches_the_2n_route():
    """ GATE 1 of `stage_additive_strong`, re-run here on the three sizes the
    enumerating route reaches in milliseconds.  The marked chain and the
    `2^n` route share the definition of the object and nothing built on it,
    which is what makes this a gate rather than a restatement (`PATTERN.md`
    0.1).  Worst measured 1.12e-13; the gate is 1e-11. """
    blob = json.loads((REF/'all_notions.json').read_text())
    rec = {(r['n'], r['T']): r['value'] for sec in ('sweep', 'sweep_fast')
           for r in blob[sec]
           if r['notion'] == 'additive_strong' and r['q'] == 2}
    worst, where = 0.0, None
    for n in (4, 6, 8):
        cur = MC.addstrong_curve(n, 2, smax=12)
        for T in range(1, 13):
            v = rec[(n, T)]
            if v == 0.0:
                assert cur['y'][T - 1] == 0.0
                continue
            d = abs(float(cur['y'][T - 1]) - v)/abs(v)
            if d > worst:
                worst, where = d, (n, T)
    assert worst < 1e-11, (
        f'the marked chain misses the 2^n route by {worst:.3e} at n/T={where}. '
        f'CHECK THE APPLIER DIRECTION (P @ M, not P @ M.T) and that the '
        f'readout is 2*positive-part in MASS coordinates.')


def test_the_additive_label_claim_holds_and_keeps_its_exception():
    """ The route propagates ONE label.  `PATTERN.md` section C 2.1: the
    additive argmax is a different claim from the relative one and does not
    inherit its range, so the claim is read out of `all_notions.json` and
    raised on.  Both directions: it holds at n = 4, 6, 8, 10, 12, 14, and
    n = 2 is still the exception (Pauli support 2, sectors tie).

    THE RANGE IS PINNED AS A TUPLE, NOT AS A LOWER BOUND, and when it widened
    on 2026-08-31 this test failed -- correctly.  n = 10 and 12 were always
    inside the dense route's reach; they were being ERASED from
    `all_notions.json` because `stage_sweep_fast` replaced its section instead
    of merging, so whichever of the two `sweep_fast` stages ran last won.
    `all_notions._merge_fast` is the fix.  Widening this tuple to an
    inequality would have made the same test unable to notice the reverse. """
    claim = MC.assert_additive_label_claim()
    assert claim['sizes'] == (4, 6, 8, 10, 12, 14) and claim['count'] == 72
    blob = json.loads((REF/'all_notions.json').read_text())
    arg = {(r['n'], r['T']): r['value'] for r in blob['sweep']
           if r['notion'] == 'arg_additive_mixed' and r['q'] == 2}
    sec = {(r['n'], r['T']): r['value'] for r in blob['sweep']
           if r['notion'] == 'strong_sector_additive' and r['q'] == 2}
    assert 2 - bin(arg[(2, 4)]).count('1') == 2 and sec[(2, 4)] == 'tie', (
        'n=2 no longer looks like the recorded exception. That is a change to '
        'the claim, not to a tolerance -- remeasure the range.')


@pytest.mark.parametrize('section', ('additive_strong', 'additive_strong_eps'))
def test_no_addstrong_crossing_sits_within_50x_of_its_floor(section):
    """ The refusal `relative_strong` did not need.  This readout is an `l1`
    sum with cancellation in every term, so below the floor it returns a
    smooth plausible number rather than visibly stopping; every recorded
    value must clear the measured floor by FLOOR_MARGIN and sit strictly
    before `floored_from`. """
    for r in _section('mixed_chain', section):
        if r.get('corruption') or r.get('control'):
            continue
        if r['readout'] != 'depth_to_reach_exact' or r['value'] is None:
            continue
        assert r['eps'] >= MC.FLOOR_MARGIN*r['floor'], (
            f"n={r['n']} eps={r['eps']}: target is within "
            f"{r['eps']/r['floor']:.1f}x of the floor {r['floor']:.2e}")
        assert r['value'] < r['floored_from'], (
            f"n={r['n']} eps={r['eps']}: crossing {r['value']} at or past the "
            f"floor index {r['floored_from']}")


def test_the_floor_probe_is_refused_and_the_controls_are_marked():
    """ A guard never shown to fail is not a guard.  The stage records a
    target deliberately at 10x the floor, inside the 50x band, and it must be
    a refusal; the two corruption controls must be unmistakably marked. """
    rows = _section('mixed_chain', 'additive_strong')
    probe = [r for r in rows if r.get('control')]
    assert len(probe) == 1 and probe[0]['value'] is None
    assert probe[0]['status'].startswith('[X]')
    assert 'within' in probe[0]['status']
    bad = [r for r in rows if r.get('corruption')]
    assert len(bad) == 4                      # 2 multiplicity + 2 transposed
    for r in bad:
        assert r['status'].startswith('[X]')
    d = S.addstrong_depth()
    for eps, (n, y) in d['curves'].items():
        assert not np.isnan(y).any()


def test_the_transposed_applier_separates_on_this_readout_too():
    """ `PATTERN.md` 0.6 item 1.  Unlike the relative-strong route -- where
    the transposed answer sits BELOW its own floor and only the written-number
    gate catches it -- here `sum P` leaves 1 at once, so the floor's drift term
    reaches 1.0 and the crossing is refused as well.  BOTH clauses are pinned,
    because a report that credits only the floor would be wrong at n=8 and a
    report that credits only the gate would be wrong at n=128. """
    b8 = MC.addstrong_curve(8, 2, smax=12, transpose=True)
    v8 = MC.ADDSTRONG_QUOTED[(8, 1)]
    assert abs(float(b8['y'][0]) - v8)/v8 > 0.1
    bad = MC.addstrong_curve(128, 2, transpose=True)
    assert bad['floor'] > 0.5, (
        'the transposed applier no longer inflates the floor. If that became '
        'true the floor guard would stop catching it and only the written-'
        'number gate would remain -- correct the docstrings that say otherwise '
        'rather than widening anything.')
    assert MC.addstrong_crossing(bad, 1e-2)[0] is None


@pytest.mark.parametrize('section', ('additive_strong', 'additive_strong_eps'))
def test_measurable_strong_is_the_same_rows_not_a_second_computation(section):
    """ `prop:meas` at k=2 is an equality.  Two computations here would be one
    number computed twice. """
    by = {}
    for r in _section('mixed_chain', section):
        if r.get('corruption') or r.get('control'):
            continue
        if r['readout'] != 'depth_to_reach_exact':
            continue
        by.setdefault(r['notion'], {})[(r['n'], r['eps'])] = r['value']
    assert set(by) == {'additive_strong', 'measurable_strong'}
    a, m = by['additive_strong'], by['measurable_strong']
    assert a.keys() == m.keys()
    for k in a:
        assert a[k] == m[k], f'{k}: {a[k]} != {m[k]} -- bitwise, or not at all'


def test_the_eps_residual_plateaus_in_n_and_does_not_settle_in_eps():
    """ The object `sec:rv-addstrong`'s eps sweep exists for, pinned in BOTH
    directions and with the over-reading it invites ruled out.

    * PLATEAU IN n: the residual moves by at most 0.19 layers from n=256 to
      n=4096 at any target.
    * NOT SETTLED IN eps: it moves by 1.90 layers from 1e-1 to 1e-9 at
      n=4096, and the increments (-0.54 ... -0.11) are still 0.11 layers per
      decade at the last one.

    **This is not a test that the spread diverges, and it must not become
    one.** A convergent 3-parameter fit matches these nine points as well as a
    divergent 2-parameter one (rms 0.0256 vs 0.0247); the data does not
    discriminate, so what is pinned is the measurement.
    """
    d = S.addstrong_depth(epss=EPS9, section='additive_strong_eps')
    r4096 = {eps: float(d['resid'][eps][1][-1]) for eps in EPS9}
    want = [-1.3107, -1.8483, -2.1948, -2.4504, -2.6548, -2.8256, -2.9718,
            -3.0996, -3.2113]
    for eps, w in zip(EPS9, want):
        assert abs(r4096[eps] - w) < 5e-4, f'eps={eps}: {r4096[eps]} vs {w}'
    assert abs((r4096[1e-1] - r4096[1e-9]) - 1.9006) < 1e-3
    for eps in EPS9:
        n, r = d['resid'][eps]
        assert abs(r.max() - r.min()) < 0.19, (
            f'eps={eps}: the residual moves by {abs(r.max()-r.min()):.4f} '
            f'layers over n=256..4096, so it is no longer a plateau in n and '
            f'the eps sweep is not measuring what its docstring says')
    last = r4096[1e-8] - r4096[1e-9]
    assert 0.10 < abs(last) < 0.13, (
        f'the last decade moves by {abs(last):.4f} layers. If that went to '
        f'zero the spread WOULD have settled and the wording everywhere must '
        f'change; if it grew, so must the range the claim is stated on.')


# ------------------------- the second series invariant: a common small-n core
#
# WHY A SECOND ONE.  `ensemble.assert_series_covers_label_claim` is keyed on a
# series' dominant-LABEL claim and `test_pm_stab_chain.py` runs it on the four
# grids that have one.  `lambda_*` has none -- it is an eigenvalue of the shell
# chain, not a max over labels -- so that guard has nothing to key on, never
# looked at it, and it was the one PM series still missing `n = 14` after the
# 2026-08-31 pass added `n = 14` everywhere the guard could see.  This test is
# keyed on the ACCESSORS instead: whatever `figures/pm_series.py` exposes as a
# series, with no required arguments, must carry the family's small-`n` core.
# So a new series is covered the day it is written rather than the day someone
# remembers to list it.

#: Accessors that legitimately start above the core, WITH the reason.  An
#: exemption is a sentence someone has to write; a hole is not.  The names are
#: checked to exist below, so a rename cannot silently exempt something else.
CORE_EXEMPT = {
    'anticon_amplitude':
        "the amplitude form 2 sqrt(gamma n / 2 pi) has its own verified range, "
        "n = 32..512 (README, 'the same-sign weak AMPLITUDE'); at n = 8 the "
        "ratio is 0.479 because the interior Koenigs value is 4.3x under-built. "
        "The small-n points would be plotted against a form that does not hold "
        "there, which is a different defect from the one this check prevents.",
    'addweak_residual':
        "residuals.json:additive is a deliberately coarse large-n grid "
        "(n = 8, 32, ... 1024) for the E5 - E0 depth residual, and E5 contains "
        "the same amplitude form with the same n >= 32 range. Nothing on it is "
        "read at small n.",
}


def _core_accessors():
    """ Every zero-required-argument accessor `pm_series` defines, by name.

    Enumerated rather than listed: a listed set is the failure this whole
    check exists to prevent, one level up.  The `form_fn` helpers take a
    required `n`, so the signature test is what separates a series from a
    formula.
    """
    import inspect
    out = []
    for name, fn in inspect.getmembers(S, inspect.isfunction):
        if name.startswith('_') or fn.__module__ != 'pm_series':
            continue
        sig = inspect.signature(fn)
        if any(p.default is p.empty for p in sig.parameters.values()):
            continue
        out.append(name)
    return sorted(out)


def test_the_accessor_enumeration_finds_the_series_it_should():
    """ The enumeration is the load-bearing part, so it is checked in both
    directions: it must find every series the README's panel table names, and
    it must not sweep up the `*_form` helpers. """
    names = set(_core_accessors())
    for want in ('rate', 'anticon_depth', 'relweak_depth', 'addweak_depth',
                 'addstrong_depth', 'addstrong_zero_depth', 'relstrong_depth'):
        assert want in names, f'{want} is no longer being checked'
    assert not [n for n in names if n.endswith('_form')]
    assert set(CORE_EXEMPT) <= names, (
        f'exempted accessors that do not exist: '
        f'{sorted(set(CORE_EXEMPT) - names)}. A stale exemption name exempts '
        f'nothing and hides that it exempts nothing.')


@pytest.mark.parametrize('name', _core_accessors())
def test_every_pm_series_carries_the_small_n_core(name):
    """ `families/perfect_matching/ensemble.py`'s second invariant, applied to
    whatever `pm_series` currently exposes. """
    from families.perfect_matching import ensemble as E
    if name in CORE_EXEMPT:
        pytest.skip(CORE_EXEMPT[name])
    E.assert_series_covers_small_n_core(getattr(S, name)()['n'],
                                        f'pm_series.{name}')


def test_the_small_n_core_check_fires_on_the_grid_that_got_past_the_old_one():
    """ The control, on a SYNTHETIC grid rather than on project state: this is
    `lambda_*`'s size list as it stood before the evening of 2026-08-31, which
    `assert_series_covers_label_claim` cannot see and this one must. """
    from families.perfect_matching import ensemble as E
    with pytest.raises(AssertionError) as e:
        E.assert_series_covers_small_n_core((4, 6, 8, 10, 12, 16, 24),
                                            'control')
    assert '14' in str(e.value)
    with pytest.raises(AssertionError):
        E.assert_series_covers_small_n_core((4, 6, 8, 10, 12, 14), 'control')
