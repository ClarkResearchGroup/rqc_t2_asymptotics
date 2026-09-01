"""
The `(j,i)` stabiliser chain, pinned against the dense `2^n` route and against
its own corruption controls.

WHAT IS BEING PROTECTED.  `families/perfect_matching/stab_chain.py` claims to
compute the mixed sector's PER-LABEL diagonal `K^T(b,b)` and per-label row
`l1` functional EXACTLY, at every Pauli support `h`, in `(h+1)(n-h+1)` states
instead of `2^n`.  "Exactly" is the whole content: if it were an approximation
the strong notions would still look fine, because every downstream reader of
this family compares the family against itself.

Three tiers, per `CONVENTIONS.md` section 6:

* tier 1 -- the exact oracle.  The dense `2^n` route at `n = 8`, every `h`,
  both readouts, in the units the two routes actually share (see below).
* tier 2 -- structural identities that do not need the oracle: row
  stochasticity, detailed balance, the orbit partition `sum_O m(O) = 2^n`, the
  all-ones row contributing exactly `0`, and the `h = 1` collapse onto
  `mixed_chain.py`'s independently-derived `(k,s)` chain.
* tier 3 -- negative tests.  Four deliberate corruptions, each asserted to be
  REJECTED, and one asserted to be INVISIBLE -- because a gate's blind spot is
  a fact about the gate and belongs in the pinned record, not in a comment.

THE UNIT OF THE COMPARISON.  Both routes compute `K^T(b,b)`, a probability.
The relative deviation divides it by `pi(b)`, which is `10^-4` and smaller
here, so a relative comparison divides the dense route's `eps_mach` absolute
error by `pi(b)` too.  Asserting relatively fails on correct data at
`q = 3, n = 8, h = 7, T = 12` (`1.3e-8` relative, `1.6e-17` absolute).  The
assertions below are in absolute units for that reason and the reason is the
test's subject, not its incidental setup.

`n = 8` at `q = 2` and `q = 3`; the whole file is a few seconds.
"""

import numpy as np
import pytest

from families.perfect_matching import stab_chain as SC

N = 8
DEPTHS = (1, 2, 4, 8, 12)


# ------------------------------------------------------- tier 1: the oracle
@pytest.mark.parametrize('q', [2, 3])
def test_matches_dense_route_at_every_h(q):
    """ Every `h = 0..n`, both notions, against the full `2^n` kernel. """
    ed, et, erel, table, gram = SC.gate_dense(N, q, DEPTHS)
    tol = SC._GATE_TOL(N)
    assert ed <= tol['diagonal_abs'], f'diagonal off by {ed:.3e}'
    assert et <= tol['tvd_abs'], f'TVD off by {et:.3e}'
    assert erel <= tol['relative_on_live_cells'], f'relative {erel:.3e}'
    assert len(table) == (N + 1)*len(DEPTHS)


@pytest.mark.parametrize('q', [2, 3])
def test_global_pair_max_is_the_global_diagonal_max(q):
    """ Gram / half A, MEASURED on the dense route rather than assumed.

    `theory/convergence_reductions.tex` `lem:gramcollapse` derives it; this
    checks the derivation's instance, so that the chain's diagonal-only output
    is known to be the pair max here and not merely believed to be.
    """
    _, gram = SC.dense_reference(N, q, DEPTHS)
    for T, (pair, diag) in gram.items():
        assert abs(pair/diag - 1.0) <= 1e-12, f'T={T}: {pair!r} vs {diag!r}'


def test_strong_lumpability_of_the_orbits():
    """ Two labels of one `(j,i)` orbit send the same mass to every orbit.

    This is the numerical form of the lumpability argument, not a consistency
    check on top of it: a non-zero spread would mean the chain is not a factor
    of the full kernel and `M^T` would not be a lumping of `K^T`.
    """
    for h in (1, 2, 3, N//2):
        spread, row = SC.gate_lumpability(N, h, 2)
        assert spread <= 1e-12, f'h={h}: within-orbit spread {spread:.3e}'
        assert row <= 1e-12, f'h={h}: lumped row vs dense {row:.3e}'


# ---------------------------------------------- tier 2: structural identities
@pytest.mark.parametrize('h', list(range(N + 1)))
def test_orbit_partition_and_reference(h):
    assert SC.assert_orbit_partition(N, h) == 1 << N
    Pi, lg = SC.orbit_reference(N, h, 2)
    st = SC.orbit_states(N, h)
    assert len(Pi) == (h + 1)*(N - h + 1)
    # MASS coordinates: the class masses sum to 1 over the non-identity class.
    assert abs(float(Pi.sum()) - 1.0) < 1e-12
    # The all-ones label is the OTHER closed class; its Haar row is delta_b,
    # not the support measure (PATTERN.md 0.6 item 5), so it carries no mass
    # here and a route that gave it `1/(q^{2n}-1)` would be wrong by 1.0.
    assert float(Pi[st.index((0, 0))]) == 0.0
    # `b`'s own orbit is a singleton, which is why the diagonal needs no
    # multiplicity correction.
    assert SC.orbit_multiplicity(N, h)[st.index((h, 0))] == 1.0


@pytest.mark.parametrize('h', [1, 2, 3, 4])
def test_row_stochastic_and_reversible(h):
    from families.perfect_matching.mixed_chain import assert_detailed_balance
    M = SC.layer_matrix(N, h, 2)
    assert SC.assert_row_stochastic(M) <= 1e-12
    Pi, _ = SC.orbit_reference(N, h, 2)
    assert assert_detailed_balance(M[1:, 1:], Pi[1:]) <= 1e-12


def test_all_ones_row_contributes_exactly_zero():
    """ `h = 0` is `b` = the all-ones label.  INCLUDED and asserted to be `0`,
    never excluded -- `PATTERN.md` 0.6 item 5 is explicit that excluding it is
    the wrong repair, because then no row functional ever exercises the
    reference at the label where a closed form is most likely to be wrong. """
    d, tv = SC.curves(N, 0, 2, 12)
    assert not d.any() and not tv.any()


def test_h1_collapses_onto_the_marked_chain():
    """ The `(k,s)` chain of `mixed_chain.py` is this one at `h = 1`.

    The two derivations share no combinatorics -- that file accumulates
    `cross_pair_law` from a ratio recursion, this one conditions on one
    vertex's partner -- so agreement is evidence about both.
    """
    for n in (6, 8, 10):
        dd, dt = SC.gate_marked_chain(n, 2)
        assert max(dd, dt) <= 1e-10, f'n={n}: {dd:.3e}, {dt:.3e}'


def test_the_two_bases_agree():
    """ `base='recursive'` (self-contained) against `base='weight_chain'`
    (short-circuits the `a+b == 0` corner with the support-size chain). """
    for h in (1, 2, 3):
        assert SC.gate_bases(N, h, 2) <= 1e-12


# -------------------------------------------------- tier 3: negative tests
FIRES = ('uniform_partner', 'swap_edge_weights', 'density_reference',
         'transpose')
BLIND = ('allones_support_measure',)


@pytest.mark.parametrize('corruption', FIRES)
def test_gate_rejects_the_corruption(corruption):
    """ A gate never shown to fail has not been shown to be a gate. """
    tol = SC._GATE_TOL(N)
    try:
        SC._CORRUPT = corruption
        ed, et, erel, _, _ = SC.gate_dense(N, 2, DEPTHS)
    finally:
        SC._CORRUPT = None
    assert ed > tol['diagonal_abs'] or et > tol['tvd_abs'], (
        f'{corruption!r} passed the gate at n={N}: diag {ed:.3e}, '
        f'tvd {et:.3e}')


@pytest.mark.parametrize('corruption', BLIND)
def test_gate_is_blind_to_the_corruption(corruption):
    """ PINNED AS A LIMIT OF THE GATE, not as a pass.

    `Pi[(0,0)] = 1/(q^{2n}-1)` instead of `0` moves nothing here, and the
    reason is structural rather than a tolerance: `(0,0)` is unreachable from
    any state with non-empty support, so `P_T[(0,0)] = 0` at every depth and
    the term enters the TVD as `(0 - 1/(q^{2n}-1))^+ = 0`.  What catches that
    corruption is `mixed_chain.assert_marked_reference`'s exact-zero clause,
    i.e. a check on the REFERENCE, and this test exists to record that the
    readout comparison is not that check.
    """
    tol = SC._GATE_TOL(N)
    try:
        SC._CORRUPT = corruption
        ed, et, _, _, _ = SC.gate_dense(N, 2, DEPTHS)
    finally:
        SC._CORRUPT = None
    assert ed <= tol['diagonal_abs'] and et <= tol['tvd_abs'], (
        f'{corruption!r} now MOVES the readouts. That is good news and this '
        f'test is stale -- move it to FIRES.')


def test_corruption_knob_is_off_by_default():
    assert SC._CORRUPT is None


# ----------------------------------------- the label claim, as a measurement
def test_h1_attains_both_maxima_over_all_h():
    """ The exhaustive search, small instance.  `h = 1` ATTAINS the max (to the
    tie tolerance); it is not always the unique argmax, because at shallow
    depth many `h` have `TVD = 1` to 16 digits. """
    rel, add, ar, aa, tr, ta, D, V, at_r, at_a = SC.strong_notions(N, 2, 20)
    assert at_r.all() and at_a.all()
    assert list(ar) == [1]*20


def test_series_grids_cover_the_label_claim_window():
    """ Every depth series must contain every size in the window where its
    value IS the notion.  `n = 14` was missing from three of the four until
    2026-08-31 while being the LARGEST size in that window. """
    from families.perfect_matching import ensemble as E
    from families.perfect_matching import ladder as LA
    from families.perfect_matching import mixed_chain as MC
    from families.perfect_matching import addstrong_deep as AD
    for grid, what in ((LA.DEPTH_SIZES, 'ladder.DEPTH_SIZES'),
                       (MC.RELSTRONG_SIZES, 'mixed_chain.RELSTRONG_SIZES'),
                       (MC.ADDSTRONG_SIZES, 'mixed_chain.ADDSTRONG_SIZES'),
                       (AD.DEEP_SIZES, 'addstrong_deep.DEEP_SIZES')):
        E.assert_series_covers_label_claim(grid, what)
    with pytest.raises(AssertionError):
        E.assert_series_covers_label_claim((4, 6, 8, 10, 12, 16), 'control')


# ------------------------ F51: the conditionality has to reach `status`
# ------------------------ F55: and the conditionality is TWO steps, not one
def test_mixed_chain_status_carries_the_label_claim_range():
    """ Every `[V]` row of `mixed_chain.json` outside the range on which the
    curve IS the notion is labelled `[V | label claim ...]`, and rows inside
    it are not.

    F51: the recorded value is the curve of ONE label. It IS the notion only
    where the dominant-label claim holds. That conditionality used to live in
    `note`, which nothing reads, while `status` -- the field the board and
    every downstream reader use -- said a bare `[V]`.

    F55: and the label claim is only HALF of it. A strong notion is the max
    over BOTH sectors, so a mixed-sector curve is the notion only where the
    mixed sector has been shown to be the worse one -- a second step with its
    own, SHORTER range.

    **THE BOUNDARY IS READ, NOT WRITTEN HERE.** This test used to carry
    `n <= 64 and T <= 4n` as a literal; that was the label step's range and it
    was stale by 16 in `n` and had nothing to say about the cross-sector step
    at all. It now asks `crosssector.identified_range` where the boundary is,
    which is the same object the code under test uses -- so what is being
    tested is that `status` AGREES with the range, which is the defect F51 and
    F55 both are, rather than that the range has a particular value.
    """
    import json
    from pathlib import Path
    from families.perfect_matching import crosssector as XS
    blob = json.loads((Path(__file__).resolve().parents[1]/'families' /
                       'perfect_matching'/'reference'/'mixed_chain.json'
                       ).read_text())
    rng = {n: XS.identified_range(n)['T_max_by_n']
           for n in ('additive_strong', 'relative_strong')}
    seen_in, seen_out, seen_deep = 0, 0, 0
    for stage in ('relative_strong', 'additive_strong',
                  'additive_strong_eps'):
        for r in blob[stage]:
            if not str(r['status']).startswith('[V'):
                continue
            assert r['identification'], f'{stage}: no identification field'
            assert r['identification_range'], f'{stage}: no range field'
            assert r['cross_sector'], f'{stage}: no cross_sector field'
            n, T = r.get('n'), r.get('T')
            if n is None:
                continue
            notion = ('additive_strong' if 'additive' in str(r['notion'])
                      or 'measurable' in str(r['notion'])
                      else 'relative_strong')
            per = rng[notion]
            if T is None and r.get('unit') == 'layers (depth)' and isinstance(
                    r.get('value'), (int, float)):
                T = float(r['value'])
            if n in per and (T is None or T <= per[n]):
                assert r['status'].startswith('[V]'), (stage, n, T,
                                                       r['status'])
                seen_in += 1
            else:
                assert r['status'].startswith('[V | label claim'), (
                    stage, n, T, r['status'])
                seen_out += 1
                if n in per:
                    seen_deep += 1
    assert seen_in and seen_out, 'the test saw only one side of the boundary'
    assert seen_deep, (
        'no row is inside the cross-sector range in n and outside it in T. '
        'That is the third status this pass introduced and a test that never '
        'sees it is not covering it.')


def test_the_cross_sector_step_is_recorded_and_is_shorter_than_the_label_step():
    """ F55: `identified_to` promoted a MIXED-sector search to a claim about a
    notion defined as a max over BOTH sectors.

    The two steps are independent and the cross-sector one is the shorter, so
    a range that is the label step's alone is too long. Asserted in the
    direction that keeps the gap visible: there must BE sizes where the label
    step holds and the cross-sector step does not, and they must be recorded
    as such rather than dropped.
    """
    from families.perfect_matching import crosssector as XS
    for notion in ('additive_strong', 'relative_strong'):
        r = XS.identified_range(notion)
        lab = set(r['label']['T_max_by_n'])
        xs = set(r['cross_sector']['sizes'])
        assert lab - xs, (
            f'{notion}: every size the label step reaches is also cross-'
            f'sector checked. Either the same-sign sweep grew -- in which '
            f'case say so and delete this assertion -- or the two ranges have '
            f'been collapsed into one, which is F55.')
        assert set(r['cross_sector']['mixed_only_sizes']) == lab - xs
        assert r['n_max'] == max(xs), (
            f'{notion}: the identified range reaches past the cross-sector '
            f'step, so it is the label step wearing a strong notion\'s name.')
        assert not XS.verified(notion)['same_sign_wins_at'], (
            f'{notion}: the SAME-SIGN sector now attains the strong max '
            f'somewhere. Every strong-notion series in this family propagates '
            f'a MIXED label, so this is a finding and not a tolerance.')


# --------------------- the shared census memo: bit-identity and its controls
def _unshared(n, h, q):
    """ The per-`h` memo, i.e. the route as it stood before `census_memo`. """
    return SC.layer_matrix(n, h, q, 'recursive')


@pytest.mark.parametrize('q', [2, 3, 5])
def test_shared_census_memo_is_bit_identical(q):
    """ Sharing the census memo across the `h` sweep must not move a bit.

    WHAT THIS CAN FIRE ON, measured: a memo whose key omits any of the four
    colour counts (the control below) fails at the first `h` it collides on,
    by `O(1)`, not by `O(eps)`.  A reassociating "speedup" -- folding the
    partner weight into the edge coefficient, say -- would show here as a
    `~1e-16` difference, which `array_equal` also refuses.

    THE CONTROL is `test_shared_census_memo_control_fails` below.  A
    bit-identity assertion that has never been seen to fail is not evidence.

    WHAT IT CANNOT FIRE ON: anything that changes BOTH routes, since the
    unshared side is the same `_census_law`.  The dense-`2^n` gate at the top
    of this file is what covers that, and it is a different object.
    """
    for n in (6, 10, 14):
        mem = SC.census_memo(n)
        for h in range(1, n + 1):
            a = _unshared(n, h, q)
            b = SC.layer_matrix(n, h, q, 'recursive', memo=mem)
            assert np.array_equal(a, b), (
                f'shared census memo moved the layer at n={n}, h={h}, q={q} '
                f'by {np.abs(a - b).max():.3e}; it must be bit-identical')
            mem.retire(h)
        assert mem.live_bytes() == 0, 'the sweep did not retire every key'


class _shape_keyed(dict):
    """ A census memo keyed on `(a+b, c+d)` -- the two ARRAY DIMENSIONS --
    instead of on the four colour counts.  That is the natural wrong sharing:
    the shapes are what look interchangeable, and `(3,1,2,2)` and `(1,3,2,2)`
    have the same shape and different laws. """

    def get(self, key, default=None):
        return dict.get(self, (key[0] + key[1], key[2] + key[3]), default)

    def __setitem__(self, key, value):
        dict.__setitem__(self, (key[0] + key[1], key[2] + key[3]), value)


def test_shared_census_memo_control_fails():
    """ THE CONTROL for the bit-identity test above.  A memo that shares MORE
    than the licence allows moves the layer by `1.0` -- `O(1)`, not `O(eps)` --
    so `array_equal` there is not a decorative assertion. """
    n, q = 10, 2
    w0, w1 = SC.edge_rule(q)
    laws = {(x, y): SC._edge_law(x, y, w0, w1)
            for x in range(4) for y in range(4)}
    bad = _shape_keyed()
    moved = 0.0
    for h in range(1, n + 1):
        good = _unshared(n, h, q)
        st = SC.orbit_states(n, h)
        M = np.zeros((len(st), h + 1, n - h + 1))
        for k, (j, i) in enumerate(st):
            f = SC._census_law(j, h - j, i, n - h - i, laws, bad, None)
            M[k, :f.shape[0], :f.shape[1]] = f
        moved = max(moved, float(np.abs(
            good - M.reshape(len(st), len(st))).max()))
    assert moved > 1e-3, (
        'the deliberately over-sharing memo did NOT move the answer, so '
        'test_shared_census_memo_is_bit_identical has not been shown to be '
        f'able to fail (worst move {moved:.3e})')


def test_census_memo_refuses_a_descending_sweep():
    """ The retirement interval `[a+b, n-c-d]` is exact only for an ascending
    `h`.  A descending caller still gets the right answers -- a retired key is
    recomputed -- so the refusal is about the COST CLAIM, and it says so. """
    mem = SC.census_memo(8)
    mem.retire(4)
    with pytest.raises(ValueError, match='ASCENDING'):
        mem.retire(3)


@pytest.mark.parametrize('n', [10, 14, 20])
def test_peak_memo_bytes_is_an_upper_bound_and_not_a_loose_one(n):
    """ The memory prediction is what decides whether a size is admitted, so
    it is pinned against the peak it predicts, MEASURED.

    It is a REFUSAL, so `predicted >= measured` is the direction that matters;
    the second clause is there so it cannot be made vacuously safe by
    inflating it.  Measured ratio 0.58-0.61 at `n = 48..100`
    (`peak_memo_bytes`), looser at these small sizes, hence 3x not 2x.
    """
    q = 2
    mem = SC.census_memo(n)
    peak = 0
    for h in range(1, n + 1):
        SC.layer_matrix(n, h, q, 'recursive', memo=mem)
        peak = max(peak, mem.live_bytes())
        mem.retire(h)
    pred = SC.peak_memo_bytes(n)
    assert peak <= pred, f'measured peak {peak} exceeds the prediction {pred}'
    assert pred <= 3*peak, f'prediction {pred} is more than 3x the peak {peak}'


def test_the_memory_ceiling_refuses_the_size_it_is_meant_to():
    """ THE GUARD FIRING.  `stage_argmax` calls `predict_bytes` on
    `peak_memo_bytes(n)`; on a 24 GiB machine that admits `n = 100`
    (7.73 GiB bound, 4.50 GiB measured, **96% of the 8.0 GiB ceiling**) and
    refuses `n = 104` (9.71 GiB).  **That is the wall this sweep has** -- at
    `n = 100` the wall time is 76.8 s, 64% of the 120 s cap, so the cap is not
    what stops it and raising the cap would buy nothing. """
    from shared import budget
    ceiling = 8*2**30                     # 1/3 of the 24 GiB reference machine
    for n, fits in ((64, True), (100, True), (104, False), (112, False)):
        nb = SC.peak_memo_bytes(n)
        if fits:
            budget.predict_bytes(f'peak census memo n={n}', nb, ceiling=ceiling)
        else:
            with pytest.raises(budget.MemoryCeilingExceeded):
                budget.predict_bytes(f'peak census memo n={n}', nb,
                                     ceiling=ceiling)
