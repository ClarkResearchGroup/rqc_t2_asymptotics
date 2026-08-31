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
def test_mixed_chain_status_carries_the_label_claim_range():
    """ Every `[V]` row of `mixed_chain.json` outside the exhaustive all-`h`
    range is labelled `[V | label claim ...]`, and rows inside it are not.

    F51: the recorded value is the curve of ONE label. It IS the notion only
    where the dominant-label claim holds. That conditionality used to live in
    `note`, which nothing reads, while `status` -- the field the board and
    every downstream reader use -- said a bare `[V]`.
    """
    import json
    from pathlib import Path
    blob = json.loads((Path(__file__).resolve().parents[1]/'families' /
                       'perfect_matching'/'reference'/'mixed_chain.json'
                       ).read_text())
    seen_in, seen_out = 0, 0
    for stage in ('relative_strong', 'additive_strong',
                  'additive_strong_eps'):
        for r in blob[stage]:
            if not str(r['status']).startswith('[V'):
                continue
            assert r['identification'], f'{stage}: no identification field'
            assert r['identification_range'], f'{stage}: no range field'
            n, T = r.get('n'), r.get('T')
            if n is not None and n <= 64 and (T is None or T <= 4*n):
                assert r['status'].startswith('[V]'), (stage, n, T,
                                                       r['status'])
                seen_in += 1
            elif n is not None:
                assert r['status'].startswith('[V | label claim'), (
                    stage, n, T, r['status'])
                seen_out += 1
    assert seen_in and seen_out, 'the test saw only one side of the boundary'
