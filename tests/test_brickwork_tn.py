"""
The matrix-product brickwork route: gates, and the negative tests that show the
gates can fire.

`CONVENTIONS.md` section 6 asks for three tiers, all gated downward, and the
third -- *"a suite containing only passes does not show where the assumptions
bind"* -- carries most of the weight for a TRUNCATED route.  A truncated route's
failure mode is a number that is smooth in `n`, smooth in `T`, monotone, and the
right order of magnitude, so the only thing separating a working one from a
broken one is a test that has been seen to fail.  Every corruption here is a
mistake this repo has shipped, guarded against, or documented:

  * the transposed applier (`edge_kernel` for `edge_transfer`), and the fact
    that the DIAGONAL readout is blind to it while the vector is not;
  * the averaged layer (`graphs/path`'s rule on this connectivity);
  * the reprojection removed, which is the one that costs orders of magnitude
    and costs NOTHING at a size where the truncation does not bite -- so the
    test is pinned at a size where it does;
  * the label-class reduction, pinned BOTH ways -- exactly valid for the notion
    (`relative_weak`'s row functional is a class function, asserted at `0.0`)
    and invalid for the diagonal proxy this route actually computes. An earlier
    version of that test pinned only the second half and was named as though it
    refuted the first.
"""

import math

import numpy as np
import pytest

from shared import kernels as K
from families.brickwork import tn
from families.brickwork import tn_curves as TC
from families.brickwork import curves as C
from shared import notions as N
from families.brickwork import cycle_driver as drv
from families.brickwork import _tn_driver as D
from families.brickwork.open_boundary import ensemble as OPEN
from families.brickwork.periodic_boundary import ensemble as RING


CELLS = ((OPEN, 'open'), (RING, 'periodic'))


def _ns(name, ns):
    return [n for n in ns if not (name == 'periodic' and (n % 2 or n < 4))]


def _exact_deviation(ens, n, q, sector, b, depth):
    """ `K^t(b,.) - K_Haar(b,.)` from the dense `single_label_cycle` route. """
    S = np.zeros((2,)*n + (1,))
    S[tuple((b >> (n - 1 - s)) & 1 for s in range(n)) + (0,)] = 1.0
    H = K.haar_row(n, q, sector, b)
    out = []
    for t in range(depth):
        S = drv.apply_cycle(S, ens.layers(n), q, sector, 1,
                            t0=t % len(ens.layers(n)))
        out.append(S.reshape(-1) - H)
    return out


# ---------------------------------------------------------------- tier 1
@pytest.mark.parametrize('n', [4, 5, 6, 8])
def test_stationary_mps_matches_shared_kernels(n, q, tol):
    """ The MPS stationary measure is a SECOND implementation of a formula.

    `CONVENTIONS.md` section 9 licenses duplicated physics only when it is
    cross-checked; this is the cross-check.  Both parity classes of the
    same-sign sector, because there are two and reaching for "the" stationary
    measure there is the standing error `shared/kernels.py` warns about.
    """
    for parity in (0, 1):
        got = tn.LabelMPS.stationary(n, q, 'same', parity).to_dense()
        assert np.abs(got - K.stationary(n, q, 'same', parity)).max() < \
            tol['exact']
    got = tn.LabelMPS.stationary(n, q, 'mixed').to_dense()
    assert np.abs(got - K.stationary(n, q, 'mixed')).max() < tol['exact']


@pytest.mark.parametrize('n', [4, 5, 6])
def test_haar_row_mps_matches_including_the_identity_pauli(n, q, tol):
    """ Including the mixed sector's all-ones row, whose Haar limit is
    `delta_b` and NOT the stationary measure -- this project's most-repeated
    failure (`shared/notions.py` header lists three separate instances).
    """
    for sector in K.SECTORS:
        for b in (0, 1, (1 << n) - 1, (1 << (n - 1)) | 1):
            got = tn.LabelMPS.haar_row(n, q, sector, b).to_dense()
            assert np.abs(got - K.haar_row(n, q, sector, b)).max() < \
                tol['exact']


def test_deviation_sums_to_zero_and_refuses_the_identity_pauli():
    for n in (4, 6):
        for sector in K.SECTORS:
            for b in K.valid_rows(n, sector):
                d = tn.deviation_state(n, 2, sector, int(b))
                assert abs(d.total()) < 1e-14
    with pytest.raises(ValueError, match='identity'):
        tn.deviation_state(5, 2, 'mixed', 31)


@pytest.mark.parametrize('ens,name', CELLS)
@pytest.mark.parametrize('n', [4, 6])
def test_full_vector_agreement_with_the_dense_route(ens, name, n):
    """ Tier 1: every label, every depth, both sectors, against
    `all_labels_cycle`.

    Compared ABSOLUTELY.  A relative comparison is meaningless where the dense
    reference is at its own roundoff floor, and it is: at `n = 4` periodic the
    ODD parity block reaches Haar EXACTLY at depth 2, so its reference
    deviation is `7e-18` and a relative test reports 31 against an absolute
    agreement of `2e-16`.
    """
    if name == 'periodic' and (n % 2 or n < 4):
        pytest.skip('periodic brickwork is even n >= 4')
    for sector in K.SECTORS:
        g = TC.dense_cross_check(ens, n, 2, sector, depth=6)
        assert g['max_abs_deviation'] < 1e-13
        assert g['max_rel_deviation_above_floor'] < 1e-10


@pytest.mark.parametrize('ens,name', CELLS)
def test_matches_the_exact_single_label_route_deep(ens, name):
    """ Tier 2: cross-route agreement on the OVERLAP of the two routes' ranges,
    at a depth the all-label route cannot afford.  `n = 14`, 30 layers.
    """
    n = 14
    b = int(ens.dominant_label(n))
    ref = _exact_deviation(ens, n, 2, 'same', b, 30)
    hb = K.haar_row(n, 2, 'same', b)[b]
    rows, _ = TC.diagonal_curve(ens, n, b, 2, eps_stop=0.0, depth_cap=30)
    worst = 0.0
    for r, d in zip(rows, ref):
        exact = d[b]/hb
        if abs(exact) > 1e2*(1 << n)*np.finfo(float).eps:
            worst = max(worst, abs(r['eps'] - exact)/abs(exact))
    assert worst < 1e-9, f'{name}: {worst:.2e}'


def test_long_range_gate_equals_the_dense_answer():
    """ The swap network the ring's wrap bond `(0, n-1)` needs.

    Exercised on the ring itself rather than on a synthetic pair, because the
    thing that can go wrong is the site ordering being left permuted after the
    network -- which a single gate in isolation would not reveal.
    """
    n, q = 6, 2
    ref = _exact_deviation(RING, n, q, 'same', 0, 5)
    st = tn.deviation_state(n, q, 'same', 0).canonicalise(0)
    t = tn.Truncation(chi_max=4096, rtol=1e-15)
    modes = tn.closed_class_modes(n, q, 'same')
    for i, d in enumerate(ref):
        tn.apply_cycle(st, RING.layers(n), q, 'same', 1, t0=i % 2, trunc=t,
                       modes=modes)
        assert np.abs(st.to_dense() - d).max() < 1e-14


# ---------------------------------------------------------------- tier 3
@pytest.mark.parametrize('ens,name', CELLS)
def test_the_wrong_operator_corruptions_are_caught(ens, name):
    """ Each deliberate WRONG OPERATOR moves the deviation vector by a lot.

    `wrong_phase` is deliberately not in this list: on the ring it is not a
    wrong operator at all -- see the next test, which is where it belongs.
    Margins are asserted loosely because the point is that the gate fires; the
    numbers are recorded in `results/tn.json`.
    """
    rec = D.corruptions(ens, n=6)
    assert rec['clean']['vector'] < 1e-13
    for kind in ('transposed_applier', 'averaged_layer', 'even_layer_only'):
        assert rec[kind]['vector'] > 0.1, (name, kind, rec[kind])


def test_starting_on_the_wrong_half_layer_is_a_corruption_only_on_the_CHAIN():
    """ **The shift automorphism, measured from a third direction.**

    Starting the alternating word on the odd half-layer instead of the even one
    is a different operator on the open chain -- the two half-layers there have
    different gate counts, `n/2` and `n/2 - 1`.  On the ring both are perfect
    matchings and a one-site rotation carries one exactly onto the other, so the
    reversed/rephased word is a RELABELLING: individual rows move, and any
    functional that does not see the labelling does not.

    Measured here at `n = 6`, `q = 2`, depth 6, from the MPS route:

        family      vector      diagonal at the cell's own leader
        open        5.85e-01    1.50e+01
        periodic    8.10e-02    8.88e-16

    The periodic chain's `phase0.stage_shift` measures the same fact from the
    permutation side (`|K_rev - P K_fwd P^T| <= 5.6e-17`, rows moving by up to
    `4.0e-1`, notions by `0`) and `ensemble.strong_notions_rescued_by_shift`
    states it.  **The `8.88e-16` in the diagonal column is that statement, and
    the `8.10e-02` beside it is the half of it that is easy to forget**: the
    ring's rows DO move. A future readout that is not label-blind inherits the
    left-hand column, not the right-hand one.
    """
    o = D.corruptions(OPEN, n=6)['wrong_phase']
    r = D.corruptions(RING, n=6)['wrong_phase']
    assert o['vector'] > 0.5 and o['diagonal'] > 1.0
    assert r['vector'] > 1e-3, 'the ring\'s rows must still move'
    assert r['diagonal'] < 1e-13, (
        'the ring\'s label-blind readout must NOT move: this is the shift '
        'automorphism, and if it has stopped holding then '
        'ensemble.strong_notions_rescued_by_shift is now false too')


def test_the_diagonal_readout_is_not_blind_on_this_family_and_says_so():
    """ The transposed applier moves the DIAGONAL too, here.

    `shared/kernels.py` records the transposed applier moving the kernel by 0.62
    and the diagonal by 7.8e-16 -- on `perfect_matching`.  On brickwork the
    diagonal does move (1.26 open, 13.8 periodic), so the diagonal readout is
    not blind HERE.  Pinned because the general warning is what a reader carries
    across, and a route whose headline readout is the diagonal needs to know
    which of the two situations it is in.
    """
    for ens in (OPEN, RING):
        rec = D.corruptions(ens, n=6)['transposed_applier']
        assert rec['vector'] > 0.5 and rec['diagonal'] > 0.5


@pytest.mark.slow
@pytest.mark.parametrize('ens,name', CELLS)
def test_reprojection_is_load_bearing(ens, name):
    """ The same operator, the same tolerance, with and without the stationary
    reprojection -- pinned at a size where the truncation actually bites.

    **At `n = 6` this test passes vacuously**: the exact bond is 8, `rtol=1e-7`
    discards nothing, and the two runs are bit-identical.  That is not a
    demonstration, it is a mechanism that was never switched on, and it is how
    this check was first written.  `n = 14` is past the point where it bites.
    """
    rec = D.reprojection_demo(ens, n=14, depth=40, rtol=1e-7)
    assert rec['max_rel_error_with_reprojection'] < 1e-5
    assert rec['ratio'] > 100.0, (name, rec['ratio'])


@pytest.mark.parametrize('ens,name', CELLS)
@pytest.mark.parametrize('n', [6, 7, 8, 10])
def test_the_row_functional_is_EXACTLY_constant_on_a_label_class(ens, name, n):
    """ **How many distinct experiments there are: `2^ceil(n/2)`, not `2^n`.**

    For `T >= 1` the whole row `K^T(b,.)` depends on `b` only through
    `tn_curves.label_class(n, b)` -- the even-bond wall pattern plus the bits of
    any site the even layer does not cover.  Asserted at `0.0` and not at a
    tolerance, because it is exact: the even layer's gate output depends on its
    pair only through `b_i XOR b_j`, so the layer forgets the rest.

    Therefore `relative_weak`, whose per-row quantity is `max_a |K/H - 1|`, is a
    CLASS function, and a max over `2^ceil(n/2)` representatives is the max over
    all `2^n` labels. That is the fact the next test is careful not to be read
    as contradicting.
    """
    if name == 'periodic' and (n % 2 or n < 4):
        pytest.skip('periodic brickwork is even n >= 4')
    per = (name == 'periodic')
    S = C._delta(n)
    H = K.haar_kernel(n, 2, 'same')
    classes = {}
    for b in range(1 << n):
        classes.setdefault(TC.label_class(n, b, periodic=per), []).append(b)
    assert len(classes) == 1 << ((n + 1)//2 if not per else n//2)
    for t in range(8):
        S = drv.apply_cycle(S, ens.layers(n), 2, 'same', 1, t0=t % 2)
        Kt = C._read(S, n)
        _, pair, _ = N.row_functionals(Kt, H)
        for bs in classes.values():
            assert np.abs(Kt[bs] - Kt[bs[0]]).max() == 0.0
            assert pair[bs].max() - pair[bs].min() == 0.0
    reps = TC.wall_class_representatives(n, periodic=per)
    assert {TC.label_class(n, b, periodic=per) for b in reps} == set(classes)
    assert len(reps) == len(classes)


def test_a_class_is_NOT_a_shortcut_for_the_DIAGONAL_proxy():
    """ **A refuted claim pinned in the refuted direction -- and the claim it
    refutes is narrower than this test once said it was.**

    `eps_diag(b) = K^T(b,b)/H(b,b) - 1` is NOT class-constant, spread of order
    the value itself. That is because it ties the column to the row: every
    member of a class shares the row, and each reads a *different column* out of
    it.

    **It does not refute the class reduction for the notion** -- see the
    previous test, where the row functional is exactly constant. The earlier
    version of this test was named
    `test_wall_class_representatives_are_not_a_shortcut_for_the_max` and its
    docstring said the shortcut was refuted, full stop. It is refuted only for
    the diagonal proxy `families/brickwork/tn.py` computes. Both halves are
    pinned here so neither can be read without the other.
    """
    n, q, T = 8, 2, 12
    S = C._delta(n)
    for t in range(T):
        S = drv.apply_cycle(S, OPEN.layers(n), q, 'same', 1, t0=t % 2)
    Kt = C._read(S, n)
    H = K.haar_kernel(n, q, 'same')
    d = np.array([Kt[b, b]/H[b, b] - 1.0 for b in range(1 << n)])
    classes = {}
    for b in range(1 << n):
        classes.setdefault(TC.label_class(n, b), []).append(b)
    spread = max((d[bs].max() - d[bs].min())/max(abs(d[bs]).max(), 1e-300)
                 for bs in classes.values())
    assert spread > 1.0, (
        'eps_diag has become constant on label classes; if that is real then '
        'the diagonal route inherits the 2^ceil(n/2) reduction too and '
        'tn_curves should say so')


@pytest.mark.parametrize('ens,name', CELLS)
@pytest.mark.parametrize('n', [6, 8, 10])
def test_class_reduced_max_equals_the_dense_max_over_all_labels(ens, name, n):
    """ **The reduction, gated: `2^(n/2)` propagations give the `2^n` answer.**

    `max_over_classes` returns `relative_weak` -- the notion, `max` over the
    column, not the diagonal proxy -- from one representative per label class.
    Compared against the dense route's max over ALL `2^n` query rows.

    The second assertion is the free one and is the more valuable: the same
    dense states give `max_b |diag(b)|` over every label, so this also CHECKS
    the diagonal collapse instead of assuming it. That collapse is one of the
    two unproved claims the single-label route rests on, and it is `[V]` only to
    `n = 12` today.
    """
    S = C._delta(n)
    H = K.haar_kernel(n, 2, 'same')
    truth = []
    for t in range(8):
        S = drv.apply_cycle(S, ens.layers(n), 2, 'same', 1, t0=t % 2)
        Kt = C._read(S, n)
        _, pair, diag = N.row_functionals(Kt, H)
        truth.append((pair.max(), float(np.abs(diag).max())))
    rows, meta = TC.max_over_classes(ens, n, 2, depth=8)
    assert meta['exhaustive'] and meta['classes'] == 1 << (n//2)
    for r, (rel, dia) in zip(rows, truth):
        # `max_over_classes` returns the raw functionals (`relative`,
        # `additive`); the NOTION names are assembled by
        # `notions_over_classes`, which is where the A1 licence is applied.
        # Keeping the two vocabularies apart is deliberate -- a notion carries a
        # licence and a functional does not.
        assert abs(r['relative'] - rel)/rel < 1e-10
        assert abs(r['diagonal_max'] - dia)/dia < 1e-10
        assert r['collapse_rel_gap'] < 1e-12


def test_class_reduced_route_refuses_odd_n_and_oversized_n():
    """ Even `n` only by decision, and capped where `to_dense` caps. Both
    refuse by name rather than degrading -- `CONVENTIONS.md` section 6's
    "validity is a code state". """
    with pytest.raises(ValueError, match='odd'):
        TC.max_over_classes(OPEN, 9, 2)
    with pytest.raises(ValueError, match='to_dense caps'):
        TC.max_over_classes(OPEN, 26, 2)


def test_competitor_set_is_bounded_and_refuses_past_its_reach():
    """ It shipped with a `2^(n/2)` term and hung at `n = 64`. Pinned. """
    for n in (12, 16, 32, 64):
        assert len(TC.competitor_labels(n, OPEN)) <= TC.MAX_COMPETITORS
    with pytest.raises(ValueError, match='ceiling'):
        TC.competitor_labels(128, OPEN)


def test_chi_cap_raises_rather_than_truncating_silently():
    t = tn.Truncation(chi_max=2, rtol=1e-14)
    st = tn.deviation_state(12, 2, 'same', int(OPEN.dominant_label(12)))
    st.canonicalise(0)
    with pytest.raises(tn.ChiExceeded):
        tn.apply_cycle(st, OPEN.layers(12), 2, 'same', 8, trunc=t,
                       modes=tn.closed_class_modes(12, 2, 'same'))


def test_a_mixture_layer_is_refused():
    """ `apply_cycle` implements `alternating_disjoint`; a genuine mixture is a
    different layer rule and is refused rather than silently averaged. """
    st = tn.deviation_state(6, 2, 'same', 33).canonicalise(0)
    bad = [drv.averaged_layer(OPEN.layers(6))]
    with pytest.raises(ValueError, match='MIXTURE'):
        tn.apply_cycle(st, bad, 2, 'same', 1, trunc=tn.Truncation())


def test_non_disjoint_gate_set_is_refused():
    st = tn.deviation_state(6, 2, 'same', 33).canonicalise(0)
    with pytest.raises(ValueError, match='disjoint'):
        tn.apply_half_layer(st, [(0, 1), (1, 2)], 2, 'same', tn.Truncation())


# ------------------------------------------------------- the paper's model
def test_paper_alpha_is_the_repos_own_spectral_gap(q):
    """ `1/alpha == ln(1/sqrt(lambda_1))` with the OPEN chain's independently
    verified closed form.  Two objects derived by different people from
    different arguments; equal by identity, so a difference is a transcription
    error in one of them.
    """
    for n in (4, 6, 10, 24, 50):
        a, _ = TC.paper_model(n, q)
        lam = OPEN.predicted_period_lam1(n, q)
        assert abs(1.0/a - 0.5*math.log(1.0/lam)) < 1e-13


def test_paper_beta_matches_the_source_repos_transcription(q):
    """ `paper_model` against an INDEPENDENT transcription of the same two
    equations -- the one in the separate package `random_circuit_concentration`
    (`scripts/s08_19_brickwork_t2_plots.compute_alpha_j`, which computes the
    argument of beta's logarithm as `alpha_j` with `omega = 2 pi j / N`).

    Transcribing an expression with four cosines of three different arguments is
    exactly the operation that goes wrong silently, so it is done twice.
    """
    def upstream(n, mode):
        w = 2.0*math.pi/n
        X = ((q*q + 1.0)**2 - 4.0*q*q*math.cos(w) if mode == 'eb'
             else (q*q - 1.0)**2)
        num = 4.0*(1.0/math.tan(w/2.0))**2*X*X
        den = (n*n*(q**8 - 2.0*(q**4 - 1.0)*q*q*math.cos(w) - 1.0)
               + n*(4.0*q**4*math.cos(2.0*w) - 4.0*q**4))
        rt = (q*q + 1.0)/(2.0*q)/math.cos(math.pi/n)
        return 1.0 + math.log(num/den)/math.log(rt)
    for n in (6, 10, 24, 50, 128):
        for mode, tag in (('entangled_boundaries', 'eb'), ('collision', 'c')):
            _, beta = TC.paper_model(n, q, mode)
            assert abs(beta - upstream(n, tag)) < 1e-11, (n, mode)


def test_the_two_paper_modes_differ_only_in_betas_numerator(q):
    """ The paper says the collision form differs from the entangled-boundaries
    one "only slightly, in the numerator of beta".  Pinned, because the two are
    a copy-paste apart and swapping them is silent. """
    for n in (8, 32):
        a1, b1 = TC.paper_model(n, q, 'entangled_boundaries')
        a2, b2 = TC.paper_model(n, q, 'collision')
        assert a1 == a2
        assert b1 != b2


# ------------------------------------------------ the periodic closed form
@pytest.mark.parametrize('q', [2, 3])
@pytest.mark.parametrize('n', [6, 8, 10, 12])
def test_periodic_closed_form_reproduces_the_curve(n, q):
    """ **The periodic chain's closed form, gated against the exact curve.**

        eps_anti(T) = sum_{k odd, 1<=k<n/2} C_k lam_k^{T/2}
        lam_k = [(2q/(q^2+1)) cos(k pi/n)]^4          [D], Deneris Thm 1 squared
        C_k   = (q^2-1)^2 / (4 q^2 sin^2(k pi/n))     [V], not derived

    Asserted only above the handover depth: the form keeps the single-wall band
    and nothing else, so at `T = 2` the multi-wall modes are still alive and it
    is wrong there by up to 94% at `n = 40`. That is not a defect in the form and
    the test says where the form applies rather than pretending it applies
    everywhere.
    """
    t = tn.Truncation(rtol=1e-14, chi_max=1024)
    rows, _ = TC.diagonal_curve(RING, n, 0, q, trunc=t, eps_stop=1e-10)
    checked = 0
    for r in rows:
        if r['T'] % 2 or not 1e-9 <= r['eps'] <= 1e-3:
            continue
        pred = TC.periodic_curve(n, q, r['T'])
        assert abs(pred - r['eps'])/r['eps'] < 1e-4, (n, q, r['T'])
        checked += 1
    assert checked >= 3


@pytest.mark.parametrize('q', [2, 3])
def test_periodic_depth_form_is_exact_to_a_thousandth_of_a_layer(q):
    """ The inverted form against the measured depth-to-reach.

    `full` is essentially exact -- **0.001 layers** -- which is four orders of
    magnitude tighter than the Belkin manuscript's chain form manages on its own
    family (about one layer). `leading` keeps only `k = 1` and is the analogue of
    what the manuscript writes; it is good to `0.1` layers.
    """
    for n in (6, 10, 16, 24):
        t = tn.Truncation(rtol=1e-13, chi_max=1024)
        rows, _ = TC.diagonal_curve(RING, n, 0, q, trunc=t, eps_stop=1e-9)
        for eps in (1e-2, 1e-4, 1e-6):
            T = TC.depth_to_reach(rows, eps)
            if T is None:
                continue
            assert abs(T - TC.periodic_depth(n, q, eps, 'full')) < 5e-3
            assert abs(T - TC.periodic_depth(n, q, eps, 'leading')) < 0.11


def test_periodic_amplitude_q_dependence_is_a_pure_factor():
    """ `C_k`'s `q`-dependence is `(q^2-1)^2/q^2`, independent of `n` AND of `k`.

    Pinned because it is the structural half of the amplitude and the half most
    likely to be broken by a plausible-looking edit: a `q` moved inside the
    `sin` would still fit `q = 2`.
    """
    for n in (6, 8, 12, 20, 40):
        r2 = [c for _, c in TC.periodic_band(n, 2)]
        r3 = [c for _, c in TC.periodic_band(n, 3)]
        want = ((9 - 1)**2/9.0)/((4 - 1)**2/4.0)          # 256/81
        for a, b in zip(r2, r3):
            assert abs(b/a - want) < 1e-12


def test_periodic_alpha_is_half_the_chain_alpha():
    """ Deneris' Corollary 1's factor of two, as an identity between the two
    families' forms rather than as a remark. """
    for q in (2, 3):
        for n in (6, 10, 24, 40):
            a_chain, _ = TC.paper_model(n, q)
            lam1, _ = TC.periodic_band(n, q)[0]
            a_ring = 2.0/math.log(1.0/lam1)
            assert abs(a_ring - a_chain/2.0) < 1e-12, (n, q)


def test_periodic_band_refuses_odd_n():
    with pytest.raises(ValueError, match='even'):
        TC.periodic_band(9, 2)


def test_no_periodic_paper_model():
    with pytest.raises(ValueError, match='no published periodic form'):
        TC.paper_model(8, 2, 'periodic')


# --------------------------------------------------------------- the claim
@pytest.mark.parametrize('ens,name', CELLS)
def test_the_dominant_label_claim_holds_where_it_is_claimed(ens, name):
    """ Exhaustive max over ALL labels, at `T >= 4` -- and the record that it
    fails below 4, which is what the claim's own exceptions list says. """
    n = 6
    rows, meta = TC.max_over_labels(ens, n, 2, eps_stop=1e-6)
    assert meta['exhaustive']
    b = int(ens.dominant_label(n))
    mine, _ = TC.diagonal_curve(ens, n, b, 2, eps_stop=0.0,
                                depth_cap=meta['depth'])
    claimed = {r['T']: abs(r['eps']) for r in mine}
    for r in rows:
        if r['T'] < 4 or r['eps'] <= 0:
            continue
        assert claimed[r['T']]/r['eps'] > 1 - 1e-9, (name, r)
