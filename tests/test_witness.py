"""
Tier-3 tests: what is general, and what is only true of our families.

`witness.py` builds a deliberately non-family ensemble by a route that touches
no part of `shared/`.  That buys three different things, and this file spends it
on all three:

1. **An independent check of the Haar reference.**  Getting the Haar reference
   wrong is the single recurring failure class in the material we inherited --
   three separate instances on record, all returning plausible numbers.  Here
   the reference is rebuilt from invariant theory and compared against
   `shared.kernels.haar_kernel`.  Two routes agreeing is evidence; one route
   agreeing with itself is not.

2. **A counterexample that must keep failing.**  The diagonal collapse holds in
   the same-sign sector and fails in the mixed one.  If the mixed-sector check
   below ever starts reporting that the collapse holds, the *witness* has
   drifted -- do not relax the test, rebuild the witness.

3. **A negative test for `shared/notions.py`.**  Its relative error is a max
   over pairs, not over the diagonal.  On our families the two agree, so no
   family test can distinguish them.  Here they differ by ~5x.
"""

import numpy as np
import pytest

import witness as W
from shared import kernels as K_
from shared import notions as NO

DEPTHS = (1, 2, 3)


# --------------------------------------- 1. the independent Haar reference
@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_shared_haar_kernel_matches_the_invariant_theory_twirl(sector):
    """ `shared.kernels.haar_kernel` from a route with no Weingarten in it.

    This covers the two specific things that have been wrong before: the mixed
    sector's all-ones row being the stationary measure instead of `delta_b`,
    and the same-sign sector having ONE stationary measure instead of one per
    parity block.  Both are visible in this 4x4 comparison.
    """
    ours = K_.haar_kernel(W.N, W.Q, sector)
    theirs = W.label_kernel(W.haar_super(sector), sector)
    assert np.abs(ours - theirs).max() < 1e-12


def test_the_absorbing_row_really_is_absorbing():
    """ Pinned separately because it is the exact bug upstream shipped. """
    H = W.label_kernel(W.haar_super('mixed'), 'mixed')
    assert abs(H[-1, -1] - 1.0) < 1e-12
    assert abs(H[-1, :-1]).max() < 1e-12


# ------------------------------------------- 2. the structural identities
@pytest.mark.parametrize('sector', ['same', 'mixed'])
@pytest.mark.parametrize('T', DEPTHS)
def test_delta_is_locally_invariant_on_both_sides(sector, T):
    """ `Delta = L o Delta o L`.  The whole content of the diamond-norm
    identity, and the property that puts the witness in the same class as our
    families for the identities that ARE general. """
    _, _, Delta, Lt = W.kernels_at_depth(T, sector)
    resid = max(np.abs(Lt @ Delta - Delta).max(),
                np.abs(Delta @ Lt - Delta).max())
    assert resid < 1e-12


@pytest.mark.parametrize('sector', ['same', 'mixed'])
@pytest.mark.parametrize('T', DEPTHS)
def test_the_extremal_input_is_a_normalised_projector(sector, T):
    """ `rho = Pi_b/Tr Pi_b` attains `max_b TVD` exactly.

    The achievability half of the additive-error identity
    `(1/2)||Phi_E - Phi_Haar||_diamond = max_b TVD`, which is what makes
    `additive_error` an EQUALITY rather than a bound.  `I1` in `TASKS.md` turns
    on that word.
    """
    KE, KH, Delta, _ = W.kernels_at_depth(T, sector)
    rows = K_.valid_rows(W.N, sector)
    tvd, _, _ = NO.row_functionals(KE, KH, reference='traced')
    b = int(rows[int(np.argmax(tvd[rows]))])
    Pb = W.projector(W.LABELS[b], sector)
    val = W.half_trace_dist(Delta, (Pb/np.trace(Pb).real).reshape(W.D2, W.D2), 1)
    assert abs(val - tvd[rows].max()) < 1e-12


@pytest.mark.parametrize('sector', ['same', 'mixed'])
@pytest.mark.parametrize('T', DEPTHS)
def test_generalized_spectrum_is_the_set_of_kernel_ratios(sector, T):
    """ Identity (3): the Choi generalized spectrum IS `K/K_Haar` over the
    supported pairs.  This is what licenses `relative_error` being a max over
    pairs of a kernel ratio rather than a norm of an operator difference. """
    ME, _ = W.moment_super(T, sector)
    ev = W.generalized_spectrum(ME, W.haar_super(sector))
    KE, KH, _, _ = W.kernels_at_depth(T, sector)
    ratios = np.array([KE[i, j]/KH[i, j]
                       for i in range(len(W.LABELS))
                       for j in range(len(W.LABELS)) if KH[i, j] > 1e-12])
    assert abs(ev.max() - ratios.max()) < 1e-10
    assert abs(ev.min() - ratios.min()) < 1e-10
    assert (set(np.round(np.unique(ev), 9))
            == set(np.round(np.unique(ratios), 9)))


# ------------------------------------ 3. the counterexample, in both directions
@pytest.mark.parametrize('T', DEPTHS)
def test_same_sign_collapse_holds(T):
    """ Theorem 1 of the Belkin paper: the same-sign relative error sits on the
    diagonal.  Passing is the positive half of the pair below. """
    KE, KH, _, _ = W.kernels_at_depth(T, 'same')
    _, pair, diag = NO.row_functionals(KE, KH, reference='traced')
    assert abs(pair.max() - np.abs(diag).max()) < 1e-10


@pytest.mark.parametrize('T', [1, 3])
def test_mixed_collapse_FAILS_and_must_keep_failing(T):
    """ THE COUNTEREXAMPLE.  Pinned in the refuted direction.

    At odd depth this ensemble's mixed-sector relative error sits strictly OFF
    the diagonal, by more than 4x.  A suite made only of our families cannot see
    this: for the perfect-matching family the collapse does hold at every `n`
    and `T` checked, so a diagonal-only implementation would pass everything we
    otherwise run.

    If this ever fails by reporting that the collapse holds, the witness has
    drifted -- rebuild it.  Do not relax the bound.
    """
    KE, KH, _, _ = W.kernels_at_depth(T, 'mixed')
    _, pair, diag = NO.row_functionals(KE, KH, reference='traced')
    assert pair.max() > 4*np.abs(diag).max()


@pytest.mark.parametrize('T', [2])
def test_mixed_collapse_happens_to_hold_at_even_depth(T):
    """ Recorded because it is the trap: check at even depth only and the
    counterexample is invisible. """
    KE, KH, _, _ = W.kernels_at_depth(T, 'mixed')
    _, pair, diag = NO.row_functionals(KE, KH, reference='traced')
    assert abs(pair.max() - np.abs(diag).max()) < 1e-10


def test_notions_reads_the_off_diagonal_maximum():
    """ End to end: `shared.notions` on the witness returns the off-diagonal
    value, not the diagonal one.  This is the negative test for the decision
    that `relative_*` maximises over pairs. """
    Ks, Hs = {}, {}
    for s in K_.SECTORS:
        Ks[s], Hs[s], _, _ = W.kernels_at_depth(3, s)
    got = NO.notions_at_depth(Ks, W.N, W.Q, haar=Hs, reference='traced',
                              sector_collapse_licensed=True)
    _, _, diag = NO.row_functionals(Ks['mixed'], Hs['mixed'],
                                     reference='traced')
    assert got['relative_strong'] > 4*np.abs(diag).max()


def test_the_witness_has_A1_which_is_why_the_line_above_may_say_so():
    """ The licence the test above passes, checked rather than asserted.

    `notions_at_depth` now requires A1 (transposition invariance) to be
    declared before it will collapse the orientation words onto two sectors
    (audit F15).  The witness word is `V_T G V_{T-1} G ... G V_0` with the
    `V_i` INDEPENDENT and `G` fixed, so reversing it gives
    `V_0 G V_1 ... G V_T`, which is the same distribution letter for letter --
    A1 holds at every depth, for the trivial reason that a word of independent
    letters is reversal-invariant in distribution.

    What is measured here is the consequence that makes the word i.i.d. in the
    first place: the depth-`T` moment operator is the `T`-th POWER of the
    depth-1 one, `M_T = M_1^T`.  A word that is a power of one letter is
    reversal-invariant letter for letter, so A1 is immediate; a word that is
    not -- brickwork's alternating layers -- has no such argument, and there A1
    is measured false at even depth.

    This is worth a test rather than a comment because A1 is exactly the kind
    of licence that gets carried across families on a resemblance: it holds
    here and for `perfect_matching` because both draw layers i.i.d., and it
    fails for brickwork because brickwork alternates. Same lemma, different
    word, opposite answer.
    """
    for sector in K_.SECTORS:
        M1 = W.kernels_at_depth(1, sector)[2] + W.haar_super(sector)
        for T in (2, 3, 4):
            MT = W.kernels_at_depth(T, sector)[2] + W.haar_super(sector)
            assert np.abs(MT - np.linalg.matrix_power(M1, T)).max() < 1e-13, (
                sector, T)


# ---------------------------------------- achievability, the statistical half
@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_no_entangled_input_beats_the_projector(sector, rng):
    """ The other half of achievability: an ancilla does not help.

    A statistical check, not a proof -- it can only fail, never confirm.  Each
    sample is a 256x256 Hermitian eigendecomposition at n=2, so 20 of them cost
    about a second and this stays in the default suite; upstream ran 60 in a
    standalone script.  Measured before choosing the count, per
    `CONVENTIONS.md` section 4: the fix for a job that does not fit the cap is
    a cheaper instance, and the corollary is that a job that does fit should
    not be hidden behind a marker.
    """
    T = 3
    KE, KH, Delta, _ = W.kernels_at_depth(T, sector)
    rows = K_.valid_rows(W.N, sector)
    tvd, _, _ = NO.row_functionals(KE, KH, reference='traced')
    best = float(tvd[rows].max())
    for _ in range(20):
        A = (rng.normal(size=(W.D2*W.D2, W.D2*W.D2))
             + 1j*rng.normal(size=(W.D2*W.D2, W.D2*W.D2)))
        rho = A @ A.conj().T
        rho /= np.trace(rho).real
        assert W.half_trace_dist(Delta, rho, W.D2) <= best + 1e-10
