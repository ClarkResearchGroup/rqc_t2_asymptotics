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

2. **A counterexample that must keep failing.**  The diagonal collapse fails in
   the mixed sector at odd depth, and -- at `n=3`, which is new here -- in the
   same-sign sector too, for a symmetric gate at odd depth.  If either
   counterexample ever starts reporting that the collapse holds, the *witness*
   has drifted -- do not relax the test, rebuild the witness.

3. **A negative test for `shared/notions.py`.**  Its relative error is a max
   over pairs, not over the diagonal.  On our families the two agree, so no
   family test can distinguish them.  Here they differ by ~5x.

WHAT CHANGED, AND WHY THE FILE NOW REACHES `n=3` (F53, F54).  The same-sign
half of item 2 used to be represented by `test_same_sign_collapse_holds`, which
called itself the positive half of the counterexample pair.  It is not evidence
of anything: at `n=2` the same-sign Haar-supported blocks are `2x2`, the
deviation `u` is rank one, and a rank-one `u = +-ff^T` satisfies the collapse
whatever the sign of its eigenvalue.  The test passes for every gate, every
depth and every sign -- a shipped guard that could not fail, documented as a
control.  It is kept below as what it actually is (a shape pin), its vacuity is
now itself measured rather than asserted in prose
(`test_the_n2_same_sign_deviation_is_rank_one`), and the real control lives at
`n=3` with a symmetric gate, where `u` has rank three and the collapse can and
does break.

The `n=3` block below is therefore two tests in one shape, and the SECOND is
the more valuable:

  - odd `T`: the same-sign collapse FAILS -- the negative control the repo did
    not have;
  - even `T`: it is restored exactly -- the **first non-vacuous confirmation of
    `lem:palindrome` (2)** anywhere in the repo, because it is the first time
    the even-`T` claim has been checked at a rank where it could have failed.

The parity split is the whole content, so both halves are pinned, and the rank
is pinned alongside them: an even-`T` pass at rank one would prove nothing, and
a future edit that quietly returned this file to rank-one blocks would turn the
even-`T` tests back into guards that cannot fail without changing a line of
their own code.
"""

import numpy as np
import pytest

import witness as W
from shared import kernels as K_
from shared import notions as NO

DEPTHS = (1, 2, 3)

#: The size of the same-sign control.  Three, because at two the collapse is
#: forced by the block shape and at four the Haar reference stops being cheap.
N3 = 3

#: Depths of the control.  Odd depths fail, even depths hold; both are pinned.
N3_ODD, N3_EVEN = (5, 7), (2, 4, 6, 8)

#: Measured ratios at `COE_SEED`, `n=3`, same-sign: `pair.max()/|diag|.max()`.
#: Quoted here so a drift shows up as a number rather than as a pass/fail.
N3_MEASURED = {1: 1.000000, 2: 1.000000, 3: 1.000000, 4: 1.000000,
               5: 1.134665, 6: 1.000000, 7: 1.054965, 8: 1.000000}


def _parity_blocks(n):
    """ The same-sign sector's two closed blocks: parity of the Hamming weight.

    This is the support pattern of the same-sign Haar kernel, which is why `u`
    is block-diagonal on it and why its RANK is `2^(n-1) - 1` per block rather
    than `2^n - 1`: one stationary measure per block, not one overall.
    """
    L = W.labels(n)
    return [[i for i in range(len(L)) if sum(L[i]) % 2 == p] for p in (0, 1)]


def _coe_same_sign(T):
    """ `(pair.max(), |diag|.max())` for the n=3 COE control at depth `T`. """
    KE = W.moment_kernel(T, 'same', N3, W.symmetric_gate(W.COE_SEED, N3))
    KH = W.haar_label_kernel('same', N3)
    _, pair, diag = NO.row_functionals(KE, KH, reference='traced')
    return float(pair.max()), float(np.abs(diag).max())


def _u_min_eig(T, n=N3, G=None):
    """ The most negative eigenvalue of `u = K/K_Haar - 1` over the blocks.

    `u` is symmetric on each block for a self-adjoint layer (measured `7e-16`),
    and `u >= 0` is the hypothesis of the collapse theorem: `u` PSD gives
    `|u(b,a)| <= sqrt(u(b,b) u(a,a)) <= max_c u(c,c)` and the pair max lands on
    the diagonal.  So this one number is the MECHANISM behind the parity split,
    and it is worth asserting next to the ratios it explains.
    """
    if G is None:
        G = W.symmetric_gate(W.COE_SEED, n)
    KE = W.moment_kernel(T, 'same', n, G)
    KH = W.haar_label_kernel('same', n)
    u = KE/np.where(KH > 1e-12, KH, 1.0) - 1.0
    return min(float(np.linalg.eigvalsh((u[np.ix_(b, b)]
                                         + u[np.ix_(b, b)].T)/2).min())
               for b in _parity_blocks(n))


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
def test_same_sign_collapse_holds_at_n2_because_it_cannot_do_otherwise(T):
    """ A SHAPE GUARD, NOT A CONTROL.  **This test cannot fail** (F53).

    It pins that the `n=2` same-sign kernel is block-`2x2`, hence that `u` is
    rank one, hence that the pair max collapses onto the diagonal identically --
    for every gate, every depth and either sign of the surviving eigenvalue.
    Measured: keeping only the negative mode gives `1.0000`; keeping only the
    positive mode gives `1.0000`; the worst ratio over 40 independent gates x
    `T=1..6` is `1.0000000034`.  It is a fine regression pin on the machinery
    and it is worthless as evidence for Theorem 1, which is what its docstring
    used to claim it was.

    The real control is `test_same_sign_collapse_FAILS_at_n3` below.
    """
    KE, KH, _, _ = W.kernels_at_depth(T, 'same')
    _, pair, diag = NO.row_functionals(KE, KH, reference='traced')
    assert abs(pair.max() - np.abs(diag).max()) < 1e-10


@pytest.mark.parametrize('T', DEPTHS)
def test_the_n2_same_sign_deviation_is_rank_one(T):
    """ The reason the test above cannot fail, measured instead of asserted.

    Each same-sign parity block of `u = K/K_Haar - 1` has exactly ONE singular
    value above roundoff.  A rank-one symmetric `u = +-ff^T` obeys
    `|u(b,a)| = |f(b)||f(a)| <= max_c f(c)^2` with no hypothesis on the sign,
    and at `n=2` both blocks are `2x2` so no other rank is available.  The
    numbers show it at exactly zero margin: at `T=1` the off-diagonal entry
    `0.086050` equals `sqrt(0.009561 x 0.774450)` to machine precision.

    If this ever reports rank > 1 at `n=2`, the vacuity argument above has
    stopped applying and the guard has silently become a real test -- which
    would be good news, and would need saying out loud rather than discovering.
    """
    KE, KH, _, _ = W.kernels_at_depth(T, 'same')
    u = KE/np.where(KH > 1e-12, KH, 1.0) - 1.0
    for blk in _parity_blocks(W.N):
        sv = np.linalg.svd(u[np.ix_(blk, blk)], compute_uv=False)
        assert len(blk) == 2, ('n=2 same-sign blocks are 2x2', blk)
        assert sv[1] < 1e-12*max(sv[0], 1e-300), (T, blk, sv)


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


# ------------------------ 3b. the same-sign control, at the size where it bites
@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_the_projector_route_reproduces_the_superoperator_route(sector):
    """ THE GATE ON EVERYTHING BELOW.  Run before trusting any `n=3` number.

    `moment_kernel` / `haar_label_kernel` reach the label kernel by applying the
    channel to the `2^n` projectors, never building the `q^4n`-square
    superoperator.  That is what makes `n=3` affordable, and it is a second
    implementation of the same quantity, so it has to be checked against the
    first at the size where both exist.  Measured agreement: `7e-16` over
    `T=1..3` and both sectors, and `6e-17` on the Haar reference.

    A rewrite that agrees with itself is not a rewrite that is right; the
    generalised per-site twirl is exactly the kind of index permutation that
    produces plausible numbers when it is wrong.
    """
    assert np.abs(W.haar_label_kernel(sector, W.N)
                  - W.label_kernel(W.haar_super(sector), sector)).max() < 1e-14
    for T in DEPTHS:
        new = W.moment_kernel(T, sector, W.N)
        old = W.label_kernel(W.moment_super(T, sector)[0], sector)
        assert np.abs(new - old).max() < 1e-14, (sector, T)


@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_the_n3_route_has_the_right_label_conventions(sector):
    """ The `n=3` Haar reference against `shared.kernels.haar_kernel`.

    The n=2 version of this test (top of the file) is there to check `shared/`
    by an independent route.  This one is there to check the OTHER direction:
    the projector ordering, the per-site axis map and the label ordering of the
    new size-`n` code, at the size where a transposition bug would first have
    somewhere to hide.  Both readings are worth having and they cost one line.
    """
    mine = W.haar_label_kernel(sector, N3)
    theirs = K_.haar_kernel(N3, W.Q, sector)
    assert np.abs(mine - theirs).max() < 1e-12


def test_the_coe_gate_is_self_adjoint_and_the_witness_gate_is_not():
    """ The hypothesis of `lem:palindrome`, checked rather than assumed.

    `G = U U^T` makes the layer self-adjoint, so the `pi`-symmetrised label
    kernel is symmetric: measured `1.1e-16` at `n=3`.  The file's own
    `entangling_gate` is not (`1.3e-1` at `n=3`, against `2e-16` at `n=2` where
    the 2x2 blocks force it), which is why the as-is gate is NOT the control
    for this: it fails the collapse at even `T` as well (`1.30` at `T=6`), but
    it violates A6 at the same time and so isolates nothing.  It remains a good
    control FOR A6, and that is what this test records it as.

    The `n=2` value is the trap in miniature: measure asymmetry there and the
    two gates look identical.
    """
    def asym(G, n):
        K = W.moment_kernel(1, 'same', n, G)
        w = np.array([np.trace(W.projector(b, 'same')).real
                      for b in W.labels(n)])
        assert w.min() > 0
        S = (np.sqrt(w)[:, None]*K)/np.sqrt(w)[None, :]
        return float(np.abs(S - S.T).max())

    assert asym(W.symmetric_gate(W.COE_SEED, N3), N3) < 1e-12
    assert asym(W.entangling_gate(W.SEED, N3), N3) > 1e-2
    assert asym(W.entangling_gate(W.SEED, W.N), W.N) < 1e-12    # the trap


@pytest.mark.parametrize('T', N3_ODD)
def test_same_sign_collapse_FAILS_at_n3(T):
    """ THE MISSING CONTROL.  Pinned in the refuted direction.

    At `n=3` with the fixed COE gate, the SAME-SIGN relative error sits strictly
    off the diagonal at odd depth.  Margins, which matter more than the
    pass/fail because they are small enough for a sloppy tolerance to swallow:

        T=5   pair 8.207624e-05   diag 7.233522e-05   ratio 1.134665
        T=7   pair 1.516821e-06   diag 1.437793e-06   ratio 1.054965

    Both are four to five orders of magnitude above the roundoff floor of the
    quantities they are computed from, so the gap is not a cancellation
    artefact; the second assertion below pins that separately, because "the
    ratio exceeded 1" is exactly the kind of claim that survives a bug.  The
    failing pair at `T=5` is `(0,1,0)` vs `(1,0,0)`.

    Ratio bounds are set below the measured value with a few percent of room --
    tight enough that a regression to `1.0000` fails loudly, loose enough that
    a compiler's summation order does not.  **Do not relax them toward 1.0**:
    the whole content of this test is that the ratio is not 1, and a bound of
    `1.001` would pass on noise.  If this test starts reporting collapse,
    something restored a symmetry the ensemble was chosen not to have.

    8 of 30 independent COE gates fail this way (seeds 0..29, odd `T <= 11`,
    worst ratio 4.33), so the seed is not doing exotic work; it is doing
    reproducible work.  Verified range: `q=2`, `n=3`, `T <= 8`.
    """
    pair, diag = _coe_same_sign(T)
    bound = {5: 1.10, 7: 1.04}[T]
    assert pair > bound*diag, (T, pair, diag, pair/diag)
    assert diag > 1e-9, (T, diag)          # the gap is not two roundoffs apart
    # ...and the mechanism: at odd `T` the deviation is genuinely indefinite,
    # by 6 to 11 orders more than roundoff (`-1.5e-6` at T=5, `-3.9e-6` at T=7),
    # so the collapse was not protected here.  Failing this line while the two
    # above still pass would mean the ratio moved for some other reason.
    assert _u_min_eig(T) < -1e-9, (T, _u_min_eig(T))


@pytest.mark.parametrize('T', N3_EVEN)
def test_even_depth_collapse_holds_at_n3(T):
    """ `lem:palindrome` (2), and the first time it has been NON-VACUOUSLY true.

    A self-adjoint layer makes an even-`T` word a mirror square, which gives
    A1'' and restores the collapse; an odd word has an unprotected middle
    letter and does not.  This is the even half of that split, on the same
    ensemble, same gate, same code path as the failing test above -- the two
    differ only in the parity of `T`, which is what makes the pair an
    experiment rather than two measurements.

    Non-vacuous is the operative word and it is the entire reason this test is
    worth more than its odd-`T` sibling.  Every previous confirmation of the
    even-`T` restoration in this repo was taken at `n=2`, where `u` is rank one
    and the collapse holds unconditionally -- the lemma was never at risk, so
    its agreement carried no information.  Here `u` has rank three (pinned by
    `test_the_n3_deviation_has_rank_three`), the same ensemble's odd depths do
    fail, and the even depths hold to `1.000000000000`.

    Measured margin: `|pair - diag| < 1e-17` at every even `T`, i.e. exact
    agreement, not agreement within a tolerance chosen after the fact.

    The mechanism is asserted alongside the number, because a ratio of exactly
    `1.0` is what BOTH a working restoration and a broken kernel produce.  At
    even `T` the deviation `u` is PSD -- `lam_min` is `-8e-16, -4e-15, -6e-15,
    -7e-15` at `T=2,4,6,8`, which is zero -- and PSD is precisely the
    hypothesis under which the pair max must sit on the diagonal.  At the odd
    depths of the sibling test the same quantity is `-1.5e-6` and `-3.9e-6`,
    nine orders larger.  So the parity split is visible in the mechanism and
    not only in the outcome, which is the difference between a confirmation and
    a coincidence.
    """
    pair, diag = _coe_same_sign(T)
    assert abs(pair - diag) < 1e-10, (T, pair, diag)
    assert abs(N3_MEASURED[T] - pair/diag) < 1e-5
    assert _u_min_eig(T) > -1e-12, (T, _u_min_eig(T))


@pytest.mark.parametrize('T', (1, 5))
def test_the_n3_deviation_has_rank_three(T):
    """ What makes the even-`T` test above capable of failing.

    Each same-sign parity block is `4x4` at `n=3`, carries one stationary
    measure, and leaves `u` of rank three -- measured singular values
    `[9.7e-1, 4.8e-1, 1.6e-1, 3.2e-16]` at `T=1`, and
    `[5.2e-5, 1.5e-6, 9.0e-9, 1.9e-15]` at `T=5`.  Rank three is above the
    rank-one regime in which the collapse is automatic (see
    `test_the_n2_same_sign_deviation_is_rank_one`), so at even `T` the collapse
    had somewhere to break and did not.

    This test exists because the previous same-sign "control" was vacuous for a
    reason invisible in its own assertion.  Pinning the rank puts the reason in
    the suite: if a future edit returns these blocks to rank one, THIS fails,
    rather than the even-`T` tests silently becoming guards.

    The null singular value is bounded ABSOLUTELY, not relative to `sv[0]`.
    `u` is a ratio of `O(1)` kernel entries, so its noise floor stays near
    `1e-15` while the whole block decays like `lam_2^T` -- a relative bound
    passes at `T=1` and fails at `T=5` for no reason but the decay.  Writing it
    relative was this test's own first version, and it failed correctly.
    """
    KE = W.moment_kernel(T, 'same', N3, W.symmetric_gate(W.COE_SEED, N3))
    KH = W.haar_label_kernel('same', N3)
    u = KE/np.where(KH > 1e-12, KH, 1.0) - 1.0
    for blk in _parity_blocks(N3):
        assert len(blk) == 4, blk
        sv = np.linalg.svd(u[np.ix_(blk, blk)], compute_uv=False)
        assert sv[2] > 1e-6*sv[0], (T, blk, sv)     # rank at least three
        assert sv[3] < 1e-13, (T, blk, sv)          # and exactly three
        assert sv[2] > 1e3*sv[3], (T, blk, sv)      # with room between them


@pytest.mark.slow
def test_even_depth_collapse_holds_across_thirty_coe_gates():
    """ The control's range, at breadth rather than at one seed.  ~20 s.

    30 independent COE gates at `n=3`: the collapse holds to `1e-12` at every
    even `T` in `N3_EVEN` for all 30, and fails at some odd `T` for 8 of them
    (seeds 0..29, worst ratio 4.33 at seed 20, `T=3`).  Both halves are
    asserted, the second as a floor: if NO gate fails at odd depth, the
    ensemble has stopped being a counterexample and the even-`T` result below
    it has gone vacuous again.

    Marked slow rather than trimmed to fit, per `CONVENTIONS.md` Section 4; the
    single-seed versions above carry the same claims inside the default suite.
    """
    KH = W.haar_label_kernel('same', N3)
    nfail = 0
    for seed in range(30):
        G = W.symmetric_gate(seed, N3)
        for T in N3_EVEN:
            KE = W.moment_kernel(T, 'same', N3, G)
            _, pair, diag = NO.row_functionals(KE, KH, reference='traced')
            assert abs(pair.max() - np.abs(diag).max()) < 1e-12*max(
                np.abs(diag).max(), 1e-12), (seed, T)
        for T in (1, 3, 5, 7):
            KE = W.moment_kernel(T, 'same', N3, G)
            _, pair, diag = NO.row_functionals(KE, KH, reference='traced')
            if pair.max() > (1 + 1e-9)*np.abs(diag).max():
                nfail += 1
                break
    assert nfail == 8, nfail


def test_assert_layer_psd_is_one_sided():
    """ `shared.kernels.assert_layer_psd` FIRES on an ensemble that collapses.

    The recorded witness for that guard, and the reason its docstring says in
    so many words that failing it does not mean the collapse is false.  The
    witness's same-sign layer at `n=2` has `lam_min = -7.8555e-2` -- the very
    same number as its mixed layer, both sectors having spectrum
    `{-0.0785547, +0.0860504, 1, 1}` -- so the assertion fires in both.  In the
    mixed sector the collapse then really does fail, by ~5x at odd depth.  In
    the same-sign sector it holds at every depth.  One value, two opposite
    truths: `eigvalsh` on the symmetrised kernel is SUFFICIENT, never a
    discriminator, and it was recorded as two-directional evidence once (F53).

    Anyone who trips this assertion on a fine ensemble and is tempted to relax
    it should read this test first: that is what it is here for.
    """
    w = np.array([np.trace(W.projector(b, 'same')).real for b in W.LABELS])
    for sector in ('same', 'mixed'):
        L = W.moment_kernel(1, sector, W.N)
        lam = K_.layer_psd_lam_min(L, w)
        assert abs(lam - (-0.0785547)) < 1e-6, (sector, lam)
        with pytest.raises(AssertionError, match='not PSD'):
            K_.assert_layer_psd(L, w, what=f'witness {sector} layer')

    # ...and the same-sign collapse holds there anyway, at every depth.
    for T in range(1, 7):
        KE, KH, _, _ = W.kernels_at_depth(T, 'same')
        _, pair, diag = NO.row_functionals(KE, KH, reference='traced')
        assert abs(pair.max() - np.abs(diag).max()) < 1e-10, T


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
