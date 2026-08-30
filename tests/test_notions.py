"""
Tier-1 tests for `shared.notions`: the nine convergence-notion readouts.

The exact oracle used here is the smallest one available and it is a strong
one: **at n=2 a single Haar two-site gate IS an exact 2-design**, so the depth-1
label kernel equals the Haar reference to machine precision in both sectors and
every one of the nine notions must be exactly zero.  That single case pins the
support-mask trap that upstream shipped -- a bare `H > 0` mask admits numerical
zeros and returned a relative error of 1.078 at exactly this point.

Everything else here pins a failure mode rather than a value, because the
failure modes in this material all return plausible numbers: a strong notion
maximised over a subset of the sectors, a subdominant eigenvalue that is
actually 1, a Haar reference that is the stationary measure where the truth is
a point mass, and an argmax read off a tie.

`dense_kernel` below is a test utility, not a shared route.  When
`shared/solvers.py` lands it should move there and this file should import it;
it lives here for now because `shared/notions.py` deliberately does not build
kernels (that separation is the whole point of the module) and a test needs one
from somewhere.
"""

from itertools import combinations

import numpy as np
import pytest

from shared import kernels as K_
from shared import notions as NO


def dense_kernel(n, q, sector, edges, depth=1):
    """ The dense 2^n x 2^n depth-`depth` label kernel, ROW convention.

    Built by pushing one delta per label through `kernels.apply_row_transfer`,
    which is the row direction: column `b` starts as the delta at `b` and is
    `K^t(b, .)` afterwards.  Site 0 is the leading axis, i.e. the most
    significant bit, matching `shared/kernels.py`.
    """
    N = 1 << n
    S = np.zeros((2,)*n + (N,))
    for b in range(N):
        S[tuple((b >> (n - 1 - i)) & 1 for i in range(n)) + (b,)] = 1.0
    for _ in range(depth):
        S = K_.apply_row_transfer(S, edges, q, sector)
    out = np.zeros((N, N))
    for a in range(N):
        out[:, a] = S[tuple((a >> (n - 1 - i)) & 1 for i in range(n))]
    return out


def complete_edges(n):
    """ Every pair: the edge-averaged layer rule on the complete graph.

    NOT the perfect-matching family -- one uniformly random edge per layer, not
    a site-covering matching.  Used here because it is the cheapest nontrivial
    kernel available without a family module, and because notions are supposed
    not to care which family produced their argument.
    """
    return list(combinations(range(n), 2))


# ------------------------------------------------- the exact-oracle gate
def test_two_sites_one_layer_is_exactly_haar(q):
    """ The premise of the next test, checked rather than assumed. """
    for s in K_.SECTORS:
        K = dense_kernel(2, q, s, [(0, 1)])
        assert np.abs(K - K_.haar_kernel(2, q, s)).max() < 1e-15, s


def test_every_notion_is_zero_at_an_exact_two_design(q):
    """ All nine notions vanish where the ensemble is exactly Haar.

    THE SUPPORT-MASK TRAP LIVES HERE.  `relative_*` divides by the reference,
    and with a bare `H > 0` mask the structural zeros of the same-sign sector
    (the wrong parity block) enter the ratio as numerical noise.  Upstream that
    returned 1.078 for a quantity that is exactly 0.  A tolerance mask returns
    0, and this test is what keeps it a tolerance.
    """
    Ks = {s: dense_kernel(2, q, s, [(0, 1)]) for s in K_.SECTORS}
    got = NO.notions_at_depth(Ks, 2, q, period_kernels=Ks,
                              sector_collapse_licensed=True)
    for key in ('anticoncentration', 'additive_weak', 'additive_strong',
                'relative_weak', 'relative_strong', 'measurable_weak',
                'measurable_strong'):
        assert abs(got[key]) < 1e-12, (key, got[key])


def test_depth_zero_matches_the_definition(q):
    """ At depth 0 the kernel is the identity and the TVD is computable by hand.

    `TVD(delta_b, H_b) = 1 - H[b,b]`, so the additive error is
    `2 max_b (1 - H[b,b])`.  A closed form checked against the implementation is
    the second independent route this tier asks for.
    """
    n = 4
    N = 1 << n
    Ks = {s: np.eye(N) for s in K_.SECTORS}
    got = NO.notions_at_depth(Ks, n, q, sector_collapse_licensed=True)
    H = K_.haar_kernel(n, q, 'same')
    want = 2.0*max(1.0 - H[b, b] for b in K_.valid_rows(n, 'same'))
    assert abs(got['additive_weak'] - want) < 1e-12


# ------------------------------------------------------ the failure modes
def test_strong_notions_refuse_a_missing_sector(q):
    """ A supremum over a subset is not a supremum, and does not look wrong.

    Same shape as the missing `(0,2)` sector that
    `kernels.assert_sectors_complete` rules out: the answer stays a plausible
    error curve and is simply too small.
    """
    Ks = {'same': dense_kernel(2, q, 'same', [(0, 1)])}
    with pytest.raises(ValueError, match='maximum over sectors'):
        NO.notions_at_depth(Ks, 2, q, check=False,
                            sector_collapse_licensed=True)


def test_subdominant_modulus_drops_every_near_unit_eigenvalue(q):
    """ Both sectors carry more than one stationary mode.

    Measured at n=2: the two largest eigenvalue moduli are 1 and 1 in BOTH
    sectors -- the same-sign sector's two parity blocks, and the mixed sector's
    stationary measure plus its absorbing identity-Pauli row.  "Sort and take
    the second" returns 1 here, which reads as a chain that never converges.
    """
    for s in K_.SECTORS:
        K = dense_kernel(2, q, s, [(0, 1)])
        ev = np.sort(np.abs(np.linalg.eigvals(K)))[::-1]
        assert ev[1] > 1 - 1e-9, 'the premise: the second eigenvalue IS 1'
        assert NO.subdominant_modulus(K) < 1e-9


def test_assert_haar_reference_catches_the_absorbing_row(q):
    """ The specific wrong reference upstream shipped, pinned in the refuted
    direction: the mixed all-ones row as the stationary measure, not delta. """
    n = 3
    H = K_.haar_kernel(n, q, 'mixed')
    NO.assert_haar_reference(H, n, q, 'mixed')         # the right one passes
    H_bad = H.copy()
    H_bad[-1] = K_.stationary(n, q, 'mixed')
    with pytest.raises(AssertionError, match='identity Pauli'):
        NO.assert_haar_reference(H_bad, n, q, 'mixed')
    # Note what this object also is: with its last row replaced, EVERY row is
    # the stationary measure, so it is rank 1 as well and the A7 clause would
    # catch it too.  The absorbing-row clause runs first because "the identity
    # Pauli's row is delta" is the more specific diagnosis, and it is the one
    # upstream actually shipped.
    assert np.linalg.matrix_rank(H_bad) == 1


def broadcast_measure(n, q, which):
    """ Adam Auditor's F13 counterexamples: a rank-1 stand-in for the rank-2
    Haar projector, one measure copied into every row.

    `parity0`
        the same-sign parity-0 stationary measure -- the C2 incident verbatim,
        the one `assert_haar_reference`'s own docstring named as its reason for
        existing.
    `trace`
        the trace measure `mu(a) ~ Tr Pi_a`, which is the MIXTURE of the two
        class limits.  It has full support, so it is the sharper of the two:
        it also survives `assert_no_leakage_off_support`, which is what catches
        the parity-0 one in the collector.  No row of the true kernel ever
        converges to it -- at q=2 it differs from the truth by a factor ~2.
    """
    N = 1 << n
    if which == 'parity0':
        return np.broadcast_to(K_.stationary(n, q, 'same', 0), (N, N)).copy()
    w = np.bitwise_count(np.arange(N, dtype=np.int64)).astype(float)
    tr = float(q)**n*((q + 1)/2.0)**(n - w)*((q - 1)/2.0)**w
    return np.broadcast_to(tr/tr.sum(), (N, N)).copy()


@pytest.mark.parametrize('which', ['parity0', 'trace'])
def test_haar_structure_refuses_a_rank_one_stand_in(q, which):
    """ F13, the sharpest instance of "named for a sufficient condition,
    checks a necessary one": the function whose docstring cited the
    stationary-measure incident as its reason for existing PASSED that
    incident.  Rank 1 where A7 fixes rank 2, and nothing said so.

    Both clauses of the old body are satisfied by these objects -- the shape is
    right and every row is a probability vector -- which is the generative
    question answering itself: the set it accepted was every row-stochastic
    matrix of the right shape whose mixed all-ones row is a delta, and that set
    contains the failure the function is named after.
    """
    n = 4
    bad = broadcast_measure(n, q, which)
    assert np.linalg.matrix_rank(bad) == 1, 'the premise: it IS rank 1'
    assert np.abs(bad.sum(axis=1) - 1).max() < 1e-12, 'and it IS stochastic'
    with pytest.raises(AssertionError, match='ONE distinct row'):
        NO.assert_haar_structure(bad, n, 'same')
    with pytest.raises(AssertionError, match='ONE distinct row'):
        NO.assert_haar_reference(bad, n, q, 'same')


def test_the_rank_one_stand_in_pins_the_error_flat(q):
    """ Why the rank clause is worth its lines: what the accepted object DID.

    A rank-1 reference does not make the error large, it makes it constant --
    the curve stops decaying and reads as an ensemble that never converges,
    which is a plausible-looking result rather than an obvious bug.  Measured
    at n=4, q=2 (audit F13): `2.000000` at every depth for the parity-0
    broadcast against a truth decaying `0.81 -> 0.24 -> 0.022 -> 1.7e-4`.
    """
    n = 4
    bad = broadcast_measure(n, q, 'parity0')
    rows = K_.valid_rows(n, 'same')
    flat, true = [], []
    for T in (2, 4, 8, 16):
        K = dense_kernel(n, q, 'same', complete_edges(n), depth=T)
        flat.append(2*NO.row_functionals(K, bad)[0][rows].max())
        true.append(2*NO.row_functionals(
            K, K_.haar_kernel(n, q, 'same'))[0][rows].max())
    assert max(flat) - min(flat) < 1e-12, 'the stand-in gives a FLAT curve'
    assert true[0] > 10*true[-1], 'while the truth decays by more than 10x'


def test_haar_reference_catches_a_structurally_right_wrong_measure(q):
    """ The clause the rank check does NOT cover, and why the signature gained
    `q`: a reference with exactly the right structure and the wrong numbers.

    Building the same-sign reference at the wrong local dimension gives a
    rank-2 idempotent with the right parity split -- `assert_haar_structure`
    passes it, correctly, because it is checking A7 and A7 holds.  Only the
    comparison against the canonical construction distinguishes it, which is
    what makes `assert_haar_reference` a sufficient check and its name honest.
    """
    n = 3
    H_bad = K_.haar_kernel(n, q + 1, 'same')
    NO.assert_haar_structure(H_bad, n, 'same')         # A7 holds for it
    with pytest.raises(AssertionError, match='not the Haar reference'):
        NO.assert_haar_reference(H_bad, n, q, 'same')


def test_haar_structure_refuses_a_projector_onto_the_wrong_two_classes(q):
    """ The parity clause, demonstrated firing -- the one guard here that a
    rank-2 idempotent can still fail.

    Built as a genuine rank-2 projector: the labels are split into the low and
    high halves and each block carries the uniform measure on itself.  It is
    stochastic, rank 2 and exactly idempotent, so the three clauses before it
    all pass; it is simply a DIFFERENT chain's equilibrium.  Every readout in
    this module would return a plausible curve against it.
    """
    n, N = 3, 8
    H = np.zeros((N, N))
    H[:N//2, :N//2] = 2.0/N
    H[N//2:, N//2:] = 2.0/N
    assert np.linalg.matrix_rank(H) == 2 and np.abs(H @ H - H).max() < 1e-15
    assert np.abs(H.sum(axis=1) - 1).max() < 1e-15
    with pytest.raises(AssertionError, match='do not split by the'):
        NO.assert_haar_structure(H, n, 'same')


def test_subdominant_modulus_refuses_a_layer_that_freezes_a_site(q):
    """ F14: a layer that misses an edge leaves sites frozen, which multiplies
    the unit eigenspace and is invisible to every other oracle.

    Measured (audit F14, same-sign, q=2): the single-edge layer gives 4 unit
    eigenvalues at n=3 and 8 at n=4, against the 2 that A7 fixes, and the
    reported decay rate is `1.11e-16` -- "converges in one layer", on a chain
    that never converges at all.  Under-reporting is the dangerous direction:
    it manufactures a design certificate.

    The kernel stays row-stochastic and non-negative throughout, which is the
    whole point: those are the checks that do not fire.
    """
    for n in (3, 4):
        good = dense_kernel(n, q, 'same', complete_edges(n))
        frozen = dense_kernel(n, q, 'same', [(0, 1)])
        assert np.abs(frozen.sum(axis=1) - 1).max() < 1e-12
        assert frozen.min() > -1e-14
        assert NO.subdominant_modulus(good) > 0.5, 'the covering layer is fine'

        ev = np.abs(np.linalg.eigvals(frozen))
        assert np.count_nonzero(ev >= 1 - 1e-9) == 1 << (n - 1)
        assert NO.subdominant_modulus(frozen, unit_modes=None) < 1e-12, (
            'the premise: unguarded, it reports "converges in one layer"')
        with pytest.raises(AssertionError, match='not the 2 that A7 fixes'):
            NO.subdominant_modulus(frozen)


def test_subdominant_modulus_refuses_a_modulus_one_that_is_not_plus_one(q):
    """ The second, cheaper-to-hit variant of F14: the drop is by MODULUS, so a
    periodic chain's `-1` would be discarded as stationary and the function
    would report a decay rate for a chain that oscillates forever. """
    K = np.array([[0.0, 1.0], [1.0, 0.0]])         # eigenvalues +1 and -1
    ev = np.linalg.eigvals(K)
    assert np.count_nonzero(np.abs(ev) >= 1 - 1e-9) == 2, 'the premise'
    with pytest.raises(AssertionError, match='not \\+1'):
        NO.subdominant_modulus(K)


# ------------------------------------------------------------- the licences
def test_strong_notions_need_the_A1_licence_declared(q):
    """ F15: `notions.py` rested on A1 and named only A4.

    A1 (transposition invariance) is what collapses the sixteen orientation
    words onto two sectors; A4 (conjugation invariance) is what makes `(0,2)` a
    relabelling of `(2,0)`.  Only the second was checked, and grep for `A1` in
    `shared/` returned nothing.  A1 is measured FALSE at even brickwork depth
    for both boundary conditions, so the module was correct only because
    `perfect_matching` is the family that happens to be active -- exactly the
    condition `shared/registry.py` exists to remove.

    Undeclared must raise rather than default, for the same reason `LAYER_RULE`
    has no default.
    """
    n = 4
    Ks = {s: dense_kernel(n, q, s, complete_edges(n), depth=2)
          for s in K_.SECTORS}
    with pytest.raises(ValueError, match='A1 \\(transposition invariance\\)'):
        NO.notions_at_depth(Ks, n, q)
    with pytest.raises(ValueError, match='not declared'):
        NO.additive_error(*_tvd_and_rows(Ks, n, q), strong=True)


def test_strong_notions_are_withheld_where_A1_is_declared_false(q):
    """ The brickwork-at-even-depth case: weak notions still computed, strong
    ones ABSENT from the result rather than returned wrong.

    Absence is the loud choice: a consumer that reads `out['additive_strong']`
    gets a `KeyError` naming the key, where a `None` or a silently-weak value
    would propagate into a curve.  The reason is carried in the result under
    `strong_notions_withheld`, so a sweep can report why rather than crash.
    """
    n = 4
    Ks = {s: dense_kernel(n, q, s, complete_edges(n), depth=2)
          for s in K_.SECTORS}
    P = {s: dense_kernel(n, q, s, complete_edges(n)) for s in K_.SECTORS}
    got = NO.notions_at_depth(Ks, n, q, period_kernels=P,
                              sector_collapse_licensed=False)
    for weak in ('additive_weak', 'relative_weak', 'measurable_weak',
                 'spectral_gap_weak', 'anticoncentration'):
        assert weak in got
    for strong in ('additive_strong', 'relative_strong', 'measurable_strong',
                   'spectral_gap_strong', 'strong_sector_additive'):
        assert strong not in got
    assert 'A1' in got['strong_notions_withheld']

    lic = NO.notions_at_depth(Ks, n, q, period_kernels=P,
                              sector_collapse_licensed=True)
    assert lic['additive_strong'] >= lic['additive_weak']


def _tvd_and_rows(Ks, n, q):
    tvd, rows = {}, {}
    for s, K in Ks.items():
        tvd[s] = NO.row_functionals(K, K_.haar_kernel(n, q, s))[0]
        rows[s] = K_.valid_rows(n, s)
    return tvd, rows


def test_leakage_off_the_reference_support_is_caught(q):
    """ Mass where the reference has none is an INFINITE relative error, and
    the pair-ratio mask would report it as zero. """
    n = 3
    H = K_.haar_kernel(n, q, 'same')
    K = H.copy()
    off = np.argwhere(H[0] == 0.0)[0, 0]               # a wrong-parity column
    K[0, off] = 0.1
    with pytest.raises(AssertionError, match='no\\s+support'):
        NO.assert_no_leakage_off_support(K, H)


def test_ties_are_reported_and_are_real(q):
    """ An argmax over a tie is arbitrary, so the count is returned with it.

    Upstream read "the optimal label is the collision one" off exactly such a
    tie: two of its modules report all-zeros and all-ones respectively, from
    the same numbers, because they iterate in different index order.
    """
    n = 4
    Ks = {s: dense_kernel(n, q, s, complete_edges(n), depth=2)
          for s in K_.SECTORS}
    got = NO.notions_at_depth(Ks, n, q, sector_collapse_licensed=True)
    assert got['ties_additive_mixed'] > 1, 'expected a tie in the mixed sector'
    tvd, _, _ = NO.row_functionals(Ks['mixed'], K_.haar_kernel(n, q, 'mixed'))
    rows = K_.valid_rows(n, 'mixed')
    top = tvd[rows].max()
    counted = int(np.count_nonzero(tvd[rows] >= top - NO.TIE_TOL*max(top, 1)))
    assert counted == got['ties_additive_mixed']


def test_every_argmax_is_reported_with_a_tie_count(q):
    """ F20: `arg_relative_*` was a bare `np.argmax` in the same loop where
    `arg_additive_*` carried a count, against the module's own stated rule.

    The relative functional is where a tie is most expected -- F12 found the
    pair maximum attained by a diagonal/off-diagonal TIE rather than by
    diagonal dominance -- so an argmax read off it without a count is exactly
    the reported case. Asserted here as a property of the OUTPUT SHAPE, not of
    one instance: every `arg_*` key must have a matching `ties_*` key, so a
    future diagnostic cannot be added without one.
    """
    n = 4
    Ks = {s: dense_kernel(n, q, s, complete_edges(n), depth=2)
          for s in K_.SECTORS}
    got = NO.notions_at_depth(Ks, n, q, sector_collapse_licensed=True)
    args = [k for k in got if k.startswith('arg_')]
    ties = [k for k in got if k.startswith('ties_')]
    # THE PROPERTY IS THE PAIRING, IN BOTH DIRECTIONS.  The literal
    # `len(args) == 4` that stood here was an accidental coupling to the output
    # SHAPE: it went red when SH5 added the pair functional's COLUMN argmax
    # (`arg_relative_col_*`) *together with* its tie count, i.e. on an addition
    # that obeyed the rule this test exists to enforce.  What replaces it is
    # STRICTLY STRONGER, not looser, in three ways -- the map is checked in
    # both directions (a `ties_` with no `arg_` was previously invisible), the
    # two sectors must carry the SAME diagnostics (a key added for one sector
    # only was previously invisible), and the non-emptiness clause stops it
    # ever going vacuously green.
    assert args and ties, (args, ties)
    assert sorted(k.replace('arg_', '', 1) for k in args) == \
        sorted(k.replace('ties_', '', 1) for k in ties)
    per_sector = {}
    for k in args:
        stem, _, s = k.rpartition('_')
        per_sector.setdefault(s, set()).add(stem)
    assert set(per_sector) == set(K_.SECTORS), sorted(per_sector)
    assert len(set(map(frozenset, per_sector.values()))) == 1, per_sector
    for k in args:
        assert k.replace('arg_', 'ties_', 1) in got, k
        assert got[k.replace('arg_', 'ties_', 1)] >= 1

    # And the count is real, over EVERY row -- `relative_error` maxes over all
    # of them, so a diagnostic on `valid_rows` would name a label the reported
    # value need not have come from.
    _, pair, _ = NO.row_functionals(Ks['mixed'], K_.haar_kernel(n, q, 'mixed'))
    top = pair.max()
    counted = int(np.count_nonzero(pair >= top - NO.TIE_TOL*max(top, 1)))
    assert counted == got['ties_relative_mixed']
    assert abs(got['relative_mixed'] - top) < 1e-15


def test_an_exactly_tied_sector_is_reported_as_a_tie(q):
    """ The other half of F20: `strong_sector_*` decided with a bare `>` and so
    reported `'same'` on an exact tie -- a claim about which sector dominates,
    made where nothing dominates.

    Demonstrated on the case where the tie is structural rather than lucky: at
    n=2 one Haar two-site gate is an exact 2-design, so every notion is exactly
    0 in both sectors and neither sector attains anything.
    """
    Ks = {s: dense_kernel(2, q, s, [(0, 1)]) for s in K_.SECTORS}
    got = NO.notions_at_depth(Ks, 2, q, sector_collapse_licensed=True)
    assert got['additive_strong'] < 1e-12, 'the premise: both sectors are 0'
    assert got['strong_sector_additive'] == 'tie'
    assert got['strong_sector_relative'] == 'tie'

    # A genuine separation must still be reported as one, or the tolerance has
    # swallowed the answer.
    n = 4
    Ks = {s: dense_kernel(n, q, s, complete_edges(n), depth=2)
          for s in K_.SECTORS}
    got = NO.notions_at_depth(Ks, n, q, sector_collapse_licensed=True)
    assert got['strong_sector_additive'] in ('same', 'mixed')


# --------------------------------------------------------- structural facts
def test_measurable_equals_additive_at_k_two(q):
    """ Proposition 3, applied in exactly one place.  A k=2 accident: it fails
    at k >= 3, and this test is the marker for whoever gets there. """
    n = 4
    Ks = {s: dense_kernel(n, q, s, complete_edges(n), depth=3)
          for s in K_.SECTORS}
    got = NO.notions_at_depth(Ks, n, q, sector_collapse_licensed=True)
    assert got['measurable_weak'] == got['additive_weak']
    assert got['measurable_strong'] == got['additive_strong']


def test_the_two_sectors_share_a_spectrum(q):
    """ The label kernels of the two sectors are conjugate, so the decay rate
    is one number and `spectral_gap_strong` differs from the weak one only
    through the amplitudes, never through the rate. """
    n = 4
    P = {s: dense_kernel(n, q, s, complete_edges(n)) for s in K_.SECTORS}
    gaps = [NO.subdominant_modulus(P[s]) for s in K_.SECTORS]
    assert abs(gaps[0] - gaps[1]) < 1e-10


def test_additive_error_decays_with_depth(q):
    n = 4
    prev = np.inf
    for T in (1, 2, 4, 8):
        Ks = {s: dense_kernel(n, q, s, complete_edges(n), depth=T)
              for s in K_.SECTORS}
        got = NO.notions_at_depth(Ks, n, q, sector_collapse_licensed=True)
        assert 0.0 <= got['additive_strong'] < prev
        assert got['additive_strong'] >= got['additive_weak']
        prev = got['additive_strong']


# ------------------------------------------- the pinning guard, C18/F35
def test_pinned_guard_fires_on_the_underflow_floor_and_not_on_a_deep_tail():
    """ `assert_max_not_pinned_to_tolerance` on the branch where it is LIVE.

    Before audit C18 this guard was called only on the `'traced'` branch, where
    `assert_support_gap` refuses the whole band it fires on first -- 0 firings
    in 20 000 constructed rows.  It is now called on the `'closed_form'` branch
    against `UNDERFLOW_FLOOR`, a constant no mask shares, and both halves are
    pinned here: it must fire on a max sitting on the double range and it must
    NOT fire on a max merely deep in the tail, which `PATTERN.md` 0.3 says is
    the expected place for it.
    """
    deep = np.array([[1.0, 1e-3, 1e-100]])
    val, col, at, _ = NO.pair_functional(deep*np.array([[1, 1, 1e3]]), deep,
                                        'closed_form')
    assert int(col[0]) == 2 and at[0] == pytest.approx(1e-100)

    floored = np.array([[1.0, 1e-3, 1e-307]])
    with pytest.raises(AssertionError, match='pinned to a constant'):
        NO.pair_functional(floored*np.array([[1, 1, 1e3]]), floored,
                          'closed_form')


def test_pinned_guard_is_silent_on_every_reference_this_repo_builds():
    """ THE FALSE-ALARM CONTROL for the test above.  The new call is on the
    branch every family uses, so it has to be shown silent there -- the
    smallest kept `pi/pi_max` on these is `6.3e-7` to `3.8e-13`, and the guard
    fires at `1e-306`. """
    for n, q, sector in ((10, 2, 'mixed'), (8, 5, 'mixed'), (10, 2, 'same')):
        H = K_.haar_kernel(n, q, sector)
        rows = K_.valid_rows(n, sector)[:8]
        Km = H[rows].copy()
        Km[:, 0] *= 3.0                      # a deviation somewhere legitimate
        NO.pair_functional(Km, H[rows], 'closed_form')
