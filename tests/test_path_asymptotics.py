"""The `graphs/path` asymptotic amplitude forms (`families/graphs/path/asymptotics.py`).

Pins, in order of how much rests on them:

  * `rho = 1/q`, the wall-spin correlation, against the dense `2^n` measure --
    this is the single fact all three weak rows reduce to;
  * each of the five closed forms by its FLATNESS column, not by its constant,
    because a leading constant can be right while the form is wrong (the
    `graphs/complete` `b(n)` incident, `auditor_suggestions.md`);
  * the two overflow repairs, at the `(n, q)` that used to fail;
  * the `deliverables.amplitudes(..., weak_only=True)` contract -- that the
    weak cells are reachable at `q = 5, 7` WITHOUT the mixed sector.

This is also the first test `graphs/path` has (correctness finding F88).
"""
import numpy as np
import pytest

from families.graphs.path import asymptotics as AS
from families.graphs.path import deliverables as DEL
from families.graphs.path import mixed_form as MF
from families.graphs.path import wall_form as WF


# --------------------------------------------------------------- rho = 1/q
@pytest.mark.parametrize('q', [2, 3, 5, 7])
def test_rho_is_one_over_q_as_an_identity(q):
    """Not a measurement: `s -> (1-s)/(1+s)` is an involution and
    `s = (q-1)/(q+1)` is its `1/q`."""
    assert abs(AS.rho(q) - 1.0/q) < 1e-15
    s = (q - 1.0)/(q + 1.0)
    assert abs((1 - AS.rho(q))/(1 + AS.rho(q)) - s) < 1e-15


@pytest.mark.parametrize('n,q,p', [(6, 2, 0), (6, 2, 1), (8, 3, 0),
                                   (8, 5, 1), (7, 7, 0)])
def test_closed_correlations_match_the_dense_stationary_measure(n, q, p):
    """The one check that would catch a wrong `pi` -- the failure class no
    structural oracle sees (`_agents/correctness-auditor/notes.md`, C1)."""
    from shared import kernels as K
    from families.graphs.path import spectrum as SP
    idx = SP.parity_index(n, p)
    pi = K.stationary(n, q, 'same', p)[idx]
    pi = pi/pi.sum()
    ps = WF.prefix_signs(n)[idx]
    assert np.abs(ps.T @ (pi[:, None]*ps)
                  - AS.pair_correlation(n, q, p)).max() < 1e-13
    assert np.abs(pi @ ps - AS.spin_mean(n, q, p)).max() < 1e-13


# ------------------------------------------------------- the flatness columns
@pytest.mark.parametrize('q', [2, 3, 5, 7])
def test_weak_leading_forms_have_the_derived_subleading_constant(q):
    """`n^2 (A/A_leading - 1)` must approach the constant DERIVED before it was
    measured, and must be flat -- checking `A/n -> (8/pi^2)s` instead would
    pass on a form with the wrong `1/n` term."""
    s = (q - 1.0)/(q + 1.0)
    k_rel = np.pi**2*(3.0*q/(q - 1.0)**2 - 1.0/6.0)
    k_anti = -np.pi**2*(q/(q - 1.0)**2 + 1.0/6.0)
    k_add = (3.0 - s*s)/(16.0*s)
    col = {}
    for n in (128, 256, 512):
        a_rel, a_anti, a_add = AS.exact_weak(n, q)
        col[n] = (n*n*(a_rel/AS.A_relative_weak(n, q, order=0) - 1.0),
                  n*n*(a_anti/AS.A_anticoncentration(n, q, order=0) - 1.0),
                  n*(a_add/AS.A_additive_weak(n, q, order=0) - 1.0))
    # flat: the n = 256 and n = 512 entries agree on the quadratic columns
    assert abs(col[512][0] - col[256][0]) < 1e-2*abs(k_rel)
    assert abs(col[512][1] - col[256][1]) < 1e-2*abs(k_anti)
    # and land on the derived constants
    assert abs(col[512][0] - k_rel) < 1e-2*abs(k_rel)
    assert abs(col[512][1] - k_anti) < 1e-2*abs(k_anti)
    # the additive column converges like 1/n, so Richardson it once rather
    # than loosening the tolerance -- a loose tolerance would accept a
    # different constant
    rich = 2*col[512][2] - col[256][2]
    assert abs(rich - k_add) < 2e-3*k_add


@pytest.mark.parametrize('q', [2, 3, 5, 7])
def test_weak_full_forms_kill_their_own_leading_error(q):
    """With the correction restored, `n^2(A/A_full - 1) -> 0` on the two
    quadratic rows.  This is the ablation, not a second look at the same
    number: it fails if the correction has the wrong sign or size."""
    for n in (256, 512):
        a_rel, a_anti, _ = AS.exact_weak(n, q)
        assert abs(n*n*(a_rel/AS.A_relative_weak(n, q) - 1.0)) < 0.05
        assert abs(n*n*(a_anti/AS.A_anticoncentration(n, q) - 1.0)) < 0.05


@pytest.mark.parametrize('q', [2, 3, 5, 7])
def test_strong_leading_forms_are_right_and_miss_by_n_minus_two(q):
    """`n^2 (A/A_hat - 1)` flat and `O(10)` -- so `A_hat` has the right
    exponential rate, the right power of `n` and the right constant."""
    ns = [n for n in (64, 128) if n <= AS.STRONG_N_MAX[q]]
    col = {}
    for n in ns:
        a_rs, a_as = AS.exact_strong(n, q)
        col[n] = (n*n*np.expm1(np.log(a_rs) - AS.log_A_relative_strong(n, q)),
                  n*n*np.expm1(np.log(a_as) - AS.log_A_additive_strong(n, q)))
    assert abs(col[128][0] - col[64][0]) < 0.05*abs(col[128][0])
    assert abs(col[128][1] - col[64][1]) < 0.05*abs(col[128][1])


@pytest.mark.parametrize('n,q', [(4, 2), (8, 2), (5, 3), (16, 3),
                                 (12, 5), (64, 5), (7, 7), (64, 7),
                                 (10, 4), (10, 11)])
def test_strong_ratio_is_an_exact_finite_n_identity(n, q):
    """`A_as/A_rs = 2(q^2-1) q^{-(n+2)}/(1 - q^{-2n})`, exact to float64 from
    `n = 4` -- MEASURED, not derived, and the reason the two strong flatness
    columns coincide.  Pinned at small `n` too, where an asymptotic would
    visibly fail and this does not."""
    a_rs, a_as = AS.exact_strong(n, q)
    pred = (2.0*(q*q - 1.0)*float(q)**(-n - 2)/(1.0 - float(q)**(-2.0*n)))
    assert abs(a_as/a_rs/pred - 1.0) < 1e-13


# --------------------------------------------------------- the two overflows
@pytest.mark.parametrize('n,q', [(4, 2), (8, 3), (12, 5), (20, 7)])
def test_class_mass_rewrite_matches_the_formula_it_replaced(n, q):
    """The `q^{2n}` was divided out, not approximated: identical where the old
    expression is finite, and still a probability."""
    l, r = MF.classes(n)
    x = q*q - 1.0
    old = (np.where(l + r == n - 1, x,
                    x*x*np.float_power(float(q), 2.0*(n - l - r - 2)))
           / (float(q)**(2.0*n) - 1.0))
    new = MF.class_mass(n, q, l, r)
    assert np.abs(new - old).max() <= 1e-15*old.max()
    assert abs(new.sum() - 1.0) < 1e-12


@pytest.mark.parametrize('q', [3, 5, 7])
def test_wall_form_transfer_matrix_survives_large_n(q):
    """`(1+s)^n` used to overflow to `nan` near `n = 2048`.  The amplitude is
    `Theta(n)`, so a finite, positive, right-order value is the assertion."""
    a = WF.amp_relative(2048, q, 1, 0)
    assert np.isfinite(a) and a > 0
    assert abs(a/AS.A_relative_weak(2048, q) - 1.0) < 1e-6


@pytest.mark.parametrize('q', [2, 5, 7])
def test_weak_amplitudes_are_reachable_without_the_mixed_sector(q):
    """`deliverables.amplitudes(..., weak_only=True)` must not touch
    `mixed_form`; `q = 5, n = 128` is the case that used to raise."""
    a = DEL.amplitudes(128, q, weak_only=True)
    assert set(a) == set(DEL.WEAK_NOTIONS)
    assert a['measurable_weak']['A'] == a['additive_weak']['A']
    assert np.isfinite(a['relative_weak']['A'])


def test_mixed_route_reaches_q5_n128_at_all():
    """The `OverflowError` that made the whole seven-cell call unreachable."""
    a = DEL.amplitudes(128, 5)
    assert np.isfinite(a['relative_strong']['A_mixed'])


# ------------------------------------------- the exact finite-n normaliser
@pytest.mark.parametrize('q', [2, 3, 5, 7, 11])
@pytest.mark.parametrize('p', [0, 1])
def test_exact_normaliser_closed_form(q, p):
    """`E_pi[raw_1^2] = (n/2) kappa (1 -+ nu)/(1 +- nu)` -- EXACT at finite
    `n`, against `wall_form`'s independent transfer-matrix evaluation."""
    for n in (4, 7, 16, 64, 199):
        assert abs(WF.norm_const(n, q, 1, p)**2/AS.exact_norm(n, q, p)
                   - 1.0) < 1e-13


@pytest.mark.parametrize('n,q', [(6, 2), (33, 3), (128, 5), (199, 7)])
def test_weak_amplitudes_have_a_closed_form_at_finite_n(n, q):
    """`A_rw` and `A_ac` in `O(1)` arithmetic, against the exact route.  The
    even block wins for a reason (larger numerator AND smaller normaliser),
    so this also pins that the max over parities is not a sweep."""
    c_rel, c_anti = AS.exact_weak_closed(n, q)
    a_rel, a_anti, _ = AS.exact_weak(n, q)
    assert abs(c_rel/a_rel - 1.0) < 1e-13
    assert abs(c_anti/a_anti - 1.0) < 1e-13
    assert WF.amp_relative(n, q, 1, 0) > WF.amp_relative(n, q, 1, 1)


# ------------------------------------------------- the k >= 2 argmax hazard
# `k` coprime to `n`: otherwise a sine coefficient vanishes and
# `argmax_label` refuses outright, which is its own (correct) guard.
@pytest.mark.parametrize('n,q,k,p', [(8, 2, 3, 0), (8, 2, 3, 1),
                                     (9, 3, 2, 1), (9, 3, 4, 0),
                                     (10, 5, 3, 0), (8, 7, 5, 1),
                                     (9, 2, 7, 0)])
def test_argmax_is_right_above_the_top_mode(n, q, k, p):
    """At `k = 1` every `sin(pi(j+1)/n)` is positive and the argmax is
    `10...01`; at `k >= 2` the sine signs ALTERNATE and carrying the top-mode
    argmax up the ladder is wrong with no symptom, because every norm that
    would catch it is quadratic and sign-blind.  So: sweep the block.

    Nothing in `asymptotics.py` reads a `k >= 2` argmax -- this pins that
    `wall_form.argmax_label`, which `deliverables.handover_depth` reaches for,
    does not have the defect either."""
    from families.graphs.path import spectrum as SP
    lab, peak, _, _ = WF.argmax_label(n, q, k, p)
    idx = SP.parity_index(n, p)
    raw = WF.raw_dense(n, q, k, p)[idx]
    swept = np.abs(raw).max()/WF.norm_const(n, q, k, p)
    assert abs(peak/swept - 1.0) < 1e-12
    assert np.abs(raw[np.searchsorted(idx, lab)])/WF.norm_const(
        n, q, k, p) == pytest.approx(swept, rel=1e-12)
    # and the top-mode argmax is genuinely a DIFFERENT label at k >= 2, so
    # the test above is not vacuous
    assert lab != WF.argmax_label(n, q, 1, p)[0]
