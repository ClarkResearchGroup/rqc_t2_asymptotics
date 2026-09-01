"""
`graphs/cycle`'s remaining functional forms, tied down where each can fail.

Five claims are tested, and each one is here because it has a specific way of
being wrong that nothing else in the repo would catch:

1. **The unit.** `families/graphs/cycle/additive.py` reports
   `eps_a = 2 max_b TVD_b`.  `perfect_matching` recorded a TVD under
   `notion='additive_weak'` for a week and every internal check passed, because
   they all compared the family against itself.  The only object that can catch
   it is the SHARED definition, so the family's row curve is gated against
   `shared.notions.row_functionals` on the dense `2^n` route.

2. **The rank-1 collapse.**  `eps_a(T) = lambda_1^T max_b|u_1(b)| E_pi|u_1|` is
   the whole derivation of `additive_weak` here.  Tested against the exact
   depth curve, not against another closed form.

3. **`kappa` is not `sqrt(2/pi)`.**  The cycle's `u_1` is NOT asymptotically
   Gaussian under `pi`; `graphs/complete`'s is.  Substituting the Gaussian
   value -- which is exactly what the `erf` closure does -- costs `Theta(n)`
   layers here.  A negative test, because the available error is to inherit
   complete's constant.

4. **The limit law's variance is exactly `pi^2/4`.**  That identity is what
   ties the derived law to the independently-computed normalisation
   `sd(v) = n/s` in `eigenvector.amplitude_closed_form`; if the law were wrong
   the two would not meet.

5. **Half A of `relative_strong`** -- the global pair max is on the diagonal,
   in BOTH sectors, at odd and even depth -- **and the gate can fail**, shown
   on `tests/witness.py`'s COE ensemble.

`CONVENTIONS.md` section 6: tier 1 (exact oracle at small `n`) and tier 3
(negative tests).  `n <= 8`, `q = 2`; the file runs in a few seconds.
"""

import numpy as np
import pytest

import witness
from families.graphs.cycle import additive as AD
from families.graphs.cycle import eigenvector as EV
from families.graphs.cycle import phase0 as P0
from families.graphs.cycle import spectrum as SP
from shared import kernels as K_
from shared import notions as NO


# --------------------------------------------------------------- 1. the unit
@pytest.mark.parametrize('n,q,parity', [(6, 2, 0), (6, 2, 1), (8, 2, 0)])
def test_row_curve_is_two_times_tvd(n, q, parity):
    """ The family's `eps_a` is the SHARED `additive_error`, not a TVD.

    Both directions: the ratio is `2`, and it is not `1`.  A test that only
    asserted "the family agrees with itself up to a constant" is exactly what
    was missing when this went wrong on another family.
    """
    b = 0 if parity == 0 else 1
    depths = (1, 2, 3, 5, 8)
    T, E = AD.row_curve(n, q, 'same', b, max(depths), stop=0.0, parity=parity)
    H = K_.haar_kernel(n, q, 'same')
    for d in depths:
        Kt = P0.production_kernel(n, q, 'same', depth=d)
        tvd, _, _ = NO.row_functionals(Kt, H, reference='closed_form')
        assert E[d - 1] == pytest.approx(2*tvd[b], rel=1e-11), (
            f'family eps_a {E[d-1]} vs 2*shared TVD {2*tvd[b]} at T={d}')
        assert abs(E[d - 1] - tvd[b]) > 1e-6*tvd[b], (
            'the family curve equals the bare TVD: the factor 2 is missing')


# ------------------------------------------------- 2. the rank-1 collapse
@pytest.mark.parametrize('n,q', [(7, 2), (8, 2), (8, 3)])
def test_rank1_collapse_reproduces_the_exact_amplitude(n, q):
    """ `eps_a(T)/lambda_1^T -> max_b|u_1(b)| * E_pi|u_1|`.

    This is `PATTERN.md` section C's rank-`r` estimate at `r = 1` with
    `<pi, u_1> = 0` collapsing the `l1` positive part.  Checked against the
    exact curve; the tolerance is the plateau spread, which is the accuracy the
    exact side is known to.
    """
    lam = SP.lambda_1(n, q)
    lo, hi = AD.deep_window(n)
    T, E = AD.row_curve(n, q, 'same', 0, 400*n, stop=0.1*lo, parity=0)
    deep = AD.plateau(T, E, lam, lo, hi)
    assert deep is not None
    p, idx, u = AD.u1_same(n, q, 0, 'closed')
    pred = float(np.abs(u).max()*(p*np.abs(u)).sum())
    tol = max(1e-6, 5*deep['spread'])
    assert pred == pytest.approx(deep['B'], rel=tol)


@pytest.mark.parametrize('n,q', [(8, 2), (10, 2)])
def test_dominant_additive_label_is_all_zeros_on_the_even_block(n, q):
    """ The additive argmax is its own claim (section C 2.1-2.2), and its
    verified range excludes `n = 6`, where it is a weight-2 orbit instead. """
    p, idx, u = AD.u1_same(n, q, 0, 'closed')
    assert int(idx[int(np.argmax(np.abs(u)))]) == 0
    # and the exception is real, not a rounding accident
    p6, idx6, u6 = AD.u1_same(6, 2, 0, 'closed')
    assert int(idx6[int(np.argmax(np.abs(u6)))]) != 0


# ------------------------------------------- 3. kappa is not sqrt(2/pi)
def test_kappa_is_not_the_gaussian_constant():
    """ NEGATIVE TEST.  `graphs/complete`'s `E_pi|u_1| -> sqrt(2/pi)` does not
    transfer, and inheriting it is the available error.

    The exact `2^n` route shows the trend (monotone toward `KAPPA`); it does
    NOT show separation, because the sequence passes through `sqrt(2/pi)` on
    its way down.  The sampling route at `n = 128` shows the separation.  Both
    halves are here because either alone is compatible with the wrong constant.
    """
    assert abs(AD.KAPPA - AD.GAUSS) > 0.1
    vals = {}
    for n in (10, 14):
        p, idx, u = AD.u1_same(n, 2, 0, 'closed')
        vals[n] = float((p*np.abs(u)).sum())
    assert vals[14] < vals[10], 'E_pi|u_1| is not decreasing toward kappa'
    assert abs(vals[14] - AD.KAPPA) < abs(vals[10] - AD.KAPPA)
    #: the sequence PASSES THROUGH the Gaussian value on its way down -- it is
    #: `0.830` at `n = 10` and `0.779` at `n = 14` against `0.798` -- so "moving
    #: away from sqrt(2/pi)" is false at small `n` and is not the test.  What
    #: settles it is a size where the two candidates are many standard errors
    #: apart, which needs the sampling route rather than the `2^n` one.
    mc = AD.mc_E_abs_u1(128, 2, samples=60000)
    assert mc['E_abs'] < AD.GAUSS - 20*mc['stderr'], (
        'E_pi|u_1| is not below sqrt(2/pi) at n=128')
    assert abs(mc['E_abs'] - AD.KAPPA) < 20*mc['stderr'] + 0.02


def test_limit_law_variance_is_pi_squared_over_four():
    """ `Var X = 2 + 4 sum_k (4k^2-1)^{-2} = pi^2/4`, exactly.

    The identity is load-bearing: it is what makes the derived law reproduce
    `sd(v) = n S(0) = n/s`, the normalisation `eigenvector.amplitude_closed_form`
    computes by a completely different route (an `O(n^3)` character sum).  If
    the law were wrong the two would not agree.
    """
    law = AD.limit_law_moments(kmax=4000)
    assert law['var_residual'] < 1e-10
    assert law['kappa'] == pytest.approx(AD.KAPPA, rel=1e-7)
    # and the normalisation it implies matches the independent character sum
    for n, q in ((32, 2), (64, 3)):
        d = EV.amplitude_closed_form(n, q)
        s = (q - 1.0)/(q + 1.0)
        assert np.sqrt(d['var']) == pytest.approx(n/s, rel=0.05)


# ------------------------------------------------------------ 5. half A
@pytest.mark.parametrize('n,q', [(4, 2), (6, 2), (4, 3)])
@pytest.mark.parametrize('sector', ['same', 'mixed'])
@pytest.mark.parametrize('T', [1, 2, 3, 5])
def test_pair_max_is_on_the_diagonal(n, q, sector, T):
    """ Half A, both sectors, odd depths included.  `edge_averaged` makes
    `Phi^T` PSD at every `T`, so the pair max sits on a diagonal. """
    H = K_.haar_kernel(n, q, sector)
    Kt = P0.production_kernel(n, q, sector, depth=T)
    val, col, at, ties = NO.pair_functional(Kt, H, reference='closed_form')
    N = Kt.shape[0]
    rows = np.arange(N)
    sup = H[rows, rows] > 0
    diag = np.zeros(N)
    diag[sup] = np.abs(Kt[rows, rows][sup]/H[rows, rows][sup] - 1.0)
    assert abs(val.max() - diag.max()) <= 8*np.finfo(float).eps*max(
        val.max(), 1.0)


def test_the_collapse_gate_can_fail():
    """ NEGATIVE CONTROL.  A gate never seen to fail is not a gate.

    `tests/witness.py`'s COE ensemble at `n = 3` and ODD depth breaks the PSD
    hypothesis, and the pair max then beats the diagonal.  If this ever comes
    back at `1.0` everywhere, the assertion above is inert.
    """
    G = witness.symmetric_gate(n=3)
    fired = []
    for sector in ('same', 'mixed'):
        H = witness.haar_label_kernel(sector, n=3)
        for T in (4, 5, 6, 7):
            Kt = witness.moment_kernel(T, sector, n=3, G=G)
            val, col, at, ties = NO.pair_functional(Kt, H, reference='traced')
            N = Kt.shape[0]
            rows = np.arange(N)
            sup = H[rows, rows] > 0
            diag = np.zeros(N)
            diag[sup] = np.abs(Kt[rows, rows][sup]/H[rows, rows][sup] - 1.0)
            if val.max() > diag.max()*(1 + 1e-9):
                fired.append((sector, T))
    assert ('same', 5) in fired and ('same', 7) in fired


# ------------------------------------------------ the tie-count regression
def test_tie_tolerance_is_relative_not_absolute():
    """ `shared.notions.best_row`'s `top - tol*max(|top|, 1)` becomes an
    ABSOLUTE `1e-9` once the readout drops below `1`, and every additive curve
    here ends below `1e-9`.  Measured symptom: 128 of 128 labels reported tied
    at `n = 8`, `T = 395`.  `additive._ties` uses `top*(1-tol)` instead.
    """
    v = np.array([1e-10, 5e-11, 2e-11])
    top, arg, labels, orbits = AD._ties(v, oid=np.array([0, 1, 2]))
    assert labels == 1, 'a relative tie tolerance must not tie 5e-11 to 1e-10'
    #: the shared form with the tolerance THIS FAMILY needs (`1e-9`, since the
    #: tie question is asked at the `1e-9` relative level) ties all three.
    assert int((v >= v.max() - 1e-9*max(v.max(), 1.0)).sum()) == 3
    #: `shared.best_row`'s own `TIE_TOL = 1e-12` moves the size at which the
    #: same shape bites rather than removing it: it ties everything below
    #: `1e-12`, which this family's `n = 8` curve reaches past `T ~ 380`.
    small = np.array([1e-13, 5e-14, 2e-14])
    _, _, shared_ties = NO.best_row(small, np.arange(3))
    assert shared_ties == 3, ('the shared form no longer over-counts below its '
                              'own TIE_TOL; this regression note needs '
                              'updating')
