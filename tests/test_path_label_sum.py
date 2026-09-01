"""Asserts the numbers `theory/` quotes for sec:labelsum / sec:l1l2ratio.

Every quantity is recomputed from `tests/path_label_sum.py`, which shares no
code with `families/graphs/path/`.  A `[VERIFIED]` number that cannot be re-run
cannot go red; this is that generator's harness.
"""
import numpy as np
import pytest

from path_label_sum import (amplitude_residual, correlation_residual,
                            eigenvector_residual, kurtosis_residual,
                            norm_residual)


@pytest.mark.parametrize('q', [2, 3, 5])
@pytest.mark.parametrize('n', [4, 6, 8, 9])
def test_closed_form_is_the_eigenvector(n, q):
    """Against a kernel built from the projector argument, not from the family."""
    assert eigenvector_residual(n, q) < 1e-13


@pytest.mark.parametrize('q', [2, 3, 5])
@pytest.mark.parametrize('p', [0, 1])
def test_wall_spin_correlations_and_norm(q, p):
    """E[s_j s_l] closed form, and E_pi[raw^2] = (n/2) kappa (1-nu)^{+-1}/(1+nu)."""
    for n in (6, 8, 10):
        assert correlation_residual(n, q, p) < 1e-13
        assert norm_residual(n, q, p) < 1e-13


@pytest.mark.parametrize('q', [2, 3, 5])
def test_amplitude_remainder_is_n_to_the_minus_four(q):
    """A_ac, A_rw: leading + 1/n^2 term, so the RELATIVE remainder is O(n^-4).

    Asserted as a per-doubling ratio near 16 rather than as a tolerance: a wrong
    1/n^2 coefficient would still clear a loose tolerance at large n while
    making this ratio 4, not 16.  The n^4-scaled remainder is not flat enough to
    assert directly on A_rw, whose n^-4 coefficient nearly vanishes near q = 3
    and changes sign across it -- which is why the ratio, not the constant, is
    the invariant here.
    """
    r = [np.array(amplitude_residual(n, q)) for n in (64, 128, 256)]
    for k, name in ((0, 'A_ac'), (1, 'A_rw')):
        for a, b in zip(r, r[1:]):
            assert 8.0 < a[k]/b[k] < 24.0, (q, name, [x[k] for x in r])


@pytest.mark.parametrize('q', [2, 3, 5])
def test_kurtosis_correction_to_E_abs_u(q):
    """E_pi|u_1| = sqrt(2/pi)(1 + (q^2+4q+1)/(8(q^2-1)n) + O(n^-2)).

    Same shape of assertion: the residual times n^2 must be flat.  If the 1/n
    coefficient (i.e. C_4 = A - 3A^3) were wrong the residual would be O(1/n)
    and this ratio would grow like n.
    """
    scaled = [kurtosis_residual(n, q, 0)*n*n for n in (16, 32, 64)]
    assert max(scaled)/min(scaled) < 1.35, (q, scaled)
    assert all(s > 0 for s in scaled), (q, scaled)   # platykurtic: from above
