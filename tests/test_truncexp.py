"""`eq:truncexp` and `rem:truncnumerator` (`theory/approximations.tex`), against
direct evaluation of the two-mode ratio at `c_1 lambda_1^T = eps`.  The parameter
sets carry `c_1 != 1` on purpose: at `c_1 = 1` a form without the `c_1^-D` passes."""

import math

import pytest

# lambda_1, lambda_r/lambda_1, lambda_next, c_1, c_next, eps
SETS = [(0.9, 0.98, 0.7, 1.0, 1.0, 1e-12),
        (0.9, 0.98, 0.7, 5.0, 1.0, 1e-12),
        (0.9, 0.98, 0.7, 20.0, 8.0, 1e-12),
        (0.99, 0.995, 0.9, 3.0, 2.0, 1e-6),
        (0.5, 0.9, 0.1, 0.25, 0.1, 1e-3)]


def exponents(l1, ratio, lnext):
    """ `D` and the bottom-kept `D_cut`, `rem:truncnumerator`. """
    return (math.log(l1/lnext)/math.log(1/l1),
            math.log(ratio*l1/lnext)/math.log(1/l1))


@pytest.mark.parametrize('l1,ratio,lnext,c1,cnext,eps', SETS)
def test_truncexp_is_direct_evaluation(l1, ratio, lnext, c1, cnext, eps):
    D, _ = exponents(l1, ratio, lnext)
    T = math.log(c1/eps)/math.log(1/l1)
    assert c1*l1**T == pytest.approx(eps, rel=1e-12)
    direct = (cnext/c1)*(lnext/l1)**T
    assert (cnext/c1)*(eps/c1)**D == pytest.approx(direct, rel=1e-12)
    # the form without c_1^-D holds only at c_1 = 1
    assert (cnext/c1)*eps**D/direct == pytest.approx(c1**D, rel=1e-12)


@pytest.mark.parametrize('l1,ratio,lnext,c1,cnext,eps', SETS)
def test_cut_numerator_factor(l1, ratio, lnext, c1, cnext, eps):
    D, Dcut = exponents(l1, ratio, lnext)
    assert Dcut <= D
    factor = (eps/c1)**Dcut/(eps/c1)**D
    assert factor == pytest.approx((c1/eps)**(D - Dcut), rel=1e-12)


def test_worked_point():
    """ The two numbers `rem:truncnumerator` quotes. """
    D, Dcut = exponents(0.9, 0.98, 0.7)
    assert (1/1e-12)**(D - Dcut) == pytest.approx(200, abs=0.5)
    assert (20/1e-12)**(D - Dcut) == pytest.approx(355, abs=0.5)
