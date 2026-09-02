#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`shared/solvers.py`: the rank-`k` Krylov route.

Every test here is a GATE against an independent object, not a self-consistency
check: the exact propagation route (`exact_l1_curve`, no spectrum in it), or a
property the reconstruction cannot have unless the route is right.

All instances are `n <= 10`, so the file runs in a few seconds and none of it is
marked slow.  The reach measurements live in
`families/graphs/rank_k_reach.py`, which is a driver and not a test.
"""

import numpy as np
import pytest

from shared import kernels as K
from shared import solvers as SV
from families.graphs.path import ensemble as path_ensemble
from families.graphs.cycle import ensemble as cycle_ensemble

ENS = {'path': path_ensemble, 'cycle': cycle_ensemble}


def _setup(family, n, q, sector):
    b = (1 << n) - 2
    pi = (K.stationary(n, q, 'same', int(bin(b).count('1')) & 1)
          if sector == 'same' else K.stationary(n, q, 'mixed'))
    gatesets = ENS[family].layers(n)

    def matvec(w):
        S = w.reshape((2,)*n)
        out = np.empty_like(S)
        K.apply_layer(S, gatesets, q, sector, out=out)
        return out.reshape(-1)

    return pi, matvec, b


@pytest.mark.parametrize('family', ['path', 'cycle'])
@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_rank_k_reproduces_the_exact_curve_in_depth_units(family, sector):
    """ THE GATE. At `k = 80` on `n = 8` the Krylov space is large enough that
    the reconstruction must agree with the exact propagation route, and it is
    compared in the unit the notion is READ in -- depth -- not in eigenvalue
    residual, because the two differ by a logarithm. """
    n, q = 8, 2
    pi, mv, b = _setup(family, n, q, sector)
    T, E = SV.exact_l1_curve(mv, pi, b, 1500)
    M = SV.rank_k(mv, pi, b, 80, gauge='sym')
    Ek = M.l1_curve(T)
    for target in (1e-1, 1e-2, 1e-3):
        d_ex = SV.depth_to_reach(T, E, target)
        d_k = SV.depth_to_reach(T, Ek, target)
        assert d_ex is not None and d_k is not None
        assert abs(d_k - d_ex)/d_ex < 1e-9, (
            f'{family}/{sector} at eps={target:g}: rank-80 depth {d_k} against '
            f'exact {d_ex}')


@pytest.mark.parametrize('family', ['path', 'cycle'])
def test_the_two_gauges_agree(family):
    """ Daniel's ordering (`sym`: Lanczos on the symmetric gauge, similarity
    applied once to the `k` Ritz vectors) against the `pi^{-1}`-inner-product
    route that never forms `D^{+-1/2}`.  They are the same operator in two
    gauges and must give the same depth; `q = 5` mixed is included because that
    is where `sqrt(pi_max/pi_min)` is largest at a testable size. """
    for (n, q, sector) in ((8, 2, 'same'), (8, 5, 'mixed'), (10, 3, 'mixed')):
        pi, mv, b = _setup(family, n, q, sector)
        Ms = SV.rank_k(mv, pi, b, 40, gauge='sym')
        Mr = SV.rank_k(mv, pi, b, 40, gauge='row')
        T = np.arange(1, 3001)
        ds = SV.depth_to_reach(T, Ms.l1_curve(T), 1e-3)
        dr = SV.depth_to_reach(T, Mr.l1_curve(T), 1e-3)
        assert ds is not None and dr is not None
        assert abs(ds - dr)/ds < 1e-9, f'{family} n={n} q={q} {sector}'


def test_deflation_guard_fires():
    """ The guard demonstrates itself.  Without the stationary deflation a
    spurious Ritz value of exactly `1.0` appears and `eps_a(T)` FLATTENS -- a
    curve that passes a plateau test and is noise.  With it, the curve decays.
    """
    pi, mv, b = _setup('cycle', 10, 2, 'mixed')
    off = SV.rank_k(mv, pi, b, 60, gauge='sym', deflate=False)
    on = SV.rank_k(mv, pi, b, 60, gauge='sym', deflate=True)
    assert abs(off.lam[0] - 1.0) < 1e-9, (
        'the failure this guard exists for did not occur, so this test is '
        'not evidence about the guard')
    assert abs(on.lam[0] - 1.0) > 1e-3
    deep = np.array([2000, 20000])
    e_off = off.l1_curve(deep)
    e_on = on.l1_curve(deep)
    assert e_off[1]/e_off[0] > 0.5, 'the undeflated curve should be FLAT'
    assert e_on[1] < 1e-6*e_on[0], 'the deflated curve should still be decaying'


def test_leading_excited_mode_is_not_the_largest_ritz_value_on_the_cycle():
    """ `RankK.leading_index` against `lam.max()`, on the instance that
    separates them: `graphs/cycle`, same-sign, odd parity.  The top of the
    block has `|c| ~ 1e-15` on this row and the row decays at a smaller
    eigenvalue; the exact propagation route is the arbiter. """
    n, q = 10, 2
    pi, mv, b = _setup('cycle', n, q, 'same')
    M = SV.rank_k(mv, pi, b, 120, gauge='sym')
    lam_max = float(M.lam[0])
    lam_lead, _ = M.leading()
    assert lam_max > lam_lead + 1e-3, (
        'the instance no longer separates the two readings; this test is then '
        'not evidence about leading_index')
    T, E = SV.exact_l1_curve(mv, pi, b, 900)
    m = (E > 1e-40) & (T > 500)
    lam_prop = float(np.exp(np.polyfit(T[m], np.log(E[m]), 1)[0]))
    assert abs(lam_lead - lam_prop) < 1e-7, (lam_lead, lam_prop)
    assert abs(lam_max - lam_prop) > 1e-3, (lam_max, lam_prop)


def test_l1_curve_refuses_a_fractional_depth():
    """ A negative Ritz value to a fractional power is `nan`, and `nan <= tol`
    is False -- so a bisection on `T` silently returns the bottom of its
    bracket.  Measured before the check went in; the refusal is the fix. """
    pi, mv, b = _setup('path', 8, 2, 'same')
    M = SV.rank_k(mv, pi, b, 20, gauge='sym')
    with pytest.raises(ValueError, match='integers'):
        M.l1_curve(np.array([10.5]))
    assert np.all(np.isfinite(M.l1_curve(np.array([10, 11]))))


def test_depth_error_bound_is_above_the_measured_error():
    """ The bound is a REFUSAL, not an error bar (audit F17's distinction), so
    what must hold is one-sided: it never reports less error than there is. """
    pi, mv, b = _setup('path', 8, 2, 'same')
    T, E = SV.exact_l1_curve(mv, pi, b, 1500)
    d_ex = SV.depth_to_reach(T, E, 1e-3)
    for k in (10, 20, 40, 80):
        M = SV.rank_k(mv, pi, b, k, gauge='sym')
        d_k = SV.depth_to_reach(T, M.l1_curve(T), 1e-3)
        if d_k is None:
            continue
        measured = abs(d_k - d_ex)/d_ex
        assert M.depth_error_bound(1e-3) >= measured, (k, measured)


def test_rank_k_refuses_a_dead_label():
    """ A label with `pi = 0` is the other parity block or the identity Pauli;
    its deviation row is not in this operator's domain. """
    pi, mv, _ = _setup('path', 8, 2, 'same')
    dead = int(np.flatnonzero(pi == 0.0)[0])
    with pytest.raises(ValueError, match='outside the live block'):
        SV.rank_k(mv, pi, dead, 10, gauge='sym')
