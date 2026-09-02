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


def test_unit_mode_guard_refuses_a_non_decaying_ritz_value():
    """ The guard, shown firing, and it MOVED -- record the move rather than
    deleting the old test.

    It used to live in the caller ("deflate, or the curve flattens"). It now
    lives in `RankK.__init__` as a bound on the KEPT RITZ VALUES, so it holds
    however they were obtained -- deflated operator, or ARPACK finding the unit
    mode and the caller dropping it. Consequence: `rank_k(deflate=False)`,
    which used to RETURN a model with a spurious `lam = 1`, now raises.
    """
    pi, mv, b = _setup('cycle', 10, 2, 'mixed')
    with pytest.raises(AssertionError, match='plateau test'):
        SV.rank_k(mv, pi, b, 60, gauge='sym', deflate=False)
    ok = SV.rank_k(mv, pi, b, 60, gauge='sym', deflate=True)
    assert ok.lam.max() < 1.0 - 1e-12


def test_a_unit_mode_would_flatten_the_curve():
    """ The failure the guard exists for, constructed deliberately by going
    around the constructor -- so the record still contains the thing being
    guarded against and not only the guard.

    A `lam = 1` term makes `eps_a(T)` tend to a nonzero CONSTANT, which fits an
    exponential with rate 1 and passes a plateau test. Without it the curve
    keeps decaying.
    """
    pi, mv, b = _setup('cycle', 10, 2, 'mixed')
    M = SV.eigen_model(mv, pi, b, 10, ncv=25)
    lam = np.concatenate([[1.0], M.lam])
    W = np.concatenate([np.sqrt(pi)[:, None]*1e-7, M.W], axis=1)
    c = np.concatenate([[1.0], M.c])
    bad = SV.RankK.__new__(SV.RankK)
    bad.lam, bad.W, bad.c, bad.resid = lam, W, c, np.zeros(len(lam))
    bad.pi, bad.b, bad.k, bad.gauge = pi, b, len(lam), 'planted'
    bad.live = pi > 0
    deep = np.array([2000, 20000, 200000])
    e_bad = bad.l1_curve(deep)
    e_ok = M.l1_curve(deep)
    assert e_bad[2]/e_bad[0] > 0.99, ('the planted unit mode should make the '
                                      'curve FLAT', e_bad)
    assert e_ok[2] < 1e-6*e_ok[0], ('without it the curve should still be '
                                    'decaying', e_ok)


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


# --------------------------------------------- the eigsh route (k vs ncv)
def test_krylov_dimension_is_not_a_rank():
    """ `rank_k(k)` keeps all `k` Ritz pairs of a `k`-step Krylov space; only
    about half of them are converged.  `eigen_model(k, ncv=2k+1)` returns `k`
    CONVERGED pairs.  The two are different objects and the difference is
    orders of magnitude in the readout -- this test pins that, because the
    conflation is easy to reintroduce. """
    n, q = 10, 2
    pi, mv, b = _setup('path', n, q, 'same')
    T, E = SV.exact_l1_curve(mv, pi, b, 2000)
    d_ex = SV.depth_to_reach(T, E, 1e-3)
    kry = SV.rank_k(mv, pi, b, 20, gauge='sym')
    eig = SV.eigen_model(mv, pi, b, 20, ncv=41)
    e_kry = abs(SV.depth_to_reach(T, kry.l1_curve(T), 1e-3) - d_ex)/d_ex
    e_eig = abs(SV.depth_to_reach(T, eig.l1_curve(T), 1e-3) - d_ex)/d_ex
    assert eig.resid.max() < 1e-12, eig.resid.max()
    assert e_eig < 1e-9 < e_kry, (e_eig, e_kry)


def test_eigsh_eigenvalues_match_the_closed_form_spectrum():
    """ The check only `graphs/path` allows: the same-sign spectrum is exactly
    the subset sums `1 - sum_{k in S} e_k`.  The EMPTY subset is the stationary
    mode and `eigen_model` deflates it -- dropping it is what makes this an
    apples-to-apples comparison, and not dropping it reads as a `2e-2`
    disagreement. """
    from families.graphs.path import wall_form as WF
    n, q, k = 10, 2, 20
    pi, mv, b = _setup('path', n, q, 'same')
    M = SV.eigen_model(mv, pi, b, k, ncv=41)
    e = np.array([WF.band(n, q, j) for j in range(1, n)])
    sums, walls = np.zeros(1), np.zeros(1, int)
    for ek in e:
        sums = np.concatenate([sums, sums + ek])
        walls = np.concatenate([walls, walls + 1])
    lam = (1.0 - sums)[walls > 0]
    lam = np.sort(lam)[::-1][:k]
    assert np.abs(M.lam - lam).max() < 1e-13, np.abs(M.lam - lam).max()


def test_odd_rank_splits_a_multiplet_in_the_mixed_sector():
    """ The multiplet guard, shown firing, deterministically.

    Every mixed-sector eigenvalue on `graphs/path` is two-fold (reflection
    pairs).  Rotating INSIDE a degenerate eigenspace leaves the operator alone,
    so a well-defined truncation cannot move; an odd-`r` cut does move, by up
    to 79% of the depth.  The same-sign sector has no degeneracy and is the
    negative control.
    """
    n, q = 10, 2
    pi, mv, b = _setup('path', n, q, 'mixed')
    T, E = SV.exact_l1_curve(mv, pi, b, 3000)
    d_ex = SV.depth_to_reach(T, E, 1e-3)
    M = SV.eigen_model(mv, pi, b, 20, ncv=41)
    assert M.splits_multiplet(1), 'no degeneracy: this test proves nothing here'
    assert not M.splits_multiplet(2)
    pairs = [i for i in range(19)
             if abs(M.lam[i] - M.lam[i + 1]) <= 1e-9*abs(M.lam[i])]

    def rotated(theta):
        t = np.deg2rad(theta)
        R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
        W, c = M.W.copy(), M.c.copy()
        for i in pairs:
            W[:, i:i + 2] = W[:, i:i + 2] @ R
            c[i:i + 2] = R.T @ c[i:i + 2]
        return SV.RankK(M.lam, W, c, M.resid, M.pi, M.b, M.k, M.gauge)

    d = {r: [SV.depth_to_reach(T, rotated(th).truncate(r).l1_curve(T), 1e-3)
             for th in (0.0, 45.0)] for r in (1, 2)}
    spread1 = abs(d[1][0] - d[1][1])/d_ex
    spread2 = abs(d[2][0] - d[2][1])/d_ex
    assert spread1 > 1e-3, spread1        # r = 1 is basis-dependent
    assert spread2 < 1e-12, spread2       # r = 2 keeps the whole eigenspace


def test_same_sign_has_no_multiplet_to_split():
    """ Negative control for the guard above: within ONE parity block the
    same-sign spectrum is simple, so no `r` splits anything and the rotation
    experiment has nothing to rotate. """
    pi, mv, b = _setup('path', 10, 2, 'same')
    M = SV.eigen_model(mv, pi, b, 20, ncv=41)
    assert M.legal_ranks() == list(range(1, 21))


def test_eigenpairs_refuses_ncv_le_k():
    """ `ncv` is the Krylov basis size and `k` the number of pairs; the whole
    point of this route is that they are different numbers. """
    pi, mv, b = _setup('path', 8, 2, 'same')
    with pytest.raises(ValueError, match='k < ncv'):
        SV.eigenpairs(mv, pi, 20, ncv=20)
