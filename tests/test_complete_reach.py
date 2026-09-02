#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`families/graphs/complete/reach.py`: the exclusion certificate for the all-`h`
label search, and the two cases where it must DECLINE.

Every test here runs at `n <= 32` and the whole file is a few seconds.  The
sizes that matter for reach are measured by `reach.py` itself and recorded in
`reference/reach.json`; a test suite is the wrong place to spend 40 s.

WHAT IS DELIBERATELY TESTED AT `n = 4, 6` AND NOT ONLY AT `n >= 8`.  The
certificate's failure mode is over-exclusion -- dropping the row that actually
attains the max -- and that failure is invisible wherever `h*` is right.  This
family's own recorded exception (`reference/additive.json`: same-sign argmax is
`h = n` at `n = 4, 6` and `h = 0` from `n = 8`) is a real instance where `h* = 0`
is WRONG, so it is the negative control, and it is a measurement of the family
rather than a construction.
"""

import os
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.complete import chains, reach, spectral    # noqa: E402


def _exhaustive_diag(n, q, sector, T):
    return np.array([reach.row_readouts(n, h, q, sector, T)[0]
                     for h in range(n + 1)])


# --------------------------------------------------------------- the index
@pytest.mark.parametrize('n,h', [(6, 0), (6, 3), (6, 5), (8, 1), (8, 7)])
def test_home_index_is_where_initial_masses_puts_delta_b(n, h):
    """ `home_index` and `chains.initial_masses` must name the same orbit.
    They are in two modules and `(0, 0)` is the plausible wrong answer. """
    P = chains.initial_masses(n, h)
    assert int(np.flatnonzero(P == 1.0)[0]) == reach.home_index(n, h)


# ------------------------------------------------------------------ (P) PSD
@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_lumped_chains_are_psd(sector):
    """ The hypothesis `g_h(T) = sum lam^T c` with `c >= 0` rests on, and the
    only thing between the certificate and a wrong exclusion. """
    rows = reach.stage_psd(ns=(8, 12), qs=(2, 3), verbose=False)
    for r in rows:
        if r['sector'] == sector:
            assert r['min_eigenvalue'] > 0.0, r


# -------------------------------------------------- lam_1 is the GLOBAL one
@pytest.mark.parametrize('n', [24, 48])
def test_branching_lambda_matches_the_weight_chain_in_the_same_sector(n):
    """ The `h = floor(n/2)` chain carries every distinct eigenvalue, so its
    largest below `1` must equal `spectral.weight_chain_gap`, which is the
    same number by a different (tridiagonal, `O(n)`-state) route. """
    ev = reach.lambda_global(n, 2, 'same')
    assert abs(ev[1] - spectral.weight_chain_gap(n, 2, 0)) < 1e-13


# ------------------------------------------ the certificate, where it closes
@pytest.mark.parametrize('n,sector,hstar', [(16, 'same', 0), (24, 'same', 0),
                                            (16, 'mixed', 15),
                                            (24, 'mixed', 23)])
def test_certificate_closes_and_agrees_with_the_exhaustive_sweep(n, sector,
                                                                 hstar):
    c = reach.certificate(n, 2, sector, hstar)
    assert c['survivors_relative'] == [hstar], c
    assert c['exclusion_margin_nats'] > 0.0
    G = _exhaustive_diag(n, 2, sector, c['Tdeep'])
    am = np.argmax(G[:, c['Tp'] - 1:], axis=0)
    assert np.all(am == hstar), f'exhaustive argmax leaves h*={hstar}'


# ------------------------------------------------ ... and where it must not
def test_it_declines_on_the_families_own_n_equals_4_and_6_exception():
    """ NEGATIVE CONTROL 1.  The certificate is not told the exception exists;
    it must refuse to reduce to `{0}` and must keep the true argmax. """
    for n in (4, 6):
        c = reach.certificate(n, 2, 'same', 0)
        G = _exhaustive_diag(n, 2, 'same', c['Tdeep'])
        truth = {int(x) for x in np.argmax(G[:, c['Tp'] - 1:], axis=0)}
        assert truth == {n}, (n, truth)                # the exception is real
        assert not c['closes_relative'], (n, c['survivors_relative'])
        assert truth <= set(c['survivors_relative']), (n, c)


def test_it_declines_when_hstar_is_wrong():
    """ NEGATIVE CONTROL 2.  Fed `h* = n-2`, it must not certify `n-2` alone
    and must not exclude the true `n-1`. """
    for n in (16, 24):
        c = reach.certificate(n, 2, 'mixed', n - 2)
        assert not c['closes_relative'], (n, c['survivors_relative'])
        assert (n - 1) in c['survivors_relative'], (n, c['survivors_relative'])


def test_it_declines_when_Tp_is_too_shallow():
    """ NEGATIVE CONTROL 3.  `Tp` too small must cost survivors, never
    correctness -- the bound stays true, it just stops separating.  A `Tp`
    knob that changed nothing would mean the certificate was not using it. """
    tight = reach.certificate(24, 2, 'same', 0, Tp=8*24)
    loose = reach.certificate(24, 2, 'same', 0, Tp=2*24)
    assert tight['survivors_relative'] == [0]
    assert len(loose['survivors_relative']) > 1
    assert 0 in loose['survivors_relative']


def test_the_additive_certificate_is_weaker_than_the_relative_one():
    """ The Cauchy-Schwarz step costs half the nats, and that cost is stated
    in the module docstring rather than left for a reader to discover.  If
    this ever passes with equality the two bounds have been confused. """
    c = reach.certificate(32, 2, 'mixed', 31)
    assert set(c['survivors_relative']) <= set(c['survivors_additive'])
    assert len(c['survivors_additive']) > len(c['survivors_relative'])
