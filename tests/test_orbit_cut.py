#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
What makes `theory/convergence_reductions.tex` Section `sec:orbitamplitude` able
to go red.

Every number this file asserts is quoted in that section, and every number
quoted there that is basis-independent is asserted here.  The point of the pair
(`tests/orbit_cut.py` is the generator) is that the remark's `[VERIFIED]` tag
now has a producer: before this existed, `grep '1\\.4517'` over the repo returned
nothing and the remark could not be re-run (auditor C23).

THE ONE THING THIS FILE DELIBERATELY DOES NOT PIN.  The `point` side of a cut
that splits a multiplet.  It is a property of the eigensolver's arbitrary basis
inside the eigenspace, and `test_point_side_is_not_basis_independent` asserts
that it MOVES rather than asserting where it lands.  Pinning it would be
pinning LAPACK.
"""

import numpy as np
import pytest

import orbit_cut as OC


TOL_LINALG = 1e-10
TOL_QUOTE = 5e-6          # the documents quote 6 decimals


# ------------------------------------------------- the multiplet structure
def test_star_top_multiplet_is_n_minus_2_fold():
    """ `rem:orbitcutinside`: the star's third level is `(n-2)`-fold, so at
    `n = 10` the ranks `3..9` are all inside it and the closing rank is `10`. """
    K, pi = OC.mixed_chain('star', 10, 2)
    w, _ = OC.spectrum(K, pi)
    assert OC.multiplets(w)[:3] == [(1, 1), (2, 1), (3, 8)]
    assert OC.closing_rank(w, 3) == 10
    assert OC.closing_rank(w, 4) == 10        # r=4 does NOT close it


def test_cycle_top_multiplet_is_a_doublet():
    """ `rem:orbitcutinside`: the cycle's second level is a momentum-`+-k`
    doublet, so `r = 2` is illegal and `r = 3` closes it. """
    K, pi = OC.mixed_chain('cycle', 10, 2)
    w, _ = OC.spectrum(K, pi)
    assert OC.multiplets(w)[:2] == [(1, 1), (2, 2)]
    assert OC.closing_rank(w, 2) == 3


# ------------------------------------------ the identity holds at a legal cut
@pytest.mark.parametrize('family, n, r, value', [
    ('star', 10, 1, 0.478436),
    ('star', 10, 2, 0.955724),
    ('star', 10, 10, 4.923243),
    ('cycle', 10, 1, 0.160436),
    ('cycle', 10, 3, 0.420033),
])
def test_legal_cut_both_sides_agree(family, n, r, value):
    """ `lem:orbitamp` itself: at a union of complete eigenspaces, over a
    genuine `G`-orbit, the two sides are equal to the last bit. """
    K, pi = OC.mixed_chain(family, n, 2)
    w, Phi = OC.spectrum(K, pi)
    O = OC.weight_one_shell(n, OC.orbit_sites(family, n))
    d = OC.cut_pair(w, Phi, pi, O, int(O[0]), r)
    assert d['gap_at_cut'] > 1e-9
    assert abs(d['point'] - d['trace']) < TOL_LINALG
    assert abs(d['trace'] - value) < TOL_QUOTE


# --------------------------------------- the two numbers a broken cut produces
@pytest.mark.parametrize('family, n, r, trace', [
    ('star', 10, 3, 1.451664),
    ('cycle', 10, 2, 0.2902345),
])
def test_broken_cut_trace_side(family, n, r, trace):
    """ `rem:orbitcutinside`, the half that is a number.  The trace side of a
    cut inside a multiplet is well defined and the two sides disagree. """
    K, pi = OC.mixed_chain(family, n, 2)
    w, Phi = OC.spectrum(K, pi)
    O = OC.weight_one_shell(n, OC.orbit_sites(family, n))
    d = OC.cut_pair(w, Phi, pi, O, int(O[0]), r)
    assert d['gap_at_cut'] < 1e-9              # the cut IS inside a multiplet
    assert abs(d['trace'] - trace) < TOL_QUOTE
    assert abs(d['point'] - d['trace']) > 1e-3


@pytest.mark.parametrize('family, n, idx, gram', [
    ('star', 10, range(3, 11), 0.49593988),
    ('cycle', 10, range(2, 4), 0.12979854),
])
def test_schur_makes_the_orbit_gram_scalar(family, n, idx, gram):
    """ `lem:cutbasis`(1).  `Pi_M 1_O Pi_M` restricted to a `G`-irreducible
    multiplet is a multiple of the identity, which is the whole reason the
    trace side of a broken cut is still a number. """
    K, pi = OC.mixed_chain(family, n, 2)
    _, Phi = OC.spectrum(K, pi)
    O = OC.weight_one_shell(n, OC.orbit_sites(family, n))
    G = OC.orbit_gram(Phi, pi, O, list(idx))
    diag = np.diag(G)
    assert np.abs(G - np.diag(diag)).max() < TOL_LINALG   # scalar: off-diagonal
    assert np.ptp(diag) < TOL_LINALG                     # scalar: equal diagonal
    assert abs(diag.mean() - gram) < TOL_QUOTE            # and the quoted value


@pytest.mark.parametrize('family, n, idx, s, fixed', [
    ('star', 10, range(3, 11), 1, 0.95572383),
    ('cycle', 10, range(2, 4), 1, 0.16043647),
])
def test_trace_side_is_basis_independent(family, n, idx, s, fixed):
    """ `lem:cutbasis`(1), measured: 64 random orthonormal bases of the
    multiplet, and the trace side does not move -- and equals the Schur
    prediction `fixed + s t_M/dim M`. """
    K, pi = OC.mixed_chain(family, n, 2)
    _, Phi = OC.spectrum(K, pi)
    O = OC.weight_one_shell(n, OC.orbit_sites(family, n))
    idx = list(idx)
    vals = fixed + OC.trace_over_random_bases(Phi, pi, O, int(O[0]), idx, s)
    _, _, predicted, _ = OC.point_range_over_bases(Phi, pi, O, int(O[0]),
                                                   idx, s)
    assert np.ptp(vals) < TOL_LINALG
    assert abs(vals.mean() - (fixed + predicted)) < TOL_LINALG


@pytest.mark.parametrize('family, n, idx, s, fixed, closed', [
    ('star', 10, range(3, 11), 1, 0.95572383, 4.923243),
    ('cycle', 10, range(2, 4), 1, 0.16043647, 0.420033),
])
def test_point_side_is_not_basis_independent(family, n, idx, s, fixed, closed):
    """ `lem:cutbasis`(2).  The point side sweeps the WHOLE interval from the
    value below the multiplet to the value at the closing rank, so it carries
    no information at all -- and the trace's value is interior, i.e. there is
    always a basis at which the broken identity holds exactly at `b`. """
    K, pi = OC.mixed_chain(family, n, 2)
    _, Phi = OC.spectrum(K, pi)
    O = OC.weight_one_shell(n, OC.orbit_sites(family, n))
    idx = list(idx)
    lo, hi, predicted, _ = OC.point_range_over_bases(Phi, pi, O, int(O[0]),
                                                     idx, s)
    assert abs(fixed + lo - fixed) < TOL_LINALG
    assert abs(fixed + hi - closed) < TOL_QUOTE          # endpoints attained
    assert lo < predicted < hi                           # trace is interior
    # and a real solver's answer moves under an exact relabelling
    r = min(idx) + s - 1                       # the first illegal rank
    seen = [OC.point_after_relabelling(family, n, 2, r, seed)['point']
            for seed in range(4)]
    trs = [OC.point_after_relabelling(family, n, 2, r, seed)['trace']
           for seed in range(4)]
    assert np.ptp(seen) > 1e-3                 # the point moves
    assert np.ptp(trs) < TOL_LINALG            # the trace does not


# ----------------------------------------------------- the reach table itself
@pytest.mark.parametrize('family, n, trace, is_orbit', [
    ('complete', 8, 0.8878, True),
    ('complete', 10, 0.8685, True),
    ('star', 8, 0.9394, True),
    ('star', 10, 0.9557, True),
    ('cycle', 8, 0.6622, True),
    ('cycle', 10, 0.4200, True),
    ('path', 8, 0.3658, False),
    ('path', 10, 0.2208, False),
])
def test_reach_table(family, n, trace, is_orbit):
    """ `rem:orbitreach`.  The tabulated quantity is the TRACE side; on the
    three families whose shell is a single orbit the point side equals it, and
    on the `path` it does not, because the weight-one shell is several orbits
    there. """
    d = OC.reach_row(family, n, 2)
    assert abs(d['trace'] - trace) < 1e-4
    assert d['looks_like_an_orbit'] is is_orbit
    assert (abs(d['point'] - d['trace']) < TOL_LINALG) is is_orbit


@pytest.mark.slow
@pytest.mark.parametrize('family, trace', [
    ('complete', 0.8799), ('star', 0.9712), ('cycle', 0.2782),
    ('path', 0.1407),
])
def test_reach_table_n12(family, trace):
    """ The `n = 12` column, which is the slow one (4095-square dense solve). """
    assert abs(OC.reach_row(family, 12, 2)['trace'] - trace) < 1e-4


# ------------------------------------- the window a degeneracy tolerance sits in
def test_degeneracy_window_is_eight_decades_and_solver_dependent():
    """ `theory/numerics.tex`: the tolerance's two sides are NOT fourteen
    decades apart grid-wide, and the noise side depends on the eigensolver.

    Star, `n = 10`, mixed: the smallest genuine gap in the top twelve is
    `5.7e-7` at `q = 5` -- and it is the gap at the `r = 1` cut that is
    `4.6e-6`, so the ceiling is a gap a route actually uses. """
    d5 = OC.degeneracy_margins('star', 10, 5)
    assert 5.0e-7 < d5['genuine'] < 6.5e-7
    assert 4.0e-6 < d5['gap_at_r1'] < 5.5e-6
    sym = OC.degeneracy_margins('star', 10, 2, solver='eigh')['noise']
    non = OC.degeneracy_margins('star', 10, 2, solver='eig')['noise']
    assert sym < 1e-14 and non > 10*sym       # eig is the noisier route
    assert non < d5['gap_at_r1']/100          # the window is still open here


def test_which_guard_clause_survives_a_basis_choice():
    """ `rem:orbitcutinside`, the guard paragraph.  Over the COMPLETE family of
    rank-1 cuts inside the cycle's doublet (`n=10`, `q=2`), the identity
    residual reaches zero -- so that clause alone is silenceable -- while the
    orbit spread never falls below `0.8`. """
    th, res, spr = OC.sweep_doublet('cycle', 10, 2, 2)
    assert (np.sign(res[:-1]) != np.sign(res[1:])).sum() == 2
    assert np.abs(res).max() > 0.4   # and it is far from zero elsewhere
    assert 0.80 < spr.min() < 0.82 and 0.84 < spr.max() < 0.86
