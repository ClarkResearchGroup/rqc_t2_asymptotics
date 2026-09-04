#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Tests for `families/graphs/tree/shape_lumped.py`: the SHAPE-LUMPED exact
`additive_strong` route for `graphs/tree`, which reaches `n=31` instead of
`n=16` by lumping the `2^n` label chain onto the orbits of `Stab(v)` (`v` the
query label's marked site) via the tree's subtree-shape recursion -- see that
module's own docstring for the method.  This is a mechanical port of an
already-validated private script; these tests re-establish the validation
inside the repo's own test suite (`PATTERN.md` item 10: "no notion goes onto
a reduced route until it has reproduced the full-space route").

Four checks:
  (a) `n in {6, 8, 10}`, both sectors, every site, `query in {'single_zero',
      'single_one'}`, plus `query='all_zero'`: the lumped `T_reach_0_001`
      against a brute-force DENSE propagation over the full `2^n` label
      space, ported into this file (not imported from outside the repo) so
      the test is self-contained;
  (b) `n in {12, 14, 16}`, both sectors: the lumped max-over-sites number
      against the independently-computed `dense_2n_maxsite` route's own
      number in `results/exact_addstrong_maxsite.json` (skipped if that file
      is absent -- `results/` is file_cache, not committed);
  (c) structural sanity on the shape factorisation: each shape factor's
      orbit multiplicities sum to `2^(subtree size)`, the product of the
      factor dimensions is the claimed `dim`, and the assembled layer covers
      exactly `n-1` edges;
  (d) the two invariants `curve()` already asserts internally -- one-layer
      mass conservation and `pi_mass` stationarity -- promoted to a
      first-class test at one size.
"""

import json
import math
import os

import numpy as np
import pytest

from families.graphs.tree import shape_lumped as SL
from shared.kernels import edge_kernel

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAXSITE_PATH = os.path.join(_ROOT, 'families', 'graphs', 'tree', 'results',
                            'exact_addstrong_maxsite.json')

RTOL_DENSE = 1e-9
RTOL_MAXSITE = 1e-8

NS_DENSE = (6, 8, 10)
NS_MAXSITE = (12, 14, 16)


# --------------------------------------------------------- dense reference
def dense_curve(n, sector, marked, d=2, q=2, tmax=4096, stop=1e-4,
                 query='single_zero'):
    """ Brute-force reference, ported from the source script's own
    `val_dense.py` (an independent dense-propagation check written against
    `shape_lumped`, not derived from it): propagate the deviation row over
    the FULL `2^n` label space directly -- no lumping at all -- in
    `shape_lumped`'s OWN bit convention (bit `v` of a label int is tree
    VERTEX `v`, `SL.build_tree`'s BFS-fill numbering), so `T_reach_0_001`
    from this and from `SL.curve` are directly comparable with no
    relabelling (see `shape_lumped.py`'s "BIT CONVENTION" docstring note).
    """
    edges, children, parent = SL.build_tree(n, d)
    N = 1 << n
    k = edge_kernel(q, sector)
    w = np.array([bin(a).count('1') for a in range(N)])
    if sector == 'mixed':
        pi = (q*q - 1.0)**(n - w)
        pi[N - 1] = 0.0
        pi = pi/pi.sum()
    else:
        qmask = SL.query_mask_of(n, 0 if marked is None else marked,
                                 'all_zero' if marked is None else query)
        parity = bin(qmask).count('1') & 1
        D = float(q)**n
        tr = D*((q + 1)/2.0)**(n - w)*((q - 1)/2.0)**w
        pi = np.where((w & 1) == parity, tr, 0.0)
        pi = pi/(D*(D + 1)/2 if parity == 0 else D*(D - 1)/2)
    b = SL.query_mask_of(n, 0 if marked is None else marked,
                         'all_zero' if marked is None else query)
    u = -pi.copy()
    u[b] += 1.0
    idx = np.arange(N)
    maps = []
    for (i, j) in edges:
        bi = (idx >> i) & 1
        bj = (idx >> j) & 1
        row = 2*bi + bj
        tg = []
        for a in range(4):
            t = (idx & ~(1 << i) & ~(1 << j)) | ((a >> 1) << i) | ((a & 1) << j)
            tg.append(t)
        maps.append((row, tg))
    Ts, Es = [0], [float(np.abs(u).sum())]
    for T in range(1, tmax + 1):
        out = np.zeros(N)
        for (row, tg) in maps:
            for a in range(4):
                wv = k[row, a]
                nz = wv != 0
                np.add.at(out, tg[a][nz], wv[nz]*u[nz])
        u = out/(n - 1)
        e = float(np.abs(u).sum())
        Ts.append(T)
        Es.append(e)
        if e < stop:
            break
    return SL.depth_to_reach(Ts, Es, 1e-3)


# =================================================== (a) dense cross-check
@pytest.mark.parametrize('query', ('single_zero', 'single_one'))
@pytest.mark.parametrize('sector', ('same', 'mixed'))
@pytest.mark.parametrize('n', NS_DENSE)
def test_shape_lumped_matches_dense_every_site(n, sector, query):
    for site in range(n):
        lumped = SL.curve(n, sector, site, query=query,
                          verbose=False)['T_reach_0_001']
        dense = dense_curve(n, sector, site, query=query)
        assert lumped is not None and dense is not None, (
            f'n={n} {sector} {query} site={site}: T_reach did not converge')
        assert lumped == pytest.approx(dense, rel=RTOL_DENSE), (
            f'n={n} {sector} {query} site={site}: lumped={lumped!r} '
            f'dense={dense!r}')


@pytest.mark.parametrize('sector', ('same', 'mixed'))
@pytest.mark.parametrize('n', NS_DENSE)
def test_shape_lumped_matches_dense_all_zero(n, sector):
    lumped = SL.curve(n, sector, None, query='all_zero',
                      verbose=False)['T_reach_0_001']
    dense = dense_curve(n, sector, None, query='all_zero')
    assert lumped is not None and dense is not None, (
        f'n={n} {sector} all_zero: T_reach did not converge')
    assert lumped == pytest.approx(dense, rel=RTOL_DENSE), (
        f'n={n} {sector} all_zero: lumped={lumped!r} dense={dense!r}')


# ============================================ (b) max-over-sites vs results
def _lumped_max_over_sites(n, sector, d=2):
    """ Max, over one representative per `Aut(tree)` site orbit, of the
    lumped `T_reach_0_001` -- same reduction `run_shape.py.run` uses (a
    single-zero label's `T_reach` depends only on its site's orbit). """
    edges, children, parent = SL.build_tree(n, d)
    iso = SL.iso_class(children, n)
    key = {}
    for u in range(n):
        key[u] = ('root',) if parent[u] == -1 else (key[parent[u]], iso[u])
    reps = sorted({key[u]: u for u in range(n)}.values())
    vals = [SL.curve(n, sector, r, query='single_zero',
                     verbose=False)['T_reach_0_001'] for r in reps]
    assert all(v is not None for v in vals)
    return max(vals)


@pytest.mark.parametrize('sector', ('same', 'mixed'))
@pytest.mark.parametrize('n', NS_MAXSITE)
def test_shape_lumped_max_over_sites_matches_exact_addstrong(n, sector):
    if not os.path.exists(MAXSITE_PATH):
        pytest.skip(f'{MAXSITE_PATH} absent (results/ is file_cache, not '
                    f'committed)')
    ref = json.load(open(MAXSITE_PATH))
    rows = [r for r in ref['rows'] if r['n'] == n and r['sector'] == sector]
    assert len(rows) == 1, f'expected exactly one row for n={n} {sector}'
    ref_val = rows[0]['T_reach_max_over_sites']

    got = _lumped_max_over_sites(n, sector)
    assert got == pytest.approx(ref_val, rel=RTOL_MAXSITE), (
        f'n={n} {sector}: shape_lumped max-over-sites={got!r} != '
        f'exact_addstrong_maxsite.json value {ref_val!r}')


# ============================================================ (c) structural
@pytest.mark.parametrize('n', (6, 10, 14))
def test_shape_factor_masses_and_dims(n):
    for marked in (0, n // 2, n - 1):
        F = SL.build(n, 'same', marked, verbose=False)

        # each shape factor's orbit multiplicities sum to the full state
        # count of that subtree: |{0,1}^{subtree(u)}| = 2^nv.
        for r in F.shape_roots:
            S = F.shapes[r]
            assert int(S.mult.sum()) == 2**S.nv, (
                f'n={n} marked={marked} root={r}: sum(mult)='
                f'{int(S.mult.sum())} != 2**{S.nv}')

        # the product of the factor dimensions is the claimed total dim.
        claimed = (1 << len(F.expanded))
        for r in F.shape_roots:
            claimed *= F.shapes[r].size
        assert claimed == F.dim == int(np.prod(F.dims, dtype=object))

        # the packed bits plus every shape-factor subtree partition the n
        # vertices exactly once (no vertex dropped or double-counted).
        nv_total = len(F.expanded) + sum(F.shapes[r].nv for r in F.shape_roots)
        assert nv_total == n

        # the assembled layer covers exactly n-1 edges.
        assert F.n_edge_terms == n - 1


# ================================================== (d) conservation laws
@pytest.mark.parametrize('sector', ('same', 'mixed'))
def test_layer_mass_conserving_and_pi_mass_stationary(sector):
    n, marked = 10, 3
    F = SL.build(n, sector, marked, verbose=False)
    SL.alloc_buffers(F, np.float64)
    kern = edge_kernel(2, sector)
    pim = SL.pi_mass(F, np.float64)

    total = float(pim.sum())
    assert total == pytest.approx(1.0, abs=1e-10), (
        f'pi_mass sums to {total}, not 1')

    # pi_mass is a fixed point of the (normalised) layer.
    u = np.empty_like(pim)
    SL.apply_layer(F, pim, u, kern)
    u /= (n - 1)
    resid = float(np.abs(u - pim).max())
    assert resid < 1e-10, f'pi_mass is not stationary: resid={resid:.3e}'

    # the deviation row's total signed mass is identically 0 at every T
    # (sum_a w_T(a) = 1 for every T, since pi_mass itself sums to 1) --
    # a dropped transfer term breaks this even though it may leave
    # T_reach numerically close.
    dev = -pim.copy()
    dev[SL.index_of(F, F.query_mask)] += 1.0
    out = np.empty_like(dev)
    for T in range(1, 21):
        SL.apply_layer(F, dev, out, kern)
        out *= (1.0/(n - 1))
        dev, out = out, dev
        drift = abs(float(dev.sum()))
        assert drift < 1e-8, f'mass not conserved at T={T}: drift={drift:.3e}'
