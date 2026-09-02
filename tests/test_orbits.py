#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Tests for `shared/orbits.py`, the orbit-discovery core.

Every orbit-count assertion is checked against a count computed
INDEPENDENTLY of `orbits.py` -- either a closed-form necklace/bracelet
formula (hand-derived, `math.gcd`/`math.comb` only) or a from-scratch
Burnside cycle-index sum built directly from rotation/reflection formulas,
never by calling into `orbits.py` itself.
"""

import json
import math
import os
import time
from dataclasses import replace

import numpy as np
import pytest

from shared.orbits import (
    bit_permute, build_lumped_chain, canonical_edges, canonical_labels,
    close_group, lumped_row_curve, stab_orbits, stabilizer,
)
from shared.kernels import apply_layer, haar_row, stationary
from families.graphs.cycle import ensemble as cycle_ensemble
from families.graphs.path import ensemble as path_ensemble
from families.graphs.hypercube import ensemble as hypercube_ensemble

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


# ----------------------------------------------------- independent oracles
def _totient(m):
    result = m
    p = 2
    mm = m
    while p * p <= mm:
        if mm % p == 0:
            while mm % p == 0:
                mm //= p
            result -= result // p
        p += 1
    if mm > 1:
        result -= result // mm
    return result


def _necklace_count(n):
    """ (1/n) sum_{d|n} phi(d) 2^{n/d} -- binary necklaces up to rotation. """
    total = 0
    for d in range(1, n + 1):
        if n % d == 0:
            total += _totient(d) * (2 ** (n // d))
    assert total % n == 0
    return total // n


def _bracelet_count(n):
    """ Binary bracelets up to rotation AND reflection, via Burnside on D_n.

    sum over rotations r=0..n-1 of 2**gcd(r,n), plus the reflection
    contribution (two conjugacy classes when n is even, one when n is odd),
    all divided by |D_n| = 2n.
    """
    rot_sum = sum(2 ** math.gcd(r, n) for r in range(n))
    if n % 2 == 1:
        refl_sum = n * 2 ** ((n + 1) // 2)
    else:
        refl_sum = (n // 2) * 2 ** (n // 2 + 1) + (n // 2) * 2 ** (n // 2)
    total = rot_sum + refl_sum
    assert total % (2 * n) == 0
    return total // (2 * n)


# ------------------------------------------------------------ group builders
def _sn_gens(n):
    """ Adjacent transposition + n-cycle: a standard generating set for S_n. """
    adj = list(range(n))
    adj[0], adj[1] = adj[1], adj[0]
    cyc = [(i + 1) % n for i in range(n)]
    return [np.array(adj), np.array(cyc)]


def _cyclic_gens(n):
    return [np.array([(i + 1) % n for i in range(n)])]


def _dihedral_gens(n):
    rot = np.array([(i + 1) % n for i in range(n)])
    refl = np.array([(n - 1 - i) % n for i in range(n)])
    return [rot, refl]


# ============================================================ S_n orbits
@pytest.mark.parametrize('n', [6, 8])
def test_sn_orbits_are_hamming_weights(n):
    gens = _sn_gens(n)
    canon, reps, counts, orbit_of = canonical_labels(n, gens)

    assert len(reps) == n + 1

    weight_of_rep = [bin(int(r)).count('1') for r in reps]
    assert sorted(weight_of_rep) == list(range(n + 1))

    counts_by_weight = dict(zip(weight_of_rep, counts.tolist()))
    for k in range(n + 1):
        assert counts_by_weight[k] == math.comb(n, k)

    assert counts.sum() == 2 ** n


# ============================================================ cyclic orbits
@pytest.mark.parametrize('n', [8, 10, 12])
def test_cyclic_orbit_count_matches_necklaces(n):
    gens = _cyclic_gens(n)
    _, reps, counts, _ = canonical_labels(n, gens)
    assert len(reps) == _necklace_count(n)
    assert counts.sum() == 2 ** n


# ============================================================ dihedral orbits
@pytest.mark.parametrize('n', [8, 10])
def test_dihedral_orbit_count_matches_bracelets(n):
    gens = _dihedral_gens(n)
    _, reps, counts, _ = canonical_labels(n, gens)
    assert len(reps) == _bracelet_count(n)
    assert counts.sum() == 2 ** n


# ============================================================ close_group
def test_close_group_orders():
    assert close_group(_cyclic_gens(12), 12).shape[0] == 12
    assert close_group(_dihedral_gens(10), 10).shape[0] == 20
    assert close_group(_sn_gens(6), 6).shape[0] == math.factorial(6)


# ============================================================ bit_permute
def test_bit_permute_matches_hamming_weight_invariance():
    n = 8
    labels = np.arange(2 ** n, dtype=np.uint32)
    gens = _sn_gens(n)
    for g in gens:
        out = bit_permute(labels, g, n)
        w_in = np.array([bin(int(x)).count('1') for x in labels[:64]])
        w_out = np.array([bin(int(x)).count('1') for x in out[:64]])
        assert np.array_equal(w_in, w_out)


def test_bit_permute_site_mapping_direction():
    # site 0 -> site 2 under this perm; label with only site0's bit set must
    # land on site2's bit. Site i's bit lives at position n-1-i (MSB = site
    # 0), matching `apply_layer`'s convention -- see F117 / module docstring.
    n = 4
    perm = np.array([2, 1, 0, 3])
    site0_bit = 1 << (n - 1 - 0)   # = 0b1000
    site2_bit = 1 << (n - 1 - 2)   # = 0b0010
    out = bit_permute(np.array([site0_bit], dtype=np.uint8), perm, n)
    assert int(out[0]) == site2_bit


# ============================================================ stabilizer
def test_s8_stabilizer_size():
    n = 8
    gens = _sn_gens(n)
    label = 0b00000111  # 3 ones (whichever 3 sites they are); S_n on sites
                        # is convention-agnostic to the site<->bit mapping
    stab = stabilizer(gens, n, label)
    assert stab.shape[0] == math.factorial(3) * math.factorial(5)
    # every returned element really fixes the label
    for g in stab:
        assert int(bit_permute(np.array([label], dtype=np.uint8), g, n)[0]) == label


# ============================================================ edge orbits
def test_cycle_c8_under_d8_one_edge_orbit():
    n = 8
    gens = _dihedral_gens(n)
    edges = [(i, (i + 1) % n) for i in range(n)]
    reps, weights = canonical_edges(edges, gens)
    assert len(reps) == 1
    assert weights == [1.0]


def test_path_p8_under_reflection_four_edge_orbits():
    n = 8
    refl = np.array([(n - 1 - i) % n for i in range(n)])
    gens = [refl]
    edges = [(i, i + 1) for i in range(n - 1)]  # 7 edges
    reps, weights = canonical_edges(edges, gens)

    assert len(reps) == 4
    weight_counts = sorted(weights)
    # three orbits of size 2 (weight 2/7), one orbit of size 1 (weight 1/7),
    # matching pairing {i,6-i} for i=0,1,2 and the fixed middle edge i=3.
    assert weight_counts == sorted([2 / 7, 2 / 7, 2 / 7, 1 / 7])
    assert sum(weights) == pytest.approx(1.0)


def test_hypercube_q3_one_edge_orbit():
    n = 8  # 2^3 vertices of Q_3
    # translations: XOR by each of the 3 basis vectors
    trans_gens = []
    for k in range(3):
        trans_gens.append(np.array([s ^ (1 << k) for s in range(n)]))
    # coordinate-bit permutations: adjacent transposition of bits + 3-cycle
    def bit_permute_sites(bitperm):
        out = []
        for s in range(n):
            bits = [(s >> b) & 1 for b in range(3)]
            new = 0
            for b in range(3):
                new |= bits[b] << bitperm[b]
            out.append(new)
        return np.array(out)

    coord_gens = [
        bit_permute_sites([1, 0, 2]),
        bit_permute_sites([1, 2, 0]),
    ]
    gens = trans_gens + coord_gens

    edges = [(i, j) for i in range(n) for j in range(i + 1, n)
             if bin(i ^ j).count('1') == 1]
    assert len(edges) == 12

    group = close_group(gens, n)
    assert group.shape[0] == 48

    reps, weights = canonical_edges(edges, gens)
    assert len(reps) == 1
    assert weights == [1.0]


# ============================================================ timing / memory
def test_timing_n20_group40():
    n = 20
    gens = _dihedral_gens(n)  # |G| = 40
    assert close_group(gens, n).shape[0] == 40

    t0 = time.time()
    canon, reps, counts, orbit_of = canonical_labels(n, gens)
    elapsed = time.time() - t0
    print(f'\ncanonical_labels(n=20, |G|=40) wall time: {elapsed:.3f} s')

    assert elapsed < 10.0
    assert counts.sum() == 2 ** n
    assert len(reps) == _bracelet_count(n)


def test_memory_dtype_sanity_n20():
    n = 20
    gens = _cyclic_gens(n)
    canon, reps, counts, orbit_of = canonical_labels(n, gens)
    assert canon.dtype == np.uint32          # documented: n<=32 -> uint32
    assert orbit_of.dtype == np.int64
    assert canon.shape == (2 ** n,)
    assert orbit_of.shape == (2 ** n,)


# ======================================================= lumped-chain helpers
def _dense_row(n, q, sector, gatesets, b, depths):
    """ Dense K^t(b, .) for every requested t, via `shared.kernels.apply_layer`
    (the ground truth the lumped route is checked against, `PATTERN.md` item
    10's "no notion goes onto a reduced route until it has reproduced the
    full-space route"). """
    N = 1 << n
    S = np.zeros((2,) * n + (1,))
    flat = S.reshape(N, 1)
    flat[int(b), 0] = 1.0
    wanted = set(int(t) for t in depths)
    out = {}
    for t in range(1, max(wanted) + 1):
        S = apply_layer(S, gatesets, q, sector)
        if t in wanted:
            out[t] = S.reshape(N).copy()
    return out


def _check_lumped_matches_dense(n, q, sector, edges, gatesets, gens, b,
                                depths, tol=1e-12):
    """ Full comparison for one (family, sector, b): the dense row is constant
    on Stab_G(b)-orbits at every depth (lem:equivariance item 3's licence,
    asserted here rather than assumed), and the lumped route reproduces the
    dense route's per-orbit values, its TVD, and the diagonal entry at `b`. """
    b = int(b)
    reps, counts, orbit_of, stab = stab_orbits(n, gens, b)
    chain = build_lumped_chain(n, edges, stab, q, sector, b)
    lumped = lumped_row_curve(chain, b, depths, q, sector)
    dense = _dense_row(n, q, sector, gatesets, b, depths)
    pi_full = haar_row(n, q, sector, b)
    reps_int = reps.astype(np.int64)

    for i, t in enumerate(lumped['depths']):
        row = dense[t]
        for o in range(len(reps)):
            vals = row[orbit_of == o]
            assert np.allclose(vals, vals[0], atol=1e-12), (
                f'n={n} sector={sector} b={b} t={t}: dense row is not '
                f'constant on Stab(b)-orbit {o}, spread '
                f'{float(vals.max() - vals.min())!r}')
            dense_val = float(vals[0])
            lumped_val = lumped['entry_at'](int(reps_int[o]), k=i)
            assert abs(dense_val - lumped_val) < tol, (n, sector, b, t, o)

        tvd_dense = float(np.maximum(row - pi_full, 0.0).sum())
        assert abs(tvd_dense - lumped['tvd'][i]) < tol, (
            n, sector, b, t, tvd_dense, lumped['tvd'][i])
        assert abs(row[b] - lumped['entry_at_b'][i]) < tol
    return lumped, dense


# =============================================== validation 1: cycle / path
@pytest.mark.parametrize('n', [6, 8, 10])
@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_lumped_matches_dense_cycle(n, sector):
    edges = cycle_ensemble.edges(n)
    gatesets = cycle_ensemble.layers(n)
    gens = _dihedral_gens(n)
    depths = list(range(1, 3 * n + 1))

    labels = [0, 1, (1 << (n - 1)) | 0b101]           # 0, single-one, "random"
    if sector == 'mixed':
        labels = [b for b in labels if b != (1 << n) - 1]
    for b in labels:
        _check_lumped_matches_dense(n, 2, sector, edges, gatesets, gens, b,
                                    depths)


@pytest.mark.parametrize('n', [6, 8, 10])
@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_lumped_matches_dense_path(n, sector):
    edges = path_ensemble.edges(n)
    gatesets = path_ensemble.layers(n)
    refl = np.array([(n - 1 - i) % n for i in range(n)])
    gens = [refl]
    depths = list(range(1, 3 * n + 1))

    labels = [0, 1, (1 << (n - 1)) | 0b101]
    if sector == 'mixed':
        labels = [b for b in labels if b != (1 << n) - 1]
    for b in labels:
        _check_lumped_matches_dense(n, 2, sector, edges, gatesets, gens, b,
                                    depths)


# ================================================= validation 2: hypercube
@pytest.mark.parametrize('n,aut_order', [(8, 48), (16, 384)])
def test_lumped_matches_dense_hypercube(n, aut_order):
    edges = hypercube_ensemble.edges(n)
    gatesets = hypercube_ensemble.layers(n)
    gens = hypercube_ensemble.automorphism_generators(n)
    assert close_group(gens, n).shape[0] == aut_order

    depths = [1, 2, 3, 5, 8, 13, 21, 34]
    depths = [t for t in depths if t <= 3 * (n.bit_length() - 1) + 10]

    for sector in ('same', 'mixed'):
        for b in (0, 1):
            reps, counts, orbit_of, stab = stab_orbits(n, gens, b)
            if b == 0:
                assert stab.shape[0] == aut_order       # Stab_G(0) = full Aut
            print(f'\nQ_{n.bit_length()-1} (n={n}) b={b} sector={sector}: '
                  f'{len(reps)} Stab_G(b)-orbits, |Stab_G(b)|={stab.shape[0]}')
            _check_lumped_matches_dense(n, 2, sector, edges, gatesets, gens,
                                        b, depths)


# ===================================== validation 2b: asymmetric fixtures
#
# F117: `cycle`, `path` and `hypercube` above are all invariant, as edge
# lists, under the site reversal i -> n-1-i -- ring symmetry, the path's own
# reflection, and Q_3's bit-complement automorphism respectively. That
# reversal is EXACTLY the difference between `orbits.py`'s old (wrong)
# site<->bit convention and `shared.kernels.apply_layer`'s real one, so none
# of the checks above could ever see the bug: reversing the graph's vertex
# labels is a no-op on a reversal-symmetric graph. These two fixtures are
# deliberately NOT reversal-symmetric, so `_check_lumped_matches_dense`
# (which calls `apply_layer` for "dense") actually exercises the site<->bit
# convention, not just the mass-propagation algebra.
def _star_leaf_gens(n):
    """ Automorphisms of the star centered at site 0: S_{n-1} on the leaves
    {1, ..., n-1} (hub 0 fixed), generated by a transposition + a cycle. """
    adj = list(range(n))
    if n >= 3:
        adj[1], adj[2] = adj[2], adj[1]
    cyc = [0] + [1 + ((i - 1 + 1) % (n - 1)) for i in range(1, n)]
    return [np.array(adj, dtype=np.int64), np.array(cyc, dtype=np.int64)]


def test_lumped_matches_dense_star_n4_asymmetric():
    """ n=4 star centred at site 0, `edges=[(0,1),(0,2),(0,3)]` -- the exact
    fixture from F117's independent check: NOT invariant under i -> 3-i
    (edge (0,1) would map to (3,2), not present). Automorphism group is S_3
    on the leaves. """
    n = 4
    edges = [(0, 1), (0, 2), (0, 3)]
    gatesets = [[e] for e in edges]
    gens = _star_leaf_gens(n)
    assert close_group(gens, n).shape[0] == 6          # S_3 on the 3 leaves

    depths = list(range(1, 3 * n + 1))
    labels = [0, 1, 2, 4, 8, 0b0111, 0b1011, 0b1101]   # includes asymmetric b
    for sector in ('same', 'mixed'):
        bs = labels if sector == 'same' else [b for b in labels
                                               if b != (1 << n) - 1]
        for b in bs:
            _check_lumped_matches_dense(n, 2, sector, edges, gatesets, gens,
                                        b, depths)


def test_lumped_matches_dense_pendant_n7_asymmetric():
    """ n=7: a path 0-1-2-3-4 with two extra pendants 5, 6 hung off the
    middle vertex 2 (`edges=[(0,1),(1,2),(2,3),(3,4),(2,5),(2,6)]`). NOT
    invariant under i -> 6-i (edge (0,1) would map to (6,5), not present --
    5 and 6 are not adjacent). Its automorphism group includes the
    transposition swapping the two pendants (5 6), which fixes everything
    else -- the auditor's suggested `Stab` example -- so `gens` here is
    exactly that one nontrivial, non-reversal generator. """
    n = 7
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5), (2, 6)]
    gatesets = [[e] for e in edges]
    gens = [np.array([0, 1, 2, 3, 4, 6, 5], dtype=np.int64)]  # swap pendants
    assert close_group(gens, n).shape[0] == 2

    depths = [1, 2, 3, 5, 8, 13, 21]
    # asymmetric query labels: distinct bit patterns not respecting the
    # pendant swap, plus the swap-symmetric ones for contrast.
    labels = [0, 1 << 6, 1 << 5, 1 << 4, (1 << 5) | (1 << 4),
              0b0011011, 0b1100101]
    for sector in ('same', 'mixed'):
        bs = labels if sector == 'same' else [b for b in labels
                                               if b != (1 << n) - 1]
        for b in bs:
            _check_lumped_matches_dense(n, 2, sector, edges, gatesets, gens,
                                        b, depths)


# ============================================ validation 3: reference curve
def test_lumped_reproduces_cycle_reference_curve():
    """ Reproduce `families/graphs/cycle/reference/curve_same_n4_10.json`'s
    `tvd_max` at n=8, 10 via the lumped route.  `tvd_max` (see
    `families/graphs/cycle/curve.py::block_curve`) is a MAX OVER EVERY LABEL
    `b` in one parity block -- so, per lem:equivariance item 2, that max is
    exactly a max over one representative per full-G label orbit (G =
    dihedral), with G-orbit representatives grouped by their (shared, since G
    only permutes sites) Hamming-weight parity. """
    ref_path = os.path.join(_ROOT, 'families', 'graphs', 'cycle', 'reference',
                             'curve_same_n4_10.json')
    ref = json.load(open(ref_path))
    assert ref['sector'] == 'same'
    by_np_t = {}
    for r in ref['rows']:
        by_np_t[(r['n'], r['parity'], r['T'])] = r['tvd_max']

    depths = [1, 2, 3, 5, 8, 13, 21, 34, 55, 89]
    for n in (8, 10):
        edges = cycle_ensemble.edges(n)
        gatesets = cycle_ensemble.layers(n)
        gens = _dihedral_gens(n)
        _, reps, counts, _ = canonical_labels(n, gens)
        max_t = max(t for t in depths if (n, 0, t) in by_np_t)
        my_depths = [t for t in depths if t <= max_t]

        for parity in (0, 1):
            reps_p = [int(r) for r in reps
                      if bin(int(r)).count('1') % 2 == parity]
            curves = {}
            for b in reps_p:
                _, _, _, stab = stab_orbits(n, gens, b)
                chain = build_lumped_chain(n, edges, stab, 2, 'same', b)
                res = lumped_row_curve(chain, b, my_depths, 2, 'same')
                curves[b] = dict(zip(res['depths'], res['tvd']))
            for t in my_depths:
                if (n, parity, t) not in by_np_t:
                    continue
                mine = max(curves[b][t] for b in reps_p)
                ref_val = by_np_t[(n, parity, t)]
                assert abs(mine - ref_val) < 1e-10, (n, parity, t, mine,
                                                      ref_val)


# ============================================ validation 4: corruption tooth
def test_corruption_drop_orbit_size_from_pi_mass():
    """ `CONVENTIONS.md` section 11: drop the `|o|` factor from `pi_mass`
    (i.e. carry the per-representative reference value instead of the class
    mass -- exactly the mistake `PATTERN.md` item 10 warns is "wrong
    plausibly") and confirm the comparison in validation 1 fails by a large,
    persistent factor -- a real test that PASSES BECAUSE the corrupted route
    FAILS. """
    n = 8
    q = 2
    sector = 'same'
    b = 0
    edges = cycle_ensemble.edges(n)
    gatesets = cycle_ensemble.layers(n)
    gens = _dihedral_gens(n)
    depths = [1, 2, 3, n, 2 * n, 3 * n]

    reps, counts, orbit_of, stab = stab_orbits(n, gens, b)
    chain = build_lumped_chain(n, edges, stab, q, sector, b)
    pi_row = haar_row(n, q, sector, b)
    corrupted_pi_mass = pi_row[reps.astype(np.int64)]        # missing |o|
    assert not np.allclose(corrupted_pi_mass, chain.pi_mass)
    bad_chain = replace(chain, pi_mass=corrupted_pi_mass)

    good = lumped_row_curve(chain, b, depths, q, sector)
    bad = lumped_row_curve(bad_chain, b, depths, q, sector)
    dense = _dense_row(n, q, sector, gatesets, b, depths)
    pi_full = haar_row(n, q, sector, b)

    for i, t in enumerate(depths):
        tvd_dense = float(np.maximum(dense[t] - pi_full, 0.0).sum())
        assert abs(good['tvd'][i] - tvd_dense) < 1e-10
        # the corrupted route is wrong by a large, non-vanishing factor at
        # every depth checked -- not a rounding-sized deviation.
        assert abs(bad['tvd'][i] - tvd_dense) > 0.05
