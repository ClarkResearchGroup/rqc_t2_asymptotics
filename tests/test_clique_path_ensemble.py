"""
Tests for `families/graphs/clique_path`: the row-of-cliques graph, its
`S_k^m` symmetry, and the direct tensor-contraction lumped route.
"""

from math import comb, factorial

import numpy as np
import pytest

from families.graphs.clique_path import ensemble as E
from families.graphs.clique_path import lumped as L
from shared import kernels as K
from shared import registry as R
from shared import solvers as SV
from shared.orbits import close_group


# ------------------------------------------------------------- resolve()
@pytest.mark.parametrize('n,expect', [
    (4, (2, 2)), (9, (3, 3)), (8, (2, 4)), (15, (3, 5)),
    (16, (4, 4)), (25, (5, 5)), (36, (6, 6)), (49, (7, 7)),
])
def test_resolve_default_grid(n, expect):
    assert E.resolve(n) == expect


def test_resolve_explicit_both():
    assert E.resolve(8, m=4, k=2) == (4, 2)
    assert E.resolve(8, m=2, k=4) == (2, 4)
    with pytest.raises(ValueError):
        E.resolve(8, m=3, k=3)


def test_resolve_explicit_one():
    assert E.resolve(12, m=3) == (3, 4)
    assert E.resolve(12, k=4) == (3, 4)
    with pytest.raises(ValueError):
        E.resolve(10, m=3)


def test_resolve_refuses_degenerate():
    with pytest.raises(ValueError):
        E.resolve(4, m=1, k=4)          # m=1 is graphs/complete
    with pytest.raises(ValueError):
        E.resolve(4, m=4, k=1)          # k=1 is graphs/path


def test_m_of_k_of():
    assert E.m_of(8) == 2
    assert E.k_of(8) == 4


# ------------------------------------------------------------- graph
@pytest.mark.parametrize('m,k', [(2, 2), (3, 3), (2, 4), (4, 2), (3, 5)])
def test_edge_count_and_degree(m, k):
    n = E.n_qubits(m, k)
    edges = E.edges(n, m, k)
    expect = m * comb(k, 2) + (m - 1) * k * k
    assert len(edges) == expect
    assert len(set(edges)) == expect            # no duplicates
    for i, j in edges:
        assert i != j and 0 <= i < n and 0 <= j < n

    deg = np.zeros(n, dtype=int)
    for i, j in edges:
        deg[i] += 1
        deg[j] += 1
    for c in range(m):
        clique_deg = (k - 1) + (1 if c > 0 else 0) * k + \
            (1 if c < m - 1 else 0) * k
        for site in range(c * k, c * k + k):
            assert deg[site] == clique_deg


def test_layers_matches_edges():
    n = 9
    spec = E.layers(n, 3, 3)
    assert spec == [[e] for e in E.edges(n, 3, 3)]
    assert E.LAYER_RULE == 'edge_averaged'


# --------------------------------------------------------- sk_generators
@pytest.mark.parametrize('m,k', [(2, 2), (3, 3), (2, 4)])
def test_sk_generators_are_automorphisms_of_order_k_factorial_m(m, k):
    n = E.n_qubits(m, k)
    edges = E.edges(n, m, k)
    eset = {tuple(sorted(e)) for e in edges}
    gens = E.sk_generators(n, m, k)
    assert len(gens) == m * (k - 1)
    for g in gens:
        assert sorted(g) == list(range(n))
        for i, j in edges:
            assert tuple(sorted((g[i], g[j]))) in eset
    group = close_group(gens, n)
    assert group.shape[0] == factorial(k) ** m


# ------------------------------------------------------------------ routes
def test_routes_shape():
    routes = E.routes()
    assert 'dense_2n' in routes
    assert 'stab_orbit_lumped_generic' in routes
    assert 'clique_path_direct' in routes
    for r in routes.values():
        assert r['exact'] is True
        assert isinstance(r['valid_n'], tuple)


# --------------------------------------------------------------- registry
def test_registry_resolves():
    cell = ('clique_path', 'edge_averaged')
    assert cell in R.GRID
    assert cell in R.ACTIVE
    mod = R.load(cell)
    assert mod is E
    assert R.translate('clique_path') == cell
    assert R.translate('row_of_cliques') == cell


# --------------------------------------------------- direct lumped route
@pytest.mark.parametrize('m,k', [(2, 2), (3, 3)])
@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_pi_mass_matches_dense_stationary(m, k, sector):
    """ `lumped._pi_mass`'s closed-form orbit-lumped Haar row against
    `shared.kernels.stationary`, aggregated by weight vector -- independent
    of `build_terms`/`step` entirely. """
    n = E.n_qubits(m, k)
    layout, _, _ = L.build_terms(m, k, 2, sector, None)
    pi = L._pi_mass(layout, m, k, 2, sector, 0, None, 0)
    assert abs(pi.sum() - 1.0) < 1e-12

    if sector == 'same':
        dense = K.stationary(n, 2, 'same', 0)
    else:
        dense = K.stationary(n, 2, 'mixed')
    agg = np.zeros((k + 1,) * m)
    for a in range(1 << n):
        w = tuple(sum(((a >> (n - 1 - (c * k + s))) & 1) for s in range(k))
                  for c in range(m))
        agg[w] += dense[a]
    assert np.allclose(pi, agg, atol=1e-12)


@pytest.mark.parametrize('m,k', [(2, 2), (3, 3), (2, 4), (4, 2)])
@pytest.mark.parametrize('sector', ['same', 'mixed'])
def test_direct_matches_dense(m, k, sector):
    n = E.n_qubits(m, k)
    spec = E.layers(n, m, k)
    kind = SV.LAYER_KIND[E.LAYER_RULE]
    matvec, steps = SV.layer_matvec(spec, kind, n, 2, sector)
    assert steps == 1

    pi0 = (K.stationary(n, 2, 'same', 0) if sector == 'same'
          else K.stationary(n, 2, 'mixed'))
    Td, Ed = SV.exact_l1_curve(matvec, pi0, 0, 60, stop=1e-9)
    res = L.run_b0(m, k, sector=sector, t_max=len(Td), stop=1e-9, eps=1e-3)
    Lc = min(len(Ed), len(res['E']))
    assert np.max(np.abs(Ed[:Lc] - res['E'][:Lc])) < 1e-12

    site = 0
    b = ((1 << n) - 1) ^ (1 << (n - 1 - site))
    pib = (K.stationary(n, 2, 'same', bin(b).count('1') & 1)
          if sector == 'same' else K.stationary(n, 2, 'mixed'))
    Td2, Ed2 = SV.exact_l1_curve(matvec, pib, b, 60, stop=1e-9)
    res2 = L.run_single_zero(m, k, 0, sector=sector, t_max=len(Td2),
                             stop=1e-9, eps=1e-3)
    Lc2 = min(len(Ed2), len(res2['E']))
    assert np.max(np.abs(Ed2[:Lc2] - res2['E'][:Lc2])) < 1e-12


@pytest.mark.parametrize('m,k', [(2, 2), (3, 3)])
def test_direct_matches_generic_orbits_route(m, k):
    """ `lumped.py`'s direct route against `shared.orbits.stab_orbits` +
    `build_lumped_chain` on the same `S_k^m` generators. """
    from shared.orbits import stab_orbits, build_lumped_chain

    n = E.n_qubits(m, k)
    gens = E.sk_generators(n, m, k)
    sector = 'same'
    reps, counts, orbit_of, stab = stab_orbits(n, gens, 0)
    chain = build_lumped_chain(n, list(E.edges(n, m, k)), stab, 2, sector, 0)
    d = np.zeros(len(reps))
    d[int(chain.orbit_of[0])] = 1.0
    d -= chain.pi_mass
    live = chain.pi_mass > 0.0
    for _ in range(40):
        d = d @ chain.M
    v_generic = float(np.abs(d[live]).sum())

    res = L.run_b0(m, k, sector=sector, t_max=40, stop=1e-9, eps=1e-3)
    assert abs(v_generic - res['E'][39]) < 1e-12


def test_step_fixes_pi():
    """ Stationarity: `pi @ step == pi` for the direct route's operator --
    the property `lumped.step`'s docstring relies on to carry the DEVIATION
    gauge (`PATTERN.md` item 12). """
    m, k = 3, 3
    for sector in ('same', 'mixed'):
        layout, terms, _ = L.build_terms(m, k, 2, sector, None)
        pi = L._pi_mass(layout, m, k, 2, sector, 0, None, 0)
        pi2 = L.step(pi, terms)
        assert np.allclose(pi, pi2, atol=1e-12)

        layout_j, terms_j, _ = L.build_terms(m, k, 2, sector, 1)
        pi_j = L._pi_mass(layout_j, m, k, 2, sector, 0, 1, (m * k - 1) % 2)
        pi_j2 = L.step(pi_j, terms_j)
        assert np.allclose(pi_j, pi_j2, atol=1e-12)


def test_n_orbits_are_polynomial_in_n_not_exponential():
    """ The whole point (`README.md`): both orbit spaces stay small at
    `(7,7)`, `n=49`, where `2^n` is astronomically larger. """
    m, k = 7, 7
    n = E.n_qubits(m, k)
    layout0, _, _ = L.build_terms(m, k, 2, 'same', None)
    assert int(np.prod(layout0.shape)) == (k + 1) ** m == 8 ** 7
    layoutj, _, _ = L.build_terms(m, k, 2, 'same', 0)
    assert int(np.prod(layoutj.shape)) == (k + 1) ** (m - 1) * 2 * k
    assert (k + 1) ** m < 2 ** n
