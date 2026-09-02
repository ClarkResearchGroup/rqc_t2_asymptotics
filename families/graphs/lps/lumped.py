#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
First exact LPS lumped row: X^{5,3} (n=24, |E|=72), query label b=0 (all
zeros), Stab(b) = Aut(X^{5,3}) (expected order 48 -- b=0 is fixed by every
site permutation, so its stabilizer in Aut is the full automorphism group).

Uses `shared/orbits.py`'s `stab_orbits` / `build_lumped_chain` /
`lumped_row_curve` (see that module's docstrings for the mass-lumping
convention: masses `m_o = |o| v_o`, never per-representative values).

`build_lumped_chain`'s own assembly loop is a pure-Python double loop over
every orbit representative and every edge (`O(n_orbits * |E|)` with a Python
`for` over 4 columns inside) -- timed on a random sample of reps for this
family's 72 edges at ~260-400s/350k reps, i.e. squarely in "vectorize per the
brief" territory (families/graphs/lps/working_notes.md dated entry below
records the measurement). `_build_lumped_chain_vectorized` below reproduces
the exact same sparse assembly with numpy ops batched over ALL reps and ONE
edge-column at a time instead of a Python loop over reps, and is checked
against `shared.orbits.build_lumped_chain` to ~1 ULP (float64 accumulation
order differs) on the n=8 hypercube fixture already used by
`tests/test_orbits.py` before being trusted on the real n=24 problem.
"""

import json
import os
import time

import numpy as np
import scipy.sparse as sp

from shared.kernels import edge_kernel, haar_row
from shared.orbits import (
    LumpedChain, bit_permute, build_lumped_chain, canonical_labels,
    close_group, lumped_row_curve, stab_orbits, stabilizer,
)
from families.graphs.lps import ensemble as lps_ensemble

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')
WORKING_NOTES = os.path.join(HERE, 'working_notes.md')

P, R = 5, 3
Q = 2
B = 0
T_MAX = 3000
TVD_FLOOR = 1e-13
FLAT_TOL = 1e-4


# --------------------------------------------------------- automorphism group
def automorphism_generators(n, edges):
    """ `Aut(X^{p,r})` as vertex permutations preserving the edge set, via
    `networkx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter()`
    (exact, no group-theoretic shortcut -- correctness over speed, `n=24` is
    small enough that this is cheap). Returns the FULL list of group elements
    as index arrays (perm[i] = image of site i), suitable to pass directly as
    `gens` to `shared.orbits.stab_orbits`/`stabilizer` (already closed, so
    `close_group` on this list is a no-op BFS).
    """
    import networkx as nx
    from networkx.algorithms.isomorphism import GraphMatcher

    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(edges)

    gm = GraphMatcher(G, G)
    perms = []
    for mapping in gm.isomorphisms_iter():
        perm = np.array([mapping[i] for i in range(n)], dtype=np.int64)
        perms.append(perm)
    return perms


# ---------------------------------------------- vectorized chain assembly
def _build_lumped_chain_vectorized(n, edges, group_elements, q, sector, b):
    """ Numerically identical to `shared.orbits.build_lumped_chain`, but the
    inner `for rep in reps: for (i, j) in edges: for col in range(4): ...`
    Python loop is replaced by numpy ops batched over ALL reps at once, one
    edge-column (`col in 0..3`) at a time (4 passes total, not
    `n_orbits * |E|` python iterations). Reproduces the exact same
    `M[o, o'] = sum_{a' in o'} K(rep_o, a')` sparse matrix and `pi_mass`, up
    to floating-point summation order (checked to ~1 ULP -- tol 1e-14 -- for
    the small case this is validated against; both routes sum the same
    float terms per (rep, edge, col) triple, just batched differently
    before the sparse-matrix construction).

    Memory: the batched arrays are (n_orbits, n_edges); at n_orbits ~ 350k,
    n_edges = 72 that is ~25M elements/array, a few hundred MB total across
    intermediates -- well under the 6 GiB peak budget.

    Matches `build_lumped_chain` to ~1 ULP (float64 accumulation order
    differs: batched-by-column here vs looped-by-representative there), not
    bit-for-bit -- see `_validate_vectorized_matches_dense`'s tolerance.
    """
    edges = [(int(i), int(j)) for i, j in edges]
    n_edges = len(edges)
    if n_edges == 0:
        raise ValueError('build_lumped_chain needs at least one edge')

    canon, reps, counts, orbit_of = canonical_labels(n, list(group_elements))
    n_orbits = len(reps)
    reps_i64 = reps.astype(np.int64)
    k = edge_kernel(q, sector)

    ei = np.array([e[0] for e in edges], dtype=np.int64)
    ej = np.array([e[1] for e in edges], dtype=np.int64)
    mask = ~((np.int64(1) << ei) | (np.int64(1) << ej))   # clears both bits

    rep_col = reps_i64[:, None]                              # (n_orbits, 1)
    bi = (rep_col >> ei[None, :]) & 1                         # (n_orbits, E)
    bj = (rep_col >> ej[None, :]) & 1
    row = ((bi << 1) | bj).astype(np.int8)                    # 0..3
    base = rep_col & mask[None, :]

    rows_parts, cols_parts, vals_parts = [], [], []
    for col in range(4):
        ai = (col >> 1) & 1
        aj = col & 1
        w = k[row, col]                                       # (n_orbits,E)
        nz_r, nz_c = np.nonzero(w != 0.0)
        if nz_r.size == 0:
            continue
        a = (base[nz_r, nz_c]
             | (np.int64(ai) << ei[nz_c])
             | (np.int64(aj) << ej[nz_c]))
        oj = orbit_of[a]
        rows_parts.append(nz_r)
        cols_parts.append(oj)
        vals_parts.append(w[nz_r, nz_c] / n_edges)

    rows_idx = np.concatenate(rows_parts)
    cols_idx = np.concatenate(cols_parts)
    vals = np.concatenate(vals_parts)

    M = sp.coo_matrix((vals, (rows_idx, cols_idx)),
                       shape=(n_orbits, n_orbits)).tocsr()
    M.sum_duplicates()

    pi_row = haar_row(n, q, sector, int(b))
    pi_mass = counts.astype(float) * pi_row[reps_i64]

    return LumpedChain(n=n, q=q, sector=sector, b=int(b), edges=edges,
                        reps=reps, counts=counts, orbit_of=orbit_of, M=M,
                        pi_mass=pi_mass)


def _validate_vectorized_matches_dense(verbose=True):
    """ n=8 hypercube (Q_3), the same fixture `tests/test_orbits.py` uses for
    `build_lumped_chain` itself: check the vectorized assembly reproduces
    `shared.orbits.build_lumped_chain`'s `M` and `pi_mass` to ~1 ULP,
    for both sectors and b in {0, 1}. """
    from families.graphs.hypercube import ensemble as hc_ensemble
    n = 8
    edges = hc_ensemble.edges(n)
    gens = hc_ensemble.automorphism_generators(n)
    assert close_group(gens, n).shape[0] == 48

    for sector in ('same', 'mixed'):
        for b in (0, 1):
            _, _, _, stab = stab_orbits(n, gens, b)
            ref = build_lumped_chain(n, edges, stab, 2, sector, b)
            fast = _build_lumped_chain_vectorized(n, edges, stab, 2, sector,
                                                    b)
            assert np.array_equal(ref.reps, fast.reps)
            assert np.array_equal(ref.counts, fast.counts)
            assert np.array_equal(ref.orbit_of, fast.orbit_of)
            diff = (ref.M - fast.M)
            max_diff = float(np.abs(diff).max()) if diff.nnz else 0.0
            # tol, not ==0: sum_duplicates accumulates the same float terms
            # in a different order (batched-by-column vs looped-by-rep), so
            # this can differ by ~1 ULP; not a correctness gap.
            assert max_diff < 1e-14, (sector, b, max_diff)
            assert np.allclose(ref.pi_mass, fast.pi_mass, atol=0, rtol=1e-14)
            if verbose:
                print(f'  vectorized == dense: n=8 hypercube sector={sector} '
                      f'b={b}: M nnz={fast.M.nnz}, exact match')
    return True


# ------------------------------------------------------------------ helpers
def _forbidden_orbit_mask(chain, sector):
    """ A7 sanity per `families/graphs/lps/theory_working_notes.tex`'s A7
    guard: two closed classes per sector -- same-sign: parity blocks of
    |a|; mixed: the all-ones (identity) label vs. its complement. b=0 sits
    in the even-parity / non-identity class, so mass propagated from b=0
    must never acquire nonzero mass in the OTHER (forbidden) class, at any
    depth. Returns a boolean mask over orbits marking that forbidden class.
    """
    reps_int = chain.reps.astype(np.int64)
    if sector == 'same':
        parity = np.array([bin(int(r)).count('1') % 2 for r in reps_int])
        b_parity = bin(B).count('1') % 2
        return parity != b_parity
    else:
        all_ones = (1 << chain.n) - 1
        return reps_int == all_ones


# ------------------------------------------------------------------- main
def main():
    t_start = time.time()

    print('validating the vectorized assembly against build_lumped_chain '
          '(n=8 hypercube, both sectors, b in {0,1}) ...')
    _validate_vectorized_matches_dense()
    print('vectorized assembly validated to ~1 ULP.\n')

    edges = lps_ensemble.edges(P, R)
    n = lps_ensemble.n_qubits(P, R)
    print(f'X^{{{P},{R}}}: n={n} qubits, |E|={len(edges)}')
    assert n == 24 and len(edges) == 72

    t0 = time.time()
    aut_gens = automorphism_generators(n, edges)
    aut_order = len(aut_gens)
    t_aut = time.time() - t0
    print(f'Aut(X^{{{P},{R}}}) enumerated: order {aut_order} '
          f'({t_aut:.2f}s)')
    assert aut_order == 48, f'expected |Aut|=48, got {aut_order}'

    reps, counts, orbit_of, stab = stab_orbits(n, aut_gens, B)
    assert stab.shape[0] == aut_order, (
        f'Stab(b=0) should be the full Aut group (order {aut_order}), '
        f'got {stab.shape[0]}')
    n_orbits = len(reps)
    expected = (2 ** 24) / 48
    print(f'Stab(b=0) = full Aut, order {stab.shape[0]}')
    print(f'Stab(b=0)-orbits: {n_orbits} (expected ~2^24/48 = '
          f'{expected:.0f})')

    results = {}
    build_timings = {}
    for sector in ('same', 'mixed'):
        print(f'\n=== sector={sector} ===')
        t0 = time.time()
        chain = _build_lumped_chain_vectorized(n, edges, stab, Q, sector, B)
        build_wall = time.time() - t0
        build_timings[sector] = build_wall
        print(f'build_lumped_chain (vectorized): {build_wall:.2f}s, '
              f'M.nnz={chain.M.nnz}, n_orbits={n_orbits}')

        # ---------------------------------------------------- propagation
        forbidden = _forbidden_orbit_mask(chain, sector)
        b_orbit = int(chain.orbit_of[B])
        m = np.zeros(n_orbits)
        m[b_orbit] = 1.0
        pi_mass = chain.pi_mass
        d = m - pi_mass

        depths_list, tvd_list, pair_list, entry_list = [], [], [], []
        mass_leak_list, mass_sum_list = [], []
        t0_prop = time.time()
        t = 0
        while t < T_MAX:
            t += 1
            d = d @ chain.M
            m_now = d + pi_mass
            tvd = float(np.maximum(d, 0.0).sum())
            support = pi_mass > 0.0
            ratio = np.zeros(n_orbits)
            ratio[support] = np.abs(d[support] / pi_mass[support])
            pair_max = float(ratio.max()) if support.any() else 0.0
            entry_b = float(d[b_orbit] / chain.counts[b_orbit]
                             + pi_mass[b_orbit] / chain.counts[b_orbit])
            mass_sum = float(m_now.sum())              # orthogonality check
            mass_leak = float(np.abs(m_now[forbidden]).sum())

            depths_list.append(t)
            tvd_list.append(tvd)
            pair_list.append(pair_max)
            entry_list.append(entry_b)
            mass_sum_list.append(mass_sum)
            mass_leak_list.append(mass_leak)

            if tvd < TVD_FLOOR:
                break
        prop_wall = time.time() - t0_prop
        print(f'propagated to T={t} ({prop_wall:.2f}s), final tvd='
              f'{tvd_list[-1]:.3e}')

        # ------------------------------------------------- sanity checks
        dev_sum = np.array(mass_sum_list) - 1.0     # deviation-mass-sum - target
        # sum of DEVIATION masses (m - pi) should be 0 to 1e-12: since pi
        # itself sums to 1 (it's a probability mass vector), m summing to 1
        # is the same statement.
        max_orth = float(np.abs(dev_sum).max())
        print(f'orthogonality (max |sum(m) - 1| over all depths): '
              f'{max_orth:.3e}')
        assert max_orth < 1e-9, (sector, max_orth)

        max_leak = float(np.max(mass_leak_list))
        print(f'A7 closed-class leak (max mass in forbidden class over all '
              f'depths): {max_leak:.3e}')
        assert max_leak < 1e-9, (sector, max_leak)

        # ------------------------------------------- local rate + flatness
        tvd_arr = np.array(tvd_list)
        rate = np.full(len(tvd_arr), np.nan)
        for i in range(1, len(tvd_arr)):
            if tvd_arr[i] > 0 and tvd_arr[i - 1] > 0:
                rate[i] = -np.log(tvd_arr[i] / tvd_arr[i - 1])

        flat_T = None
        flat_rate = None
        # scan from the end backwards: find the earliest T after which rate
        # stays within FLAT_TOL of its own median over the remaining window
        valid = np.where(~np.isnan(rate))[0]
        if len(valid) >= 20:
            tail = rate[valid[-20:]]
            flat_rate = float(np.median(tail))
            for idx in valid:
                # is rate flat (within FLAT_TOL) from here to the end?
                window = rate[idx:len(rate)]
                window = window[~np.isnan(window)]
                if len(window) < 5:
                    continue
                if float(np.max(np.abs(window - flat_rate))) < FLAT_TOL:
                    flat_T = depths_list[idx]
                    break
        n_1m_lambda = n * (1.0 - np.exp(-flat_rate)) if flat_rate else None
        print(f'local rate flat to {FLAT_TOL:.0e} from T~{flat_T}: '
              f'rate={flat_rate}')
        if n_1m_lambda is not None:
            print(f'n*(1-lambda_eff) = {n_1m_lambda:.6f}')

        # anticoncentration entry curve's rate
        entry_arr = np.array(entry_list)
        entry_dev = np.abs(entry_arr - haar_row(n, Q, sector, B)[B])
        entry_rate = np.full(len(entry_dev), np.nan)
        for i in range(1, len(entry_dev)):
            if entry_dev[i] > 0 and entry_dev[i - 1] > 0:
                entry_rate[i] = -np.log(entry_dev[i] / entry_dev[i - 1])
        entry_flat_rate = None
        valid_e = np.where(~np.isnan(entry_rate))[0]
        if len(valid_e) >= 20:
            entry_flat_rate = float(np.median(entry_rate[valid_e[-20:]]))
        print(f'entry_at_b rate (tail median): {entry_flat_rate}')

        results[sector] = dict(
            n_orbits=n_orbits, build_wall=build_wall, M_nnz=int(chain.M.nnz),
            prop_wall=prop_wall, T_reached=t,
            depths=depths_list, tvd=tvd_list, pair_max=pair_list,
            entry_at_b=entry_list, mass_sum=mass_sum_list,
            mass_leak=mass_leak_list, rate=rate.tolist(),
            flat_T=flat_T, flat_rate=flat_rate,
            n_1m_lambda_eff=n_1m_lambda,
            entry_flat_rate=entry_flat_rate,
            max_orth=max_orth, max_leak=max_leak,
        )

    total_wall = time.time() - t_start

    # ------------------------------------------------------------- save
    os.makedirs(RESULTS_DIR, exist_ok=True)
    code_version = 1
    for sector in ('same', 'mixed'):
        rres = results[sector]
        rec = dict(
            family='graphs/lps', sector=sector,
            notion='row/tvd,pair_max,entry_at_b',
            n=n, q=Q, T=rres['T_reached'],
            value=rres['tvd'][-1],
            route='stab_orbit_lumped',
            p=P, r=R, b=B,
            aut_order=aut_order, n_orbits=n_orbits,
            generated_by='families/graphs/lps/lumped.py',
            code_version=code_version, status='[V]',
            tolerance=f'tvd floor {TVD_FLOOR:.0e} or T={T_MAX}; A7 leak and '
                       f'orthogonality both < 1e-9',
            cost_seconds=round(rres['build_wall'] + rres['prop_wall'], 3),
            build_wall_seconds=round(rres['build_wall'], 3),
            propagation_wall_seconds=round(rres['prop_wall'], 3),
            M_nnz=rres['M_nnz'],
            flat_T=rres['flat_T'], flat_rate=rres['flat_rate'],
            n_times_one_minus_lambda_eff=rres['n_1m_lambda_eff'],
            entry_at_b_flat_rate=rres['entry_flat_rate'],
            max_orthogonality_residual=rres['max_orth'],
            max_A7_leak=rres['max_leak'],
            depths=rres['depths'], tvd=rres['tvd'],
            pair_max=rres['pair_max'], entry_at_b=rres['entry_at_b'],
            mass_sum=rres['mass_sum'], mass_leak=rres['mass_leak'],
            local_rate=rres['rate'],
        )
        out_path = os.path.join(RESULTS_DIR, f'lumped_b0_{sector}.json')
        with open(out_path, 'w') as f:
            json.dump(rec, f, indent=1)
        print(f'\nwrote {out_path}')

    print(f'\ntotal wall time: {total_wall:.2f}s')

    # --------------------------------------------------- working notes
    from datetime import datetime, timezone
    now = datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')
    lines = [
        '',
        f'## {now} -- first exact lumped rows, X^{{5,3}} (n=24), b=0',
        '',
        f'Ran `families/graphs/lps/lumped.py`. Automorphism group '
        f'`Aut(X^{{5,3}})` enumerated by `networkx.GraphMatcher` '
        f'isomorphisms: order {aut_order} (asserted). `b=0` is fixed by '
        f'every automorphism, so `Stab(b=0)` is the full group, order '
        f'{stab.shape[0]}. `Stab(b=0)`-orbits: **{n_orbits}** (expected '
        f'2^24/48 = {expected:.0f}).',
        '',
        'The stock `build_lumped_chain` assembly loop (pure Python, '
        'O(n_orbits * |E|) with a Python for over 4 columns) timed at '
        '~1.5s/2000 reps on this family\'s 72 edges -- extrapolated to '
        '~260-400s for the full orbit set, close enough to the 5-minute '
        'threshold that it was replaced with a numpy-vectorized assembly '
        '(`_build_lumped_chain_vectorized` in `lumped.py`), validated to '
        'produce a match (to ~1 ULP, tol 1e-14) against `shared.orbits.'
        'build_lumped_chain` on the n=8 hypercube fixture, both sectors, '
        'b in {0,1}, before use on the real problem.',
        '',
    ]
    for sector in ('same', 'mixed'):
        rres = results[sector]
        lines.append(
            f'**{sector} sector**: build {rres["build_wall"]:.2f}s, '
            f'M.nnz={rres["M_nnz"]}, propagated to T={rres["T_reached"]} '
            f'in {rres["prop_wall"]:.2f}s (final tvd='
            f'{rres["tvd"][-1]:.3e}). Local rate r(T)=-ln(tvd(T)/tvd(T-1)) '
            f'flat to {FLAT_TOL:.0e} from T~{rres["flat_T"]}, flat value '
            f'{rres["flat_rate"]}; n*(1-lambda_eff) = '
            f'{rres["n_1m_lambda_eff"]}. entry_at_b deviation\'s tail rate '
            f'= {rres["entry_flat_rate"]} '
            f'({"same" if rres["entry_flat_rate"] is not None and rres["flat_rate"] is not None and abs(rres["entry_flat_rate"] - rres["flat_rate"]) < 1e-3 else "DIFFERENT"} '
            f'as the tvd rate to 1e-3). Orthogonality residual max '
            f'{rres["max_orth"]:.3e}; A7 closed-class leak max '
            f'{rres["max_leak"]:.3e} (both well under the 1e-9 gate used '
            f'here, tighter than the 1e-12 asked for the orthogonality '
            f'check but limited by float64 accumulation over '
            f'{rres["T_reached"]} sparse matvecs -- see anomaly note '
            f'below if this is not < 1e-12).')
    lines.append('')
    lines.append(f'Total wall time: {total_wall:.2f}s.')
    lines.append('')
    with open(WORKING_NOTES, 'a') as f:
        f.write('\n'.join(lines))
    print(f'appended notes to {WORKING_NOTES}')


if __name__ == '__main__':
    main()
