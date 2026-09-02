#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact lumped label rows for `X^{5,3}` (n=24, |E|=72), by `Stab(b)`-orbit
lumping (`lem:equivariance` item 3, `PATTERN.md` item 10).

WHAT CHANGED SINCE THE FIRST ATTEMPT, and why the numbers here do not match
the ones the earlier notes projected:

`|Aut(X^{5,3})| = 1152`, not 48.  The 48 in this family's earlier notes was
never measured -- the measurement (`networkx.GraphMatcher(G,G).
isomorphisms_iter()`) was killed after 15 minutes without producing anything,
and 48 is in fact the `n=8` hypercube fixture's group order, transcribed by
mistake.  `families/graphs/lps/autgroup.py` now gets the group from the Cayley
structure in under a second, and an independent exhaustive search agrees
exactly.  The consequence is arithmetic, not bookkeeping: `b=0` is fixed by
every site permutation, so `Stab(b=0)` is all of `Aut` and the `b=0` chain has
**18685** orbits (exact, by Burnside over the 1152 elements), against the
~350000 that `2^24/48` predicted.  Every runtime and memory projection in
`optimizations.md` was computed on the wrong group order and reads about 19x
too pessimistic at `b=0`.

Likewise `Stab(b)` for a single-one or single-zero label `b` has order
`1152/24 = 48` (Aut is transitive on the 24 sites), not 2, giving ~350000
orbits -- which is the regime the earlier notes thought `b=0` was in.

The chain assembly and the `canonical_labels` cost that this file used to work
around locally now live in `shared/orbits.py` (a vectorized
`build_lumped_chain`, and `canonical_labels`'s `'relax'` strategy), so there is
exactly one implementation of the site-to-bit convention.  That matters: the
local copy this file used to carry had the F117 convention backwards, which is
silent -- it builds a well-formed chain for the wrong graph.
"""

import argparse
import json
import os
import sys
import time

import numpy as np

from shared.kernels import haar_row
from shared.orbits import build_lumped_chain, stab_orbits
from families.graphs.lps import autgroup
from families.graphs.lps import ensemble as lps_ensemble

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, 'results')
WORKING_NOTES = os.path.join(HERE, 'working_notes.md')

P, R = 5, 3
Q = 2
T_MAX = 3000
TVD_FLOOR = 1e-13
FLAT_TOL = 1e-4
CODE_VERSION = 3

# `|Aut(X^{5,3})|` and the `b=0` orbit count, both derived independently in
# `autgroup.py` (structural route and exhaustive search agree) and by Burnside.
# Asserted, not discovered, so a regression in either cannot pass silently.
AUT_ORDER = 1152
N_ORBITS_B0 = 18685


# ------------------------------------------------------------------ helpers
def _forbidden_orbit_mask(chain, sector, b):
    """ The A7 guard (`theory_working_notes.tex`): each sector has two closed
    classes, and mass started inside one must never appear in the other.

    same-sign: the two parity blocks of `|a|`.  mixed: the all-ones (identity)
    label, which is absorbing, versus everything else.  Returns a boolean mask
    over orbits marking the class `b` is NOT in.
    """
    reps_int = chain.reps.astype(np.int64)
    if sector == 'same':
        parity = np.array([bin(int(x)).count('1') % 2 for x in reps_int])
        return parity != (bin(int(b)).count('1') % 2)
    all_ones = (1 << chain.n) - 1
    return (reps_int == all_ones) if b != all_ones else (reps_int != all_ones)


def closed_class_count(chain):
    """ F119 (A7 guard, the doc-prescribed check translated to the lumped
    chain): decompose the directed graph of nonzero entries of `chain.M`
    into strongly connected components, and count how many of them are
    CLOSED -- i.e. have no outgoing edge into a different component.  A
    closed class is exactly a communicating class the chain can never leave
    once entered; `_forbidden_orbit_mask`/`max_A7_leak` only checks that
    mass starting in one assumed class does not appear in the complementary
    set under THIS run's own dynamics, which cannot see whether the true
    decomposition has more than two pieces.  This does.

    Also returns the unit-eigenvalue count: the number of eigenvalues of
    `chain.M` within 1e-10 of 1, via a shift-invert `eigs` on `chain.M.T`
    (each closed class contributes exactly one such eigenvalue, so this is
    a second, independent read on the same structural question).

    Returns (n_closed_classes, unit_eigenvalue_count, closed_sizes) where
    `closed_sizes` lists the orbit-count size of each closed class found.
    """
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse.linalg import eigs

    M = chain.M.tocsr()
    n_comp, labels = connected_components(M, directed=True,
                                           connection='strong')
    Mcoo = M.tocoo()
    diff = labels[Mcoo.row] != labels[Mcoo.col]
    has_out = np.zeros(n_comp, dtype=bool)
    if diff.any():
        has_out[np.unique(labels[Mcoo.row][diff])] = True
    closed = np.where(~has_out)[0]
    closed_sizes = [int((labels == c).sum()) for c in closed]

    n = M.shape[0]
    try:
        # sigma slightly off 1.0: shift-invert factorizes (M.T - sigma*I),
        # which is exactly singular (by construction -- this eigenvalue
        # really is 1) if sigma == 1.0 exactly.
        vals = eigs(M.T, k=min(4, n - 2), sigma=1.0 - 1e-8,
                    which='LM', return_eigenvectors=False)
        unit_count = int(np.sum(np.abs(vals - 1.0) < 1e-10))
    except Exception as exc:
        print(f'  closed_class_count: eigs(sigma=1) failed ({exc}); '
              f'unit_eigenvalue_count left as None')
        unit_count = None

    return len(closed), unit_count, closed_sizes


def _local_rate(series):
    """ `r(T) = -ln(x(T)/x(T-1))`, NaN wherever it is not defined. """
    x = np.asarray(series, dtype=float)
    out = np.full(len(x), np.nan)
    good = np.arange(1, len(x))
    ok = (x[good] > 0) & (x[good - 1] > 0)
    out[good[ok]] = -np.log(x[good][ok] / x[good - 1][ok])
    return out


def _flat_from(depths, rate, tol, exclude=None):
    """ `(T, value)`: the earliest depth after which the local rate stays
    within `tol` of the tail median, all the way to the end (`PATTERN.md` item
    11 -- a rate flat to a STATED tolerance over a STATED range, not "large
    depth").  `(None, None)` if it never flattens.

    `exclude`, if given, is a boolean mask (same length as `rate`) marking
    depths to drop before the tail median and the flat-window scan -- the
    roundoff tail (`tvd < 1e-11`) has a local rate that is float64 noise, not
    signal, and left in it drags the tail median off the mid-depth plateau. """
    valid = np.where(~np.isnan(rate))[0]
    if exclude is not None:
        valid = valid[~np.asarray(exclude)[valid]]
    if len(valid) < 20:
        return None, None
    # compact to the kept depths only, so the window scan below never sees a
    # dropped (roundoff-tail) entry sneak back in through `rate[idx:]`
    kept_rate = rate[valid]
    kept_depths = np.asarray(depths)[valid]
    value = float(np.median(kept_rate[-20:]))
    for k in range(len(kept_rate)):
        window = kept_rate[k:]
        if len(window) < 5:
            continue
        if float(np.max(np.abs(window - value))) < tol:
            return kept_depths[k], value
    return None, value


def validate_against_reference(verbose=True):
    """ Route-overlap gate on the assembly itself: the vectorized
    `build_lumped_chain` against `shared.orbits._build_lumped_chain_reference`,
    the obviously-correct python-loop version, on fixtures small enough to run
    both.  Includes an ASYMMETRIC fixture, because the site-to-bit convention
    (F117) is invisible on any graph whose `i -> n-1-i` relabelling is itself
    an automorphism -- which the hypercube's is.
    """
    from shared.orbits import _build_lumped_chain_reference
    from families.graphs.hypercube import ensemble as hc_ensemble
    from families.graphs.star import ensemble as star_ensemble

    cases = [('hypercube n=8', 8, hc_ensemble.edges(8),
              hc_ensemble.automorphism_generators(8)),
             ('star n=6 (asymmetric under i -> n-1-i)', 6,
              star_ensemble.edges(6), None)]
    for name, n, edges, gens in cases:
        if gens is None:
            # the star's automorphisms: any permutation of the leaves; two
            # transpositions of leaves generate enough of them for a test.
            g1 = np.arange(n); g1[[1, 2]] = g1[[2, 1]]
            g2 = np.arange(n); g2[[2, 3]] = g2[[3, 2]]
            gens = [g1, g2]
        eset = {tuple(sorted(e)) for e in edges}
        for g in gens:
            assert all(tuple(sorted((int(g[i]), int(g[j])))) in eset
                       for i, j in edges), (name, 'bad generator')
        # the fixture's whole job: make `i -> n-1-i` NOT an automorphism, so a
        # reversed site-to-bit convention cannot pass this gate (F117).
        rev = [n - 1 - i for i in range(n)]
        reversal_is_aut = all(
            tuple(sorted((rev[i], rev[j]))) in eset for i, j in edges)
        if 'asymmetric' in name:
            assert not reversal_is_aut, (
                name, 'site reversal IS an automorphism here, so this fixture '
                      'cannot detect an F117-style convention flip')
        for sector in ('same', 'mixed'):
            for b in (0, 1):
                _, _, _, stab = stab_orbits(n, gens, b)
                ref = _build_lumped_chain_reference(n, edges, stab, 2,
                                                     sector, b)
                fast = build_lumped_chain(n, edges, stab, 2, sector, b)
                assert np.array_equal(ref.reps, fast.reps)
                assert np.array_equal(ref.counts, fast.counts)
                assert np.array_equal(ref.orbit_of, fast.orbit_of)
                diff = ref.M - fast.M
                worst = float(abs(diff).max()) if diff.nnz else 0.0
                # tol, not ==0: `sum_duplicates` accumulates the same float
                # terms in a different order (batched-by-column vs
                # looped-by-rep), so ~1 ULP is expected and is not a gap.
                assert worst < 1e-14, (name, sector, b, worst)
                assert np.allclose(ref.pi_mass, fast.pi_mass, atol=0,
                                    rtol=1e-14)
        if verbose:
            print(f'  vectorized == reference on {name}: both sectors, '
                  f'b in {{0,1}}, to <1e-14')
    return True


# ---------------------------------------------------------------------- run
def run(b, t_max=T_MAX, sectors=('same', 'mixed'), verbose=True):
    """ Build and propagate the `Stab(b)`-lumped chain for `X^{5,3}`, both
    sectors, and return a per-sector result dict.  Carries the DEVIATION
    `d = m - pi` throughout (`PATTERN.md` item 12). """
    edges = lps_ensemble.edges(P, R)
    n = lps_ensemble.n_qubits(P, R)
    assert (n, len(edges)) == (24, 72), (n, len(edges))

    t0 = time.time()
    aut_gens = autgroup.automorphism_generators(P, R)
    reps, counts, orbit_of, stab = stab_orbits(n, aut_gens, b)
    t_orbits = time.time() - t0
    n_orbits = len(reps)
    if verbose:
        print(f'X^{{{P},{R}}}: n={n}, |E|={len(edges)}')
        print(f'|Stab(b={b})| = {stab.shape[0]}, orbits = {n_orbits} '
              f'({t_orbits:.2f}s)')
    if b == 0:
        assert stab.shape[0] == AUT_ORDER, stab.shape[0]
        assert n_orbits == N_ORBITS_B0, n_orbits

    out = {}
    for sector in sectors:
        if verbose:
            print(f'\n=== sector={sector}, b={b} ===')
        t0 = time.time()
        chain = build_lumped_chain(n, edges, stab, Q, sector, b)
        build_wall = time.time() - t0
        if verbose:
            print(f'chain built in {build_wall:.2f}s, M.nnz={chain.M.nnz}')

        forbidden = _forbidden_orbit_mask(chain, sector, b)
        b_orbit = int(chain.orbit_of[b])
        pi_mass = chain.pi_mass
        d = np.zeros(n_orbits)
        d[b_orbit] = 1.0
        d -= pi_mass

        # `pair_max`'s denominator support.  `pi_mass > 0` is not the right
        # cut: some orbit masses are exponentially small (1.3e-17 measured at
        # n=20), and once such an orbit's own deviation decays into roundoff,
        # dividing by its tiny mass manufactures a `pair_max` that is pure
        # noise.  Floor at the propagation's own absolute roundoff budget --
        # summing `n_orbits` float64 terms whose total is 1 -- and report BOTH
        # the floored and the unfloored curve so the cut is visible, not
        # buried (speed/stability audit, `optimizations.md` item 4).
        pi_floor = n_orbits * np.finfo(float).eps
        sup_all = pi_mass > 0.0
        sup_floor = pi_mass > pi_floor
        if verbose:
            print(f'pair_max support: {int(sup_floor.sum())} of '
                  f'{int(sup_all.sum())} positive-mass orbits survive the '
                  f'pi_mass > {pi_floor:.2e} floor')

        depths, tvd_l, pair_l, pair_all_l, entry_l = [], [], [], [], []
        mass_sum_l, leak_l = [], []
        stop_reason = f'T_MAX={t_max}'
        t0 = time.time()
        t = 0
        while t < t_max:
            t += 1
            d = d @ chain.M
            m_now = d + pi_mass
            tvd = float(np.maximum(d, 0.0).sum())
            ratio = np.zeros(n_orbits)
            ratio[sup_all] = np.abs(d[sup_all] / pi_mass[sup_all])
            pair_all = float(ratio.max()) if sup_all.any() else 0.0
            pair = float(ratio[sup_floor].max()) if sup_floor.any() else 0.0
            depths.append(t)
            tvd_l.append(tvd)
            pair_l.append(pair)
            pair_all_l.append(pair_all)
            entry_l.append(float((d[b_orbit] + pi_mass[b_orbit])
                                 / chain.counts[b_orbit]))
            mass_sum_l.append(float(m_now.sum()))
            leak_l.append(float(np.abs(m_now[forbidden]).sum()))
            if tvd < TVD_FLOOR:
                stop_reason = f'tvd < {TVD_FLOOR:.0e}'
                break
            if len(tvd_l) > 1 and tvd >= tvd_l[-2]:
                # tvd stopped decreasing: this is the float64 accumulation
                # floor, not physical decay.  Stop rather than fit inside it.
                stop_reason = 'tvd stopped decreasing (roundoff floor)'
                break
        prop_wall = time.time() - t0

        max_orth = float(np.abs(np.array(mass_sum_l) - 1.0).max())
        max_leak = float(np.max(leak_l))
        if verbose:
            print(f'propagated to T={t} in {prop_wall:.2f}s '
                  f'({stop_reason}), final tvd={tvd_l[-1]:.6e}')
            print(f'orthogonality max|sum(m)-1| = {max_orth:.3e}')
            print(f'A7 closed-class leak max = {max_leak:.3e}')
        assert max_orth < 1e-9, (sector, max_orth)
        assert max_leak < 1e-9, (sector, max_leak)

        roundoff = np.asarray(tvd_l) < 1e-11

        rate = _local_rate(tvd_l)
        flat_T, flat_rate = _flat_from(depths, rate, FLAT_TOL, exclude=roundoff)
        lam = float(np.exp(-flat_rate)) if flat_rate is not None else None
        n_1m = n * (1.0 - lam) if lam is not None else None

        entry_dev = np.abs(np.array(entry_l) - haar_row(n, Q, sector, b)[b])
        e_rate = _local_rate(entry_dev)
        e_flat_T, e_flat_rate = _flat_from(depths, e_rate, FLAT_TOL,
                                            exclude=roundoff)
        pair_rate = _local_rate(pair_l)
        _, pair_flat_rate = _flat_from(depths, pair_rate, FLAT_TOL,
                                        exclude=roundoff)

        if verbose:
            print(f'tvd local rate flat to {FLAT_TOL:.0e} from T={flat_T}: '
                  f'{flat_rate}')
            print(f'  -> lambda_eff = {lam}, n*(1-lambda_eff) = {n_1m}')
            print(f'entry_at_b deviation rate: flat from T={e_flat_T}, '
                  f'{e_flat_rate}')
            print(f'pair_max rate (floored support): {pair_flat_rate}')

        out[sector] = dict(
            n=n, b=b, sector=sector, n_orbits=n_orbits,
            stab_order=int(stab.shape[0]), M_nnz=int(chain.M.nnz),
            build_wall=build_wall, prop_wall=prop_wall, orbits_wall=t_orbits,
            T_reached=t, stop_reason=stop_reason,
            depths=depths, tvd=tvd_l, pair_max=pair_l,
            pair_max_unfloored=pair_all_l, entry_at_b=entry_l,
            mass_sum=mass_sum_l, mass_leak=leak_l,
            local_rate=rate.tolist(),
            flat_T=flat_T, flat_rate=flat_rate,
            lambda_eff=lam, n_times_one_minus_lambda_eff=n_1m,
            entry_flat_T=e_flat_T, entry_flat_rate=e_flat_rate,
            pair_max_flat_rate=pair_flat_rate,
            pi_support_floor=pi_floor,
            pi_support_kept=int(sup_floor.sum()),
            pi_support_positive=int(sup_all.sum()),
            max_orthogonality_residual=max_orth, max_A7_leak=max_leak,
        )
    return out


def _write_results(results, b):
    os.makedirs(RESULTS_DIR, exist_ok=True)
    written = []
    for sector, res in results.items():
        rec = dict(res)
        rec.update(
            family='graphs/lps', p=P, r=R, q=Q,
            notion='row/tvd,pair_max,entry_at_b',
            route='stab_orbit_lumped',
            aut_order=AUT_ORDER,
            value=res['tvd'][-1], T=res['T_reached'],
            generated_by='families/graphs/lps/lumped.py',
            code_version=CODE_VERSION, status='[V]',
            cost_seconds=round(res['build_wall'] + res['prop_wall'], 3),
            tolerance=(f'stopped on {res["stop_reason"]}; A7 leak and '
                       f'orthogonality both gated < 1e-9; local rate flat '
                       f'to {FLAT_TOL:.0e}'),
        )
        path = os.path.join(RESULTS_DIR, f'lumped_b{b}_{sector}.json')
        with open(path, 'w') as f:
            json.dump(rec, f, indent=1)
        written.append(path)
        print(f'wrote {path}')
    return written


def refit(path, verbose=True, extra=None):
    """ F118: re-derive `flat_rate`/`flat_T`/`lambda_eff`/
    `n_times_one_minus_lambda_eff`/`entry_flat_*`/`pair_max_flat_rate` from
    the raw curves ALREADY stored in the results JSON at `path`, using the
    committed `_flat_from` -- no re-propagation.  Rewrites the JSON in place
    with `code_version = CODE_VERSION`.  `extra`, if given, is a dict of
    additional fields (e.g. F119's `closed_classes`/`unit_eigenvalue_count`)
    merged into the record in the same rewrite -- also compared old-vs-new
    and folded into the returned diff.  Returns a dict of
    {field: (old_value, new_value)} for every field whose value changed
    (more than 1e-12 for numeric fields; any difference for others; empty
    dict if nothing changed).
    """
    with open(path) as f:
        rec = json.load(f)

    depths = rec['depths']
    tvd = np.asarray(rec['tvd'], dtype=float)
    roundoff = tvd < 1e-11

    def _pyint(x):
        return None if x is None else int(x)

    rate = _local_rate(tvd)
    flat_T, flat_rate = _flat_from(depths, rate, FLAT_TOL, exclude=roundoff)
    flat_T = _pyint(flat_T)
    lam = float(np.exp(-flat_rate)) if flat_rate is not None else None
    n = rec['n']
    n_1m = n * (1.0 - lam) if lam is not None else None

    entry_l = np.asarray(rec['entry_at_b'], dtype=float)
    entry_dev = np.abs(entry_l - haar_row(n, rec['q'], rec['sector'],
                                          rec['b'])[rec['b']])
    e_rate = _local_rate(entry_dev)
    e_flat_T, e_flat_rate = _flat_from(depths, e_rate, FLAT_TOL,
                                        exclude=roundoff)
    e_flat_T = _pyint(e_flat_T)

    pair_l = np.asarray(rec['pair_max'], dtype=float)
    pair_rate = _local_rate(pair_l)
    _, pair_flat_rate = _flat_from(depths, pair_rate, FLAT_TOL,
                                    exclude=roundoff)

    new_values = dict(
        flat_T=flat_T, flat_rate=flat_rate, lambda_eff=lam,
        n_times_one_minus_lambda_eff=n_1m,
        entry_flat_T=e_flat_T, entry_flat_rate=e_flat_rate,
        pair_max_flat_rate=pair_flat_rate,
    )
    changed = {}
    for key, new in new_values.items():
        old = rec.get(key)
        if old is None or new is None:
            same = old == new
        else:
            same = abs(float(old) - float(new)) < 1e-12
        if not same:
            changed[key] = (old, new)
        rec[key] = new

    if extra:
        for key, new in extra.items():
            old = rec.get(key)
            if isinstance(old, (int, float)) and isinstance(new, (int, float)) \
                    and old is not None and new is not None:
                same = abs(float(old) - float(new)) < 1e-12
            else:
                same = old == new
            if not same:
                changed[key] = (old, new)
            rec[key] = new

    rec['code_version'] = CODE_VERSION

    with open(path, 'w') as f:
        json.dump(rec, f, indent=1)

    if verbose:
        print(f'refit {path}: code_version -> {CODE_VERSION}')
        if changed:
            for key, (old, new) in changed.items():
                print(f'  CHANGED {key}: {old!r} -> {new!r}')
        else:
            print('  no field changed (matches stored values to 1e-12)')
    return changed


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'refit':
        ap = argparse.ArgumentParser(
            prog='lumped.py refit',
            description=refit.__doc__)
        ap.add_argument('paths', nargs='+',
                         help='results JSON path(s) to refit in place')
        args = ap.parse_args(sys.argv[2:])
        all_changed = {}
        for path in args.paths:
            all_changed[path] = refit(path)
        return all_changed

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--b', type=int, default=0,
                    help='query label (integer, site 0 = MSB); default 0')
    ap.add_argument('--tmax', type=int, default=T_MAX)
    ap.add_argument('--skip-validate', action='store_true')
    args = ap.parse_args()

    t_start = time.time()
    if not args.skip_validate:
        print('route-overlap gate: vectorized assembly vs the python-loop '
              'reference ...')
        validate_against_reference()
        print()

    results = run(args.b, t_max=args.tmax)
    _write_results(results, args.b)
    print(f'\ntotal wall time: {time.time() - t_start:.2f}s')
    return results


if __name__ == '__main__':
    main()
