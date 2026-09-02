#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Orbit-discovery core for a family-agnostic symmetry-lumping tool.

LABELS are bit strings a in {0,1}^n, represented as python/numpy integers
0 .. 2^n - 1.  BIT-ORDERING CONVENTION (matched to `shared/kernels.py`): site
i's value is bit `n-1-i` of the integer (value `2**(n-1-i)`), site 0 is the
MSB.  This is `shared.kernels.apply_layer`'s convention, not a free choice:
`apply_layer`'s docstring says "S has shape (2,)*n + (L,): one column per
label, sites leading, site 0 the leading axis" (kernels.py:695), and a
`(2,)*n` array's axis 0 has C-order stride `2**(n-1)` when flattened to a
length-`2**n` label index -- i.e. axis `i` (= site `i`) is bit `n-1-i` of the
flat label, NOT bit `i`.  (`kernels._hamming`'s use of `np.bitwise_count` on
`np.arange`'s raw bit pattern is convention-agnostic: Hamming weight does not
change under `i -> n-1-i`, so it does not pin down or contradict this either
way.)  Every function below that turns a "site `i`" (from an edge list, a
`gens` permutation, or `build_lumped_chain`'s `edges`) into a label bit uses
`n-1-i`, so that a label integer built here means exactly what
`apply_layer`/`_dense_row`-style code means by "the label read off
`S.reshape(2**n, L)`" -- see F117.

A group G <= S_n of site permutations is given by GENERATORS, each an integer
index array `perm` of length n meaning site i maps to site perm[i] (so
`perm` acts on SITES; `bit_permute` below is the induced action on LABELS).

Composition convention for two site-permutations p, q (as index arrays):
    compose(p, q)[i] = p[q[i]]
i.e. `compose(p, q)` is "apply q, then p" (ordinary function composition of
i -> p[q[i]]).  This is used only internally, to close the generating set
into a group; it is not exposed as part of the label-orbit API.
"""

from dataclasses import dataclass
from itertools import combinations

import numpy as np
import scipy.sparse as sp

from shared.kernels import edge_kernel, haar_row


# --------------------------------------------------------------- dtypes
def _min_uint_dtype(n):
    """ Smallest unsigned numpy dtype that holds every label 0 .. 2^n - 1. """
    if n <= 8:
        return np.uint8
    if n <= 16:
        return np.uint16
    if n <= 32:
        return np.uint32
    if n <= 64:
        return np.uint64
    raise ValueError(f'n={n} needs more than 64 bits per label')


# --------------------------------------------------------------- close_group
def _compose(p, q):
    """ compose(p, q)[i] = p[q[i]]: apply q, then p. """
    return p[q]


def close_group(gens, n):
    """ BFS closure of `gens` (index arrays of length n) under composition.

    Returns an array of shape (|G|, n), dtype int64, one row per group
    element (including the identity), each row appearing exactly once.
    `gens` must be nonempty; each generator must be a permutation of
    range(n).  Handles |G| into the tens of thousands (BFS over a python
    dict keyed by the tuple form of each element; a few generators times
    |G| BFS steps, each an O(n) numpy composition).
    """
    gens = [np.asarray(g, dtype=np.int64) for g in gens]
    if not gens:
        raise ValueError('close_group needs at least one generator')
    for g in gens:
        if g.shape != (n,) or sorted(g.tolist()) != list(range(n)):
            raise ValueError(f'generator {g} is not a permutation of range({n})')

    identity = np.arange(n, dtype=np.int64)
    seen = {tuple(identity.tolist()): identity}
    frontier = [identity]
    while frontier:
        nxt = []
        for e in frontier:
            for g in gens:
                cand = _compose(g, e)
                key = tuple(cand.tolist())
                if key not in seen:
                    seen[key] = cand
                    nxt.append(cand)
        frontier = nxt

    return np.stack(list(seen.values()), axis=0).astype(np.int64)


# ----------------------------------------------------------- reduce_generators
def reduce_generators(elements, n, target_order=None):
    """ A SMALL generating subset of `elements` (each a length-n index array).

    Greedy, and cheap because it skips anything already generated: keep a
    running closure, walk `elements`, and only pay for a fresh `close_group`
    when the candidate lies OUTSIDE the running closure.  Each such payment at
    least doubles the subgroup order (Lagrange: a proper subgroup has index
    >= 2), so the number of closures is at most `log2(|G|)` -- ten or so for
    the group orders this project reaches, not `len(elements)`.

    Why this exists: `canonical_labels`'s relaxation strategy costs one gather
    over 2^n labels per generator per sweep.  `stab_orbits` hands it the FULL
    element list of `Stab_G(b)` (that is what `stabilizer` returns, by design),
    so at `|Stab| = 1152` and `n = 24` the difference between relaxing against
    1152 "generators" and against the 3 that actually generate them is the
    difference between an hour and a few seconds.

    Returns a list of index arrays whose closure equals `close_group(elements,
    n)`; raises if it cannot reach `target_order` (default: the closure of all
    of `elements`), so a silent under-generation is impossible.
    """
    elements = [np.asarray(g, dtype=np.int64) for g in elements]
    if not elements:
        raise ValueError('reduce_generators needs at least one element')
    if target_order is None:
        target_order = int(close_group(elements, n).shape[0])

    identity = tuple(range(n))
    chosen = []
    reached = {identity}
    for g in elements:
        key = tuple(int(x) for x in g)
        if key in reached:
            continue
        chosen.append(g)
        reached = {tuple(int(x) for x in row)
                   for row in close_group(chosen, n)}
        if len(reached) == target_order:
            return chosen
    raise AssertionError(
        f'reduce_generators: closure of the chosen {len(chosen)} element(s) '
        f'has order {len(reached)}, short of the requested {target_order} -- '
        f'`elements` does not generate a group of that order')


# --------------------------------------------------------------- bit_permute
def bit_permute(labels, perm, n):
    """ Induced action on labels of the site-permutation `perm`.

    Site i's bit (value 2**(n-1-i), MSB = site 0 -- see module docstring,
    matched to `apply_layer`) moves to site perm[i]. Vectorized over `labels`
    (any integer array-like) with n numpy shift/mask/or ops over the WHOLE
    array -- no python loop over individual labels. Output dtype is the
    smallest unsigned dtype that holds n bits, unless `labels` already
    carries a wide-enough unsigned dtype, which is preserved.
    """
    labels = np.asarray(labels)
    perm = np.asarray(perm)
    if labels.dtype.kind == 'u' and np.iinfo(labels.dtype).bits >= n:
        dtype = labels.dtype
    else:
        dtype = _min_uint_dtype(n)
    labels = labels.astype(dtype, copy=False)
    scalar = np.dtype(dtype).type
    out = np.zeros_like(labels)
    one = scalar(1)
    for i in range(n):
        bit = (labels >> scalar(n - 1 - i)) & one
        out |= bit << scalar(n - 1 - int(perm[i]))
    return out


# ----------------------------------------------------------- canonical_labels
def canonical_labels(n, gens, strategy='auto'):
    """ Canonical rep (= orbit min) of every label 0 .. 2^n - 1 under G=<gens>.

    Returns (canon, reps, counts, orbit_of):
      canon     -- shape (2^n,), dtype _min_uint_dtype(n): canon[a] = min of
                   a's G-orbit.
      reps      -- shape (n_orbits,): the distinct canonical values, sorted
                   ascending (this is `np.unique`'s reps output).
      counts    -- shape (n_orbits,): orbit masses |orbit(reps[k])|.
      orbit_of  -- shape (2^n,), dtype int64: index into reps/counts for
                   every label (the `np.unique` inverse index).

    TWO STRATEGIES, same fixed point, very different costs.  `strategy` is
    'auto' (the default), 'sweep' or 'relax'.

    'sweep' -- close `gens` into the full group G and take the elementwise min
    of `canon` against `bit_permute(arange(2^n), g, n)` for every g in G.  One
    pass, no convergence check, but the cost is |G| times an O(n * 2^n) bit
    shuffle: measured at ~3.0 s per group element at n=24 (`families/graphs/
    lps/optimizations.md`), so |G| = 1152 would be about an hour.

    'relax' -- the alternative this docstring used to only describe: precompute
    the label action `a -> g.a` for a SMALL generating set (via
    `reduce_generators`, so it does not matter whether the caller passed
    generators or a full element list -- `stab_orbits` passes the latter), then
    repeat `canon = min(canon, canon[g.a])` over those generators until nothing
    changes.  Correct because min-relaxation on the orbit digraph (edges
    a -> g.a, strongly connected on each orbit since G is a finite group and
    `gens` generates it) converges to the orbit min, and monotone so the fixed
    point is unique.  Cost is (sweeps x |reduced gens|) gathers over 2^n rather
    than |G| bit shuffles: at n=24, |G|=1152 that is 3 generators x a handful
    of sweeps, i.e. seconds.  Each precomputed action array is 2^n entries, so
    the memory is (|reduced gens| + 2) x 2^n x dtype bytes.

    'auto' picks 'relax' once the closed group is bigger than `2 * n` elements
    (the crossover where |G| bit shuffles start to cost more than the fixed
    point iteration), and 'sweep' below that, where the sweep's lack of a
    convergence check makes it the simpler thing to be right about.  The two
    are pinned against each other in `tests/test_orbits.py`.

    MEMORY as a function of n: `canon` and `orbit_of` are each 2^n elements;
    canon at _min_uint_dtype(n) bytes/element (1 byte at n<=8, 8 bytes at
    32<n<=64), orbit_of at 8 bytes/element (int64, since a `np.unique`
    inverse index must be able to count up to 2^n labels). At n=20 that is
    ~1 MB for canon (uint32) + 8 MB for orbit_of; reps/counts are at most
    2^n elements too but in practice orbit-count-many, i.e. tiny.
    """
    if strategy not in ('auto', 'sweep', 'relax'):
        raise ValueError(f'unknown strategy {strategy!r}')

    N = 1 << n
    dtype = _min_uint_dtype(n)
    idx = np.arange(N, dtype=dtype)
    canon = idx.copy()

    group = close_group(gens, n)
    if strategy == 'auto':
        strategy = 'relax' if group.shape[0] > 2 * n else 'sweep'

    if strategy == 'sweep':
        for g in group:
            cand = bit_permute(idx, g, n)
            np.minimum(canon, cand, out=canon)
    else:
        small = reduce_generators(group, n, target_order=group.shape[0])
        actions = [bit_permute(idx, g, n) for g in small]
        while True:
            changed = False
            for act in actions:
                cand = canon[act]
                np.minimum(cand, canon, out=cand)
                if not np.array_equal(cand, canon):
                    canon = cand
                    changed = True
            if not changed:
                break

    reps, orbit_of, counts = np.unique(canon, return_inverse=True,
                                        return_counts=True)
    orbit_of = orbit_of.astype(np.int64, copy=False)
    return canon, reps, counts, orbit_of


# ------------------------------------------------------------- stabilizer
def stabilizer(gens, n, label):
    """ Stab_G(label): elements g of G=<gens> with bit_permute(label,g,n)==label.

    Returns an array of shape (|Stab|, n), dtype int64: the full list of
    stabilizing group elements (not just a generating set for the
    stabilizer -- fine per spec, and simplest to consume in tests).
    """
    group = close_group(gens, n)
    label_arr = np.array([label], dtype=_min_uint_dtype(n))
    keep = []
    for g in group:
        if int(bit_permute(label_arr, g, n)[0]) == label:
            keep.append(g)
    if not keep:
        # identity is always in the stabilizer of every label
        keep = [np.arange(n, dtype=np.int64)]
    return np.stack(keep, axis=0).astype(np.int64)


# ------------------------------------------------------------- canonical_edges
def canonical_edges(edges, gens):
    """ Orbits of an edge list under G=<gens>, acting on edges via sites.

    `edges` is an iterable of (i, j) site pairs (unordered; i != j). `gens`
    are the generators of G; n is inferred as `len(gens[0])`.

    An edge (i, j) maps under g to the unordered pair (g[i], g[j]); its
    canonical rep is the min, over g in G, of that pair (compared as a
    2-tuple after sorting each candidate, so canonical reps sort
    consistently and reproducibly).

    Returns (edge_orbit_reps, edge_orbit_weights):
      edge_orbit_reps    -- list of the distinct canonical (i, j) pairs
                             (i < j), one per orbit, in the order first
                             encountered while scanning `edges`.
      edge_orbit_weights -- parallel list, |E_k| / |E| for each orbit.
    """
    edges = [tuple(sorted((int(i), int(j)))) for i, j in edges]
    if not edges:
        return [], []
    n = len(gens[0])
    group = close_group(gens, n)

    def canon_edge(e):
        i, j = e
        best = None
        for g in group:
            gi, gj = int(g[i]), int(g[j])
            cand = (gi, gj) if gi < gj else (gj, gi)
            if best is None or cand < best:
                best = cand
        return best

    canon_cache = {}
    order = []
    orbit_count = {}
    for e in edges:
        if e not in canon_cache:
            canon_cache[e] = canon_edge(e)
        c = canon_cache[e]
        if c not in orbit_count:
            orbit_count[c] = 0
            order.append(c)
        orbit_count[c] += 1

    total = len(edges)
    reps = order
    weights = [orbit_count[c] / total for c in order]
    return reps, weights


# --------------------------------------------------------------- stab_orbits
def stab_orbits(n, gens, b):
    """ Stab_G(b) (G = <gens>) and its label orbits, for the inner-lumping
    route of `theory/convergence_reductions.tex` lem:equivariance item 3.

    Returns (reps, counts, orbit_of, stab):
      reps, counts, orbit_of -- exactly `canonical_labels`'s outputs, but for
                                 the SUBGROUP Stab_G(b) rather than G itself.
      stab                   -- the full list of Stab_G(b) elements (shape
                                 (|Stab|, n)), as returned by `stabilizer`; this
                                 is what `build_lumped_chain` wants as its
                                 `group_elements` argument.

    `b` itself is always a singleton orbit here (every element of Stab_G(b)
    fixes it by definition) -- lem:equivariance item 3's closing remark, and
    the fact `build_lumped_chain`/`lumped_row_curve` rely on to seed the
    initial mass vector as a single delta at that orbit.
    """
    stab = stabilizer(gens, n, b)
    canon, reps, counts, orbit_of = canonical_labels(n, list(stab))
    return reps, counts, orbit_of, stab


# ----------------------------------------------------------- build_lumped_chain
@dataclass
class LumpedChain:
    """ The lumped label chain of lem:equivariance item 3, for one query label
    `b` and its stabilizer orbits, carrying MASSES (`PATTERN.md` item 10) --
    never per-representative values -- in every field below.

    n, q, sector, b  -- what this chain is for; `edges`/`n_edges` record the
                         edge-averaged layer's edge list, so a `LumpedChain`
                         is fully self-describing.
    reps             -- (n_orbits,): canonical rep label of each Stab_G(b)
                         orbit (== `stab_orbits`'s `reps`).
    counts           -- (n_orbits,): orbit masses |o|.
    orbit_of         -- (2^n,): orbit index of every label 0 .. 2^n - 1.
    M                -- (n_orbits, n_orbits) scipy.sparse.csr_matrix: the
                         lumped one-layer transfer, ROW-carrying, so a mass row
                         vector `m` propagates as `m' = m @ M` (matches
                         `shared.kernels.apply_layer`'s row convention).
    pi_mass          -- (n_orbits,): reference orbit masses `|o| * pi(rep_o)`,
                         `pi = shared.kernels.haar_row(n, q, sector, b)` (so
                         the same-sign parity split and the mixed sector's
                         all-ones absorbing exception are both handled by
                         reusing that closed form rather than re-deriving it).
    """
    n: int
    q: int
    sector: str
    b: int
    edges: list
    reps: np.ndarray
    counts: np.ndarray
    orbit_of: np.ndarray
    M: 'sp.csr_matrix'
    pi_mass: np.ndarray


def build_lumped_chain(n, edges, group_elements, q, sector, b, chunk=None):
    """ Build the lumped one-layer transfer chain M[o, o'] for the query label
    `b`, over the Stab_G(b)-orbits given by `group_elements` (Stab_G(b)'s full
    element list, e.g. `stab_orbits(...)[3]` or `stabilizer(...)`).

    `M[o, o'] = sum_{a' in o'} K(rep_o, a')`, K the label kernel of the
    edge-averaged layer, `K = (1/|E|) sum_e k_e` with `k_e` the 4x4 single-edge
    kernel of `shared.kernels.edge_kernel` (see that module: rows/cols indexed
    `2*b_i + b_j` for edge `(i, j)`). By equivariance (lem:equivariance item 1)
    `sum_{a in o} K(a, a') = (|o|/|o'|) M[o, o']` for every `a' in o'`, so mass
    coordinates `m_o = |o| v_o` (v = per-label row value, constant on Stab_G(b)
    orbits) propagate EXACTLY as `m' = m @ M` -- no representative anywhere in
    the recursion (`PATTERN.md` item 10). `b` is required only to build the
    matching reference `pi_mass` (`shared.kernels.haar_row` needs it for the
    same-sign parity split and the mixed sector's absorbing exception).

    Vectorized: the `for rep: for edge: for col in range(4)` python triple loop
    of `_build_lumped_chain_reference` becomes numpy ops batched over a CHUNK of
    representatives at a time, one of the four kernel columns at a time (so four
    passes per chunk, not `n_orbits * |E|` python iterations).  Measured 11-20x
    faster than the reference at n=16..20, and it removes the reference's
    python-list triplet accumulation, which is the larger problem at scale (~90
    bytes per nonzero, i.e. ~20 GB at 2e8 nonzeros, against ~12 bytes here).

    `chunk` is the number of orbit representatives held in flight; the batched
    intermediates are `(chunk, |E|)` int64 arrays, so the default targets about
    64 MiB apiece and the peak does not grow with `n_orbits`.  Pass an explicit
    `chunk` only to trade memory for a few percent of speed.

    Results agree with `_build_lumped_chain_reference` to ~1 ULP rather than
    bit-for-bit: both sum the same float terms per (rep, edge, col) triple, but
    `coo_matrix.sum_duplicates` accumulates them batched-by-column here and
    looped-by-representative there.  `tests/test_orbits.py` pins the agreement
    at 1e-14, and both routes are separately pinned against the dense (no
    lumping) propagation on cycle, path, hypercube and two asymmetric fixtures.

    BIT CONVENTION (F117): site `i` of an edge is bit `n-1-i` of the label
    integer, matching `bit_permute` and `shared.kernels.apply_layer`.  Getting
    this backwards is silent -- it produces a well-formed chain for the WRONG
    graph -- and it survives on any fixture whose site relabelling `i -> n-1-i`
    is itself an automorphism, which is why the asymmetric fixtures exist.
    """
    edges = [(int(i), int(j)) for i, j in edges]
    n_edges = len(edges)
    if n_edges == 0:
        raise ValueError('build_lumped_chain needs at least one edge')

    canon, reps, counts, orbit_of = canonical_labels(n, list(group_elements))
    n_orbits = len(reps)
    reps_i64 = reps.astype(np.int64)
    k = edge_kernel(q, sector)

    # site i -> bit n-1-i (F117); see the docstring's BIT CONVENTION note
    pos_i = np.array([n - 1 - e[0] for e in edges], dtype=np.int64)
    pos_j = np.array([n - 1 - e[1] for e in edges], dtype=np.int64)
    clear = ~((np.int64(1) << pos_i) | (np.int64(1) << pos_j))

    if chunk is None:
        chunk = max(1, (64 * 1024 * 1024) // (8 * n_edges))

    rows_parts, cols_parts, vals_parts = [], [], []
    for lo in range(0, n_orbits, chunk):
        hi = min(lo + chunk, n_orbits)
        rep_col = reps_i64[lo:hi, None]                    # (chunk, 1)
        bi = (rep_col >> pos_i[None, :]) & 1               # (chunk, E)
        bj = (rep_col >> pos_j[None, :]) & 1
        row = ((bi << 1) | bj).astype(np.int8)             # 0..3
        base = rep_col & clear[None, :]
        del bi, bj
        for col in range(4):
            ai = (col >> 1) & 1
            aj = col & 1
            w = k[row, col]                                # (chunk, E)
            nz_r, nz_c = np.nonzero(w != 0.0)
            if nz_r.size == 0:
                continue
            a = (base[nz_r, nz_c]
                 | (np.int64(ai) << pos_i[nz_c])
                 | (np.int64(aj) << pos_j[nz_c]))
            rows_parts.append((nz_r + lo).astype(np.int64))
            cols_parts.append(orbit_of[a])
            vals_parts.append(w[nz_r, nz_c] / n_edges)

    if not rows_parts:
        raise AssertionError('build_lumped_chain assembled an empty matrix')
    M = sp.coo_matrix((np.concatenate(vals_parts),
                       (np.concatenate(rows_parts),
                        np.concatenate(cols_parts))),
                      shape=(n_orbits, n_orbits)).tocsr()
    M.sum_duplicates()

    pi_row = haar_row(n, q, sector, int(b))
    pi_mass = counts.astype(float) * pi_row[reps_i64]

    return LumpedChain(n=n, q=q, sector=sector, b=int(b), edges=edges,
                        reps=reps, counts=counts, orbit_of=orbit_of, M=M,
                        pi_mass=pi_mass)


def _build_lumped_chain_reference(n, edges, group_elements, q, sector, b):
    """ REFERENCE implementation of `build_lumped_chain`: the same matrix,
    assembled by an explicit python loop over every orbit representative and
    every edge.  Kept because it is the version that is obviously correct by
    inspection, and `tests/test_orbits.py` pins the fast path against it; it
    is too slow to use at n=24 (measured 5.0-5.5 us per (rep, edge), so
    350k orbits x 72 edges is ~2 minutes and 8M orbits is ~48 minutes,
    `families/graphs/lps/optimizations.md`), and it builds its triplets in
    python lists, which cost ~90-100 bytes per nonzero before scipy sees
    them.

    Build the lumped one-layer transfer chain M[o, o'] for the query label
    `b`, over the Stab_G(b)-orbits given by `group_elements` (Stab_G(b)'s full
    element list, e.g. `stab_orbits(...)[3]` or `stabilizer(...)`).

    `M[o, o'] = sum_{a' in o'} K(rep_o, a')`, K the label kernel of the
    edge-averaged layer, `K = (1/|E|) sum_e k_e` with `k_e` the 4x4 single-edge
    kernel of `shared.kernels.edge_kernel` (see that module: rows/cols indexed
    `2*b_i + b_j` for edge `(i, j)`). By equivariance (lem:equivariance item 1)
    `sum_{a in o} K(a, a') = (|o|/|o'|) M[o, o']` for every `a' in o'`, so mass
    coordinates `m_o = |o| v_o` (v = per-label row value, constant on Stab_G(b)
    orbits) propagate EXACTLY as `m' = m @ M` -- no representative anywhere in
    the recursion (`PATTERN.md` item 10). `b` is required only to build the
    matching reference `pi_mass` (`shared.kernels.haar_row` needs it for the
    same-sign parity split and the mixed sector's absorbing exception).

    Correctness over speed: built by iterating every rep and every edge (no
    edge-orbit grouping), `O(n_orbits * |E|)` sparse-entry insertions.
    """
    edges = [(int(i), int(j)) for i, j in edges]
    n_edges = len(edges)
    if n_edges == 0:
        raise ValueError('build_lumped_chain needs at least one edge')

    canon, reps, counts, orbit_of = canonical_labels(n, list(group_elements))
    n_orbits = len(reps)
    reps_int = reps.astype(np.int64)
    k = edge_kernel(q, sector)

    rows_idx, cols_idx, vals = [], [], []
    for oi in range(n_orbits):
        rep = int(reps_int[oi])
        for (i, j) in edges:
            # site i's bit is at position n-1-i, matching apply_layer's
            # "site 0 = MSB" convention -- see module docstring / F117.
            pi, pj = n - 1 - i, n - 1 - j
            bi = (rep >> pi) & 1
            bj = (rep >> pj) & 1
            row = (bi << 1) | bj
            base = rep & ~(1 << pi) & ~(1 << pj)
            for col in range(4):
                w = float(k[row, col])
                if w == 0.0:
                    continue
                ai = (col >> 1) & 1
                aj = col & 1
                a = base | (ai << pi) | (aj << pj)
                oj = int(orbit_of[a])
                rows_idx.append(oi)
                cols_idx.append(oj)
                vals.append(w / n_edges)

    M = sp.coo_matrix((vals, (rows_idx, cols_idx)),
                       shape=(n_orbits, n_orbits)).tocsr()
    M.sum_duplicates()

    pi_row = haar_row(n, q, sector, int(b))
    pi_mass = counts.astype(float) * pi_row[reps_int]

    return LumpedChain(n=n, q=q, sector=sector, b=int(b), edges=edges,
                        reps=reps, counts=counts, orbit_of=orbit_of, M=M,
                        pi_mass=pi_mass)


# ------------------------------------------------------------ lumped_row_curve
def lumped_row_curve(chain, b, depths, q, sector):
    """ Propagate the lumped DEVIATION `d = m - pi_mass` (`PATTERN.md` item 12:
    carry the deviation, not the state) from `R_b = delta_b` through `chain.M`,
    and read off `tvd`, `pair_max` and the diagonal entry at `b` at each
    requested depth.

    `depths` is any iterable of positive ints (need not be sorted or
    contiguous); the chain is advanced one step at a time up to
    `max(depths)` and a snapshot is recorded whenever the running depth is
    requested.

    Returns a dict:
      depths       -- sorted list of the requested depths actually reached.
      tvd          -- list, `sum_o max(d_o, 0)` (`PATTERN.md` eq:lumpedtvd
                       carried in masses, matches `shared.notions`' positive-
                       part-sum `tvd` exactly since `d` is already `m - pi`).
      pair_max     -- list, `max_o |d_o / pi_mass_o|` over orbits with
                       `pi_mass_o > 0` (matches `shared.notions.pair_functional`
                       restricted to the support of the reference).
      entry_at_b   -- list, the per-label value of the row AT `b` itself,
                       `d_o/|o| + pi(rep_o)` for `o` = `b`'s own (singleton)
                       orbit -- lem:equivariance item 3's "needs no correction"
                       diagonal readout.
      entry_at     -- callable `entry_at(a0, k=-1)`: the per-label row value at
                       any label `a0`, read off depth `depths[k]`'s deviation
                       (default the last one recorded).
      deviation    -- the full lumped deviation vector `d` at the last
                       requested depth (length `n_orbits`).
    """
    if chain.b != int(b) or chain.q != q or chain.sector != sector:
        raise ValueError(
            f'chain was built for (b={chain.b}, q={chain.q}, '
            f'sector={chain.sector!r}) but asked for (b={b}, q={q}, '
            f'sector={sector!r})')

    depths = sorted(set(int(t) for t in depths))
    if not depths or depths[0] < 1:
        raise ValueError('depths must be a nonempty iterable of positive ints')
    max_depth = depths[-1]
    wanted = set(depths)

    n_orbits = chain.reps.shape[0]
    m = np.zeros(n_orbits)
    b_orbit = int(chain.orbit_of[int(b)])
    m[b_orbit] = 1.0                       # delta_b: mass 1 on its own orbit
    pi_mass = chain.pi_mass

    out_depths, tvd_list, pair_list, entry_list = [], [], [], []
    deviations = {}
    d = m - pi_mass
    for t in range(1, max_depth + 1):
        d = d @ chain.M
        if t in wanted:
            tvd = float(np.maximum(d, 0.0).sum())
            support = pi_mass > 0.0
            ratio = np.zeros(n_orbits)
            ratio[support] = np.abs(d[support] / pi_mass[support])
            pair_max = float(ratio.max()) if support.any() else 0.0
            entry_b = float(d[b_orbit] / chain.counts[b_orbit]
                            + pi_mass[b_orbit] / chain.counts[b_orbit])
            out_depths.append(t)
            tvd_list.append(tvd)
            pair_list.append(pair_max)
            entry_list.append(entry_b)
            deviations[t] = d.copy()

    last = out_depths[-1]

    def entry_at(a0, k=-1):
        depth = out_depths[k]
        dd = deviations[depth]
        o = int(chain.orbit_of[int(a0)])
        return float(dd[o] / chain.counts[o]
                      + chain.pi_mass[o] / chain.counts[o])

    return dict(depths=out_depths, tvd=tvd_list, pair_max=pair_list,
                entry_at_b=entry_list, entry_at=entry_at,
                deviation=deviations[last])
