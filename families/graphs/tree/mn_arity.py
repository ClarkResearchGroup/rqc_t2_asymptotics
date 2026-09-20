#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
m_n / theta / Qhat / A1 on d-ary trees at general branching arity d and
general local dimension q -- extends `mn_exact.py`'s two routes (A: exact
full enumeration; B: Stab(v)-lumped Arnoldi/Lanczos) along two new axes:

  (1) arity sweep: complete d-ary trees at q=2 fixed (d=1 path control,
      d=2 binary [already in mn_exact_tight.md], d=3 ternary, d=4 quaternary).
  (2) q sweep: complete binary trees (d=2) at q=2,3,4,8.

READS ONLY from mn_exact.py, spectral.py, shape_lumped.py, dual_qsd.py (no
edits). `shape_lumped.build_tree`/`build` already take `d` and `q` as plain
parameters -- NOT hard-wired to the binary q=2 tree -- so the orbit-lumping
machinery (Route B) needs no reimplementation, only re-parameterized driver
code (this file). `dual_qsd.py`'s Route A (`compute_qsd`/`compute_f1_direct`)
*is* generic in the edge list (so arity sweeps reuse it unmodified) but
hard-codes `Q_LOCALDIM=2` internally, so the q-sweep's brute-force route is a
local re-derivation using the same reusable pieces (`dual_qsd.dual_kernel`,
`dual_qsd.build_layer_operator`, both already parameterized by q via the
kernel argument) with general q substituted in by hand.

Formulas (mn_exact.py's, generalized to q -- ONE correction found along the
way: mn_exact.py writes `phi0 = 1/(2^n+1)`, which reads at its fixed q=2 as
"label-count base" and "local-dimension base" coinciding; cross-checked here
against the independent QSD-flux phi0 (`compute_qsd_q`), the general form is
`phi0 = 1/(q^n+1)` -- the two formulas agree only at q=2. See
mn_arity_tight.md):
    phi0 = 1/(q^n+1)
    N = -phi0 / f1(b=0)
    m_n = ((N^2+phi0^2)*(q^{2n}-1) + 1) / q^n
    theta = N * E_pi|f1| / (2*phi0)
    Qhat(v) = phi0 + N*f1(b_v),  A1(v) = f1(b_v) * E_pi|f1|

Results -> results/mn_arity/*.json (gitignored).
"""

import os
import sys
import json
import time
import math
import argparse

import numpy as np
import scipy.linalg as sla
import scipy.sparse as spp
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree.dual_qsd import (                                  # noqa: E402
    compute_qsd, compute_f1_direct, dual_kernel, build_layer_operator,
)
from families.graphs.tree.qsd_markov import q_full_array, m_n_exact          # noqa: E402
from families.graphs.tree.shape_lumped import (                              # noqa: E402
    build_tree, build, alloc_buffers, pi_mass, index_of,
)
from families.graphs.tree.spectral import make_matvec                        # noqa: E402
from families.graphs.tree.mn_exact import (                                  # noqa: E402
    bounded_arnoldi, top_nontrivial_mode, _lanczos_iter, _ritz_top,
)
from shared.kernels import edge_kernel, stationary                           # noqa: E402

RESULTS_DIR = os.path.join(_HERE, 'results', 'mn_arity')
os.makedirs(RESULTS_DIR, exist_ok=True)


def write_json(name, obj):
    path = os.path.join(RESULTS_DIR, name)
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1, default=float)
    print(f'  wrote {path}', flush=True)


# ------------------------------------------------------------- tree helpers
def root_leaf_vertices(n, d):
    """ Depths from `build_tree`'s own parent array (generalizes
    `mn_exact.root_leaf_vertices`, which hard-codes `site_roles(n, 2)`). """
    _, _, parent = build_tree(n, d)
    depth = [0] * n
    for v in range(1, n):
        depth[v] = depth[parent[v]] + 1
    root = 0
    maxd = max(depth)
    leaf = min(v for v in range(n) if depth[v] == maxd)
    return root, leaf


def mn_formulas(n, q, f1_at_0, f1_at_bv, Epi_abs_f1):
    """ phi0 = 1/(q^n+1): mn_exact.py writes this `1/(2^n+1)` at its fixed
    q=2, which reads as base-2 label-COUNT and base-q LOCAL DIMENSION
    coinciding by accident; verified against the independent QSD-flux
    definition of phi0 (`compute_qsd_q`) that the general form is `q^n`, not
    `2^n` -- they differ starting at q=3 (see mn_arity_tight.md). """
    phi0 = 1.0 / (q ** n + 1)
    N = -phi0 / f1_at_0
    m_n = ((N ** 2 + phi0 ** 2) * (q ** (2 * n) - 1) + 1) / q ** n
    theta = N * Epi_abs_f1 / (2 * phi0)
    Qhat_v = phi0 + N * f1_at_bv
    A1_v = f1_at_bv * Epi_abs_f1
    return dict(phi0=phi0, N=N, m_n=m_n, theta=theta, Qhat_v=Qhat_v, A1_v=A1_v)


# =========================================== generalized d-ary shape lumping
# `shape_lumped.py`'s `shape_sizes`/`shapes_for`/`canon` (and hence
# `internal_op`, which calls `canon` internally) are hard-wired to
# `len(children) <= 2` -- confirmed empirically: `build(n=13, d=3, ...)`
# silently drops the 3rd child and reproduces the BINARY tree's shape count
# (1806 at h=3) instead of ternary's. Everything ELSE in the Route B pipeline
# (`plan`'s spine/hanging-subtree split, `build`'s per-factor `ops1`/`couples`
# assembly, `apply_layer`, `pi_mass`, `alloc_buffers`) is already generic in
# the number of tensor factors and does not special-case child count -- so
# only the child-count combinatorics need reimplementing, not the tensor
# machinery. This section is a from-scratch (not edited-in-place) replacement
# for exactly those three functions, generalized to any number of ISOMORPHIC
# children (true of every internal node of a COMPLETE d-ary tree, which is
# all this task needs -- a node with children split across >1 isomorphism
# class raises `NotImplementedError` below rather than silently mishandling
# it, the same failure mode the original code should have had).
#
# Combinatorics: for `k` isomorphic children each with shape space size `Pc`,
# `Aut` permutes the `k` children freely, so the subtree's shape space
# (modulo the root's own bit) is the set of MULTISETS of size `k` drawn from
# `range(Pc)` -- `C(Pc+k-1, k)` of them (`shape_lumped`'s pairwise `k=2` case,
# `a*(a+1)//2`, is the `k=2` special case of this). For a multiset with
# distinct values `v_1..v_j` at multiplicities `r_1..r_j` (`sum r_i = k`):
#     mult(multiset)  = k!/(r_1!...r_j!) * prod_i mult(v_i)^{r_i}
#     ones(multiset)  = sum_i r_i * ones(v_i)
#     rep(multiset)   = OR of one rep(v_i) per occurrence, from each of the
#                       k children's OWN rep array (each child's shape space
#                       has the same size/mult/ones as every other isomorphic
#                       child by construction, so the same value-index means
#                       the same combinatorial orbit in each -- only `rep`
#                       differs, since it carries actual vertex ids).
# `canon`'s job at such a node -- given the k children's own canon codes,
# find the multiset's rank among the `C(Pc+k-1,k)` enumerated at build time
# -- is done by SORTING the k codes and looking them up by a packed base-`Pc`
# key against the (monotonically increasing, since
# `itertools.combinations_with_replacement` enumerates in lexicographic
# order on the sorted tuple, which coincides with numeric packed-key order)
# key array via `np.searchsorted`, fully vectorized (no per-element rank
# formula needed).
import itertools                                                              # noqa: E402
from collections import Counter                                              # noqa: E402
from families.graphs.tree.shape_lumped import (                              # noqa: E402
    Shape, Factorisation, subtree_vertices, iso_class, query_mask_of,
    DENSE_MAX, SHAPE_CAP,
)


def shape_sizes_gen(children, iso, n):
    sz = [0] * n
    for u in range(n - 1, -1, -1):
        ch = children[u]
        if not ch:
            sz[u] = 2
            continue
        classes = set(iso[c] for c in ch)
        if len(classes) != 1:
            raise NotImplementedError(
                f'vertex {u} has children split across iso classes {classes}; '
                f'shape_sizes_gen only covers COMPLETE d-ary trees (a single '
                f'isomorphism class per node)')
        k = len(ch)
        Pc = sz[ch[0]]
        sz[u] = 2 * math.comb(Pc + k - 1, k)
    return sz


def plan_gen(n, d, marked, cap=SHAPE_CAP):
    """ Same recipe as `shape_lumped.plan`, using `shape_sizes_gen`; the
    MERGE_SIZE small-factor folding optimization is dropped (perf-only, not
    needed at the sizes this task reaches). """
    edges, children, parent = build_tree(n, d)
    iso = iso_class(children, n)
    sz = shape_sizes_gen(children, iso, n)

    spine, w = [], marked
    while w != -1:
        spine.append(w); w = parent[w]
    spine.reverse()

    expanded = list(spine[:-1])
    sp_set = set(spine)
    roots = [c for v in expanded for c in children[v] if c not in sp_set]
    roots.append(marked)
    changed = True
    while changed:
        changed = False
        for r in list(roots):
            if sz[r] > cap and children[r]:
                roots.remove(r); expanded.append(r); roots.extend(children[r])
                changed = True
    expanded.sort()
    roots.sort(key=lambda r: sz[r])
    return edges, children, parent, iso, expanded, roots, sz


def _group_combos(members, shapes):
    """ For `k = len(members)` isomorphic children, the `C(Pc+k-1,k)`
    multisets (in `itertools.combinations_with_replacement` order) as
    parallel (mult, ones, rep) arrays, plus the packed-key array `canon_gen`
    ranks against. """
    k = len(members)
    Pc = shapes[members[0]].size
    combos = list(itertools.combinations_with_replacement(range(Pc), k))
    P = len(combos)
    mult = np.empty(P, dtype=np.int64)
    ones = np.empty(P, dtype=np.int64)
    rep = np.empty(P, dtype=np.int64)
    keys = np.empty(P, dtype=np.int64)
    powers = [Pc ** (k - 1 - i) for i in range(k)]
    for ci, combo in enumerate(combos):
        cnt = Counter(combo)
        mcoef = math.factorial(k)
        for r_ in cnt.values():
            mcoef //= math.factorial(r_)
        mm, oo, rr, key = mcoef, 0, 0, 0
        for slot, val in enumerate(combo):
            Sm = shapes[members[slot]]
            mm *= int(Sm.mult[val])
            oo += int(Sm.ones[val])
            rr |= int(Sm.rep[val])
            key += val * powers[slot]
        mult[ci], ones[ci], rep[ci], keys[ci] = mm, oo, rr, key
    assert np.all(np.diff(keys) > 0), 'packed keys must be strictly increasing'
    return mult, ones, rep, keys, Pc


def shapes_for_gen(children, iso, roots):
    """ Same recipe as `shape_lumped.shapes_for`, generalized to any number
    of (isomorphic) children per node via `_group_combos`. Returns
    `(shapes, meta)`; `meta[u]` carries what `canon_gen` needs to re-derive a
    multiset's rank (`members`, `Pc`, `k`, `keys_sorted`). """
    need = set()
    for r in roots:
        need.update(subtree_vertices(children, r))
    shapes, meta = {}, {}
    for u in sorted(need, reverse=True):
        ch = children[u]
        ub = np.int64(1) << u
        if not ch:
            shapes[u] = Shape(u, 1, 2, 1, np.array([1, 1], np.int64),
                              np.array([0, 1], np.int64),
                              np.array([0, ub], np.int64))
            continue
        classes = set(iso[c] for c in ch)
        if len(classes) != 1:
            raise NotImplementedError(
                f'vertex {u}: mixed iso classes {classes} (shapes_for_gen '
                f'covers complete d-ary trees only)')
        members = ch
        k = len(members)
        mult, ones, rep, keys, Pc = _group_combos(members, shapes)
        P = len(mult)
        nv = k * shapes[members[0]].nv + 1
        shapes[u] = Shape(u, nv, 2 * P, P,
                          np.concatenate([mult, mult]),
                          np.concatenate([ones, ones + 1]),
                          np.concatenate([rep, rep | ub]))
        meta[u] = dict(members=members, Pc=Pc, k=k, keys_sorted=keys)
    return shapes, meta


def canon_gen(masks, root, children, iso, shapes, meta):
    """ Same recipe as `shape_lumped.canon`, generalized via `meta`. """
    code = {}
    for w in subtree_vertices(children, root):
        bit = ((masks >> w) & 1).astype(np.int64)
        ch = children[w]
        if not ch:
            code[w] = bit
            continue
        m = meta[w]
        members, Pc, k = m['members'], m['Pc'], m['k']
        sub = np.stack([code.pop(c) for c in members], axis=-1)
        sub.sort(axis=-1)
        powers = Pc ** np.arange(k - 1, -1, -1)
        packed = (sub * powers).sum(axis=-1)
        rank = np.searchsorted(m['keys_sorted'], packed)
        code[w] = bit * shapes[w].P + rank
    return code[root]


def internal_op_gen(root, children, iso, shapes, meta, k4):
    """ Same recipe as `shape_lumped.internal_op`, calling `canon_gen`. """
    verts = subtree_vertices(children, root)
    ein = [(w, c) for w in verts for c in children[w]]
    S = shapes[root]
    m = S.size
    if not ein:
        return spp.csr_matrix((m, m)), 0
    rows, cols, vals = [], [], []
    src = np.arange(m, dtype=np.int64)
    for (i, j) in ein:
        bi = (S.rep >> i) & 1
        bj = (S.rep >> j) & 1
        row = (2 * bi + bj).astype(np.int64)
        base = S.rep & ~(np.int64(1) << i) & ~(np.int64(1) << j)
        for a in range(4):
            w = k4[row, a]
            nz = np.flatnonzero(w)
            if nz.size == 0:
                continue
            nm = base[nz]
            if a >> 1:
                nm = nm | (np.int64(1) << i)
            if a & 1:
                nm = nm | (np.int64(1) << j)
            rows.append(src[nz])
            cols.append(canon_gen(nm, root, children, iso, shapes, meta))
            vals.append(w[nz])
    M = spp.coo_matrix((np.concatenate(vals),
                        (np.concatenate(rows), np.concatenate(cols))),
                       shape=(m, m)).tocsr()
    M.sum_duplicates()
    got = np.asarray(M.sum(axis=1)).ravel()
    assert np.abs(got - len(ein)).max() < 1e-9, (
        f'internal_op_gen({root}) row sums {got.min():.12g}..{got.max():.12g} '
        f'!= {len(ein)}')
    return M, len(ein)


def build_gen(n, sector, marked, d, q, cap=SHAPE_CAP, verbose=False,
              query='single_zero'):
    """ Same recipe as `shape_lumped.build`, calling the `_gen` pieces above;
    `apply_layer`/`pi_mass`/`alloc_buffers` (imported, unmodified) work
    unchanged on the resulting `Factorisation` since none of them call
    `canon` -- only `index_of_gen` (below) needs the `_meta` this stashes. """
    t0 = time.perf_counter()
    zero_query = (query == 'all_zero') or marked is None
    if zero_query:
        query = 'all_zero'
    mv = 0 if zero_query else marked
    edges, children, parent, iso, expanded, roots, sz = plan_gen(n, d, mv, cap)
    shapes, meta = shapes_for_gen(children, iso, roots)
    k = edge_kernel(q, sector)

    bitpos = {v: i for i, v in enumerate(expanded)}
    nb = len(expanded)
    dims = (1 << nb,) + tuple(shapes[r].size for r in roots)
    qmask = query_mask_of(n, mv, query)
    F = Factorisation(n=n, d=d, q=q, sector=sector,
                      marked=(None if zero_query else marked), query=query,
                      query_mask=qmask, query_parity=(bin(qmask).count('1') & 1),
                      expanded=expanded, shape_roots=roots, dims=dims,
                      dim=int(np.prod(dims, dtype=object)),
                      children=children, iso=iso, shapes=shapes)
    F._meta = meta

    n_terms = 0
    for ax, r in enumerate(roots, start=1):
        M, ne = internal_op_gen(r, children, iso, shapes, meta, k)
        n_terms += ne
        if M.nnz:
            m = dims[ax]
            if m <= DENSE_MAX:
                F.ops1.append((ax, 'dense', np.ascontiguousarray(M.T.toarray())))
            else:
                F.ops1.append((ax, 'sparse', (M.T.tocsr(), M.tocsr())))

    B = 1 << nb
    bb = np.zeros((B, B))
    n_bb = 0
    idx = np.arange(B)
    for (i, j) in edges:
        if i in bitpos and j in bitpos:
            n_bb += 1
            pi_, pj_ = bitpos[i], bitpos[j]
            bi = (idx >> pi_) & 1
            bj = (idx >> pj_) & 1
            for a in range(4):
                tgt = ((idx & ~(1 << pi_) & ~(1 << pj_))
                       | ((a >> 1) << pi_) | ((a & 1) << pj_))
                np.add.at(bb, (idx, tgt), k[2 * bi + bj, a])
    n_terms += n_bb
    F.bitop = np.ascontiguousarray(bb.T) if n_bb else None

    root_axis = {r: ax for ax, r in enumerate(roots, start=1)}
    for (i, j) in edges:
        if i in bitpos and j in root_axis:
            F.couples.append((bitpos[i], root_axis[j])); n_terms += 1
        elif j in bitpos and i in root_axis:
            F.couples.append((bitpos[j], root_axis[i])); n_terms += 1
        elif (i in bitpos) != (j in bitpos):
            raise AssertionError(f'edge {(i, j)} straddles factors: '
                                 f'expanded={expanded} roots={roots}')
    F.n_edge_terms = n_terms
    assert n_terms == n - 1, f'layer covers {n_terms} edges, tree has {n-1}'
    if verbose:
        print(f'  n={n:3d} {sector:5s} {query} marked={F.marked}: dims={dims} '
              f'dim={F.dim:,} build={time.perf_counter()-t0:.1f}s', flush=True)
    return F


def index_of_gen(F, mask):
    idx = [int(sum(((mask >> v) & 1) << i for i, v in enumerate(F.expanded)))]
    for r in F.shape_roots:
        idx.append(int(canon_gen(np.array([mask], np.int64), r,
                                  F.children, F.iso, F.shapes, F._meta)[0]))
    return tuple(idx)


def top_nontrivial_mode_gen(F, kern, n, m_max, deadline):
    """ Same recipe as `mn_exact.top_nontrivial_mode`, using `index_of_gen`
    in place of `shape_lumped.index_of` (the only difference: that function
    calls `canon`, hard-wired to <=2 children). """
    alloc_buffers(F, np.float64)
    pim = pi_mass(F, np.float64)
    u0 = -pim.copy()
    u0[index_of_gen(F, F.query_mask)] += 1.0
    u0_flat = u0.reshape(-1).copy()
    eps0_L1 = float(np.abs(u0_flat).sum())

    buf = np.empty(F.dims, dtype=np.float64)
    matvec = make_matvec(F, kern, n, buf)

    t0 = time.perf_counter()
    Qm, H, beta0, m_eff, timed_out = bounded_arnoldi(matvec, u0_flat, m_max, deadline)
    wall_arnoldi = time.perf_counter() - t0

    evals, S = sla.eig(H)
    e1 = np.zeros(H.shape[0], dtype=np.complex128)
    e1[0] = 1.0
    c = np.linalg.solve(S, e1)
    amps = beta0 * c

    stat = np.abs(evals - 1.0) < 1e-4
    order = np.argsort(-np.abs(np.where(stat, 0.0, evals)))
    order = [i for i in order if not stat[i]]

    ghost_floor = 1e-6 * max(eps0_L1, 1e-300)
    chosen = None
    for i in order:
        y = Qm @ S[:, i]
        contrib = float(np.abs(amps[i]) * np.abs(y).sum())
        if contrib > ghost_floor:
            chosen = (i, y, contrib)
            break
    if chosen is None and order:
        i = order[0]
        y = Qm @ S[:, i]
        chosen = (i, y, float(np.abs(amps[i]) * np.abs(y).sum()))

    i, y, contrib = chosen
    lam = evals[i]
    imag_frac = float(np.max(np.abs(y.imag)) / max(np.max(np.abs(y.real)), 1e-300))
    v_real = y.real.reshape(F.dims)

    f1 = np.divide(v_real, pim, out=np.zeros_like(v_real), where=pim > 0)
    norm2 = float(np.sum(pim * f1 ** 2))
    f1 = f1 / math.sqrt(norm2)
    if f1[index_of_gen(F, F.query_mask)] < 0:
        f1 = -f1

    f1_at_0 = float(f1[index_of_gen(F, 0)])
    f1_at_bv = float(f1[index_of_gen(F, F.query_mask)])
    Epi_abs_f1 = float(np.sum(pim * np.abs(f1)))

    return dict(
        f1_at_0=f1_at_0, f1_at_bv=f1_at_bv, Epi_abs_f1=Epi_abs_f1,
        lam=[float(lam.real), float(lam.imag)], contrib_l1=contrib,
        imag_frac=imag_frac, m_eff=m_eff, m_max=m_max, timed_out=timed_out,
        wall_arnoldi_s=wall_arnoldi, dim=F.dim,
    )


def route_b_one_gen(n, d, q, marked, m_max, deadline):
    F = build_gen(n, 'mixed', marked, d=d, q=q, query='single_zero', verbose=False)
    kern = edge_kernel(q, 'mixed')
    mode = top_nontrivial_mode_gen(F, kern, n, m_max, deadline)
    fm = mn_formulas(n, q, mode['f1_at_0'], mode['f1_at_bv'], mode['Epi_abs_f1'])
    out = dict(n=n, d=d, q=q, marked=marked, route='B_lumped_gen', **fm, **mode)
    return out


def route_b_pair_gen(n, d, q, marked_root, marked_leaf, m_max, total_deadline):
    t_start = time.perf_counter()
    half = t_start + (total_deadline - t_start) / 2.0
    r_root = route_b_one_gen(n, d, q, marked_root, m_max, deadline=half)
    r_leaf = route_b_one_gen(n, d, q, marked_leaf, m_max, deadline=total_deadline)
    N_root, N_leaf = r_root['N'], r_leaf['N']
    rel_disagree_N = abs(N_root - N_leaf) / max(abs(N_root), abs(N_leaf), 1e-300)
    unconverged = r_root['timed_out'] or r_leaf['timed_out']
    status = 'unconverged' if unconverged else (
        'approximate' if rel_disagree_N > 1e-3 else 'converged')
    out = dict(n=n, d=d, q=q, route='B_lumped_gen', status=status,
               rel_disagree_N_root_vs_leaf=rel_disagree_N,
               m_n=0.5 * (r_root['m_n'] + r_leaf['m_n']),
               theta=0.5 * (r_root['theta'] + r_leaf['theta']),
               Qhat_root=r_root['Qhat_v'], Qhat_leaf=r_leaf['Qhat_v'],
               A1_root=r_root['A1_v'], A1_leaf=r_leaf['A1_v'],
               ln_A1_leaf=math.log(r_leaf['A1_v']) if r_leaf['A1_v'] > 0 else None,
               root_run=r_root, leaf_run=r_leaf,
               wall_s=time.perf_counter() - t_start)
    print(f"routeB_gen(d={d},q={q}) n={n} [{status}]: m_n={out['m_n']:.6e} "
          f"theta={out['theta']:.6f} Qhat_root={r_root['Qhat_v']:.6f} "
          f"Qhat_leaf={r_leaf['Qhat_v']:.6f} A1_root={r_root['A1_v']:.6f} "
          f"A1_leaf={r_leaf['A1_v']:.6f} N_disagree={rel_disagree_N:.3e} "
          f"dim(root/leaf)={r_root['dim']}/{r_leaf['dim']} wall={out['wall_s']:.1f}s")
    write_json(f'route_b_gen_d{d}_q{q}_n{n}.json', out)
    return out


def _lanczos_setup_gen(n, d, q, marked):
    F = build_gen(n, 'mixed', marked, d=d, q=q, query='single_zero', verbose=False)
    alloc_buffers(F, np.float64)
    kern = edge_kernel(q, 'mixed')
    pim = pi_mass(F, np.float64).reshape(-1)
    sq = np.sqrt(pim)
    isq = np.divide(1.0, sq, out=np.zeros_like(sq), where=sq > 0)
    buf = np.empty(F.dims, dtype=np.float64)
    mv = make_matvec(F, kern, n, buf)

    def S(w):
        out = mv(w * sq)
        out *= isq
        out -= sq * float(sq @ out)
        return out
    iq = int(np.ravel_multi_index(index_of_gen(F, F.query_mask), F.dims))
    i0 = int(np.ravel_multi_index(index_of_gen(F, 0), F.dims))
    w0 = -sq.copy()
    w0[iq] += isq[iq]
    w0 -= sq * float(sq @ w0)
    w0 /= np.linalg.norm(w0)
    return F, S, sq, isq, pim, w0, iq, i0


def lanczos_run_gen(n, d, q, which, marked, m, budget_s):
    t0 = time.perf_counter()
    F, S, sq, isq, pim, w0, iq, i0 = _lanczos_setup_gen(n, d, q, marked)
    al, be, _ = _lanczos_iter(S, w0, m, t0 + budget_s * 0.45)
    lam, c, est = _ritz_top(al, be)
    m_eff = len(al)
    print(f'pass1 (d={d},q={q}) n={n} {which}: dim={F.dim} m={m_eff} lam={lam:.12f} '
          f'ritz_resid_est={est:.2e} wall={time.perf_counter()-t0:.0f}s', flush=True)
    sp = os.path.join(RESULTS_DIR, f'_lanczos_pass2_state_gen_d{d}_q{q}_n{n}_{which}.npz')
    al2, be2, y = _lanczos_iter(S, w0, m_eff, t0 + budget_s * 0.9, coef=c, state_path=sp)
    if y is None:
        print(f'pass2 (d={d},q={q}) n={n} {which}: checkpointed at {sp} -- UNCONVERGED',
              flush=True)
        out = dict(n=n, d=d, q=q, which=which, marked=marked, dim=F.dim,
                   route='B_lumped_lanczos_gen', m=m_eff, lam_ritz=lam,
                   ritz_resid_est=est, timed_out=True, wall_s=time.perf_counter() - t0)
        write_json(f'lanczos_gen_d{d}_q{q}_n{n}_{which}_UNCONVERGED.json', out)
        return out
    if os.path.exists(sp):
        os.remove(sp)
    replay_diff = float(np.max(np.abs(al2 - al)))
    y /= np.linalg.norm(y)
    r = S(y)
    lam_rq = float(y @ r)
    resid = float(np.linalg.norm(r - lam_rq * y))
    f1 = y * isq
    if f1[iq] < 0:
        f1 = -f1
    f1_0, f1_bv = float(f1[i0]), float(f1[iq])
    Eabs = float(np.sum(pim * np.abs(f1)))
    fm = mn_formulas(n, q, f1_0, f1_bv, Eabs)
    out = dict(n=n, d=d, q=q, which=which, marked=marked, dim=F.dim,
               route='B_lumped_lanczos_gen', m=len(al), lam_ritz=lam, lam_rayleigh=lam_rq,
               resid=resid, ritz_resid_est=est, replay_alpha_maxdiff=replay_diff,
               timed_out=False,
               f1_at_0=f1_0, f1_at_bv=f1_bv, Epi_abs_f1=Eabs, **fm,
               wall_s=time.perf_counter() - t0)
    write_json(f'lanczos_gen_d{d}_q{q}_n{n}_{which}.json', out)
    print({k: v for k, v in out.items() if k not in ('root_run', 'leaf_run')}, flush=True)
    return out


def lanczos_pair_gen(n, d, q, m_root, m_leaf, budget_s_each=280):
    root, leaf = root_leaf_vertices(n, d)
    r_root = lanczos_run_gen(n, d, q, 'root', root, m_root, budget_s_each)
    r_leaf = lanczos_run_gen(n, d, q, 'leaf', leaf, m_leaf, budget_s_each)
    rel_disagree_N = abs(r_root['N'] - r_leaf['N']) / max(abs(r_root['N']), abs(r_leaf['N']), 1e-300)
    status = 'approximate' if rel_disagree_N > 1e-3 else 'converged'
    out = dict(n=n, d=d, q=q, route='B_lumped_lanczos_gen', status=status,
               rel_disagree_N_root_vs_leaf=rel_disagree_N,
               m_n=0.5 * (r_root['m_n'] + r_leaf['m_n']),
               theta=0.5 * (r_root['theta'] + r_leaf['theta']),
               Qhat_root=r_root['Qhat_v'], Qhat_leaf=r_leaf['Qhat_v'],
               A1_root=r_root['A1_v'], A1_leaf=r_leaf['A1_v'],
               ln_A1_leaf=math.log(r_leaf['A1_v']) if r_leaf['A1_v'] > 0 else None,
               root_run=r_root, leaf_run=r_leaf)
    write_json(f'lanczos_pair_gen_d{d}_q{q}_n{n}.json', out)
    print(f'LANCZOS PAIR gen d={d} q={q} n={n} [{status}]: m_n={out["m_n"]:.6e} '
          f'N_disagree={rel_disagree_N:.3e}')
    return out


# ==================================================== Route A (q=2, any d)
def route_a_arity(n, d):
    """ Exact full enumeration at q=2, any arity d (`dual_qsd`'s routines are
    already generic in the edge list -- only q=2 is baked in, matching this
    section's fixed q). d=1 (path) needs `reflect=True`: mirror symmetry
    makes lambda_1 doubly degenerate (see `dual_qsd.compute_qsd`'s
    docstring). """
    t0 = time.perf_counter()
    edge_list, children, parent = build_tree(n, d)
    root, leaf = root_leaf_vertices(n, d)
    reflect = (d == 1)

    res = compute_qsd(n, edge_list, reflect=reflect)
    qf = q_full_array(n, res)
    mn_direct = m_n_exact(qf)   # independent cross-check, q=2-specific formula

    lam1, f1_full, pi_full = compute_f1_direct(n, edge_list, reflect=reflect)
    full_mask = (1 << n) - 1
    b_root = full_mask ^ (1 << root)
    b_leaf = full_mask ^ (1 << leaf)
    Epi_abs_f1 = float((pi_full * np.abs(f1_full)).sum())
    out_root = mn_formulas(n, 2, float(f1_full[0]), float(f1_full[b_root]), Epi_abs_f1)
    out_leaf = mn_formulas(n, 2, float(f1_full[0]), float(f1_full[b_leaf]), Epi_abs_f1)
    rel_err_mn = abs(out_root['m_n'] - mn_direct) / abs(mn_direct)

    out = dict(n=n, d=d, q=2, route='A_exact', root=root, leaf=leaf,
               wall_s=time.perf_counter() - t0, lam1=lam1,
               m_n=out_root['m_n'], m_n_direct_crosscheck=mn_direct,
               rel_err_mn_vs_direct=rel_err_mn,
               theta=out_root['theta'],
               Qhat_root=out_root['Qhat_v'], Qhat_leaf=out_leaf['Qhat_v'],
               A1_root=out_root['A1_v'], A1_leaf=out_leaf['A1_v'],
               ln_A1_leaf=math.log(out_leaf['A1_v']) if out_leaf['A1_v'] > 0 else None)
    print(f"routeA(d={d}) n={n}: m_n={out['m_n']:.6e} theta={out['theta']:.6f} "
          f"Qhat_root={out['Qhat_root']:.6f} Qhat_leaf={out['Qhat_leaf']:.6f} "
          f"A1_root={out['A1_root']:.6f} A1_leaf={out['A1_leaf']:.6f} "
          f"crosscheck_rel_err={rel_err_mn:.3e} wall={out['wall_s']:.2f}s")
    write_json(f'route_a_d{d}_n{n}.json', out)
    return out


def route_a_path_sweep(ns):
    out = {}
    for n in ns:
        out[n] = route_a_arity(n, 1)
    return out


# ==================================================== Route B (any d, any q)
def route_b_one(n, d, q, marked, m_max, deadline):
    """ Same recipe as `mn_exact.route_b_one`, parameterized by (d, q). """
    F = build(n, 'mixed', marked, d=d, q=q, query='single_zero', verbose=False)
    kern = edge_kernel(q, 'mixed')
    mode = top_nontrivial_mode(F, kern, n, m_max, deadline)
    fm = mn_formulas(n, q, mode['f1_at_0'], mode['f1_at_bv'], mode['Epi_abs_f1'])
    out = dict(n=n, d=d, q=q, marked=marked, route='B_lumped', **fm, **mode)
    return out


def route_b_pair(n, d, q, marked_root, marked_leaf, m_max, total_deadline):
    t_start = time.perf_counter()
    half = t_start + (total_deadline - t_start) / 2.0
    r_root = route_b_one(n, d, q, marked_root, m_max, deadline=half)
    r_leaf = route_b_one(n, d, q, marked_leaf, m_max, deadline=total_deadline)
    N_root, N_leaf = r_root['N'], r_leaf['N']
    rel_disagree_N = abs(N_root - N_leaf) / max(abs(N_root), abs(N_leaf), 1e-300)
    unconverged = r_root['timed_out'] or r_leaf['timed_out']
    status = 'unconverged' if unconverged else (
        'approximate' if rel_disagree_N > 1e-3 else 'converged')
    out = dict(n=n, d=d, q=q, route='B_lumped', status=status,
               rel_disagree_N_root_vs_leaf=rel_disagree_N,
               m_n=0.5 * (r_root['m_n'] + r_leaf['m_n']),
               theta=0.5 * (r_root['theta'] + r_leaf['theta']),
               Qhat_root=r_root['Qhat_v'], Qhat_leaf=r_leaf['Qhat_v'],
               A1_root=r_root['A1_v'], A1_leaf=r_leaf['A1_v'],
               ln_A1_leaf=math.log(r_leaf['A1_v']) if r_leaf['A1_v'] > 0 else None,
               root_run=r_root, leaf_run=r_leaf,
               wall_s=time.perf_counter() - t_start)
    print(f"routeB(d={d},q={q}) n={n} [{status}]: m_n={out['m_n']:.6e} "
          f"theta={out['theta']:.6f} Qhat_root={r_root['Qhat_v']:.6f} "
          f"Qhat_leaf={r_leaf['Qhat_v']:.6f} A1_root={r_root['A1_v']:.6f} "
          f"A1_leaf={r_leaf['A1_v']:.6f} N_disagree={rel_disagree_N:.3e} "
          f"dim(root/leaf)={r_root['dim']}/{r_leaf['dim']} wall={out['wall_s']:.1f}s")
    write_json(f'route_b_d{d}_q{q}_n{n}.json', out)
    return out


# ---------------------------------------------- Route B, large dim: Lanczos
def _lanczos_setup(n, d, q, marked):
    F = build(n, 'mixed', marked, d=d, q=q, query='single_zero', verbose=False)
    alloc_buffers(F, np.float64)
    kern = edge_kernel(q, 'mixed')
    pim = pi_mass(F, np.float64).reshape(-1)
    sq = np.sqrt(pim)
    isq = np.divide(1.0, sq, out=np.zeros_like(sq), where=sq > 0)
    buf = np.empty(F.dims, dtype=np.float64)
    mv = make_matvec(F, kern, n, buf)

    def S(w):
        out = mv(w * sq)
        out *= isq
        out -= sq * float(sq @ out)
        return out
    iq = int(np.ravel_multi_index(index_of(F, F.query_mask), F.dims))
    i0 = int(np.ravel_multi_index(index_of(F, 0), F.dims))
    w0 = -sq.copy()
    w0[iq] += isq[iq]
    w0 -= sq * float(sq @ w0)
    w0 /= np.linalg.norm(w0)
    return F, S, sq, isq, pim, w0, iq, i0


def lanczos_run(n, d, q, which, marked, m, budget_s):
    t0 = time.perf_counter()
    F, S, sq, isq, pim, w0, iq, i0 = _lanczos_setup(n, d, q, marked)
    al, be, _ = _lanczos_iter(S, w0, m, t0 + budget_s * 0.45)
    lam, c, est = _ritz_top(al, be)
    m_eff = len(al)
    print(f'pass1 (d={d},q={q}) n={n} {which}: dim={F.dim} m={m_eff} lam={lam:.12f} '
          f'ritz_resid_est={est:.2e} wall={time.perf_counter()-t0:.0f}s', flush=True)
    sp = os.path.join(RESULTS_DIR, f'_lanczos_pass2_state_d{d}_q{q}_n{n}_{which}.npz')
    al2, be2, y = _lanczos_iter(S, w0, m_eff, t0 + budget_s * 0.9, coef=c, state_path=sp)
    if y is None:
        print(f'pass2 (d={d},q={q}) n={n} {which}: checkpointed at {sp} (did not '
              f'finish in budget) -- reporting UNCONVERGED', flush=True)
        out = dict(n=n, d=d, q=q, which=which, marked=marked, dim=F.dim,
                   route='B_lumped_lanczos', m=m_eff, lam_ritz=lam,
                   ritz_resid_est=est, timed_out=True,
                   wall_s=time.perf_counter() - t0)
        write_json(f'lanczos_d{d}_q{q}_n{n}_{which}_UNCONVERGED.json', out)
        return out
    if os.path.exists(sp):
        os.remove(sp)
    replay_diff = float(np.max(np.abs(al2 - al)))
    y /= np.linalg.norm(y)
    r = S(y)
    lam_rq = float(y @ r)
    resid = float(np.linalg.norm(r - lam_rq * y))
    f1 = y * isq
    if f1[iq] < 0:
        f1 = -f1
    f1_0, f1_bv = float(f1[i0]), float(f1[iq])
    Eabs = float(np.sum(pim * np.abs(f1)))
    fm = mn_formulas(n, q, f1_0, f1_bv, Eabs)
    out = dict(n=n, d=d, q=q, which=which, marked=marked, dim=F.dim,
               route='B_lumped_lanczos', m=len(al), lam_ritz=lam, lam_rayleigh=lam_rq,
               resid=resid, ritz_resid_est=est, replay_alpha_maxdiff=replay_diff,
               timed_out=False,
               f1_at_0=f1_0, f1_at_bv=f1_bv, Epi_abs_f1=Eabs, **fm,
               wall_s=time.perf_counter() - t0)
    print({k: v for k, v in out.items() if k not in ()}, flush=True)
    write_json(f'lanczos_d{d}_q{q}_n{n}_{which}.json', out)
    return out


def lanczos_pair(n, d, q, m_root, m_leaf, budget_s_each=280):
    root, leaf = root_leaf_vertices(n, d)
    r_root = lanczos_run(n, d, q, 'root', root, m_root, budget_s_each)
    r_leaf = lanczos_run(n, d, q, 'leaf', leaf, m_leaf, budget_s_each)
    rel_disagree_N = abs(r_root['N'] - r_leaf['N']) / max(abs(r_root['N']), abs(r_leaf['N']), 1e-300)
    status = 'approximate' if rel_disagree_N > 1e-3 else 'converged'
    out = dict(n=n, d=d, q=q, route='B_lumped_lanczos', status=status,
               rel_disagree_N_root_vs_leaf=rel_disagree_N,
               m_n=0.5 * (r_root['m_n'] + r_leaf['m_n']),
               theta=0.5 * (r_root['theta'] + r_leaf['theta']),
               Qhat_root=r_root['Qhat_v'], Qhat_leaf=r_leaf['Qhat_v'],
               A1_root=r_root['A1_v'], A1_leaf=r_leaf['A1_v'],
               ln_A1_leaf=math.log(r_leaf['A1_v']) if r_leaf['A1_v'] > 0 else None,
               root_run=r_root, leaf_run=r_leaf)
    write_json(f'lanczos_pair_d{d}_q{q}_n{n}.json', out)
    print(f'LANCZOS PAIR d={d} q={q} n={n} [{status}]: m_n={out["m_n"]:.6e} '
          f'N_disagree={rel_disagree_N:.3e}')
    return out


# ==================================================== q-sweep Route A (any q)
def build_M_sector_q(n, edge_list, q, sector='mixed'):
    """ Same construction as `eigfn_anatomy.build_M_sector`, generalized to
    any q (that module hard-codes its module-level `Q=2`, so this is a local
    re-derivation of the same few lines, not an edited import). """
    N = 1 << n
    K = edge_kernel(q, sector)
    scale = 1.0 / (n - 1)
    b = np.arange(N, dtype=np.int64)
    rows_all, cols_all, data_all = [], [], []
    for (i, j) in edge_list:
        bi = (b >> i) & 1
        bj = (b >> j) & 1
        r = 2 * bi + bj
        base = b & ~np.int64((1 << i) | (1 << j))
        for c in range(4):
            w = K[r, c]
            nz = w != 0.0
            if not np.any(nz):
                continue
            ci, cj = c >> 1, c & 1
            newb = base[nz] | (ci << i) | (cj << j)
            rows_all.append(b[nz])
            cols_all.append(newb)
            data_all.append(w[nz] * scale)
    rows = np.concatenate(rows_all)
    cols = np.concatenate(cols_all)
    data = np.concatenate(data_all)
    return spp.coo_matrix((data, (rows, cols)), shape=(N, N)).tocsr()


def compute_qsd_q(n, edge_list, q):
    """ Same as `dual_qsd.compute_qsd`, general q: `dual_kernel` and
    `build_layer_operator` are both already parameterized (by `w1` and by the
    4x4 kernel argument respectively) -- only the module-level `W1` constant
    (baked to q=2) needs substituting by hand. """
    w1 = 1.0 / (q * q + 1.0)
    N = 1 << n
    Kp = dual_kernel(w1)
    P = build_layer_operator(n, edge_list, Kp)
    full_mask = N - 1
    mask = np.ones(N, dtype=bool)
    mask[0] = False
    mask[full_mask] = False
    idx = np.nonzero(mask)[0]
    Pt = P[idx][:, idx]
    from scipy.sparse.linalg import eigs
    val, vec = eigs(Pt.T, k=1, which='LR')
    lam1 = float(val[0].real)
    qv = vec[:, 0].real
    if qv.sum() < 0:
        qv = -qv
    qv = qv / qv.sum()
    # phi0 = per-step absorption flux into the empty label, divided by
    # (1-lam1) (dual_qsd.compute_qsd's definition) -- NOT the closed form
    # `1/(2^n+1)` mn_exact.py uses, which is a q=2-SPECIFIC coincidence
    # (verified: differs from this flux already at q=3; see mn_arity_tight.md).
    P0 = np.asarray(P[idx, 0].todense()).ravel()
    phi0_flux = float(np.dot(qv, P0))
    phi0 = phi0_flux / (1 - lam1)
    return dict(idx=idx, q=qv, lam1=lam1, phi0=phi0)


def compute_f1_direct_q(n, edge_list, q):
    """ Same as `dual_qsd.compute_f1_direct`, general q. """
    M = build_M_sector_q(n, edge_list, q, 'mixed')
    pi_full = stationary(n, q, 'mixed')
    idx = np.nonzero(pi_full > 0)[0]
    pi_sub = pi_full[idx]
    Msub = M[idx][:, idx]
    sqrt_pi = np.sqrt(pi_sub)
    S = diags(sqrt_pi) @ Msub @ diags(1.0 / sqrt_pi)
    S = (S + S.T) * 0.5
    evals, evecs = eigsh(S, k=4, which='LA')
    order = np.argsort(-evals)
    evals, evecs = evals[order], evecs[:, order]
    nontrivial = [k for k in range(len(evals)) if evals[k] < 1 - 1e-8]
    lam1 = float(evals[nontrivial[0]])
    y = evecs[:, nontrivial[0]]
    f1_sub = y / sqrt_pi
    f1_full = np.zeros(1 << n)
    f1_full[idx] = f1_sub
    full_mask = (1 << n) - 1
    w1_labels = [full_mask ^ (1 << v) for v in range(n)]
    anchor = np.mean([f1_full[l] for l in w1_labels])
    if anchor < 0:
        f1_full = -f1_full
    return lam1, f1_full, pi_full


def m_n_exact_general(q_full, q):
    """ Same double-sum as `qsd_markov.m_n_exact`, general q base
    (`q^{2|H intersect H'|-n}` in place of that function's fixed `2^...`). """
    N = len(q_full)
    full_mask = N - 1
    q_h = np.zeros(N)
    idx0 = np.nonzero(q_full)[0]
    q_h[full_mask ^ idx0] = q_full[idx0]
    n = int(round(math.log2(N)))
    idx = np.nonzero(q_h > 0)[0]
    qs = q_h[idx]
    popcount_table = np.array([bin(x).count('1') for x in range(N)], dtype=np.int16)
    total = 0.0
    chunk = 500
    for i0 in range(0, len(idx), chunk):
        a = idx[i0:i0 + chunk]
        qa = qs[i0:i0 + chunk]
        inter = a[:, None] & idx[None, :]
        popc = popcount_table[inter].astype(np.float64)
        w = q ** (2.0 * popc - n)
        total += float(np.sum((qa[:, None] * qs[None, :]) * w))
    return total


def route_a_q(n, q):
    """ Exact full enumeration, d=2 (binary), general q. """
    t0 = time.perf_counter()
    edge_list, children, parent = build_tree(n, 2)
    root, leaf = root_leaf_vertices(n, 2)
    qsd = compute_qsd_q(n, edge_list, q)
    N_full = 1 << n
    q_full = np.zeros(N_full)
    q_full[qsd['idx']] = qsd['q']
    mn_direct = m_n_exact_general(q_full, q)

    lam1, f1_full, pi_full = compute_f1_direct_q(n, edge_list, q)
    full_mask = (1 << n) - 1
    b_root = full_mask ^ (1 << root)
    b_leaf = full_mask ^ (1 << leaf)
    Epi_abs_f1 = float((pi_full * np.abs(f1_full)).sum())
    out_root = mn_formulas(n, q, float(f1_full[0]), float(f1_full[b_root]), Epi_abs_f1)
    out_leaf = mn_formulas(n, q, float(f1_full[0]), float(f1_full[b_leaf]), Epi_abs_f1)
    rel_err_mn = abs(out_root['m_n'] - mn_direct) / abs(mn_direct)
    out = dict(n=n, d=2, q=q, route='A_exact_qgen', root=root, leaf=leaf,
               wall_s=time.perf_counter() - t0, lam1=lam1,
               m_n=out_root['m_n'], m_n_direct_crosscheck=mn_direct,
               rel_err_mn_vs_direct=rel_err_mn,
               theta=out_root['theta'],
               Qhat_root=out_root['Qhat_v'], Qhat_leaf=out_leaf['Qhat_v'],
               A1_root=out_root['A1_v'], A1_leaf=out_leaf['A1_v'],
               ln_A1_leaf=math.log(out_leaf['A1_v']) if out_leaf['A1_v'] > 0 else None)
    print(f"routeA_q(q={q}) n={n}: m_n={out['m_n']:.6e} theta={out['theta']:.6f} "
          f"Qhat_root={out['Qhat_root']:.6f} Qhat_leaf={out['Qhat_leaf']:.6f} "
          f"A1_root={out['A1_root']:.6f} A1_leaf={out['A1_leaf']:.6f} "
          f"crosscheck_rel_err={rel_err_mn:.3e} wall={out['wall_s']:.2f}s")
    write_json(f'route_a_q{q}_n{n}.json', out)
    return out


# ============================================================== stages
# NOTE: `shape_lumped.build`'s `shape_sizes`/`canon` silently mishandle >2
# children (see the generalized-lumping section above), so d=3/4 stages use
# the `_gen` routes (`route_b_pair_gen`, `lanczos_run_gen`), NOT the plain
# `route_b_pair`/`route_b_one`/`lanczos_run`, which are only correct at d<=2
# (used for the q-sweep stages below, where d=2 always).
def stage_ternary():
    for n in (4, 13):
        route_a_arity(n, 3)
    root, leaf = root_leaf_vertices(13, 3)
    route_b_pair_gen(13, 3, 2, root, leaf, m_max=160, total_deadline=time.perf_counter() + 100)
    root, leaf = root_leaf_vertices(40, 3)
    lanczos_run_gen(40, 3, 2, 'root', root, m=70, budget_s=560)


def stage_ternary_n40_leaf(m=10, budget_s=560):
    """ dim=236M at n=40 leaf (vs 27.6M at root): ~30s/matvec measured, so
    even `m=10` (20 matvecs total across both passes) is close to the 600s
    cap and unlikely to reach a converged residual -- kept as a documented
    attempt, not a claimed result (see mn_arity_tight.md). """
    _, leaf = root_leaf_vertices(40, 3)
    lanczos_run_gen(40, 3, 2, 'leaf', leaf, m=m, budget_s=budget_s)


def stage_quaternary():
    for n in (5,):
        route_a_arity(n, 4)
    root, leaf = root_leaf_vertices(5, 4)
    route_b_pair_gen(5, 4, 2, root, leaf, m_max=160, total_deadline=time.perf_counter() + 60)
    root, leaf = root_leaf_vertices(21, 4)
    route_b_pair_gen(21, 4, 2, root, leaf, m_max=200, total_deadline=time.perf_counter() + 120)


def stage_path(ns=(4, 6, 8, 10, 12, 14, 16, 18)):
    route_a_path_sweep(ns)


def stage_qsweep_small(qs=(3, 4, 8)):
    for q in qs:
        for n in (7, 15):
            route_a_q(n, q)


def stage_qsweep_n31(q, m_root=400, m_leaf=260, budget_s_each=280):
    lanczos_pair(31, 2, q, m_root, m_leaf, budget_s_each=budget_s_each)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', required=True,
                     choices=['ternary', 'ternary_n40_leaf', 'quaternary', 'path',
                              'qsweep_small', 'qsweep_n31'])
    ap.add_argument('--q', type=int)
    ap.add_argument('--m_root', type=int, default=400)
    ap.add_argument('--m_leaf', type=int, default=260)
    ap.add_argument('--budget_s_each', type=float, default=280)
    args = ap.parse_args()

    if args.stage == 'ternary':
        stage_ternary()
    elif args.stage == 'ternary_n40_leaf':
        stage_ternary_n40_leaf()
    elif args.stage == 'quaternary':
        stage_quaternary()
    elif args.stage == 'path':
        stage_path()
    elif args.stage == 'qsweep_small':
        stage_qsweep_small()
    elif args.stage == 'qsweep_n31':
        stage_qsweep_n31(args.q, args.m_root, args.m_leaf, args.budget_s_each)


if __name__ == '__main__':
    main()
