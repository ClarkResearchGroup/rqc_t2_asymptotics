#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
EXACT `additive_strong` for `graphs/tree` at large `n`, by SHAPE LUMPING.

THE IDEA.  The label chain of `shared/kernels.py` lives on `{0,1}^n`.  On a
tree it commutes with `Aut(tree)`, so a row that starts constant on the orbits
of a subgroup `G <= Aut` stays constant on them forever, and the propagation
can be run on the orbit space.  The query rows this family reports are the
single-zero labels `b_v` (all ones, site `v` cleared); `b_v` is fixed by
`Stab(v)`, so `G = Stab(v)` is the right group and the lumped propagation is
EXACT, not a rank truncation.

WHY IT FACTORISES.  With the root-to-`v` path (the SPINE) written
`v_0 = root, ..., v_d = v`,

    Stab(v) = prod_i Aut(subtree hanging off v_i)  x  Aut(subtree at v)

is a DIRECT product acting on disjoint vertex sets, so its orbits on `{0,1}^n`
are products of the factors' orbits and the orbit space is a TENSOR PRODUCT

    (spine bits, 2^d) x (shape space of each hanging subtree) x (shape at v).

Every tree edge touches at most two factors, and in MASS coordinates
`m_o = sum_{a in o} w(a)` the one-edge transfer `M_e[o,o'] = sum_{a' in o'}
k_e(rep_o, a')` is exactly identity on every factor `e` does not touch (proof:
`k_e` changes only two sites, so the inner sum has a single surviving term and
the other factors' orbit labels must match).  A layer is therefore a handful of
small matrix applications along tensor axes, not one `2^n x 2^n` matvec.

SIZES.  Complete binary tree of height `h`: shape counts `A(0)=2,
A(h)=A(h-1)(A(h-1)+1)` -> `2, 6, 42, 1806, 3263442`.  At `n = 31` (`h = 4`) the
marked-site state spaces run 3.3M (root) to 29.1M (deepest leaf), against
`2^31 = 2.1e9` -- 70x to 650x smaller, exact.

WHAT IT IS NOT.  Not a full-`Aut` lumping of a symmetric state: that carries
only trivial-irrep modes, so a single-zero query row can be treated there at
rank 1 only.  `Stab(v)` keeps every mode the query row excites.

CONVENTIONS, matched with `families/graphs/tree/exact_addstrong.py`:
  kernel `shared.kernels.edge_kernel(q, sector)`, row index `2 b_i + b_j`;
  layer `edge_averaged` = `(1/(n-1)) sum_e`;
  reference `shared.kernels.stationary` (mixed: `(q^2-1)^{#zeros}`, zero on the
  all-ones label; same: the parity block of `|b|`);
  error `eps(T) = sum_a |w_T(a) - pi(a)|`, `w_0 = delta_b`;
  readout `T_reach(1e-3)` by log-interpolation between bracketing samples;
  stop at `eps < 1e-4` or `T = 4096`.

BIT CONVENTION.  Bit `v` of a label int is tree VERTEX `v` (BFS-fill numbering,
`ensemble._build`).  That differs from `apply_layer`'s `site i -> bit n-1-i`
and does not matter: no raw label integer is compared across the boundary, and
`edge_kernel`'s rows 01 and 10 are equal in both sectors so even edge
orientation is immaterial.  What is compared is `T_reach`, a function of the
graph.
"""

import os
import sys
import time
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
from scipy.sparse import _sparsetools as _ST

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared.kernels import edge_kernel                       # noqa: E402
from families.graphs.tree import ensemble as _TE              # noqa: E402

EPS_TARGET = 1e-3
STOP = 1e-4
TMAX = 4096

#: A subtree whose shape space exceeds this is EXPANDED (its root's bit becomes
#: a tensor factor of its own and its children become separate shape factors).
#: Expansion is exact and costs at most 2x in total dimension -- nothing at all
#: when the root's children are non-isomorphic -- while keeping the per-factor
#: transfer matrices small enough to build.  Per-layer cost is ~`4|E| dim`
#: either way, so the cap only trades build memory for a little dimension.
SHAPE_CAP = 400_000

#: Above this factor size a 1-factor op is applied as SPARSE (with a transpose
#: when it is not at axis 1); below it, as a batched dense `matmul`, which BLAS
#: runs an order of magnitude faster per flop than scipy runs a sparse matvec.
DENSE_MAX = 320

#: Shape factors this small are folded into the packed-bit axis 0 instead of
#: carrying an axis of their own: their coupling to the spine then becomes part
#: of the single dense axis-0 matmul rather than a separate strided pass over
#: the whole tensor, which measured 4x cheaper (a leaf factor's own internal
#: operator is empty, so nothing is lost).  Folding stops once axis 0 reaches
#: `MERGE_B`, past which the dense axis-0 matmul (cost `B * dim`) would cost
#: more than the couplings it removes.  Only factors whose own root carries no
#: sibling symmetry are folded (`2 * prod(child sizes) == size`), since folding
#: one that does would throw that symmetry away and GROW the tensor -- measured
#: 4/3x at n=28 before this guard.
MERGE_SIZE = 16
MERGE_B = 512


# ------------------------------------------------------------------- the tree
def build_tree(n, d=2):
    """ `ensemble._build`'s BFS fill as plain lists: `(edges, children, parent)`.

    A thin format-converting wrapper around `families.graphs.tree.ensemble
    ._build`, NOT a reimplementation: numerically verified (script run once,
    not shipped) that `ensemble._build(n, d)` and this module's original
    from-scratch BFS-fill agree on `edges` and on `children`/`parent` (up to
    `ensemble`'s dict-keyed, `None`-rooted format vs. the list-indexed,
    `-1`-rooted format the rest of this module wants) for every `n` in
    `2..40` and `d` in `2, 3` -- so this delegates rather than duplicating the
    BFS fill. """
    if n < 2:
        raise ValueError(f'tree needs n >= 2, got n={n}')
    edges, children_d, parent_d = _TE._build(n, d)
    children = [children_d[v] for v in range(n)]
    parent = [(-1 if parent_d[v] is None else parent_d[v]) for v in range(n)]
    return edges, children, parent


def subtree_vertices(children, u):
    """ `u` and its descendants, deepest-first (every child before its parent). """
    out, stack = [], [u]
    while stack:
        w = stack.pop()
        out.append(w)
        stack.extend(children[w])
    out.reverse()
    return out


def iso_class(children, n):
    """ AHU canonical id of each vertex's UNLABELLED rooted subtree. """
    cls, seen = [0]*n, {}
    for u in range(n - 1, -1, -1):          # BFS numbering: children have larger ids
        key = tuple(sorted(cls[c] for c in children[u]))
        cls[u] = seen.setdefault(key, len(seen))
    return cls


# ------------------------------------------------------------- shape spaces
@dataclass
class Shape:
    """ `Aut(subtree(u))`-orbits of `{0,1}^{subtree(u)}`.

    Index layout `idx = bit*P + p`, so viewing the axis as `(2, P)` splits off
    the ROOT BIT for free -- which is what every spine coupling needs.
    """
    u: int
    nv: int                      # vertices in subtree(u)
    size: int
    P: int
    mult: np.ndarray             # |o|
    ones: np.ndarray             # number of 1-bits (constant on the class)
    rep: np.ndarray              # one member, as a global-vertex bitmask


def shape_sizes(children, iso, n):
    """ |Shape(u)| for every `u`, as exact Python ints (they overflow int64). """
    sz = [0]*n
    for u in range(n - 1, -1, -1):
        ch = children[u]
        if not ch:
            sz[u] = 2
        elif len(ch) == 1:
            sz[u] = 2*sz[ch[0]]
        elif iso[ch[0]] == iso[ch[1]]:
            a = sz[ch[0]]
            sz[u] = 2*(a*(a + 1)//2)
        else:
            sz[u] = 2*sz[ch[0]]*sz[ch[1]]
    return sz


def shapes_for(children, iso, roots):
    """ `Shape(u)` for every `u` in the union of `subtree(root)`, bottom-up. """
    need = set()
    for r in roots:
        need.update(subtree_vertices(children, r))
    shapes = {}
    for u in sorted(need, reverse=True):
        ch = children[u]
        ub = np.int64(1) << u
        if not ch:
            shapes[u] = Shape(u, 1, 2, 1, np.ones(2, np.int64),
                              np.array([0, 1], np.int64),
                              np.array([0, ub], np.int64))
            continue
        if len(ch) == 1:
            s = shapes[ch[0]]
            P, nv = s.size, s.nv + 1
            m1, o1, r1 = s.mult, s.ones, s.rep
        elif iso[ch[0]] == iso[ch[1]]:
            s = shapes[ch[0]]
            s2 = shapes[ch[1]]
            M = s.size
            lo, hi = np.triu_indices(M)
            P, nv = len(lo), s.nv + s2.nv + 1
            m1 = s.mult[lo]*s.mult[hi]*np.where(lo == hi, 1, 2)
            o1 = s.ones[lo] + s2.ones[hi]
            r1 = s.rep[lo] | s2.rep[hi]
        else:
            s1, s2 = shapes[ch[0]], shapes[ch[1]]
            P, nv = s1.size*s2.size, s1.nv + s2.nv + 1
            m1 = np.repeat(s1.mult, s2.size)*np.tile(s2.mult, s1.size)
            o1 = np.repeat(s1.ones, s2.size) + np.tile(s2.ones, s1.size)
            r1 = np.repeat(s1.rep, s2.size) | np.tile(s2.rep, s1.size)
        shapes[u] = Shape(u, nv, 2*P, P,
                          np.tile(m1, 2).astype(np.int64),
                          np.concatenate([o1, o1 + 1]).astype(np.int64),
                          np.concatenate([r1, r1 | ub]).astype(np.int64))
    return shapes


def canon(masks, root, children, iso, shapes):
    """ Shape index of `subtree(root)` for each full-tree bitmask, bottom-up. """
    code = {}
    for w in subtree_vertices(children, root):
        bit = ((masks >> w) & 1).astype(np.int64)
        ch = children[w]
        if not ch:
            code[w] = bit
        elif len(ch) == 1:
            code[w] = bit*shapes[w].P + code.pop(ch[0])
        elif iso[ch[0]] == iso[ch[1]]:
            a, b = code.pop(ch[0]), code.pop(ch[1])
            lo = np.minimum(a, b); hi = np.maximum(a, b)
            M = shapes[ch[0]].size
            code[w] = bit*shapes[w].P + (lo*M - lo*(lo - 1)//2 + (hi - lo))
        else:
            a, b = code.pop(ch[0]), code.pop(ch[1])
            code[w] = bit*shapes[w].P + a*shapes[ch[1]].size + b
    return code[root]


# --------------------------------------------------- per-subtree transfer op
def internal_op(root, children, iso, shapes, k):
    """ `D_root[o,o'] = sum over edges INSIDE subtree(root) of
    sum_{a' in o'} k_e(rep_o, a')`, summed and NOT divided by |E|; row sums
    equal the number of internal edges.

    Well defined on `Shape(root)` because the internal-edge SET is
    `Aut(subtree(root))`-invariant -- an individual edge is not.
    """
    verts = subtree_vertices(children, root)
    ein = [(w, c) for w in verts for c in children[w]]
    S = shapes[root]
    m = S.size
    if not ein:
        return sp.csr_matrix((m, m)), 0
    rows, cols, vals = [], [], []
    src = np.arange(m, dtype=np.int64)
    for (i, j) in ein:
        bi = (S.rep >> i) & 1
        bj = (S.rep >> j) & 1
        row = (2*bi + bj).astype(np.int64)
        base = S.rep & ~(np.int64(1) << i) & ~(np.int64(1) << j)
        for a in range(4):
            w = k[row, a]
            nz = np.flatnonzero(w)
            if nz.size == 0:
                continue
            nm = base[nz]
            if a >> 1:
                nm = nm | (np.int64(1) << i)
            if a & 1:
                nm = nm | (np.int64(1) << j)
            rows.append(src[nz])
            cols.append(canon(nm, root, children, iso, shapes))
            vals.append(w[nz])
    M = sp.coo_matrix((np.concatenate(vals),
                       (np.concatenate(rows), np.concatenate(cols))),
                      shape=(m, m)).tocsr()
    M.sum_duplicates()
    got = np.asarray(M.sum(axis=1)).ravel()
    assert np.abs(got - len(ein)).max() < 1e-11, (
        f'internal_op({root}) row sums {got.min():.12g}..{got.max():.12g} '
        f'!= {len(ein)}')
    return M, len(ein)


# ----------------------------------------------------------- factorisation
@dataclass
class Factorisation:
    n: int
    d: int
    q: int
    sector: str
    marked: object                       # marked vertex, or None for all-zero
    query: str
    query_mask: int
    query_parity: int
    expanded: list                       # vertices whose BIT is packed in axis 0
    shape_roots: list                    # roots of the shape factors
    dims: tuple
    dim: int
    children: list = field(repr=False, default=None)
    iso: list = field(repr=False, default=None)
    shapes: dict = field(repr=False, default=None)
    ops1: list = field(repr=False, default_factory=list)
    couples: list = field(repr=False, default_factory=list)
    bitop: object = field(repr=False, default=None)
    n_edge_terms: int = 0
    scr: object = field(repr=False, default=None)
    tbuf: object = field(repr=False, default=None)


def plan(n, d, marked, cap=SHAPE_CAP):
    """ Pick the tensor factors: the spine bits (root-to-`marked`, `marked`
    excluded) plus every subtree hanging off them, expanding any subtree whose
    shape space exceeds `cap`. """
    edges, children, parent = build_tree(n, d)
    iso = iso_class(children, n)
    sz = shape_sizes(children, iso, n)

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
    # fold small factors into the packed-bit axis (see MERGE_SIZE)
    changed = True
    while changed:
        changed = False
        for r in sorted(roots, key=lambda r: sz[r]):
            free = 2*np.prod([sz[c] for c in children[r]], dtype=object) == sz[r]
            if (free and sz[r] <= MERGE_SIZE
                    and (1 << (len(expanded) + 1)) <= MERGE_B):
                roots.remove(r); expanded.append(r); roots.extend(children[r])
                changed = True
                break
    expanded.sort()
    # ASCENDING size: a factor's coupling pass runs over contiguous stretches of
    # `P_ax * prod(dims[ax+1:])` elements, so the small factors must come first
    # or their stretches degenerate to a few elements and the pass goes 5x
    # slower (measured).
    roots.sort(key=lambda r: sz[r])
    return edges, children, parent, iso, expanded, roots, sz


QUERIES = ('single_zero', 'single_one', 'all_zero')


def query_mask_of(n, marked, query):
    """ The query label `b`, as a bitmask, for each supported family.

    All three are fixed by `Stab(marked)` (`all_zero` by the whole of `Aut`),
    which is what licenses the lumping.  `single_zero` is this family's reported
    max-over-sites probe; `single_one` and `all_zero` are the two candidates
    `truemax.py` found the SAME sector's argmax over all `2^n` labels among --
    weight-one and all-zero -- so covering them gives the same-sector true max
    over that candidate family at every `n` the route reaches.
    """
    if query == 'all_zero':
        return 0
    if query == 'single_zero':
        return ((1 << n) - 1) ^ (1 << marked)
    if query == 'single_one':
        return 1 << marked
    raise ValueError(f'{query!r}: QUERIES is {QUERIES}')


def build(n, sector, marked, d=2, q=2, cap=SHAPE_CAP, verbose=False,
          query='single_zero'):
    """ Assemble the factorised layer for the query label `query` at site
    `marked` (`marked` is ignored, and may be None, for `all_zero`). """
    t0 = time.perf_counter()
    zero_query = (query == 'all_zero') or marked is None
    if zero_query:
        query = 'all_zero'
    mv = 0 if zero_query else marked
    edges, children, parent, iso, expanded, roots, sz = plan(n, d, mv, cap)
    shapes = shapes_for(children, iso, roots)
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

    n_terms = 0
    for ax, r in enumerate(roots, start=1):
        M, ne = internal_op(r, children, iso, shapes, k)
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
                np.add.at(bb, (idx, tgt), k[2*bi + bj, a])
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


# ------------------------------------------------------------- apply a layer
#
# EVERY TERM WRITES THROUGH A PREALLOCATED BUFFER.  The obvious spellings --
# `o += np.matmul(M, x)`, `o += v2 @ M_sparse` -- each allocate and first-touch
# a whole `dim`-sized temporary, and at `n = 30` (65M entries, 520 MB) that
# page-fault storm cost more than the arithmetic: the `m=42` dense term
# measured 0.66 s against ~0.15 s of actual flops.  So: the axis-0 term writes
# STRAIGHT into `out` (which is why `out` is never zeroed), sparse terms use
# `csr_matvecs`, which accumulates into its output argument in place, and the
# rest go through `F.scr`.
_BLK = 512                       # transpose block for the last-axis sparse term


def _csr_acc(M, X, Y):
    """ `Y += M @ X` in place, `M` csr, `X`/`Y` C-contiguous `(m, k)`.

    The contiguity assert is load-bearing, not decoration: `ravel()` on a
    strided slice silently returns a COPY, so `csr_matvecs` then accumulates
    into a temporary and this function becomes a no-op.  That is exactly the
    bug a `b1[:, :k]` block buffer produced, and it shows up only as a wrong
    number.
    """
    assert X.flags.c_contiguous and Y.flags.c_contiguous, '_csr_acc needs C order'
    _ST.csr_matvecs(M.shape[0], M.shape[1], X.shape[1],
                    M.indptr, M.indices, M.data, X.ravel(), Y.ravel())


def apply_layer(F, v, out, kern):
    """ `out = v @ (sum_e M_e)`, the UNNORMALISED one-layer transfer. """
    dims = F.dims
    scr = F.scr
    if F.bitop is not None:
        np.matmul(F.bitop, v.reshape(dims[0], -1), out=out.reshape(dims[0], -1))
    else:
        out[...] = 0.0
    for (ax, kind, M) in F.ops1:
        m = dims[ax]
        pre = int(np.prod(dims[:ax]))
        post = int(np.prod(dims[ax + 1:]))
        x = v.reshape(pre, m, post)
        o = out.reshape(pre, m, post)
        if kind == 'dense':
            np.matmul(M, x, out=scr.reshape(pre, m, post))
            o += scr.reshape(pre, m, post)
            continue
        MT, M0 = M
        if post > 1:
            for p in range(pre):
                _csr_acc(MT, x[p], o[p])
        else:                            # last axis: blocked transpose in cache
            v2 = v.reshape(pre, m)
            o2 = out.reshape(pre, m)
            for st in range(0, pre, _BLK):
                en = min(st + _BLK, pre)
                if en - st == _BLK and F.tbuf[0].shape[0] == m:
                    xb, yb = F.tbuf
                else:                        # ragged tail: its own small pair
                    xb = np.empty((m, en - st), v.dtype)
                    yb = np.empty((m, en - st), v.dtype)
                np.copyto(xb, v2[st:en].T)
                yb[...] = 0.0
                _csr_acc(MT, xb, yb)
                o2[st:en] += yb.T
    for (bp, ax) in F.couples:
        m = dims[ax]
        P = m >> 1
        mid = int(np.prod(dims[1:ax]))
        post = int(np.prod(dims[ax + 1:]))
        B = dims[0]
        lo = 1 << bp
        hi = B >> (bp + 1)
        xv = v.reshape(hi, 2, lo, mid, 2, P, post)
        ov = out.reshape(hi, 2, lo, mid, 2, P, post)
        sv = scr.reshape(hi, 2, lo, mid, 2, P, post)
        for bi in range(2):
            for bj in range(2):
                r = 2*bi + bj
                if not kern[r].any():
                    continue
                src = xv[:, bi, :, :, bj, :, :]
                tmp = None
                for a in range(4):
                    w = kern[r, a]
                    if w == 0.0:
                        continue
                    if w == 1.0:
                        ov[:, a >> 1, :, :, a & 1, :, :] += src
                        continue
                    if tmp is None or tmp[1] != w:
                        t = sv[:, bi, :, :, bj, :, :]
                        np.multiply(src, w, out=t)
                        tmp = (t, w)
                    ov[:, a >> 1, :, :, a & 1, :, :] += tmp[0]
    return out


def alloc_buffers(F, dtype):
    """ One `dim`-sized scratch, plus the two cache-sized transpose blocks the
    last-axis sparse term needs.  See `apply_layer`'s header. """
    F.scr = np.empty(F.dims, dtype=dtype)
    big = max([F.dims[ax] for ax, kind, _ in F.ops1 if kind == 'sparse'],
              default=1)
    F.tbuf = (np.empty((big, _BLK), dtype=dtype),
              np.empty((big, _BLK), dtype=dtype))


# --------------------------------------------------------------- the measure
def pi_mass(F, dtype=np.float64):
    """ Lumped Haar reference `pi_mass[o] = |o| pi(rep_o)` as a tensor. """
    n, q, sector, dims = F.n, F.q, F.sector, F.dims
    nb = len(F.expanded)
    bones = np.array([bin(x).count('1') for x in range(1 << nb)], np.int64)

    if sector == 'mixed':
        base = float(q*q - 1.0)
        gs = [base**(nb - bones)] + [
            base**(F.shapes[r].nv - F.shapes[r].ones)*F.shapes[r].mult
            for r in F.shape_roots]
        t = _outer(gs, dims, dtype)/(float(q)**(2*n) - 1.0)
        t[all_ones_index(F)] = 0.0
        return t

    if sector == 'same':
        a, b = (q + 1)/2.0, (q - 1)/2.0
        gs = [a**(nb - bones)*b**bones] + [
            a**(F.shapes[r].nv - F.shapes[r].ones)*b**F.shapes[r].ones
            * F.shapes[r].mult for r in F.shape_roots]
        D = float(q)**n
        Zc = D*(D + 1)/2 if F.query_parity == 0 else D*(D - 1)/2
        t = _outer(gs, dims, dtype)*(D/Zc)
        t *= _parity_mask(F, bones)
        return t
    raise ValueError(sector)


def _outer(gs, dims, dtype=np.float64):
    t = np.asarray(gs[0], np.float64)
    for g in gs[1:-1]:
        t = np.multiply.outer(t, np.asarray(g, np.float64))
    if len(gs) > 1:
        t = np.multiply.outer(t, np.asarray(gs[-1], np.float64)).astype(dtype,
                                                                       copy=False)
    else:
        t = t.astype(dtype, copy=False)
    return np.ascontiguousarray(t.reshape(dims))


def _parity_mask(F, bones):
    ps = [(bones & 1).astype(np.int8)] + [(F.shapes[r].ones & 1).astype(np.int8)
                                          for r in F.shape_roots]
    t = ps[0]
    for p in ps[1:]:
        t = np.bitwise_xor.outer(t, p)
    return (t.reshape(F.dims) == F.query_parity)


def all_ones_index(F):
    idx = [(1 << len(F.expanded)) - 1]
    for r in F.shape_roots:
        S = F.shapes[r]
        hit = np.flatnonzero(S.ones == S.nv)
        assert hit.size == 1
        idx.append(int(hit[0]))
    return tuple(idx)


def index_of(F, mask):
    idx = [int(sum(((mask >> v) & 1) << i for i, v in enumerate(F.expanded)))]
    for r in F.shape_roots:
        idx.append(int(canon(np.array([mask], np.int64), r,
                             F.children, F.iso, F.shapes)[0]))
    return tuple(idx)


# ------------------------------------------------------------------- driver
def depth_to_reach(Ts, Es, target):
    """ `exact_addstrong._depth_to_reach_cols`'s rule, one column. """
    Ts = np.asarray(Ts, float); Es = np.asarray(Es, float)
    idx = np.flatnonzero(Es <= target)
    if idx.size == 0:
        return None
    i = int(idx[0])
    if i == 0:
        return float(Ts[0])
    lo, hi = float(Es[i - 1]), float(Es[i])
    if lo <= 0.0 or hi <= 0.0:
        return float(Ts[i])
    f = (np.log(lo) - np.log(target))/(np.log(lo) - np.log(hi))
    return float(Ts[i - 1] + f*(Ts[i] - Ts[i - 1]))


def curve(n, sector, marked, d=2, q=2, tmax=TMAX, stop=STOP, budget=None,
          cap=SHAPE_CAP, verbose=True, report_every=60.0, dtype=np.float64,
          check=True, query='single_zero'):
    """ Propagate the deviation row and read off `T_reach(1e-3)`. """
    F = build(n, sector, marked, d=d, q=q, cap=cap, verbose=verbose, query=query)
    dt = np.dtype(dtype)
    alloc_buffers(F, dt)
    if dt != np.float64:
        for i, (ax, kind, M) in enumerate(F.ops1):
            if kind == 'dense':
                F.ops1[i] = (ax, kind, M.astype(dt))
            else:
                F.ops1[i] = (ax, kind, (M[0].astype(dt), M[1].astype(dt)))
        if F.bitop is not None:
            F.bitop = F.bitop.astype(dt)
    kern = edge_kernel(q, sector)
    pim = pi_mass(F, dt)
    if check:
        ssum = float(pim.sum())
        assert abs(ssum - 1.0) < 1e-5, f'pi_mass sums to {ssum}, not 1'
        u = np.empty_like(pim)
        apply_layer(F, pim, u, kern)
        u /= (n - 1)
        res = float(np.abs(u - pim).max()/max(float(pim.max()), 1e-300))
        tol = 1e-10 if dt == np.float64 else 1e-5
        assert res < tol, f'pi is not stationary: rel resid {res:.3e}'
    else:
        u = np.empty_like(pim)
    np.multiply(pim, -1.0, out=u)
    u[index_of(F, F.query_mask)] += 1.0
    del pim
    out = np.empty_like(u)
    scale = dtype(1.0/(n - 1))

    Ts, Es = [0], [float(np.abs(u).sum())]
    t0 = time.perf_counter()
    last = t0
    T, timed_out = 0, False
    while T < tmax:
        T += 1
        apply_layer(F, u, out, kern)
        out *= scale
        u, out = out, u
        e = float(np.abs(u).sum())
        Ts.append(T); Es.append(e)
        if check and (T & 63) == 0:
            # sum_a w_T(a) = 1 for every T, so the deviation's total mass is
            # identically 0.  Cheap, and it is the invariant that a silently
            # dropped transfer term breaks -- which is how a non-contiguous
            # `csr_matvecs` buffer was caught.
            drift = abs(float(u.sum()))/max(e, 1e-300)
            assert drift < (1e-6 if dt == np.float64 else 3e-2), (f'mass drift {drift:.3e} at T={T}: the layer '
                                  f'is not conserving mass')
        now = time.perf_counter()
        if verbose and (now - last) > report_every:
            last = now
            print(f'    n={n} {sector} {F.query} m={F.marked}: T={T} eps={e:.3e} '
                  f'({now-t0:.0f}s, {(now-t0)/T:.3f}s/layer)', flush=True)
        if e < stop:
            break
        if budget is not None and (now - t0) > budget:
            timed_out = True
            break
    wall = time.perf_counter() - t0
    Tr = depth_to_reach(Ts, Es, EPS_TARGET)
    if verbose:
        print(f'    n={n} {sector} {F.query} m={F.marked}: DONE T={T} eps={Es[-1]:.3e} '
              f'T_reach={Tr} wall={wall:.1f}s ({wall/max(T,1):.3f}s/layer)',
              flush=True)
    return dict(n=n, d=d, q=q, sector=sector, marked=F.marked, query=F.query,
                query_mask=F.query_mask, route='shape_lumped_exact', dim=F.dim, dims=list(F.dims),
                expanded=F.expanded, shape_roots=F.shape_roots,
                T_final=T, eps_final=Es[-1], timed_out=timed_out,
                wall_s=wall, s_per_layer=wall/max(T, 1),
                T_reach_0_001=Tr, dtype=str(np.dtype(dtype)))
