#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cayley_anti_lib.py -- exact Aut-lumped anticoncentration curves for the
degree-3 Cayley tree (and incomplete versions), reusing shape_lumped.py.

shape_lumped.py handles rooted trees with <= 2 children per vertex.  The
Cayley tree rooted at its centre has 3 isomorphic children there.  This module
re-implements the four functions that carry that assumption (shape_sizes,
shapes_for, canon, build_tree) for any number of children, groups isomorphic
children into multisets (colex ranking), and patches them into shape_lumped.
Binary trees (d=2) run through the same code and are checked against the
existing exact data.

Anticoncentration (same sector, all-zero query, q given):
    anti(T) = K^T(0,0)/pi(0) - 1 = u[query orbit]/pi_mass[query orbit]
with u = w_T - pi the deviation, w_0 = delta_{all-zero}.  T is in gates
(one random edge per layer, layer = (1/(n-1)) sum_e K_e).

Tree selector: d=2 -> binary BFS fill (ensemble._build); d=3 -> Cayley tree:
the centre takes up to 3 children, every other vertex takes 2 (or 1 if only one
vertex is left), BFS order.  Even n -> leaf pairs only.
"""
import os
import sys
import time
import itertools
from math import comb

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from families.graphs.tree import shape_lumped as SL            # noqa: E402
from shared.kernels import edge_kernel                         # noqa: E402

_orig_build_tree = SL.build_tree


# ------------------------------------------------------------------ trees
def cayley_tree(n):
    """ (edges, children, parent): centre 0 with <=3 children, others <=2, BFS. """
    if n < 2:
        raise ValueError('n >= 2')
    children = [[] for _ in range(n)]
    parent = [-1]*n
    edges = []
    queue, qi, nxt = [0], 0, 1
    while nxt < n:
        v = queue[qi]; qi += 1
        k = min(3 if v == 0 else 2, n - nxt)
        for _ in range(k):
            children[v].append(nxt); parent[nxt] = v
            edges.append((v, nxt)); queue.append(nxt); nxt += 1
    return edges, children, parent


def _build_tree(n, d=2):
    if d == 3:
        return cayley_tree(n)
    return _orig_build_tree(n, d)


# ------------------------------------------------------- generalised shapes
def _groups(ch, iso):
    """ children grouped by isomorphism class, groups ordered by class id. """
    g = {}
    for c in ch:
        g.setdefault(iso[c], []).append(c)
    return [g[k] for k in sorted(g)]


def _csize(M, m):
    return comb(M + m - 1, m)


def _colex_rank(sorted_cols):
    """ rank of nondecreasing tuples (rows = positions) by Sum C(a_i+i-1, i). """
    r = np.zeros(sorted_cols[0].shape, np.int64)
    for i, a in enumerate(sorted_cols, start=1):
        a = a.astype(np.int64)
        if i == 1:
            r += a
        elif i == 2:
            r += (a + 1)*a//2
        elif i == 3:
            r += (a + 2)*(a + 1)*a//6
        else:
            raise NotImplementedError('more than 3 isomorphic children')
    return r


def shape_sizes(children, iso, n):
    sz = [0]*n
    for u in range(n - 1, -1, -1):
        ch = children[u]
        if not ch:
            sz[u] = 2
            continue
        P = 1
        for g in _groups(ch, iso):
            P *= _csize(sz[g[0]], len(g))
        sz[u] = 2*P
    return sz


def _multinomial_factor(cols):
    """ m!/prod(cnt!) for each multiset (cols sorted ascending, rows=positions) """
    m = len(cols)
    if m == 1:
        return np.ones(cols[0].shape, np.int64)
    if m == 2:
        return np.where(cols[0] == cols[1], 1, 2).astype(np.int64)
    if m == 3:
        a, b, c = cols
        eq_ab, eq_bc = (a == b), (b == c)
        return np.where(eq_ab & eq_bc, 1, np.where(eq_ab | eq_bc, 3, 6)).astype(np.int64)
    raise NotImplementedError


def shapes_for(children, iso, roots):
    need = set()
    for r in roots:
        need.update(SL.subtree_vertices(children, r))
    shapes = {}
    for u in sorted(need, reverse=True):
        ch = children[u]
        ub = np.int64(1) << u
        if not ch:
            shapes[u] = SL.Shape(u, 1, 2, 1, np.ones(2, np.int64),
                                 np.array([0, 1], np.int64),
                                 np.array([0, ub], np.int64))
            continue
        P, nv = 1, 1
        m1 = np.ones(1, np.int64); o1 = np.zeros(1, np.int64); r1 = np.zeros(1, np.int64)
        for g in _groups(ch, iso):
            m = len(g)
            s = shapes[g[0]]
            M = s.size
            nv += sum(shapes[c].nv for c in g)
            if m == 1:
                gm, go, gr = s.mult, s.ones, s.rep
                gP = M
            else:
                combos = np.array(list(itertools.combinations_with_replacement(range(M), m)),
                                  dtype=np.int64)
                cols = [combos[:, i] for i in range(m)]
                rank = _colex_rank(cols)
                gP = _csize(M, m)
                order = np.empty(gP, np.int64)
                order[rank] = np.arange(gP)
                cols = [c[order] for c in cols]
                gm = _multinomial_factor(cols)
                go = np.zeros(gP, np.int64); gr = np.zeros(gP, np.int64)
                for c in cols:
                    gm = gm*s.mult[c]
                    go = go + s.ones[c]
                    gr = gr | s.rep[c]
            if m > 1:
                # each child has its own vertex ids; isomorphic subtrees share
                # the same shape enumeration, so copy j uses child g[j]'s reps
                gr = np.zeros(gP, np.int64)
                for j, c in enumerate(g):
                    gr = gr | shapes[c].rep[cols[j]]
            m1 = np.repeat(m1, gP)*np.tile(gm, P)
            o1 = np.repeat(o1, gP) + np.tile(go, P)
            r1 = np.repeat(r1, gP) | np.tile(gr, P)
            P *= gP
        shapes[u] = SL.Shape(u, nv, 2*P, P,
                             np.tile(m1, 2).astype(np.int64),
                             np.concatenate([o1, o1 + 1]).astype(np.int64),
                             np.concatenate([r1, r1 | ub]).astype(np.int64))
    return shapes


def canon(masks, root, children, iso, shapes):
    code = {}
    for w in SL.subtree_vertices(children, root):
        bit = ((masks >> w) & 1).astype(np.int64)
        ch = children[w]
        if not ch:
            code[w] = bit
            continue
        idx = np.zeros(masks.shape, np.int64)
        for g in _groups(ch, iso):
            m = len(g)
            M = shapes[g[0]].size
            cs = [code.pop(c) for c in g]
            if m == 1:
                gi = cs[0]
            else:
                cs = np.sort(np.stack(cs), axis=0)
                gi = _colex_rank([cs[i] for i in range(m)])
            idx = idx*_csize(M, m) + gi
        code[w] = bit*shapes[w].P + idx
    return code[root]


def install():
    SL.build_tree = _build_tree
    SL.shape_sizes = shape_sizes
    SL.shapes_for = shapes_for
    SL.canon = canon


install()


# --------------------------------------------------------------- the curve
def anti_curve(n, d, q=2, tstop=None, stop=1e-6, budget=550.0, cap=SL.SHAPE_CAP,
               verbose=True):
    """ anti(T) for T = 0.. until anti < stop (or budget).  Returns dict. """
    t0 = time.perf_counter()
    F = SL.build(n, 'same', None, d=d, q=q, cap=cap, verbose=verbose,
                 query='all_zero')
    SL.alloc_buffers(F, np.float64)
    kern = edge_kernel(q, 'same')
    pim = SL.pi_mass(F, np.float64)
    assert abs(float(pim.sum()) - 1.0) < 1e-9, float(pim.sum())
    qidx = SL.index_of(F, F.query_mask)
    pi_q = float(pim[qidx])
    u = -pim.copy()
    u[qidx] += 1.0
    # stationarity check
    chk = np.empty_like(pim)
    SL.apply_layer(F, pim, chk, kern)
    chk /= (n - 1)
    res = float(np.abs(chk - pim).max()/pim.max())
    assert res < 1e-10, f'pi not stationary: {res}'
    out = np.empty_like(u)
    scale = 1.0/(n - 1)
    anti = [float(u[qidx])/pi_q]
    tb = time.perf_counter()
    timed_out = False
    T = 0
    while anti[-1] > stop:
        T += 1
        SL.apply_layer(F, u, out, kern)
        out *= scale
        u, out = out, u
        anti.append(float(u[qidx])/pi_q)
        if T > 20000:
            break
        if (time.perf_counter() - tb) > budget:
            timed_out = True
            break
    wall = time.perf_counter() - t0
    return dict(n=n, d=d, q=q, dim=int(F.dim), dims=[int(x) for x in F.dims],
                T_final=T, timed_out=timed_out, wall_s=wall,
                anti=anti, pi_q=pi_q)


def crossing(anti, eps):
    a = np.asarray(anti)
    idx = np.flatnonzero(a <= eps)
    if idx.size == 0:
        return None
    i = int(idx[0])
    if i == 0:
        return 0.0
    lo, hi = a[i - 1], a[i]
    f = (np.log(lo) - np.log(eps))/(np.log(lo) - np.log(hi))
    return float(i - 1 + f)
