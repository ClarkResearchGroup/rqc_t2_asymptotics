#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact `S_k^m`-lumped rows for `graphs/clique_path`, built as DIRECT TENSOR
CONTRACTIONS on the orbit coordinate -- no label enumeration, so this reaches
every `(m, k)` in `ensemble.routes()`, `(7, 7)` (`n=49`) included, at the same
`(k+1)^m` / `(k+1)^{m-1}*2k` cost the module docstring in `ensemble.py`
promises (`PATTERN.md` item 10: carry masses, name the coordinate).

WHY NOT `shared.orbits.build_lumped_chain`.  That route (used to VALIDATE this
one, see `validate_against_generic`/`validate_against_dense` below) discovers
orbits by `canonical_labels`, which enumerates all `2^n` labels -- exactly the
cost this family's whole point is to avoid past `n ~ 26`.  What replaces it
here is possible only because the orbit coordinate is known in closed form
(weight vectors) rather than discovered: `stab_orbits`/`build_lumped_chain`
are the right tool when the orbit structure is opaque, and this file is the
right tool when it factors into small per-clique pieces.

STATE TENSOR.  One axis per clique, EXCEPT the distinguished clique (if any,
for a single-zero-in-clique-j query) contributes TWO axes -- `s` (its special
site's own bit, size 2) and `wp` (the weight of its other `k-1` sites, size
`k`) -- rather than one combined size-`2k` axis, so that an edge type touching
only one of the two (e.g. the `special-generic` inter-clique edges, which
never move `wp`) is a plain single- or dual-axis contraction instead of a
partial slice of a combined axis.  A GENERIC clique contributes one axis of
size `k+1` (its own weight `w_c`).

`|E|`-MIXTURE, PER EDGE TYPE.  One layer draws one edge uniformly from `|E|`
and applies the Haar two-site kernel (`shared.kernels.edge_kernel`) to it.
Edges partition into a handful of TYPES by what population(s) they draw from
(`build_terms`), and within one type every edge behaves
identically after lumping, so the layer's action is
`d' = sum_type (count_type / |E|) * (type's local contraction of d)` -- a
short sum of O(m) small dense contractions, never an explicit `(N, N)`
matrix. Two population shapes appear:

  - SAME POOL, two sites drawn WITHOUT replacement (intra-clique edges,
    generic or the regular-regular sub-type of a distinguished clique):
    `_build_T_intra` -- the sampled pair's joint bit distribution is
    hypergeometric in the pool's weight.
  - TWO DIFFERENT POOLS, one site from each, INDEPENDENT (inter-clique edges,
    and the special-regular sub-type of a distinguished clique's own intra
    edges, since the special site is a single fixed identity and the "other"
    site is drawn from the remaining `k-1`, a different population): each
    side's bit is Bernoulli in that side's own weight (or deterministic for
    the special site), and the two are independent because they are disjoint
    populations -- `_build_joint`.

DEVIATION GAUGE (`PATTERN.md` item 12): the propagated quantity throughout is
`d = m - pi`, `pi` the orbit-lumped Haar row (closed form, `_pi_mass`, RANK-1
across clique axes since same-sector/mixed-sector `pi(a)` depends on `a` only
through its total Hamming weight -- see that function's docstring). `d`
propagates by the SAME per-type contraction as the mass (stationarity makes
`pi` a fixed point of every linear step), so `eps(T) = sum|d_T|` on the live
(`pi > 0`) orbits is `shared.solvers.exact_l1_curve`'s `2*TVD` on the nose.
"""

import os
import sys
import time
from math import comb

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                          # noqa: E402
from shared import solvers as SV                          # noqa: E402
from families.graphs.clique_path import ensemble as E      # noqa: E402

Q = 2
EPS = 1e-3


# ---------------------------------------------------------- local matrices
def _build_T_intra(pool, Ker):
    """ `(pool+1, pool+1)` transition on a SINGLE pool's weight: draw 2
    distinct sites without replacement (hypergeometric), apply `Ker`, read
    the new weight. `pool < 2` (no such edge exists) returns the identity. """
    D = pool + 1
    T = np.zeros((D, D))
    if pool < 2:
        np.fill_diagonal(T, 1.0)
        return T
    denom = pool * (pool - 1)
    for w in range(D):
        p11 = w * (w - 1) / denom
        p10 = w * (pool - w) / denom
        p00 = (pool - w) * (pool - w - 1) / denom
        rowdist = (p00, p10, p10, p11)
        for row in range(4):
            pr = rowdist[row]
            if pr == 0.0:
                continue
            ps_row = (row >> 1) + (row & 1)
            for col in range(4):
                kval = Ker[row, col]
                if kval == 0.0:
                    continue
                ps_col = (col >> 1) + (col & 1)
                w2 = w - ps_row + ps_col
                T[w, w2] += pr * kval
    return T


def _build_joint(Ker, dom_l, prob_l, upd_l, dom_r, prob_r, upd_r):
    """ `(dom_l, dom_r, dom_l, dom_r)` joint transition for one edge drawing
    ONE site each from two INDEPENDENT populations (different cliques, or a
    distinguished clique's fixed special site against its separate `k-1`
    regular pool). `prob_*(x)` is `P(bit=1 | coordinate x)`; `upd_*(x, b, a)`
    the new coordinate given the drawn bit `b` and the kernel's output `a`. """
    J = np.zeros((dom_l, dom_r, dom_l, dom_r))
    for xl in range(dom_l):
        pl = prob_l(xl)
        distl = (1.0 - pl, pl)
        for xr in range(dom_r):
            pr = prob_r(xr)
            distr = (1.0 - pr, pr)
            for bl in (0, 1):
                wl = distl[bl]
                if wl == 0.0:
                    continue
                for br in (0, 1):
                    wr = distr[br]
                    if wr == 0.0:
                        continue
                    row = 2 * bl + br
                    base = wl * wr
                    for col in range(4):
                        kval = Ker[row, col]
                        if kval == 0.0:
                            continue
                        al, ar = col >> 1, col & 1
                        xl2 = upd_l(xl, bl, al)
                        xr2 = upd_r(xr, br, ar)
                        J[xl, xr, xl2, xr2] += base * kval
    return J


def _generic_prob(k):
    return lambda w: w / k


def _generic_upd(w, b, a):
    return w - b + a


# ------------------------------------------------------------- axis layout
class Layout:
    """ Maps clique index -> tensor axis (or axis PAIR for the distinguished
    clique), and the full tensor `shape`. """

    def __init__(self, m, k, distinguished):
        self.m, self.k, self.j = m, k, distinguished
        axes = []
        pos = {}
        for c in range(m):
            if c == distinguished:
                pos[c] = ('sw', len(axes), len(axes) + 1)
                axes += [2, k]
            else:
                pos[c] = ('w', len(axes))
                axes.append(k + 1)
        self.shape = tuple(axes)
        self.pos = pos

    def w_axis(self, c):
        kind, a = self.pos[c][0], self.pos[c][1]
        assert kind == 'w', c
        return a

    def sw_axes(self, c):
        kind, a, b = self.pos[c]
        assert kind == 'sw', c
        return a, b


# --------------------------------------------------------------- transport
def _apply1(d, axis, T):
    """ `d' = d @_axis T` (`T[x,x']`, contract `d`'s `axis` against `T`'s
    axis 0). `np.tensordot` handles the (possibly non-leading) axis directly
    -- MUCH faster in practice than a manual `moveaxis`-then-`reshape`
    (measured ~5x at `n=49`, `sammy-speedster`'s territory but pinned here
    since it changes what `t_max` this family can afford): a `reshape` after
    `moveaxis` forces an actual copy whenever the moved axis was not already
    leading, which `tensordot`'s own internal transpose avoids paying twice.
    """
    new = np.tensordot(d, T, axes=([axis], [0]))
    return np.moveaxis(new, -1, axis)


def _apply2(d, axes, J):
    """ `d' = d @_{axes} J` (`J[xl,xr,xl',xr']`), same `tensordot` reasoning
    as `_apply1`. """
    a0, a1 = axes
    new = np.tensordot(d, J, axes=([a0, a1], [0, 1]))
    return np.moveaxis(new, [-2, -1], [a0, a1])


def build_terms(m, k, q, sector, distinguished=None):
    """ `(layout, terms, n_edges)`: `terms` is a list of `(axes, T_or_J,
    weight)`, `weight = count_type / n_edges`, `axes` a 1- or 2-tuple of
    tensor axis indices and `T_or_J` the matching `(D,D)` or `(D,D,D,D)`
    array from `_build_T_intra`/`_build_joint`. Applying every term via
    `_apply1`/`_apply2` and summing IS one layer's action on the deviation
    (or mass) tensor.
    """
    layout = Layout(m, k, distinguished)
    Ker = K.edge_kernel(q, sector)
    n_edges = m * comb(k, 2) + (m - 1) * k * k
    terms = []
    counted = 0

    T_generic = _build_T_intra(k, Ker)
    for c in range(m):
        if c == distinguished:
            continue
        terms.append(((layout.w_axis(c),), T_generic, comb(k, 2)))
        counted += comb(k, 2)

    if distinguished is not None:
        j = distinguished
        s_ax, wp_ax = layout.sw_axes(j)
        # special-regular: special site fixed, one of the k-1 regulars drawn
        prob_s = lambda s: float(s)                     # noqa: E731
        upd_s = lambda s, b, a: a                        # noqa: E731
        prob_wp = (lambda w: w / (k - 1)) if k > 1 else (lambda w: 0.0)
        upd_wp = lambda w, b, a: w - b + a                # noqa: E731
        J_sr = _build_joint(Ker, 2, prob_s, upd_s, k, prob_wp, upd_wp)
        n_sr = k - 1
        if n_sr > 0:
            terms.append(((s_ax, wp_ax), J_sr, n_sr))
            counted += n_sr
        # regular-regular: pool k-1, single axis wp
        T_rr = _build_T_intra(k - 1, Ker)
        n_rr = comb(k - 1, 2)
        if n_rr > 0:
            terms.append(((wp_ax,), T_rr, n_rr))
            counted += n_rr

    for c in range(m - 1):
        right = c + 1
        n_this = k * k
        if c == distinguished:
            s_ax, wp_ax = layout.sw_axes(c)
            r_ax = layout.w_axis(right)
            prob_s = lambda s: float(s)                   # noqa: E731
            upd_s = lambda s, b, a: a                      # noqa: E731
            J_sg = _build_joint(Ker, 2, prob_s, upd_s,
                                k + 1, _generic_prob(k), _generic_upd)
            terms.append(((s_ax, r_ax), J_sg, k))
            counted += k
            prob_wp = (lambda w: w / (k - 1)) if k > 1 else (lambda w: 0.0)
            upd_wp = lambda w, b, a: w - b + a              # noqa: E731
            J_rg = _build_joint(Ker, k, prob_wp, upd_wp,
                                k + 1, _generic_prob(k), _generic_upd)
            n_rg = k * (k - 1)
            if n_rg > 0:
                terms.append(((wp_ax, r_ax), J_rg, n_rg))
            counted += n_rg
        elif right == distinguished:
            l_ax = layout.w_axis(c)
            s_ax, wp_ax = layout.sw_axes(right)
            prob_s = lambda s: float(s)                    # noqa: E731
            upd_s = lambda s, b, a: a                       # noqa: E731
            J_gs = _build_joint(Ker, k + 1, _generic_prob(k), _generic_upd,
                                2, prob_s, upd_s)
            terms.append(((l_ax, s_ax), J_gs, k))
            counted += k
            prob_wp = (lambda w: w / (k - 1)) if k > 1 else (lambda w: 0.0)
            upd_wp = lambda w, b, a: w - b + a               # noqa: E731
            J_gr = _build_joint(Ker, k + 1, _generic_prob(k), _generic_upd,
                                k, prob_wp, upd_wp)
            n_gr = k * (k - 1)
            if n_gr > 0:
                terms.append(((l_ax, wp_ax), J_gr, n_gr))
            counted += n_gr
        else:
            l_ax = layout.w_axis(c)
            r_ax = layout.w_axis(right)
            J_gg = _build_joint(Ker, k + 1, _generic_prob(k), _generic_upd,
                                k + 1, _generic_prob(k), _generic_upd)
            terms.append(((l_ax, r_ax), J_gg, n_this))
            counted += n_this

    assert counted == n_edges, (counted, n_edges, m, k, distinguished)
    terms = [(axes, T, cnt / n_edges) for axes, T, cnt in terms]
    return layout, terms, n_edges


def step(d, terms):
    out = np.zeros_like(d)
    for axes, T, weight in terms:
        if len(axes) == 1:
            out += weight * _apply1(d, axes[0], T)
        else:
            out += weight * _apply2(d, axes, T)
    return out


# ------------------------------------------------------------------- pi
def _pi_mass(layout, m, k, q, sector, b_weight_total, distinguished=None,
             b_parity=None):
    """ The orbit-lumped Haar row, as a RANK-1 tensor across clique axes.

    `same`: `pi(a) prop ((q+1)/2)^{n-|a|} * ((q-1)/2)^{|a|}`, restricted to
    `|a|`'s parity matching the query `b`'s -- both factors and the
    combinatorial orbit count `C(pool, w)` depend on `a` only through each
    clique's own weight, so `pi` factors clique-by-clique; only the PARITY
    restriction is a joint (whole-tensor) condition, applied last as a mask.
    `mixed`: `pi(a) prop (q^2-1)^{n-|a|}`, `a != all-ones` (zeroed after
    building, then the whole tensor renormalized to sum 1 -- this reproduces
    `shared.kernels.stationary`'s own `row/row.sum()` without needing its
    `2^n`-sized array: both start from the same per-site product form).
    """
    # per-SITE factor f(bit): same sector f(0)=(q+1)/2, f(1)=(q-1)/2;
    # mixed sector f(0)=q^2-1, f(1)=1 (pi(a) prop base^{n-|a|}, |a| = #ones).
    if sector == 'same':
        f0, f1 = (q + 1) / 2.0, (q - 1) / 2.0
    else:
        f0, f1 = float(q * q - 1), 1.0

    vecs = []
    for c in range(m):
        if c == distinguished:
            v_s = np.array([f0, f1])                    # special site alone
            wts = np.arange(k)
            v_wp = np.array([comb(k - 1, w) for w in wts]) * \
                f0 ** (k - 1 - wts) * f1 ** wts
            vecs.append(v_s)
            vecs.append(v_wp)
        else:
            ws = np.arange(k + 1)
            v = np.array([comb(k, w) for w in ws]) * \
                f0 ** (k - ws) * f1 ** ws
            vecs.append(v)

    pi = vecs[0]
    for v in vecs[1:]:
        pi = np.multiply.outer(pi, v)
    pi = pi.reshape(layout.shape)

    if sector == 'same':
        total_w = _total_weight_tensor(layout, m, k, distinguished)
        mask = (total_w % 2) == (b_parity % 2)
        pi = np.where(mask, pi, 0.0)
    else:
        all_ones_idx = _all_ones_index(layout, m, k, distinguished)
        pi[all_ones_idx] = 0.0

    pi /= pi.sum()
    return pi


def _total_weight_tensor(layout, m, k, distinguished):
    tw = np.zeros((), dtype=np.int64)
    axes_sizes = []
    for c in range(m):
        if c == distinguished:
            s_ax, wp_ax = layout.sw_axes(c)
            v_s = np.arange(2)
            v_wp = np.arange(k)
            axes_sizes.append((s_ax, v_s))
            axes_sizes.append((wp_ax, v_wp))
        else:
            w_ax = layout.w_axis(c)
            axes_sizes.append((w_ax, np.arange(k + 1)))
    axes_sizes.sort()
    out = axes_sizes[0][1].copy().astype(np.int64)
    for _, v in axes_sizes[1:]:
        out = np.add.outer(out, v)
    return out.reshape(layout.shape)


def _all_ones_index(layout, m, k, distinguished):
    idx = [0] * len(layout.shape)
    for c in range(m):
        if c == distinguished:
            s_ax, wp_ax = layout.sw_axes(c)
            idx[s_ax] = 1
            idx[wp_ax] = k - 1
        else:
            idx[layout.w_axis(c)] = k
    return tuple(idx)


def _zero_state_index(layout, m, k, distinguished):
    """ All-zero label (used only for the `b=0` query: the distinguished
    clique never applies there). """
    idx = [0] * len(layout.shape)
    return tuple(idx)


def _single_zero_index(layout, m, k, j):
    """ The single-zero-in-clique-j label's own orbit: special site 0, its
    k-1 clique-mates all 1, every other clique all-ones. """
    idx = [0] * len(layout.shape)
    for c in range(m):
        if c == j:
            s_ax, wp_ax = layout.sw_axes(c)
            idx[s_ax] = 0
            idx[wp_ax] = k - 1
        else:
            idx[layout.w_axis(c)] = k
    return tuple(idx)


# --------------------------------------------------------------------- run
def run_b0(m, k, q=Q, sector='same', t_max=4000, stop=1e-4, eps=EPS):
    layout, terms, n_edges = build_terms(m, k, q, sector, distinguished=None)
    b_idx = _zero_state_index(layout, m, k, None)
    pi = _pi_mass(layout, m, k, q, sector, 0, distinguished=None, b_parity=0)
    return _propagate(layout, terms, pi, b_idx, t_max, stop, eps)


def run_single_zero(m, k, j, q=Q, sector='same', t_max=4000, stop=1e-4,
                     eps=EPS):
    layout, terms, n_edges = build_terms(m, k, q, sector, distinguished=j)
    b_idx = _single_zero_index(layout, m, k, j)
    n = E.n_qubits(m, k)
    pi = _pi_mass(layout, m, k, q, sector, n - 1, distinguished=j,
                  b_parity=(n - 1) % 2)
    return _propagate(layout, terms, pi, b_idx, t_max, stop, eps)


def _propagate(layout, terms, pi, b_idx, t_max, stop, eps):
    d = -pi.copy()
    d[b_idx] += 1.0
    live = pi > 0.0
    T_l, E_l = [], []
    t0 = time.perf_counter()
    for t in range(1, t_max + 1):
        d = step(d, terms)
        d -= d.sum() * pi
        v = float(np.abs(d[live]).sum())
        T_l.append(t)
        E_l.append(v)
        if v < stop:
            break
    wall = time.perf_counter() - t0
    T_arr, E_arr = np.array(T_l, float), np.array(E_l, float)
    reached = bool(E_arr[-1] < eps)
    T_reach = SV.depth_to_reach(T_arr, E_arr, eps) if reached else None
    n_orbits = int(pi.size)
    return dict(T=T_arr, E=E_arr, T_reach=T_reach, n_orbits=n_orbits,
                wall_s=wall, reached=reached)


# ------------------------------------------------------------- validation
def _dense_curve(m, k, sector, b, q=Q, tmax=400, stop=1e-9):
    """ The `dense_2n` reference curve (`exact_addstrong.py`'s route, inlined
    so validation needs no results on disk). """
    n = E.n_qubits(m, k)
    spec = E.layers(n, m, k)
    kind = SV.LAYER_KIND[E.LAYER_RULE]
    matvec, steps = SV.layer_matvec(spec, kind, n, q, sector)
    assert steps == 1
    if sector == 'same':
        pi = K.stationary(n, q, 'same', int(bin(b).count('1')) & 1)
    else:
        pi = K.stationary(n, q, 'mixed')
    return SV.exact_l1_curve(matvec, pi, b, tmax, stop=stop)


def validate_against_dense(cases=((2, 2), (3, 3), (2, 4), (4, 2)),
                            tol=1e-12, verbose=True):
    """ `lumped.py`'s direct route against `exact_row`/`exact_l1_curve`'s
    dense `2^n` route, at every `(m,k)` in `cases`, both sectors, `b=0` and
    a single-zero label in clique 0 -- the gate `ensemble.py`'s
    `stab_orbit_lumped_generic` route docstring promises. """
    ok = True
    for m, k in cases:
        n = E.n_qubits(m, k)
        for sector in ('same', 'mixed'):
            Td, Ed = _dense_curve(m, k, sector, 0)
            res = run_b0(m, k, sector=sector, t_max=len(Td), stop=1e-9,
                        eps=EPS)
            L = min(len(Ed), len(res['E']))
            diff = float(np.max(np.abs(Ed[:L] - res['E'][:L])))
            ok &= diff < tol
            if verbose:
                print(f'  b=0       (m,k)=({m},{k}) {sector:5s}: '
                      f'max|dense-lumped|={diff:.3e}')
            site = 0
            b = ((1 << n) - 1) ^ (1 << (n - 1 - site))
            Td2, Ed2 = _dense_curve(m, k, sector, b)
            res2 = run_single_zero(m, k, 0, sector=sector, t_max=len(Td2),
                                   stop=1e-9, eps=EPS)
            L2 = min(len(Ed2), len(res2['E']))
            diff2 = float(np.max(np.abs(Ed2[:L2] - res2['E'][:L2])))
            ok &= diff2 < tol
            if verbose:
                print(f'  single-zero(m,k)=({m},{k}) {sector:5s}: '
                      f'max|dense-lumped|={diff2:.3e}')
    return ok


def validate_against_generic(cases=((2, 2), (3, 3), (2, 4), (4, 2)),
                              tol=1e-12, verbose=True):
    """ `lumped.py`'s direct route against `shared.orbits.stab_orbits` +
    `build_lumped_chain` on the SAME `S_k^m` generators (`ensemble.
    sk_generators`), at every `(m,k)` in `cases`, both sectors -- the generic
    orbit-discovery route this family's direct construction replaces for
    `n > 26` (see `ensemble.py`'s `stab_orbit_lumped_generic` route entry).
    Compares the `eps(T)` curve, not orbit-by-orbit (the two routes number
    their orbits differently; `eps(T)` is the invariant that has to agree). """
    from shared.orbits import stab_orbits, build_lumped_chain

    ok = True
    for m, k in cases:
        n = E.n_qubits(m, k)
        gens = E.sk_generators(n, m, k)
        for sector in ('same', 'mixed'):
            for label, b, run_fn, run_args in (
                ('b=0', 0, run_b0, (m, k)),
                ('single-zero', ((1 << n) - 1) ^ (1 << (n - 1)),
                 run_single_zero, (m, k, 0))):
                reps, counts, orbit_of, stab = stab_orbits(n, gens, b)
                chain = build_lumped_chain(n, list(E.edges(n, m, k)), stab,
                                           Q, sector, b)
                b_orbit = int(chain.orbit_of[b])
                d = np.zeros(len(reps))
                d[b_orbit] = 1.0
                d -= chain.pi_mass
                live = chain.pi_mass > 0.0
                T_g, E_g = [], []
                for t in range(1, 401):
                    d = d @ chain.M
                    v = float(np.abs(d[live]).sum())
                    T_g.append(t)
                    E_g.append(v)
                    if v < 1e-9:
                        break
                res = run_fn(*run_args, sector=sector, t_max=len(T_g),
                            stop=1e-9, eps=EPS)
                Lc = min(len(E_g), len(res['E']))
                diff = float(np.max(np.abs(np.array(E_g[:Lc])
                                           - res['E'][:Lc])))
                ok &= diff < tol
                if verbose:
                    print(f'  {label:12s}(m,k)=({m},{k}) {sector:5s}: '
                          f'generic n_orbits={len(reps)} direct '
                          f'n_orbits={res["n_orbits"]} '
                          f'max|generic-direct|={diff:.3e}')
    return ok


#: `routes()`'s instances -- see `ensemble.py`.
INSTANCES = [(2, 2), (3, 3), (4, 4), (5, 5), (6, 6), (7, 7),
             (2, 4), (4, 2), (3, 5), (5, 3), (2, 8), (8, 2)]


def run_battery(t_max=800, stop=1e-4, eps=EPS, instances=INSTANCES,
                 verbose=True):
    """ `additive_strong` `T_reach(1e-3)` for every `(m,k)` in `instances`,
    both sectors, `b=0` and single-zero at the end clique (`j=0`) and at an
    interior clique (`j=(m-1)//2`, same as `j=0` when `m<=2` -- no interior
    clique exists, and the two cliques are symmetric by the path's own
    reflection). Returns a list of row dicts, one per (m,k,sector,label). """
    rows = []
    for m, k in instances:
        n = E.n_qubits(m, k)
        mid = (m - 1) // 2
        for sector in ('same', 'mixed'):
            r0 = run_b0(m, k, sector=sector, t_max=t_max, stop=stop, eps=eps)
            rows.append(dict(m=m, k=k, n=n, sector=sector, label='b=0',
                             clique=None, **r0))
            if verbose:
                print(f'm={m} k={k} n={n:3d} {sector:5s} b=0        '
                      f'T_reach={r0["T_reach"]} orbits={r0["n_orbits"]} '
                      f'wall={r0["wall_s"]:.2f}s')

            for label, j in (('single-zero end', 0),
                             ('single-zero mid', mid)):
                if j == 0 and label == 'single-zero mid' and m <= 2:
                    continue
                r = run_single_zero(m, k, j, sector=sector, t_max=t_max,
                                    stop=stop, eps=eps)
                rows.append(dict(m=m, k=k, n=n, sector=sector, label=label,
                                 clique=j, **r))
                if verbose:
                    print(f'm={m} k={k} n={n:3d} {sector:5s} '
                          f'{label:16s} T_reach={r["T_reach"]} '
                          f'orbits={r["n_orbits"]} wall={r["wall_s"]:.2f}s')
    return rows


def _results_path():
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, 'additive_strong_battery.json')


def _append_rows(rows):
    import json
    path = _results_path()
    existing = []
    if os.path.exists(path):
        with open(path) as f:
            existing = json.load(f)
    for r in rows:
        rr = dict(r)
        rr['T'] = None
        rr['E_final'] = float(r['E'][-1])
        del rr['E']
        existing.append(rr)
    with open(path, 'w') as f:
        json.dump(existing, f, indent=1)
    print(f'wrote {path} ({len(existing)} rows total)')


if __name__ == '__main__':
    if len(sys.argv) > 2 and sys.argv[1] == 'one':
        # ONE (m,k) instance per process -- keeps each invocation well under
        # the per-run compute budget instead of one long-running process
        # covering every instance in `routes()`.
        m, k = int(sys.argv[2]), int(sys.argv[3])
        rows = run_battery(instances=[(m, k)])
        _append_rows(rows)
    elif len(sys.argv) > 1 and sys.argv[1] == 'battery':
        rows = run_battery()
        _append_rows(rows)
    else:
        print('direct route vs dense (2^n) reference, tol=1e-12:')
        ok1 = validate_against_dense()
        print('\ndirect route vs shared.orbits generic route, tol=1e-12:')
        ok2 = validate_against_generic()
        print(f'\nALL PASS: {ok1 and ok2}')
