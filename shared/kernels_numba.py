#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
A fused single-pass `numba` kernel for edge-averaged layers -- the same
operator `shared.kernels.apply_layer` computes for `graphs/*` (`LAYER_RULE =
'edge_averaged'`: `gatesets = [[e] for e in edges]`, a uniform mixture over
single-edge gate sets), reimplemented as one `@njit` loop over the flat `2^n`
state instead of `_spread`'s per-edge `moveaxis` + strided-`+=` passes.

WHY THIS EXISTS.  `families/graphs/random_regular/optimizations.md`'s speed
audit (F-rr-speed-3, 2026-09-02) profiled `K._spread`'s per-edge term loop at
95.6% of the exact dense route's wall and measured a ~3x per-term dispatch
overhead versus one full-array op of the same element count, but could not
prototype a fused kernel because `numba` was not installed. It now is
(`environment.yml`); this module is that prototype, restricted on purpose to
the one layer rule it was profiled on (`edge_averaged` -- `graphs/*`, NOT
`brickwork/*` or `perfect_matching`, whose gate sets are multi-edge products).

SCOPE, DELIBERATELY NARROW.  `apply_layer_numba` accepts exactly the
edge-averaged shape of `gatesets` (`[[e] for e in edges]`, i.e. every gate set
here is a single edge) and rejects anything else -- a multi-edge gate set
would need the ping-pong scratch `_spread` uses for a PRODUCT within one gate
set, which this module does not implement.  It is not a drop-in replacement
for `shared.kernels.apply_layer` in general, only for the families that
declare `LAYER_RULE = 'edge_averaged'`.

CONVENTION, unchanged from `shared.kernels`: `S` has shape `(2,)*n` (one
column) or `(2,)*n + (L,)` (a batch of `L` columns, trailing axis, the
`maxsite_row` shape), site `i` is axis `i`, and under the standard row-major
`reshape`/`ravel` correspondence axis `i`'s bit sits at position `n-1-i` of
the flat label integer -- so a flat index's bit at position `n-1-i` IS the
site-`i` label, matching `single_zero_label`'s and every driver's label
convention with no re-encoding at this boundary.

THE ARITHMETIC.  For one edge `(i, j)` with bit positions `p_i = n-1-i`,
`p_j = n-1-j`, every output flat label `lab` already carries its own site-`i`
and site-`j` bits (`dst = (bit_{p_i} << 1) | bit_{p_j}`) as PART of `lab` --
the two bits the edge acts on are also the two bits that distinguish `lab`
from `lab`'s "other bits" (`lab` with those two positions cleared).  So

    out[lab] = sum_src K[dst, src] * S[other | (src bits at p_i, p_j)]

is the entire per-edge, per-output-element computation, `K = edge_transfer =
edge_kernel.T` (the column-stochastic form `_spread` already uses).  Looping
`lab` outermost and edges innermost computes the FULL `(1/|E|) sum_e (...)`
for one output element in one pass with no intermediate buffer at all --
`_spread`'s two-buffer ping-pong existed only for multi-edge PRODUCTS within
one gate set, which does not arise here (every gate set is one edge).

DETERMINISM UNDER `parallel=True`.  `prange` is taken over `lab`, the
output-index axis; each output element sums its own edges in the SAME fixed
order (the order `edges` was given) whether or not the loop is threaded, so
threading changes wall time only, not summation order or rounding.  That is
the exactness `PATTERN.md`/`CONVENTIONS.md` requires before a `parallel=True`
path may be used at all; measured to 1e-14 relative equal to the
`parallel=False` path in `tests/test_kernels_numba.py`.

WHAT WAS NOT CHANGED.  Nothing under `shared/kernels.py`, `shared/solvers.py`
or `families/graphs/random_regular/` -- a seed run is in progress against
those files.  This module is additive and imports `shared.kernels` read-only
(`edge_transfer`, for the 4x4 edge kernel).  Integration into
`shared.kernels.apply_layer` behind a flag is proposed, not applied -- see
`families/graphs/random_regular/optimizations.md`.
"""

import numpy as np
from numba import njit, prange

from . import kernels as K


# --------------------------------------------------------------- edge setup
def _extract_edges(gatesets):
    """ `gatesets` must be the `edge_averaged` shape: one edge per gate set,
    uniformly mixed (`probs=None` in `apply_layer` terms).  Anything else
    (a multi-edge gate set, or non-uniform `probs`) is out of scope -- see
    the module docstring -- and raises rather than silently doing the wrong
    sum. """
    edges = []
    for g in gatesets:
        g = list(g)
        if len(g) != 1:
            raise ValueError(
                f'apply_layer_numba only implements edge-averaged layers '
                f'(LAYER_RULE = "edge_averaged": every gate set is a single '
                f'edge); got a gate set with {len(g)} edges: {g}. Multi-edge '
                f'gate sets (brickwork/*, perfect_matching) need the '
                f'scratch-buffer product shared.kernels._spread implements '
                f'and are not supported here.')
        i, j = g[0]
        if i == j:
            raise ValueError(f'degenerate edge {g[0]}')
        edges.append((int(i), int(j)))
    if not edges:
        raise ValueError('a layer needs at least one gate set')
    return edges


def _infer_n(edges):
    """ `n` from the edges themselves: every vertex 0..n-1 of a connected
    graph (every ensemble this module is used on -- `path`, `hypercube`,
    `random_regular`, ...) appears in at least one edge, so `1 + max site
    index` recovers `n` without a separate argument, matching
    `shared.solvers.spec_sites`'s approach for the same reason (families do
    not agree on how `n` is spelled as an argument). """
    return 1 + max(v for e in edges for v in e)


def _bit_positions(edges, n):
    ei = np.array([e[0] for e in edges], dtype=np.int64)
    ej = np.array([e[1] for e in edges], dtype=np.int64)
    return (n - 1 - ei).astype(np.int64), (n - 1 - ej).astype(np.int64)


# ------------------------------------------------------------- njit kernels
#
# Four variants (single-column / batched) x (serial / parallel prange over
# the output label `lab`).  `fastmath=False` throughout: reassociating this
# sum is exactly the "bit-identity" tradeoff the 2026-08-30 `apply_layer`
# allocation fix already characterized (worst |old-new| 3.55e-15), and this
# module's own exactness test is the gate for it, not an assumption.

@njit(cache=True, fastmath=False)
def _kernel_single(Sflat, out_flat, pis, pjs, Kmat, num_edges):
    N = Sflat.shape[0]
    scale = 1.0 / num_edges
    for lab in range(N):
        acc = 0.0
        for e in range(num_edges):
            p_i = pis[e]
            p_j = pjs[e]
            bi = (lab >> p_i) & 1
            bj = (lab >> p_j) & 1
            dst = (bi << 1) | bj
            other = lab & ~((1 << p_i) | (1 << p_j))
            s = 0.0
            for src in range(4):
                w = Kmat[dst, src]
                if w != 0.0:
                    si = src >> 1
                    sj = src & 1
                    src_full = other | (si << p_i) | (sj << p_j)
                    s += w * Sflat[src_full]
            acc += s
        out_flat[lab] = scale * acc


@njit(cache=True, fastmath=False, parallel=True)
def _kernel_single_parallel(Sflat, out_flat, pis, pjs, Kmat, num_edges):
    N = Sflat.shape[0]
    scale = 1.0 / num_edges
    for lab in prange(N):
        acc = 0.0
        for e in range(num_edges):
            p_i = pis[e]
            p_j = pjs[e]
            bi = (lab >> p_i) & 1
            bj = (lab >> p_j) & 1
            dst = (bi << 1) | bj
            other = lab & ~((1 << p_i) | (1 << p_j))
            s = 0.0
            for src in range(4):
                w = Kmat[dst, src]
                if w != 0.0:
                    si = src >> 1
                    sj = src & 1
                    src_full = other | (si << p_i) | (sj << p_j)
                    s += w * Sflat[src_full]
            acc += s
        out_flat[lab] = scale * acc


@njit(cache=True, fastmath=False)
def _kernel_batched(Sflat, out_flat, pis, pjs, Kmat, num_edges):
    N = Sflat.shape[0]
    Lc = Sflat.shape[1]
    scale = 1.0 / num_edges
    for lab in range(N):
        for col in range(Lc):
            acc = 0.0
            for e in range(num_edges):
                p_i = pis[e]
                p_j = pjs[e]
                bi = (lab >> p_i) & 1
                bj = (lab >> p_j) & 1
                dst = (bi << 1) | bj
                other = lab & ~((1 << p_i) | (1 << p_j))
                s = 0.0
                for src in range(4):
                    w = Kmat[dst, src]
                    if w != 0.0:
                        si = src >> 1
                        sj = src & 1
                        src_full = other | (si << p_i) | (sj << p_j)
                        s += w * Sflat[src_full, col]
                acc += s
            out_flat[lab, col] = scale * acc


@njit(cache=True, fastmath=False, parallel=True)
def _kernel_batched_parallel(Sflat, out_flat, pis, pjs, Kmat, num_edges):
    N = Sflat.shape[0]
    Lc = Sflat.shape[1]
    scale = 1.0 / num_edges
    for lab in prange(N):
        for col in range(Lc):
            acc = 0.0
            for e in range(num_edges):
                p_i = pis[e]
                p_j = pjs[e]
                bi = (lab >> p_i) & 1
                bj = (lab >> p_j) & 1
                dst = (bi << 1) | bj
                other = lab & ~((1 << p_i) | (1 << p_j))
                s = 0.0
                for src in range(4):
                    w = Kmat[dst, src]
                    if w != 0.0:
                        si = src >> 1
                        sj = src & 1
                        src_full = other | (si << p_i) | (sj << p_j)
                        s += w * Sflat[src_full, col]
                acc += s
            out_flat[lab, col] = scale * acc


# ---------------------------------------------------------------- the public API
def apply_layer_numba(S, gatesets, q, sector, out=None, parallel=False):
    """ SAME signature/semantics as `shared.kernels.apply_layer`, restricted
    to edge-averaged layers (see module docstring for why).  `S` shape
    `(2,)*n` or `(2,)*n + (L,)`; `out`, if given, must not be `S` (same
    aliasing guard `apply_layer` has -- every output element reads possibly
    every input element, so writing over `S` would silently return neither
    the old nor the new kernel) and must be C-contiguous (so the internal
    `reshape` to `(N,)`/`(N, L)` is a view and the kernel's writes land in
    the caller's array, not a throwaway copy).

    `parallel=True` dispatches to the `prange`-over-output-label kernels;
    exact to 1e-14 relative against the serial path (see
    `tests/test_kernels_numba.py`), never applied by default -- caller's
    choice, per the module docstring's determinism note.
    """
    if out is not None and out is S:
        raise ValueError(
            'out is S: every output element reads possibly every input '
            'element, so writing the result over S would return a kernel '
            'that is neither the old one nor the new one and would not '
            'raise. Pass a different buffer.')
    edges = _extract_edges(gatesets)
    n = _infer_n(edges)
    shape_n = (2,) * n
    if S.shape == shape_n:
        batched = False
    elif S.shape[:-1] == shape_n:
        batched = True
    else:
        raise ValueError(
            f'apply_layer_numba: S.shape {S.shape} matches neither '
            f'{shape_n} (single column) nor {shape_n + ("L",)} (batched) '
            f'for n={n} inferred from the gate sets')

    N = 1 << n
    Kmat = np.ascontiguousarray(K.edge_transfer(q, sector), dtype=np.float64)
    pis, pjs = _bit_positions(edges, n)
    num_edges = len(edges)

    if out is None:
        out = np.zeros_like(S)
    if not out.flags['C_CONTIGUOUS']:
        raise ValueError('apply_layer_numba: out must be C-contiguous')

    if batched:
        L = S.shape[-1]
        Sflat = np.ascontiguousarray(S).reshape(N, L)
        out_flat = out.reshape(N, L)
        kern = _kernel_batched_parallel if parallel else _kernel_batched
    else:
        Sflat = np.ascontiguousarray(S).reshape(N)
        out_flat = out.reshape(N)
        kern = _kernel_single_parallel if parallel else _kernel_single

    kern(Sflat, out_flat, pis, pjs, Kmat, num_edges)
    return out
