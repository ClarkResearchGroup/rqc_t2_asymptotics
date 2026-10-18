#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Weekend exact-data push for both brickwork cells (2026-10-16).  Cluster driver.

ROUTES (every output records route, exact label, wall, peak RSS, host):

  dense_classes   EXACT (float64, no truncation).  The brickwork row K^T(b,.) is a
                  function of label_class(b) alone (measured 0.0 spread, n<=11;
                  re-checked here on extra class members for every chunk), so
                  max over all 2^n labels = max over 2^(n/2) class representatives
                  (halved again by the chain reflection, validated).  Each
                  representative's deviation column  delta_b - pi  is propagated
                  densely with an in-place numba gate kernel, and rel / 2*TVD / diagonal
                  are read at every depth.  Same sector -> weak notions (all depths),
                  mixed sector -> strong notions (odd depths; A1 false at even).
                  This is a CERTIFIED max over all labels, so it also certifies (or
                  refutes) any candidate set.
  dense_single    EXACT.  One label (b=0, the anticoncentration label) on the full
                  2^n vector; n up to ~32.
  tn_classes      MPS (rtol 1e-11) class route of tn_curves.max_over_classes with the
                  n<=24 dense-readout cap lifted and the readout done on a depth
                  schedule.  NOT exact: truncated, error reported by comparison with
                  dense_classes at the overlap.

Usage: exact_push.py <mode> key=value ...   (see main()).
"""
import json
import os
import resource
import socket
import sys
import time

import numpy as np
import numba as nb

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                                    # noqa: E402

BW = os.path.join(_ROOT, 'families', 'brickwork')
Q = 2


def ens_of(cell):
    if cell == 'open':
        from families.brickwork.open_boundary import ensemble as E
    elif cell == 'periodic':
        from families.brickwork.periodic_boundary import ensemble as E
    else:
        raise ValueError(cell)
    return E


# ----------------------------------------------------------------- kernels
@nb.njit(inline='always')
def _apply4(V, i0, i1, i2, i3, W, c):
    for k in range(c):
        v0 = V[i0, k]; v1 = V[i1, k]; v2 = V[i2, k]; v3 = V[i3, k]
        V[i0, k] = W[0, 0]*v0 + W[0, 1]*v1 + W[0, 2]*v2 + W[0, 3]*v3
        V[i1, k] = W[1, 0]*v0 + W[1, 1]*v1 + W[1, 2]*v2 + W[1, 3]*v3
        V[i2, k] = W[2, 0]*v0 + W[2, 1]*v1 + W[2, 2]*v2 + W[2, 3]*v3
        V[i3, k] = W[3, 0]*v0 + W[3, 1]*v1 + W[3, 2]*v2 + W[3, 3]*v3


@nb.njit(parallel=True, cache=True)
def _gate(V, bi, bj, W):
    """ one disjoint-edge transfer, in place; bit positions bi (first site), bj. """
    N, c = V.shape
    lo = min(bi, bj); hi = max(bi, bj)
    mlo = (1 << lo) - 1; mhi = (1 << hi) - 1
    bit_i = 1 << bi; bit_j = 1 << bj
    for t in nb.prange(N >> 2):
        a = ((t >> lo) << (lo + 1)) | (t & mlo)
        a = ((a >> hi) << (hi + 1)) | (a & mhi)
        _apply4(V, a, a | bit_j, a | bit_i, a | bit_i | bit_j, W, c)


@nb.njit(parallel=True, cache=True)
def _gates_low(V, bis, bjs, W, B):
    """ several gates whose bits are all < B, fused per 2^B-row cache block. """
    N, c = V.shape
    nblk = N >> B
    for blk in nb.prange(nblk):
        base = blk << B
        for g in range(bis.shape[0]):
            bi = bis[g]; bj = bjs[g]
            lo = min(bi, bj); hi = max(bi, bj)
            mlo = (1 << lo) - 1; mhi = (1 << hi) - 1
            bit_i = 1 << bi; bit_j = 1 << bj
            for t in range(1 << (B - 2)):
                a = ((t >> lo) << (lo + 1)) | (t & mlo)
                a = ((a >> hi) << (hi + 1)) | (a & mhi)
                a += base
                _apply4(V, a, a | bit_j, a | bit_i, a | bit_i | bit_j, W, c)


@nb.njit(inline='always')
def _popc(x):
    x = x - ((x >> 1) & 0x5555555555555555)
    x = (x & 0x3333333333333333) + ((x >> 2) & 0x3333333333333333)
    x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0F
    return (x * 0x0101010101010101) >> 56


@nb.njit(parallel=True, cache=True)
def _func(V, P, par, nblk, rel, pos):
    N, c = V.shape
    blk = N // nblk
    for b in nb.prange(nblk):
        for k in range(c):
            rel[b, k] = 0.0
            pos[b, k] = 0.0
        for idx in range(b*blk, (b + 1)*blk):
            w = _popc(np.uint64(idx))
            for k in range(c):
                x = V[idx, k]
                if x > 0.0:
                    pos[b, k] += x
                p = P[par[k], w]
                if p > 0.0:
                    r = abs(x)/p
                    if r > rel[b, k]:
                        rel[b, k] = r


def ref_table(n, q, sector):
    """ P[parity, weight] = Haar-row value at a label of that weight (0 off support). """
    P = np.zeros((2, n + 1))
    D = float(q)**n
    for w in range(n + 1):
        if sector == 'mixed':
            v = (q*q - 1.0)**(n - w)/(float(q)**(2*n) - 1.0) if w < n else 0.0
            P[0, w] = P[1, w] = v
        else:
            tr = D*((q + 1)/2.0)**(n - w)*((q - 1)/2.0)**w
            for par in (0, 1):
                if w % 2 == par:
                    P[par, w] = tr/(D*(D + 1)/2 if par == 0 else D*(D - 1)/2)
    return P


def edges_bits(layer, n):
    gs = layer
    assert len(gs) == 1
    return [(n - 1 - i, n - 1 - j) for (i, j) in gs[0]]


class Engine:
    def __init__(self, ens, n, q, sector, rows, nthreads=None):
        self.n, self.q, self.sector = n, q, sector
        self.rows = [int(r) for r in rows]
        self.W = np.ascontiguousarray(K.edge_transfer(q, sector), dtype=np.float64)
        self.P = ref_table(n, q, sector)
        self.par = np.array([bin(r).count('1') & 1 if sector == 'same' else 0
                             for r in self.rows], dtype=np.int64)
        c = len(self.rows)
        self.c = c
        cyc = ens.layers(n)
        self.cyc = [edges_bits(L, n) for L in cyc]
        B = 13
        while B > 3 and (1 << B)*c*8 > 65536:
            B -= 1
        B = min(B, n)
        self.B = B
        self.plan = []
        for eb in self.cyc:
            low = [(a, b) for a, b in eb if max(a, b) < B]
            high = [(a, b) for a, b in eb if max(a, b) >= B]
            self.plan.append((np.array([a for a, b in low], dtype=np.int64),
                              np.array([b for a, b in low], dtype=np.int64), high))
        N = 1 << n
        pc = np.bitwise_count(np.arange(N, dtype=np.uint32 if n <= 32 else np.uint64)).astype(np.int8)
        V = np.empty((N, c))
        for k, r in enumerate(self.rows):
            V[:, k] = -self.P[self.par[k]][pc]
            V[r, k] += 1.0
        del pc
        self.V = V
        self.nblk = max(1, min(N >> 6, 4096))

    def step(self, T):
        """ apply layer number T (1-based): cycle position (T-1) % 2, t0 = 0. """
        lo_a, lo_b, high = self.plan[(T - 1) % len(self.plan)]
        if len(lo_a):
            _gates_low(self.V, lo_a, lo_b, self.W, self.B)
        for a, b in high:
            _gate(self.V, a, b, self.W)

    def read(self):
        rel = np.zeros((self.nblk, self.c)); pos = np.zeros((self.nblk, self.c))
        _func(self.V, self.P, self.par, self.nblk, rel, pos)
        diag = np.empty(self.c)
        for k, r in enumerate(self.rows):
            p = self.P[self.par[k], bin(r).count('1')]
            diag[k] = self.V[r, k]/p if p > 0 else np.nan
        return rel.max(0), pos.sum(0), diag


# ----------------------------------------------------------- class machinery
def class_reps_reflected(n, sector, periodic, reflect=True):
    """ class representatives, one per reflection-orbit of the wall pattern. """
    from families.brickwork import tn_curves as TC
    reps = TC.class_representatives(n, sector, periodic=periodic)
    if not reflect:
        return reps
    cls = {TC.label_class(n, b, sector, periodic): b for b in reps}
    out = []
    for key, b in cls.items():
        walls, idle = key
        rk = (tuple(reversed(walls)), idle)
        if rk == key or (walls <= rk[0]):
            out.append(b)
    return sorted(out)


def extra_members(n, sector, periodic, rep, rng):
    """ a different label of the same class as rep (for the class-function check). """
    from families.brickwork import tn_curves as TC
    key = TC.label_class(n, rep, sector, periodic)
    for _ in range(200):
        b = int(rng.integers(0, 1 << n))
        if b != rep and TC.label_class(n, b, sector, periodic) == key:
            if sector == 'mixed' and b == (1 << n) - 1:
                continue
            return b
    return None


def meta(extra=None):
    d = dict(host=socket.gethostname(),
             peak_rss_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6,
             numba_threads=nb.get_num_threads(), time=time.strftime('%F %T'))
    d.update(extra or {})
    return d


def dense_classes(cell, n, q, sector, chunk, nchunks, T, out, reflect=1, check=1):
    t0 = time.time()
    ens = ens_of(cell)
    periodic = cell == 'periodic'
    reps = class_reps_reflected(n, sector, periodic, bool(reflect))
    if sector == 'mixed':
        reps = [b for b in reps if b != (1 << n) - 1]
    sel = reps[chunk::nchunks]
    rng = np.random.default_rng(1234 + chunk)
    extras = []
    if check:
        for r in sel[:2] + sel[-1:]:
            e = extra_members(n, sector, periodic, r, rng)
            if e is not None:
                extras.append((r, e))
    rows = list(sel) + [e for _, e in extras]
    eng = Engine(ens, n, q, sector, rows)
    rel = np.zeros((T, len(rows))); pos = np.zeros_like(rel); dia = np.zeros_like(rel)
    tload = time.time() - t0
    for t in range(1, T + 1):
        eng.step(t)
        rel[t-1], pos[t-1], dia[t-1] = eng.read()
    ns = len(sel)
    # class-function check: extra member vs its representative (row functionals)
    dev = 0.0
    for j, (r, e) in enumerate(extras):
        i = sel.index(r)
        a, b = rel[:, i], rel[:, ns + j]
        m = a > 1e-12
        dev = max(dev, float(np.abs(a[m] - b[m]).max()/a[m].max()) if m.any() else 0.0)
    wall = time.time() - t0
    np.savez(out, rows=np.array(sel, dtype=np.int64), rel=rel[:, :ns], pos=pos[:, :ns],
             dia=dia[:, :ns], meta=json.dumps(meta(dict(
                 route='dense_classes', exact=True, label='exact float64, no truncation; '
                 'max over all 2^n labels via class reduction (class-function property '
                 'checked on extra members)',
                 cell=cell, n=n, q=q, sector=sector, chunk=chunk, nchunks=nchunks, T=T,
                 reflect=int(reflect), n_classes_total=len(reps), wall_s=wall,
                 setup_s=tload, class_function_dev=dev, ncols=len(rows), B=eng.B))))
    print(f'dense_classes {cell} n={n} {sector} chunk {chunk}/{nchunks} cols={len(rows)} '
          f'T={T} wall={wall:.1f}s classdev={dev:.2e} -> {out}', flush=True)


def dense_single(cell, n, q, T_cap, eps_stop, out, labels='0'):
    """ anticoncentration (label 0) + row functionals of one or more labels on
    the full vector.  labels: comma list, 'dom' = the cell's dominant label. """
    t0 = time.time()
    ens = ens_of(cell)
    lab = [int(ens.dominant_label(n)) if x == 'dom' else int(x) for x in labels.split(',')]
    eng = Engine(ens, n, q, 'same', lab)
    hist = []
    below = 0
    for t in range(1, T_cap + 1):
        t1 = time.time()
        eng.step(t)
        rel, pos, dia = eng.read()
        hist.append(dict(T=t, relative=rel.tolist(), additive=(2*pos).tolist(),
                         diag=dia.tolist(), layer_s=time.time() - t1))
        below = below + 1 if abs(dia[0]) < eps_stop else 0
        print(f'  T={t} diag0={dia[0]:.4e} rel={rel[0]:.4e} {time.time()-t1:.1f}s', flush=True)
        if below >= 3:
            break
    with open(out, 'w') as f:
        json.dump(dict(route='dense_single', exact=True,
                       label='exact float64 single-label propagation on the full 2^n vector, '
                             'same-sign sector, deviation gauge; anticoncentration = diag of '
                             'column 0 (label 0); relative/additive are row functionals of each '
                             'listed label (a lower bound on the max over labels unless that '
                             'label is the argmax)',
                       cell=cell, n=n, q=q, query_labels=lab, eps_stop=eps_stop,
                       curve=hist, wall_s=time.time() - t0, **meta()), f)
    print('wrote', out, flush=True)


# -------------------------------------------------------------- TN classes
def tn_classes(cell, n, q, sector, chunk, nchunks, T, stride, t_first, out, rtol=1e-11):
    """ MPS class route, readout only at T in schedule. NOT exact. """
    from families.brickwork import tn, tn_curves as TC
    t0 = time.time()
    ens = ens_of(cell)
    periodic = cell == 'periodic'

    def to_dense(self):                     # LabelMPS.to_dense without the n<=24 cap
        v = self.A[0]
        for s in range(1, self.n):
            v = np.tensordot(v, self.A[s], axes=(v.ndim - 1, 0))
        return v.reshape(-1)*np.exp(self.log_norm)
    tn.LabelMPS.to_dense = to_dense
    reps = class_reps_reflected(n, sector, periodic, True)
    if sector == 'mixed':
        reps = [b for b in reps if b != (1 << n) - 1]
    sel = reps[chunk::nchunks]
    trunc = tn.Truncation(rtol=rtol)
    modes = tn.closed_class_modes(n, q, sector)
    cyc = ens.layers(n)
    sched = [t for t in range(1, T + 1) if t >= t_first and (t - t_first) % stride == 0 or t == T]
    rel = np.zeros((len(sched), len(sel))); pos = np.zeros_like(rel)
    chi = 0
    for j, rep in enumerate(sel):
        state = tn.deviation_state(n, q, sector, rep).canonicalise(0)
        h = K.stationary(n, q, sector, bin(rep).count('1') & 1) if sector == 'same' else K.stationary(n, q, 'mixed')
        sup = h > 0
        hs = np.where(sup, h, 1.0)
        si = 0
        for t in range(1, T + 1):
            tn.apply_cycle(state, cyc, q, sector, 1, t0=(t - 1) % len(cyc), trunc=trunc, modes=None)
            state, _ = tn.reproject(state, modes, trunc)
            if si < len(sched) and t == sched[si]:
                d = state.to_dense()
                rel[si, j] = float(np.abs(np.where(sup, d/hs, 0.0)).max())
                pos[si, j] = float(np.maximum(d, 0.0).sum())
                si += 1
        print(f'  class {j+1}/{len(sel)} rep={rep} {time.time()-t0:.0f}s', flush=True)
    np.savez(out, rows=np.array(sel, dtype=np.int64), T=np.array(sched), rel=rel, pos=pos,
             meta=json.dumps(meta(dict(route='tn_classes', exact=False,
                 label=f'MPS truncated (rtol={rtol}), class-reduced max; NOT exact',
                 cell=cell, n=n, q=q, sector=sector, chunk=chunk, nchunks=nchunks, T=T,
                 stride=stride, t_first=t_first, wall_s=time.time() - t0))))
    print('wrote', out, flush=True)


def main():
    mode = sys.argv[1]
    kw = dict(a.split('=', 1) for a in sys.argv[2:])
    conv = {'n': int, 'q': int, 'chunk': int, 'nchunks': int, 'T': int, 'reflect': int,
            'check': int, 'T_cap': int, 'eps_stop': float, 'stride': int,
            't_first': int, 'rtol': float}
    kw = {k: conv.get(k, str)(v) for k, v in kw.items()}
    kw.setdefault('q', Q)
    if 'out' in kw:
        os.makedirs(os.path.dirname(os.path.abspath(kw['out'])), exist_ok=True)
    {'dense_classes': dense_classes, 'dense_single': dense_single,
     'tn_classes': tn_classes}[mode](**kw)


if __name__ == '__main__':
    main()
