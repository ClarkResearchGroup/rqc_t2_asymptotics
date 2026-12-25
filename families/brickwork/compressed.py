#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Compressed exact propagation for both brickwork families (even n).

FACT USED.  After a Haar-averaged covering layer every gated pair carries one of two
fixed pair distributions, selected by a one-bit label z of the pair
  same sector : z = XOR of the pair's input bits;  z=0 -> (00:p, 11:r),  z=1 -> (01:1/2, 10:1/2)
  mixed sector: z = AND of the pair's input bits;  z=0 -> (00:w0, 01:w1, 10:w1), z=1 -> (11:1)
so the whole row state is  q(a) = w(z(a)) * prod_pairs P(a_pair | z_pair),  w living on 2^(n/2)
(open, odd layer: 2^(n/2+1) with the two idle boundary bits) entries.  The layer-to-layer
transfer is a chain of local 4x4 maps (carry, z_k) -> (t, carry') -- the same in-place numba
kernels as the dense route -- and the readouts (max |d/H|, sum d^+) are closed-form sums over
the 2^(#pairs) pair choices per label.  EXACT (float64, no truncation); deviation gauge
(w - w_Haar) is carried, as in the dense route.

Basis A = pairs (2k,2k+1) (layer 1, 3, ...), basis B = pairs (2k+1,2k+2) (layer 2, 4, ...).
"""
import json
import math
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
from families.brickwork.exact_push import _gate, _gates_low         # noqa: E402  (in-place 4x4 kernels)


@nb.njit(inline='always')
def _popc(x):
    x = x - ((x >> 1) & 0x5555555555555555)
    x = (x & 0x3333333333333333) + ((x >> 2) & 0x3333333333333333)
    x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0F
    return (x * 0x0101010101010101) >> 56


@nb.njit(parallel=True, cache=True)
def _tile_ops(V, pL, r, W, nchunks):
    """ apply r sequential local ops (bits (pL+r-j, pL+r-j-1), j=0..r-1) tile by tile:
    each tile = the 2^(r+1) rows differing in bits pL..pL+r, kept in a local buffer (one memory pass). """
    N, c = V.shape
    nt = 1 << (r + 1)
    ncomb = N >> (r + 1)
    lomask = (1 << pL) - 1
    per = (ncomb + nchunks - 1)//nchunks
    for ch in nb.prange(nchunks):
        buf = np.empty((nt, c))
        for comb in range(ch*per, min(ncomb, (ch + 1)*per)):
            hi = comb >> pL
            lo = comb & lomask
            base = (hi << (pL + r + 1)) | lo
            for i in range(nt):
                row = base | (i << pL)
                for k in range(c):
                    buf[i, k] = V[row, k]
            for j in range(r):
                bi = r - j; bj = r - j - 1
                lo_b = bj; hi_b = bi
                mlo = (1 << lo_b) - 1; mhi = (1 << hi_b) - 1
                bit_i = 1 << bi; bit_j = 1 << bj
                for t in range(nt >> 2):
                    a = ((t >> lo_b) << (lo_b + 1)) | (t & mlo)
                    a = ((a >> hi_b) << (hi_b + 1)) | (a & mhi)
                    _apply4_buf(buf, a, a | bit_j, a | bit_i, a | bit_i | bit_j, W, c)
            for i in range(nt):
                row = base | (i << pL)
                for k in range(c):
                    V[row, k] = buf[i, k]


@nb.njit(inline='always')
def _apply4_buf(V, i0, i1, i2, i3, W, c):
    for k in range(c):
        v0 = V[i0, k]; v1 = V[i1, k]; v2 = V[i2, k]; v3 = V[i3, k]
        V[i0, k] = W[0, 0]*v0 + W[0, 1]*v1 + W[0, 2]*v2 + W[0, 3]*v3
        V[i1, k] = W[1, 0]*v0 + W[1, 1]*v1 + W[1, 2]*v2 + W[1, 3]*v3
        V[i2, k] = W[2, 0]*v0 + W[2, 1]*v1 + W[2, 2]*v2 + W[2, 3]*v3
        V[i3, k] = W[3, 0]*v0 + W[3, 1]*v1 + W[3, 2]*v2 + W[3, 3]*v3


# ------------------------------------------------------------------ local maps
def pair_dist(q, sector):
    """ Pd[z][lam][rho] = P(left bit lam, right bit rho | label z). """
    Pd = np.zeros((2, 2, 2))
    if sector == 'same':
        p, r = K.gate_weights(q)
        Pd[0, 0, 0], Pd[0, 1, 1] = p, r
        Pd[1, 0, 1] = Pd[1, 1, 0] = 0.5
    else:
        w1 = 1.0/(q*q + 1.0); w0 = (q*q - 1.0)/(q*q + 1.0)
        Pd[0, 0, 0], Pd[0, 0, 1], Pd[0, 1, 0] = w0, w1, w1
        Pd[1, 1, 1] = 1.0
    return Pd


def comb(sector, a, b):
    return a ^ b if sector == 'same' else a & b


def local_matrix(q, sector):
    """ M[2t+rho', 2rho+z] = sum_lam P(lam,rho'|z) [t = f(rho,lam)]. """
    Pd = pair_dist(q, sector)
    M = np.zeros((4, 4))
    for rho in (0, 1):
        for z in (0, 1):
            for lam in (0, 1):
                for rp in (0, 1):
                    t = comb(sector, rho, lam)
                    M[2*t + rp, 2*rho + z] += Pd[z, lam, rp]
    return np.ascontiguousarray(M)


@nb.njit(parallel=True, cache=True)
def _init_stat(V, off, half, k, par, mixed, p0, Ptab, m):
    """ V[off+z, k] = -w_pi^A(z) for all z (compressed Haar row, parity par). """
    for z in nb.prange(half):
        O = np.int64(_popc(np.uint64(z)))
        Z0 = m - O
        if mixed:
            h = Ptab[0, 2*O]
            V[off + z, k] = -(h/(p0**Z0)) if h > 0.0 else 0.0
        else:
            h = Ptab[par, O]
            V[off + z, k] = -(h/((p0**Z0)*(0.5**O))) if h > 0.0 else 0.0


# ------------------------------------------------------------------ readout
@nb.njit(parallel=True, cache=True)
def _read(V, mp, openB, par, Rt, St, nblk, rel, pos):
    """ V: (N, c) deviation weights.  Per label (O ones among mp pairs, ie idle bits set) the
    maximum over pair choices of |d|/H and the sum of d^+ are  |x|*Rt[par,ie,O]  and
    x^+ * St[ie,O]  (tables from read_tables, built from the closed-form pair choices). """
    N, c = V.shape
    blk = N // nblk
    for b in nb.prange(nblk):
        for k in range(c):
            rel[b, k] = 0.0
            pos[b, k] = 0.0
        for idx in range(b*blk, (b + 1)*blk):
            if openB:
                lab = (idx >> 1) & ((1 << mp) - 1)
                ie = (idx & 1) + ((idx >> (mp + 1)) & 1)
            else:
                lab = idx
                ie = 0
            O = np.int64(_popc(np.uint64(lab)))
            sv = St[ie, O]
            for k in range(c):
                x = V[idx, k]
                if x > 0.0:
                    pos[b, k] += x*sv
                r = abs(x)*Rt[par[k], ie, O]
                if r > rel[b, k]:
                    rel[b, k] = r


def read_tables(n, mp, sector, Pd, Ptab):
    """ Rt[par, ie, O] = max_j prob(j)/H(w), St[ie, O] = sum_j mult(j) prob(j), for a label with
    O ones-pairs and Z0 = mp - O zero-pairs, ie idle bits set (0..2).
      same : j zero-pairs take (11): w = 2j+O+ie, prob p^(Z0-j) r^j 2^-O, mult C(Z0,j) 2^O
      mixed: j zero-pairs take a weight-1 option: w = 2O+j+ie, prob w0^(Z0-j) w1^j, mult C(Z0,j) 2^j """
    mixed = sector == 'mixed'
    p0, p1 = (Pd[0, 0, 0], Pd[0, 0, 1]) if mixed else (Pd[0, 0, 0], Pd[0, 1, 1])
    Rt = np.zeros((2, 3, mp + 1)); St = np.zeros((3, mp + 1))
    for ie in range(3):
        for O in range(mp + 1):
            Z0 = mp - O
            for j in range(Z0 + 1):
                if mixed:
                    w = 2*O + j + ie; mult = math.comb(Z0, j)*2.0**j; pr = p0**(Z0 - j)*p1**j
                else:
                    w = 2*j + O + ie; mult = math.comb(Z0, j)*2.0**O; pr = p0**(Z0 - j)*p1**j*0.5**O
                St[ie, O] += mult*pr
                for par in range(2):
                    h = Ptab[par, w] if w <= n else 0.0
                    if h > 0.0:
                        Rt[par, ie, O] = max(Rt[par, ie, O], pr/h)
    return Rt, St


@nb.njit(parallel=True, cache=True)
def _fold_open_BA(V, W, mm):
    """ open, B->A final: V axes (..., rho, e) with mm = number of leading bits; W[h*2+s] = sum_e V[h*4+rho*2+e], s=f(rho,e) """
    N, c = V.shape
    H = N >> 2
    for h in nb.prange(H):
        for k in range(c):
            for s in range(2):
                W[2*h + s, k] = 0.0
        for rho in range(2):
            for e in range(2):
                s = (rho ^ e) if mm == 0 else (rho & e)
                for k in range(c):
                    W[2*h + s, k] += V[4*h + 2*rho + e, k]


@nb.njit(parallel=True, cache=True)
def _fold_cyc(V, W, mm):
    """ periodic final combine: V axes (lam, t_0..t_{m-2}, rho), N = 2^(m+1);
    W[t_0..t_{m-2}, s] = sum_{lam,rho: f(rho,lam)=s} V[lam,t..,rho]. """
    N, c = V.shape
    m1 = N >> 2                               # 2^(m-1) = number of (t_0..t_{m-2})
    top = N >> 1
    for h in nb.prange(m1):
        for k in range(c):
            W[2*h, k] = 0.0
            W[2*h + 1, k] = 0.0
        for lam in range(2):
            for rho in range(2):
                s = (rho ^ lam) if mm == 0 else (rho & lam)
                for k in range(c):
                    W[2*h + s, k] += V[lam*top + 2*h + rho, k]


class CEngine:
    """ columns = input rows given as A-basis label patterns z (m-bit ints, bit m-1-k = pair k). """

    def __init__(self, cell, n, q, sector, zrows):
        assert n % 2 == 0 and n >= 6
        self.cell, self.n, self.q, self.sector = cell, n, q, sector
        self.m = m = n//2
        self.periodic = cell == 'periodic'
        self.mixed = 1 if sector == 'mixed' else 0
        self.zrows = [int(z) for z in zrows]
        self.c = c = len(self.zrows)
        self.M = local_matrix(q, sector)
        self.par = np.array([bin(z).count('1') & 1 if sector == 'same' else 0 for z in self.zrows],
                            dtype=np.int64)
        # reference table H[parity][weight]
        from families.brickwork.exact_push import ref_table
        self.Ptab = ref_table(n, q, sector)
        self.Ctab = np.array([[math.comb(a, b) if b <= a else 0 for b in range(m + 2)]
                              for a in range(m + 2)], dtype=np.float64)
        Pd = pair_dist(q, sector)
        if sector == 'same':
            self.p0, self.p1 = Pd[0, 0, 0], Pd[0, 1, 1]
        else:
            self.p0, self.p1 = Pd[0, 0, 0], Pd[0, 0, 1]
        self.tabs = {mm: read_tables(n, mm, sector, Pd, self.Ptab) for mm in (m, m - 1)}
        self.dummy = 1 if self.mixed else 0
        self.half = 1 << m
        B = 13
        while B > 3 and (1 << B)*c*8 > 65536:
            B -= 1
        self.B = min(B, m + 1)
        # initial state (layer 1, basis A): delta_z - w_pi^A, stored in the dummy half of a (2^(m+1), c) array
        self.V = np.zeros((1 << (m + 1), c))
        self.basis = 'A'
        off = self.half if self.mixed else 0
        for k, z in enumerate(self.zrows):
            _init_stat(self.V, off, self.half, k, int(self.par[k]), self.mixed, self.p0, self.Ptab, m)
            self.V[off + z, k] += 1.0
        self.W = np.empty((self.half, c))
        self.t = 1

    # -- stationary vector pushed to the compressed basis (zero off-support)
    def stationary_A(self):
        m, n = self.m, self.n
        z = np.arange(self.half, dtype=np.uint64)
        O = np.array([bin(int(x)).count('1') for x in range(self.half)]) if m <= 22 else None
        if O is None:
            O = _popcount_vec(z)
        Z0 = m - O
        out = np.zeros((2, self.half))
        for par in (0, 1):
            if self.sector == 'same':
                h = self.Ptab[par][O]
                den = (self.p0**Z0)*(0.5**O)
                out[par] = np.where(h > 0, h/den, 0.0)
            else:
                h = self.Ptab[0][2*O]
                out[par] = np.where(h > 0, h/(self.p0**Z0), 0.0)
        return out

    def stationary_B_open(self):
        """ open B basis: index = (e_L, t_0..t_{m-2}, e_R) with m+1 bits. """
        m = self.m
        N = 1 << (m + 1)
        idx = np.arange(N, dtype=np.uint64)
        eL = (idx >> np.uint64(m)) & np.uint64(1)
        eR = idx & np.uint64(1)
        lab = (idx >> np.uint64(1)) & np.uint64((1 << (m - 1)) - 1)
        O = _popcount_vec(lab)
        Z0 = (m - 1) - O
        ie = (eL + eR).astype(np.int64)
        out = np.zeros((2, N))
        for par in (0, 1):
            if self.sector == 'same':
                h = self.Ptab[par][O + ie]
                den = (self.p0**Z0)*(0.5**O)
                out[par] = np.where(h > 0, h/den, 0.0)
            else:
                h = self.Ptab[0][2*O + ie]
                out[par] = np.where(h > 0, h/(self.p0**Z0), 0.0)
        return out

    # -- transitions
    def _sweep(self, nops):
        m = self.m
        # tile size: 2^(r+1) rows x c columns x 8 B <= ~128 KB
        r = 1
        while r < 9 and (1 << (r + 2))*self.c*8 <= 131072:
            r += 1
        nch = nb.get_num_threads()*8
        k = 0
        while k < nops:
            rr = min(r, nops - k)
            pL = m - k - rr
            if rr >= 1 and (1 << (rr + 1)) <= self.V.shape[0]:
                _tile_ops(self.V, pL, rr, self.M, nch)
            k += rr
        return
        m = self.m
        high, lowa, lowb = [], [], []
        for k in range(nops):
            bi, bj = m - k, m - k - 1
            if max(bi, bj) < self.B:
                lowa.append(bi); lowb.append(bj)
            else:
                high.append((bi, bj))
        for bi, bj in high:
            _gate(self.V, bi, bj, self.M)
        if lowa:
            _gates_low(self.V, np.array(lowa, dtype=np.int64), np.array(lowb, dtype=np.int64),
                       self.M, self.B)

    def step(self):
        """ advance from layer t to t+1. """
        m = self.m
        if self.basis == 'A' or self.periodic:
            # A->B (or periodic either way): dummy carry already in place
            self._sweep(m)
            if self.periodic:
                _fold_cyc(self.V, self.W, self.mixed)
                self.V[...] = 0.0
                off = self.half if self.mixed else 0
                self.V[off:off + self.half] = self.W
                self.basis = 'B' if self.basis == 'A' else 'A'
            else:
                self.basis = 'B'
        else:
            self._sweep(m - 1)
            _fold_open_BA(self.V, self.W, self.mixed)
            self.V[...] = 0.0
            off = self.half if self.mixed else 0
            self.V[off:off + self.half] = self.W
            self.basis = 'A'
        self.t += 1

    def read(self):
        m = self.m
        c = self.c
        if self.basis == 'B' and not self.periodic:
            return self._call_read(self.V, m - 1, 1)       # idle bits e_L (MSB), e_R (LSB)
        off = self.half if self.mixed else 0
        return self._call_read(self.V[off:off + self.half], m, 0)

    def _call_read(self, sub, mp, openB):
        N = sub.shape[0]
        nblk = max(1, min(N >> 5, 4096))
        rel = np.zeros((nblk, self.c)); pos = np.zeros((nblk, self.c))
        Rt, St = self.tabs[mp]
        _read(sub, mp, openB, self.par, Rt, St, nblk, rel, pos)
        return rel.max(0), pos.sum(0)

    def diag0(self):
        """ anticoncentration: K^T(0,0)/H(0,0) - 1 for the all-zero label (same sector, input z=0
        columns only; output a=0 is index 0 in every basis, pair prob p each). """
        assert self.sector == 'same'
        npairs = self.m - 1 if (self.basis == 'B' and not self.periodic) else self.m
        return self.V[0, :]*(self.p0**npairs)/self.Ptab[self.par, 0]


def _popcount_vec(x):
    x = x.astype(np.uint64)
    out = np.zeros(x.shape, dtype=np.int64)
    for s in range(0, 64):
        out += ((x >> np.uint64(s)) & np.uint64(1)).astype(np.int64)
        if s > 40 and not (x >> np.uint64(s + 1)).any():
            break
    return out


# ---------------------------------------------------------- label -> z pattern
def z_of_label(n, sector, b):
    z = 0
    for k in range(n//2):
        hi = (b >> (n - 1 - 2*k)) & 1
        lo = (b >> (n - 2 - 2*k)) & 1
        z = (z << 1) | ((hi ^ lo) if sector == 'same' else (hi & lo))
    return z


def run(cell, n, q, sector, zrows, T, every=1):
    eng = CEngine(cell, n, q, sector, zrows)
    rel = np.full((T, len(zrows)), np.nan); pos = np.full_like(rel, np.nan)
    for t in range(1, T + 1):
        if t > 1:
            eng.step()
        if t % every == 0 or t == T:
            rel[t-1], pos[t-1] = eng.read()
    return rel, 2.0*pos, eng
