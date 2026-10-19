#!/usr/bin/env python3
"""
dualmc_run.py -- Monte Carlo of the additive-strong error eps(t) itself on complete
binary trees, through the exact uncovered-set duality (duality_check.py,
diag_path_tight.md sec. 4).

Conventions.  Heap labels, root 0, edge e = child v (1..n-1) joins (v-1)//2 and v.
One gate = one uniformly random edge; t = gates/(n-1).  bit 1 = identity.
eps(t) = sum_b |P_t(b) - pi(b)|  (L1 = 2 TV; the convention of
results/cutoff_test Es and of count_tv2's e^{-yh} crossings).

Dual rule (derived and checked in `kernel`).  Per gate on edge (u,v): if
exactly one endpoint is in I, then w.p. q^2/(q^2+1) both leave I, else both
join I.  Otherwise nothing.  I = {} and I = V are absorbing.

Estimator.  For b != all-identity,
    g_t(b) = h_t(b) - 1 = c' sum_I P(I_t = I) [H(b,I) - e(I)],
    c' = q^2/(q^2-1) (1 - r^n),  r = 1/q^2,  e(I) = E_pi H(., I) = (1 - r^{n-|I|})/(1 - r^n),
which is exact because E_pi g = 0, and both absorbing states contribute 0.  So only
alive (non-absorbed) dual paths enter.  Since E_pi g = 0, eps = 2 E_pi[g^-].
Dual paths are run with population control: at stage boundaries every alive path
is split into s copies of weight w/s, each copy moved by an independent random
tree automorphism fixing the probe (the dual law is invariant under these).  This
is unbiased and restores position diversity.  b ~ pi is drawn as bit-packed tables
(or enumerated exactly for n <= 15).  Plug-in 2E_b[ghat^-] is biased UP by dual
noise (Jensen); we report it (U), its leave-one-batch-out jackknife correction
(Ujk, with se), and an unbiased LOWER bound from a two-half sign split (Lo).

CLI:
  python dualmc_run.py kernel
  python dualmc_run.py run --q 2 --h 11 --probe root --B 16 --Mb 4000 --K 4000 --nb 8192
                       --t0 20 --t1 140 --dt 0.5 --tsplit 30 --dT 1 --seed 1 [--budget 1700]
     -> results/dualmc/est_q{q}_h{h}_{probe}_s{seed}.npz
"""
import argparse
import os
import sys
import time

import numpy as np
from numba import njit

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE.rsplit('/families/', 1)[0])
OUT = os.path.join(HERE, 'results', 'dualmc')
LCAP = 48          # elements stored per record; |I| > LCAP never fits inside Id(b) (prob r^48)


# ----------------------------------------------------------------- kernel (task 1)

def local_dual(q):
    """ A_e = Hs^{-1} K Hs with Hs = h (x) h, h[b, i] = f_i(b): f_0 = 1, f_1 = q^2 1{b id}.
    K Hs = Hs A_e, so P(I -> J) = A_e[J, I] (column stochastic). Index 2*x_u + x_v. """
    from shared.kernels import edge_kernel
    K = np.array(edge_kernel(q, 'mixed'))
    h = np.array([[1.0, 0.0], [1.0, q*q]])
    Hs = np.kron(h, h)
    return np.linalg.solve(Hs, K @ Hs)


def cmd_kernel(_):
    from shared.kernels import edge_kernel
    n = 7
    edges = [(0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (2, 6)]
    N = 2**n
    bits = np.array([[(b >> i) & 1 for i in range(n)] for b in range(N)])
    for q in (2, 3, 4):
        Ae = local_dual(q)
        print(f'q={q} local dual A_e (columns = from I-pattern 00,01,10,11; x=1: site in I):')
        print(np.round(Ae, 6))
        # duality_check.py's A
        K = np.array(edge_kernel(q, 'mixed'))
        M = np.zeros((N, N))
        for (u, v) in edges:
            for b in range(N):
                s = 2*bits[b, u] + bits[b, v]
                for a in range(4):
                    if K[s, a]:
                        c = (b & ~((1 << u) | (1 << v))) | ((a >> 1) << u) | ((a & 1) << v)
                        M[b, c] += K[s, a]/len(edges)
        H = np.zeros((N, N))
        for I in range(N):
            m = bits[I]
            H[:, I] = q**(2*m.sum())*(bits[:, m == 1] == 1).all(1)
        A = np.linalg.solve(H, M @ H)
        # A from the local rule
        A2 = np.zeros((N, N))
        for (u, v) in edges:
            for I in range(N):
                s = 2*bits[I, u] + bits[I, v]
                for a in range(4):
                    if Ae[a, s] != 0:
                        J = (I & ~((1 << u) | (1 << v))) | ((a >> 1) << u) | ((a & 1) << v)
                        A2[J, I] += Ae[a, s]/len(edges)
        print(f'  max |A_dualitycheck - A_local| = {np.abs(A - A2).max():.2e}')


# ------------------------------------------------------------------ simulation core

@njit(cache=True)
def seed_rng(s):
    np.random.seed(s)


@njit(cache=True)
def _set_add(lst, pos, cnt, x):
    pos[x] = cnt
    lst[cnt] = x
    return cnt + 1


@njit(cache=True)
def _set_del(lst, pos, cnt, x):
    i = pos[x]
    last = lst[cnt - 1]
    lst[i] = last
    pos[last] = i
    pos[x] = -1
    return cnt - 1


@njit(cache=True)
def sim_stage(n, q, pop, popw, xratio, allow, G0, G1, grid, gidx0,
              rec_g, rec_w, rec_sz, rec_off, rec_el, newpop, neww):
    """ Advance every particle of `pop` (packed uint64 states, weights popw) from
    gate G0 to G1.  Each particle is split into s = floor(x)+Bern(frac x) copies
    (x = xratio) of weight w/s; if s >= 2 every copy gets an independent random
    automorphism (child swaps at nodes with allow=1).  Records the state at every
    grid gate in (G0, G1] (grid sorted; gidx0 = global index of grid[0]).
    Returns (n_records, n_elements, n_newpop). """
    nw = (n + 63) // 64
    ne = n - 1
    pout = q*q/(q*q + 1.0)
    inI = np.zeros(n, np.uint8)
    tmp = np.zeros(n, np.uint8)
    perm = np.zeros(n, np.int64)
    il = np.zeros(n, np.int64)
    ip = -np.ones(n, np.int64)
    bl = np.zeros(n, np.int64)
    bp = -np.ones(n, np.int64)
    nrec = 0
    nel = 0
    nnew = 0
    ng = grid.shape[0]
    fl = np.floor(xratio)
    fr = xratio - fl
    for i in range(pop.shape[0]):
        s = int(fl)
        if np.random.random() < fr:
            s += 1
        if s < 1:
            s = 1
        w = popw[i]/s
        for cpy in range(s):
            # unpack
            for v in range(n):
                tmp[v] = (pop[i, v >> 6] >> np.uint64(v & 63)) & np.uint64(1)
            if s >= 2:
                perm[0] = 0
                for u in range(n):
                    c0 = 2*u + 1
                    if c0 >= n:
                        break
                    pu = perm[u]
                    if allow[u] == 1 and np.random.random() < 0.5:
                        perm[c0] = 2*pu + 2
                        perm[c0 + 1] = 2*pu + 1
                    else:
                        perm[c0] = 2*pu + 1
                        perm[c0 + 1] = 2*pu + 2
                for v in range(n):
                    inI[perm[v]] = tmp[v]
            else:
                for v in range(n):
                    inI[v] = tmp[v]
            # lists
            ni = 0
            for v in range(n):
                ip[v] = -1
                bp[v] = -1
            for v in range(n):
                if inI[v] == 1:
                    ni = _set_add(il, ip, ni, v)
            nb = 0
            for v in range(1, n):
                if inI[v] != inI[(v - 1) >> 1]:
                    nb = _set_add(bl, bp, nb, v)
            G = G0
            gi = 0
            while gi < ng and grid[gi] <= G0:
                gi += 1
            alive = (ni > 0) and (ni < n)
            while alive:
                p = nb/ne
                if p >= 1.0:
                    skip = 1
                else:
                    uu = np.random.random()
                    skip = 1 + int(np.log(1.0 - uu)/np.log(1.0 - p))
                Gn = G + skip
                while gi < ng and grid[gi] < Gn and grid[gi] <= G1:
                    rec_g[nrec] = gidx0 + gi
                    rec_w[nrec] = w
                    rec_sz[nrec] = ni
                    rec_off[nrec] = nel
                    if ni <= LCAP:
                        for k in range(ni):
                            rec_el[nel] = il[k]
                            nel += 1
                    nrec += 1
                    rec_off[nrec] = nel
                    gi += 1
                if Gn > G1:
                    break
                G = Gn
                e = bl[np.random.randint(nb)]
                a = (e - 1) >> 1
                if inI[a] == 1:
                    vin = a
                    vout = e
                else:
                    vin = e
                    vout = a
                if np.random.random() < pout:
                    x = vin
                    inI[x] = 0
                    ni = _set_del(il, ip, ni, x)
                else:
                    x = vout
                    inI[x] = 1
                    ni = _set_add(il, ip, ni, x)
                # edges incident to x: (parent,x) id x; children ids 2x+1, 2x+2
                for ee in (x, 2*x + 1, 2*x + 2):
                    if ee < 1 or ee >= n:
                        continue
                    bd = inI[ee] != inI[(ee - 1) >> 1]
                    if bd and bp[ee] < 0:
                        nb = _set_add(bl, bp, nb, ee)
                    elif (not bd) and bp[ee] >= 0:
                        nb = _set_del(bl, bp, nb, ee)
                alive = (ni > 0) and (ni < n)
            if alive:
                for k in range(nw):
                    newpop[nnew, k] = 0
                for k in range(ni):
                    v = il[k]
                    newpop[nnew, v >> 6] |= np.uint64(1) << np.uint64(v & 63)
                neww[nnew] = w
                nnew += 1
    return nrec, nel, nnew


@njit(cache=True)
def bern_table(n, nwb, r):
    """ bits[u, k]: 64*nwb Bernoulli(r) bits per site (binary expansion of r, 40 digits). """
    out = np.zeros((n, nwb), np.uint64)
    D = 40
    dig = np.zeros(D, np.int64)
    x = r
    for d in range(D):
        x *= 2.0
        if x >= 1.0:
            dig[d] = 1
            x -= 1.0
    dmax = D - 1
    while dmax > 0 and dig[dmax] == 0:
        dmax -= 1
    for u in range(n):
        for k in range(nwb):
            acc = np.uint64(0)
            for d in range(dmax, -1, -1):
                R = (np.uint64(np.random.randint(0, 2**32)) << np.uint64(32)) | np.uint64(np.random.randint(0, 2**32))
                if dig[d] == 1:
                    acc = acc | R
                else:
                    acc = acc & R
            out[u, k] = acc
    return out


@njit(cache=True)
def accum(bits, nbat, rbat, rw, rsz, roff, rel, q2, A):
    """ A[j, b] += w q^{2|I|} 1{I subset Id(b)} for every record (elements stored). """
    nwb = bits.shape[1]
    mask = np.empty(nwb, np.uint64)
    for m in range(rw.shape[0]):
        o0 = roff[m]
        o1 = roff[m + 1]
        if o1 == o0:
            continue
        val = rw[m]*q2**rsz[m]
        j = rbat[m]
        for k in range(nwb):
            mask[k] = bits[rel[o0], k]
        for t in range(o0 + 1, o1):
            u = rel[t]
            for k in range(nwb):
                mask[k] &= bits[u, k]
        for k in range(nwb):
            x = mask[k]
            while x != 0:
                lb = x & (~x + np.uint64(1))
                idx = int(np.log2(float(lb)))
                A[j, 64*k + idx] += val
                x ^= lb


@njit(cache=True)
def accum_img(bits, rw, rsz, roff, rel, q2, R, allow, Aj):
    """ Multi-site records: Aj[b] += (w q^{2|I|}/R) sum_{rho<R} 1{sigma_rho I subset Id(b)},
    sigma_rho independent uniform automorphisms fixing the probe (allow = swappable nodes). """
    nwb = bits.shape[1]
    n = bits.shape[0]
    mask = np.empty(nwb, np.uint64)
    stamp = -np.ones(n, np.int64)
    swp = np.zeros(n, np.int64)
    cur = 0
    for m in range(rw.shape[0]):
        o0 = roff[m]
        o1 = roff[m + 1]
        if o1 - o0 < 2:
            continue
        val = rw[m]*q2**rsz[m]/R
        for rr in range(R):
            cur += 1
            first = True
            dead = False
            for t in range(o0, o1):
                x = rel[t] + 1
                d = 0
                y = x
                while y > 1:
                    y >>= 1
                    d += 1
                pimg = 0
                for i in range(d - 1, -1, -1):
                    c = (x >> i) & 1
                    uo = (x >> (i + 1)) - 1
                    if stamp[uo] != cur:
                        stamp[uo] = cur
                        swp[uo] = 1 if (allow[uo] == 1 and np.random.random() < 0.5) else 0
                    pimg = 2*pimg + 1 + (c ^ swp[uo])
                if first:
                    for k in range(nwb):
                        mask[k] = bits[pimg, k]
                    first = False
                else:
                    anyb = np.uint64(0)
                    for k in range(nwb):
                        mask[k] &= bits[pimg, k]
                        anyb |= mask[k]
                    if anyb == 0:
                        dead = True
                        break
            if dead:
                continue
            for k in range(nwb):
                x2 = mask[k]
                while x2 != 0:
                    lb = x2 & (~x2 + np.uint64(1))
                    Aj[64*k + int(np.log2(float(lb)))] += val
                    x2 ^= lb


@njit(cache=True)
def class_counts(bits, cls, ncls):
    """ cnt[c, b] = number of identity sites of orbit class c in label b. """
    nwb = bits.shape[1]
    cnt = np.zeros((ncls, nwb*64))
    for u in range(bits.shape[0]):
        c = cls[u]
        for k in range(nwb):
            x2 = bits[u, k]
            while x2 != 0:
                lb = x2 & (~x2 + np.uint64(1))
                cnt[c, 64*k + int(np.log2(float(lb)))] += 1.0
                x2 ^= lb
    return cnt


def orbit_classes(h, pv):
    """ Orbits of single sites under the automorphisms fixing probe pv:
    root probe -> depth; leaf probe -> (depth, depth of LCA with the probe). """
    n = 2**(h + 1) - 1
    depth = np.floor(np.log2(np.arange(n) + 1)).astype(np.int64)
    anc = set()
    v = pv
    while True:
        anc.add(v)
        if v == 0:
            break
        v = (v - 1)//2
    key = []
    for u in range(n):
        if pv == 0:
            key.append((depth[u], 0))
        else:
            w = u
            while w not in anc:
                w = (w - 1)//2
            key.append((depth[u], depth[w]))
    uniq = {k: i for i, k in enumerate(sorted(set(key)))}
    cls = np.array([uniq[k] for k in key], np.int64)
    csize = np.bincount(cls).astype(float)
    return cls, csize


# --------------------------------------------------------------------- estimator

def exact_table(n, q):
    """ All 2^n labels (n <= 15) as a bit table + pi_c weights (all-identity gets 0). """
    N = 2**n
    nwb = max(1, N // 64)
    bits = np.zeros((n, nwb), np.uint64)
    bs = np.arange(N, dtype=np.int64)
    r = 1.0/(q*q)
    nid = np.zeros(N, np.int64)
    for u in range(n):
        col = ((bs >> u) & 1).astype(np.uint64)
        nid += col.astype(np.int64)
        padded = np.zeros(nwb*64, np.uint64)
        padded[:N] = col
        words = padded.reshape(nwb, 64)
        bits[u] = (words << np.arange(64, dtype=np.uint64)).sum(1).astype(np.uint64)
    wts = r**nid*(1 - r)**(n - nid)
    wts = np.concatenate([wts, np.zeros(nwb*64 - N)])
    wts[N - 1] = 0.0
    wts /= wts.sum()
    return bits, wts


def estimate(A, E, Mj, cp, wts, exact):
    """ A: (B, Nb) contained sums, E: (B,) sum w e, Mj: (B,) roots per batch.
    Returns dict of estimators (wts: b weights summing to 1). """
    B = A.shape[0]
    D = A - E[:, None]
    M = Mj.sum()
    Dt = D.sum(0)
    g = cp*Dt/M
    neg = 2*np.maximum(-g, 0)
    U = float(wts @ neg)
    var_b = float(wts @ (neg - U)**2)
    se_b = 0.0 if exact else np.sqrt(var_b/(wts > 0).sum())
    Uj = np.empty(B)
    for j in range(B):
        gj = cp*(Dt - D[j])/(M - Mj[j])
        Uj[j] = wts @ (2*np.maximum(-gj, 0))
    Ujk = B*U - (B - 1)*Uj.mean()
    se_jk = np.sqrt((B - 1)/B*((Uj - Uj.mean())**2).sum())
    h1 = np.arange(B) < B//2
    gA = cp*D[h1].sum(0)/Mj[h1].sum()
    gB = cp*D[~h1].sum(0)/Mj[~h1].sum()
    Lo = float(wts @ (-(gA < 0).astype(float)*gB - (gB < 0).astype(float)*gA))
    Uhalf = 0.5*float(wts @ (2*np.maximum(-gA, 0) + 2*np.maximum(-gB, 0)))
    return dict(U=U, Ujk=Ujk, se_jk=se_jk, se_b=se_b, Lo=Lo, Uhalf=Uhalf, Uj=Uj)


# ----------------------------------------------------------------------------- run

def probe_vertex(h, probe):
    return 0 if probe == 'root' else 2**h - 1


def cmd_run(a):
    tstart = time.time()
    q, h = a.q, a.h
    n = 2**(h + 1) - 1
    ne = n - 1
    nw = (n + 63)//64
    r = 1.0/(q*q)
    cp = q*q/(q*q - 1.0)*(1 - r**n)
    pv = probe_vertex(h, a.probe)
    allow = np.ones(n, np.int64)
    v = pv
    while v > 0:
        v = (v - 1)//2
        allow[v] = 0
    if a.probe == 'root':
        allow[:] = 1
    cls, csize = orbit_classes(h, pv)
    ncls = len(csize)
    grid = np.unique(np.round(np.arange(a.t0, a.t1 + 1e-9, a.dt)*ne).astype(np.int64))
    grid = grid[grid > 0]
    ng = len(grid)
    bounds = [0] + [int(round(t*ne)) for t in np.arange(a.tsplit, a.t1 + a.dT, a.dT)]
    bounds = sorted(set([b for b in bounds if b <= grid[-1]] + [int(grid[-1])]))
    seed_rng(a.seed)
    np.random.seed(a.seed)
    exact = n <= 15 and not a.mcb
    if exact:
        bits_ex, wts_ex = exact_table(n, q)
    B = a.B
    Mj = np.full(B, float(a.Mb))
    # initial populations
    init = np.zeros((1, nw), np.uint64)
    for v in range(n):
        if v != pv:
            init[0, v >> 6] |= np.uint64(1) << np.uint64(v & 63)
    pops = [np.repeat(init, a.Mb, 0) for _ in range(B)]
    popws = [np.ones(a.Mb) for _ in range(B)]
    res = {k: np.full(ng, np.nan) for k in ('U', 'Ujk', 'se_jk', 'se_b', 'Lo', 'Uhalf',
                                            'Palive', 'meanI', 'nrec', 'rho')}
    res['Uj'] = np.full((ng, B), np.nan)
    done_g = 0
    for st in range(len(bounds) - 1):
        G0, G1 = bounds[st], bounds[st + 1]
        sel = np.where((grid > G0) & (grid <= G1))[0]
        gsub = grid[sel] if len(sel) else np.array([G1 + 1], np.int64)
        gidx0 = int(sel[0]) if len(sel) else 0
        recs = []
        for j in range(B):
            K = pops[j].shape[0]
            x = 1.0 if (st == 0 or K == 0) else max(1.0, a.K/K)
            smax = int(np.floor(x)) + 1
            cap = K*smax*(len(sel) + 1) + 1
            rec_g = np.empty(cap, np.int64); rec_w = np.empty(cap); rec_sz = np.empty(cap, np.int64)
            rec_off = np.zeros(cap + 1, np.int64); rec_el = np.empty(cap*min(LCAP, n) + 1, np.int64)
            newpop = np.empty((K*smax, nw), np.uint64); neww = np.empty(K*smax)
            if K == 0:
                recs.append((np.empty(0, np.int64), np.empty(0), np.empty(0, np.int64),
                             np.zeros(1, np.int64), np.empty(0, np.int64)))
                continue
            nr, nel, nn = sim_stage(n, q, pops[j], popws[j], x, allow, G0, G1, gsub, gidx0,
                                    rec_g, rec_w, rec_sz, rec_off, rec_el, newpop, neww)
            pops[j] = newpop[:nn].copy(); popws[j] = neww[:nn].copy()
            recs.append((rec_g[:nr], rec_w[:nr], rec_sz[:nr], rec_off[:nr + 1], rec_el[:nel]))
        # evaluate grid points of this stage
        for gi in sel:
            if exact:
                bits, wts = bits_ex, wts_ex
            else:
                nwb = a.nb//64
                bits = bern_table(n, nwb, r)
                wts = np.full(nwb*64, 1.0)
                if n <= 64:   # exclude the all-identity label
                    allid = np.bitwise_and.reduce(bits, axis=0)
                    for k in range(nwb):
                        x = int(allid[k])
                        for bb in range(64):
                            if (x >> bb) & 1:
                                wts[64*k + bb] = 0.0
                wts /= wts.sum()
            Nb = bits.shape[1]*64
            cnt = class_counts(bits, cls, ncls)
            A = np.zeros((B, Nb)); E = np.zeros(B)
            wsum = 0.0; isum = 0.0; nrec = 0; rho_num = 0.0
            for j in range(B):
                rg, rw, rsz, roff, rel = recs[j]
                m = np.where(rg == gi)[0]
                if len(m) == 0:
                    continue
                w = rw[m]; sz = rsz[m]
                E[j] = (w*(1 - r**(n - sz))/(1 - r**n)).sum()
                wsum += w.sum(); isum += (w*sz).sum(); nrec += len(m)
                rho_num += (w**2*(q**(2.0*np.minimum(sz, LCAP)) - 1)).sum()
                o0 = roff[m]; o1 = roff[m + 1]
                lens = o1 - o0
                offs = np.zeros(len(m) + 1, np.int64); offs[1:] = np.cumsum(lens)
                idx = np.repeat(o0 - offs[:-1], lens) + np.arange(offs[-1])
                el = rel[idx]
                one = sz == 1
                if one.any():
                    Wc = np.bincount(cls[el[offs[:-1][one]]], weights=w[one], minlength=ncls)
                    A[j] += (q*q)*((Wc/csize) @ cnt)
                multi = ~one
                if multi.any():
                    accum_img(bits, w[multi], sz[multi], np.concatenate([[0], np.cumsum(lens[multi])]),
                              el[np.repeat(offs[:-1][multi], lens[multi]) + np.arange(lens[multi].sum()) -
                                 np.repeat(np.concatenate([[0], np.cumsum(lens[multi])])[:-1], lens[multi])],
                              float(q*q), a.R, allow, A[j])
            est = estimate(A, E, Mj, cp, wts, exact)
            for k in ('U', 'Ujk', 'se_jk', 'se_b', 'Lo', 'Uhalf'):
                res[k][gi] = est[k]
            res['Uj'][gi] = est['Uj']
            res['Palive'][gi] = wsum/Mj.sum()
            res['meanI'][gi] = isum/max(wsum, 1e-300)
            res['nrec'][gi] = nrec
            res['rho'][gi] = cp**2*rho_num/Mj.sum()**2/max(est['U'], 1e-300)**2
            done_g = gi + 1
        el_t = time.time() - tstart
        if a.verbose and len(sel):
            gi = sel[-1]
            print(f'stage {st} t={G1/ne:.2f} pop={sum(p.shape[0] for p in pops)} '
                  f'U={res["U"][gi]:.3e} Ujk={res["Ujk"][gi]:.3e}+-{res["se_jk"][gi]:.1e} '
                  f'Lo={res["Lo"][gi]:.3e} Pal={res["Palive"][gi]:.2e} |I|={res["meanI"][gi]:.1f} '
                  f'rho={res["rho"][gi]:.2e} wall={el_t:.0f}s', flush=True)
        if el_t > a.budget or sum(p.shape[0] for p in pops) == 0:
            break
    os.makedirs(OUT, exist_ok=True)
    fn = os.path.join(OUT, f'est_q{q}_h{h}_{a.probe}_s{a.seed}{a.tag}.npz')
    np.savez(fn, t=grid[:done_g]/ne, gates=grid[:done_g], q=q, h=h, n=n, probe=a.probe,
             B=B, R=a.R, Mb=a.Mb, K=a.K, nb=a.nb, exact=exact, wall=time.time() - tstart,
             **{k: vv[:done_g] for k, vv in res.items()})
    print('wrote', fn, f'wall={time.time() - tstart:.0f}s', flush=True)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd')
    sub.add_parser('kernel')
    r = sub.add_parser('run')
    r.add_argument('--q', type=int, default=2)
    r.add_argument('--h', type=int, default=2)
    r.add_argument('--probe', default='root')
    r.add_argument('--B', type=int, default=16)
    r.add_argument('--Mb', type=int, default=1000)
    r.add_argument('--K', type=int, default=1000)
    r.add_argument('--nb', type=int, default=4096)
    r.add_argument('--t0', type=float, default=0.5)
    r.add_argument('--t1', type=float, default=30.0)
    r.add_argument('--dt', type=float, default=0.5)
    r.add_argument('--tsplit', type=float, default=5.0)
    r.add_argument('--dT', type=float, default=1.0)
    r.add_argument('--seed', type=int, default=1)
    r.add_argument('--R', type=int, default=8, help='random automorphic images per multi-site record')
    r.add_argument('--budget', type=float, default=1700.0)
    r.add_argument('--mcb', action='store_true', help='MC b-tables even when n <= 15')
    r.add_argument('--tag', default='')
    r.add_argument('--verbose', action='store_true')
    a = ap.parse_args()
    if a.cmd == 'kernel':
        cmd_kernel(a)
    elif a.cmd == 'run':
        cmd_run(a)


if __name__ == '__main__':
    main()
