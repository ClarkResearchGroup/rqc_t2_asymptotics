#!/usr/bin/env python3
"""
engine.py -- numba explorer for the Walsh (particle) form of the same-sign t=2 operator
H = sum_e (1 - Pi_e) on infinite trees, lumped by automorphisms.  Re-implements, with
identical operator, lumping and cost function, the explorers of leaf_local.py (canopy
tree, nu2 and omega) and root_local.py (sector sub(2) of the infinite leafless tree,
mu and w_R), roughly 20-50x faster.  Resumable Dijkstra growth: grow(n_target) finalises
states in cost order, so every prefix of the finalisation order is a cost truncation.

GEOMETRIES
  'root'   : heap labels (root 1, children 2v, 2v+1), infinite, no leaves.  State =
             particle set A; edge (1,2) carries the twisted term T' = 1 - M Pi M
             (root_local.py).  Key = (e(2), e(3), [1 in A]), rho = orbit size under the
             child swaps below the root.  Seed = empty set (= tau_2).
  'canopy' : leaves at level 0, parents upwards forever (leaf_local.py; vertex v has
             level LMAX - depth(v) in a heap of height LMAX = 60).  Key = (LCA level,
             code inside subtree(LCA)), rho = 2^(1-L) * orbit size (Bloch, per cherry).
             Seed = one leaf particle.
COST (mode 0, the originals): a move into B with amplitude h costs
max(log(diag(B)/|h|), floor).  Mode 1: log((diag(B) - E0)/|Ls_AB|) with the symmetrised
lumped coupling, i.e. minus the log of the first-order amplitude ratio y_B/y_A.  States
inside the 'full' region (root: all members at depth <= Dfull; canopy: LCA level <=
Lfull) cost only the floor, so that region is always complete.
"""
import math
import numpy as np
import numba as nb
from numba import njit, types
from numba.typed import Dict, List

LMAX = 60
I64 = types.int64


def params(q):
    p = q / (q * q + 1.0)
    t = math.sqrt((1 - 2 * p) / (1 + 2 * p))
    a2 = (1 - t) ** 2 * (1 + 2 * p) / 4
    b2 = t * (1 + 2 * p)
    th = t / (1 + t)
    return dict(q=q, p=p, t=t, a2=a2, b2=b2, ab=math.sqrt(a2 * b2), x=math.sqrt(t), theta=th,
                c=1 - 2 * th, s=math.sqrt(th * (1 - th)))


def edge_T(P, twisted=False):
    """4x4 edge term in basis index 2*[i in A] + [j in A] (i = parent, j = child)."""
    a, b = math.sqrt(P['a2']), math.sqrt(P['b2'])
    e0 = np.array([1.0, 0, 0, 0])
    v = np.array([0, a, a, b])
    if twisted:
        c, s2 = P['c'], 2 * P['s']
        M1 = np.array([[c, s2], [s2, -c]])
        Mj = np.kron(np.eye(2), M1)
        e0, v = Mj @ e0, Mj @ v
    T = np.eye(4) - np.outer(e0, e0) - np.outer(v, v)
    T[np.abs(T) < 1e-15] = 0.0
    return T


# ----------------------------------------------------------------------------- helpers
@njit(cache=True)
def _bitlen(v):
    n = 0
    while v:
        v >>= 1
        n += 1
    return n


@njit(cache=True)
def _has(A, n, v):
    for k in range(n):
        if A[k] == v:
            return True
    return False


@njit(cache=True)
def _intern(tab, mult, e1, e2):
    if e1 > e2:
        e1, e2 = e2, e1
    k = (e1 << 32) | e2
    c = np.int64(-1)
    if k in tab:
        c = tab[k]
    else:
        c = len(mult)
        tab[k] = c
        if e1 != e2:
            mult.append(2.0 * mult[e1 >> 1] * mult[e2 >> 1])
        else:
            mult.append(mult[e1 >> 1] * mult[e1 >> 1])
    return c


@njit(cache=True)
def _codes_below(A, n, top, tab, mult, act, codes, geo):
    """Hash-consed codes of all strict ancestors of members, strictly below 'top'
    (top = 1 for 'root'; for 'canopy' top = LCA, whose code is also returned).
    act/codes: scratch arrays.  Returns number of active vertices; codes aligned
    with act (sorted descending)."""
    na = 0
    for k in range(n):
        v = A[k]
        if v == top:
            continue
        v >>= 1
        while v != 0:
            if geo == 0 and v == 1:
                break
            found = False
            for m in range(na):
                if act[m] == v:
                    found = True
                    break
            if found:
                break
            act[na] = v
            na += 1
            if v == top:
                break
            v >>= 1
    if geo == 1:
        # make sure top itself is present
        found = False
        for m in range(na):
            if act[m] == top:
                found = True
        if not found:
            act[na] = top
            na += 1
    # sort descending (insertion sort, small)
    for i in range(1, na):
        key = act[i]
        j = i - 1
        while j >= 0 and act[j] < key:
            act[j + 1] = act[j]
            j -= 1
        act[j + 1] = key
    for i in range(na):
        v = act[i]
        c1 = 2 * v
        c2 = 2 * v + 1
        e1 = 0
        e2 = 0
        for m in range(i):
            if act[m] == c1:
                e1 = 2 * codes[m]
            elif act[m] == c2:
                e2 = 2 * codes[m]
        if _has(A, n, c1):
            e1 += 1
        if _has(A, n, c2):
            e2 += 1
        if geo == 1 and e1 == 0 and e2 == 0:
            codes[i] = 0
        else:
            codes[i] = _intern(tab, mult, e1, e2)
    return na


@njit(cache=True)
def _code_of(act, codes, na, v):
    for m in range(na):
        if act[m] == v:
            return codes[m]
    return 0


@njit(cache=True)
def canon_root(A, n, tab, mult, act, codes):
    na = _codes_below(A, n, 1, tab, mult, act, codes, 0)
    e2 = 2 * _code_of(act, codes, na, 2) + (1 if _has(A, n, 2) else 0)
    e3 = 2 * _code_of(act, codes, na, 3) + (1 if _has(A, n, 3) else 0)
    r = 1 if _has(A, n, 1) else 0
    key = ((2 * e2 + r) << 32) | e3
    rho = mult[e2 >> 1] * mult[e3 >> 1]
    return key, rho


@njit(cache=True)
def _level(v):
    return LMAX - (_bitlen(v) - 1)


@njit(cache=True)
def canon_canopy(A, n, tab, mult, act, codes, out):
    """Returns key, rho, LCA level; writes the translated representative into out."""
    a = A[0]
    for k in range(1, n):
        u = a
        w = A[k]
        bu = _bitlen(u)
        bw = _bitlen(w)
        while bu > bw:
            u >>= 1
            bu -= 1
        while bw > bu:
            w >>= 1
            bw -= 1
        while u != w:
            u >>= 1
            w >>= 1
        a = u
    La = _level(a)
    na = _codes_below(A, n, a, tab, mult, act, codes, 1)
    ca = _code_of(act, codes, na, a)
    if La == 0:
        ca = 0
    key = ((2 * ca + (1 if _has(A, n, a) else 0)) << 6) | La
    rho = 2.0 ** (1 - La) * mult[ca]
    a0 = 1 << (LMAX - La)
    ba = _bitlen(a)
    for k in range(n):
        v = A[k]
        kk = _bitlen(v) - ba
        out[k] = (a0 << kk) | (v - (a << kk))
    return key, rho, La


# ----------------------------------------------------------------------------- state store
def new_store(geo, P, cost_floor=0.05, full=3, mode=0, E0=0.0, beta=0.0, dmin=0.05,
              lmax=10**6, pmax=10**6, full2=-10, fullp=0):
    """All containers of an explorer (numba typed)."""
    st = dict(
        geo=0 if geo == 'root' else 1,
        tab=Dict.empty(I64, I64), mult=List([1.0]),
        key2id=Dict.empty(I64, I64),
        rep=List.empty_list(I64), off=List([0]),
        cost=List.empty_list(types.float64), done=List.empty_list(I64), rank=List.empty_list(I64),
        rho=List.empty_list(types.float64), npart=List.empty_list(I64), lev=List.empty_list(I64),
        diag=List.empty_list(types.float64),
        hk=List.empty_list(types.float64), hi=List.empty_list(I64),
        order=List.empty_list(I64),
        rows=List.empty_list(I64), cols=List.empty_list(I64), vals=List.empty_list(types.float64),
        Tstd=edge_T(P), Ttw=edge_T(P, True),
        par=np.array([P['a2'], P['b2'], P['ab'], cost_floor, float(full), float(mode), E0, beta,
                      math.log(P['x']), dmin, float(lmax), float(pmax), float(full2),
                      float(fullp)]),
    )
    _seed(st['geo'], st['tab'], st['mult'], st['key2id'], st['rep'], st['off'], st['cost'],
          st['done'], st['rank'], st['rho'], st['npart'], st['lev'], st['diag'], st['hk'], st['hi'],
          st['Tstd'], st['Ttw'], st['par'])
    return st


@njit(cache=True)
def _heap_push(hk, hi, k, i):
    hk.append(k)
    hi.append(i)
    j = len(hk) - 1
    while j > 0:
        p = (j - 1) >> 1
        if hk[p] <= hk[j]:
            break
        hk[p], hk[j] = hk[j], hk[p]
        hi[p], hi[j] = hi[j], hi[p]
        j = p


@njit(cache=True)
def _heap_pop(hk, hi):
    k0 = hk[0]
    i0 = hi[0]
    lk = hk.pop()
    li = hi.pop()
    n = len(hk)
    if n > 0:
        hk[0] = lk
        hi[0] = li
        j = 0
        while True:
            l = 2 * j + 1
            if l >= n:
                break
            r = l + 1
            m = l
            if r < n and hk[r] < hk[l]:
                m = r
            if hk[j] <= hk[m]:
                break
            hk[m], hk[j] = hk[j], hk[m]
            hi[m], hi[j] = hi[j], hi[m]
            j = m
    return k0, i0


@njit(cache=True)
def _diag(geo, A, n, Tstd, Ttw, a2, b2):
    d = 0.0
    if geo == 1:
        for k in range(n):
            i = A[k]
            L = _level(i)
            # parent
            if L < LMAX:
                d += 0.5 * (1 - b2) if _has(A, n, i >> 1) else 1 - a2
            if L > 0:
                d += 0.5 * (1 - b2) if _has(A, n, 2 * i) else 1 - a2
                d += 0.5 * (1 - b2) if _has(A, n, 2 * i + 1) else 1 - a2
        return d
    # root geometry: edges_of(A) = {(1,2)} U incident edges; count each edge once
    k12 = 2 * (1 if _has(A, n, 1) else 0) + (1 if _has(A, n, 2) else 0)
    d += Ttw[k12, k12]
    for k in range(n):
        v = A[k]
        # edge (v>>1, v): counted from the child side; skip (1,2)
        if v > 1 and v != 2:
            kk = 2 * (1 if _has(A, n, v >> 1) else 0) + 1
            d += Tstd[kk, kk]
        # child edges (v, 2v), (v, 2v+1): count only if child not in A (else counted from child)
        for c in (2 * v, 2 * v + 1):
            if not _has(A, n, c):
                if v == 1 and c == 2:
                    continue
                d += Tstd[2, 2]
    return d


@njit(cache=True)
def _depth(v):
    return _bitlen(v) - 1


@njit(cache=True)
def _seed(geo, tab, mult, key2id, rep, off, cost, done, rank, rho, npart, lev, diag, hk, hi,
          Tstd, Ttw, par):
    act = np.empty(256, np.int64)
    codes = np.empty(256, np.int64)
    if geo == 0:
        A = np.empty(0, np.int64)
        key, r = canon_root(A, 0, tab, mult, act, codes)
        L = -1
    else:
        A = np.array([1 << LMAX], np.int64)
        out = np.empty(1, np.int64)
        key, r, L = canon_canopy(A, 1, tab, mult, act, codes, out)
    key2id[key] = 0
    for k in range(A.shape[0]):
        rep.append(A[k])
    off.append(len(rep))
    cost.append(0.0)
    done.append(0)
    rank.append(-1)
    rho.append(r)
    npart.append(A.shape[0])
    lev.append(L)
    diag.append(_diag(geo, A, A.shape[0], Tstd, Ttw, par[0], par[1]))
    _heap_push(hk, hi, -par[7] * (0.5 * math.log(r) + A.shape[0] * par[8]), 0)


@njit(cache=True)
def _sort_small(B, n):
    for i in range(1, n):
        key = B[i]
        j = i - 1
        while j >= 0 and B[j] > key:
            B[j + 1] = B[j]
            j -= 1
        B[j + 1] = key


@njit(cache=True)
def _moves(geo, A, n, Tstd, Ttw, a2, ab, Bs, Bn, hs):
    """Enumerate moves of A: writes target sets into Bs (rows), sizes Bn, amplitudes hs.
    Returns count."""
    m = 0
    if geo == 1:
        for k in range(n):
            i = A[k]
            L = _level(i)
            for t in range(3):
                if t == 0:
                    if L >= LMAX:
                        continue
                    j = i >> 1
                elif L == 0:
                    continue
                else:
                    j = 2 * i + (t - 1)
                if _has(A, n, j):
                    # destroy j
                    c = 0
                    for kk in range(n):
                        if A[kk] != j:
                            Bs[m, c] = A[kk]
                            c += 1
                    Bn[m] = c
                    hs[m] = -ab
                    m += 1
                else:
                    c = 0
                    for kk in range(n):
                        if A[kk] != i:
                            Bs[m, c] = A[kk]
                            c += 1
                    Bs[m, c] = j
                    Bn[m] = c + 1
                    hs[m] = -a2
                    m += 1
                    for kk in range(n):
                        Bs[m, kk] = A[kk]
                    Bs[m, n] = j
                    Bn[m] = n + 1
                    hs[m] = -ab
                    m += 1
        return m
    # root geometry: iterate over unique edges (parent i, child j)
    ne = 0
    ei = np.empty(3 * n + 1, np.int64)
    ej = np.empty(3 * n + 1, np.int64)
    ei[0] = 1
    ej[0] = 2
    ne = 1
    for k in range(n):
        v = A[k]
        cand_i = np.empty(3, np.int64)
        cand_j = np.empty(3, np.int64)
        nc = 0
        if v > 1:
            cand_i[nc] = v >> 1
            cand_j[nc] = v
            nc += 1
        cand_i[nc] = v
        cand_j[nc] = 2 * v
        nc += 1
        cand_i[nc] = v
        cand_j[nc] = 2 * v + 1
        nc += 1
        for c in range(nc):
            dup = False
            for e in range(ne):
                if ej[e] == cand_j[c]:
                    dup = True
                    break
            if not dup:
                ei[ne] = cand_i[c]
                ej[ne] = cand_j[c]
                ne += 1
    for e in range(ne):
        i = ei[e]
        j = ej[e]
        T = Ttw if (i == 1 and j == 2) else Tstd
        hi_ = _has(A, n, i)
        hj_ = _has(A, n, j)
        k = 2 * (1 if hi_ else 0) + (1 if hj_ else 0)
        for kk in range(4):
            if kk == k or T[kk, k] == 0.0:
                continue
            c = 0
            for t in range(n):
                if A[t] != i and A[t] != j:
                    Bs[m, c] = A[t]
                    c += 1
            if kk >> 1:
                Bs[m, c] = i
                c += 1
            if kk & 1:
                Bs[m, c] = j
                c += 1
            Bn[m] = c
            hs[m] = T[kk, k]
            m += 1
    return m


@njit(cache=True)
def _grow(geo, tab, mult, key2id, rep, off, cost, done, rank, rho, npart, lev, diag, hk, hi,
          order, rows, cols, vals, Tstd, Ttw, par, n_target, tau_max):
    a2, b2, ab, floor_, full = par[0], par[1], par[2], par[3], int(par[4])
    mode, E0, beta, lx, dmin = int(par[5]), par[6], par[7], par[8], par[9]
    lmax, pmax = int(par[10]), int(par[11])
    full2, fullp = int(par[12]), int(par[13])
    hmax = np.empty(1024, np.float64)
    act = np.empty(512, np.int64)
    codes = np.empty(512, np.int64)
    Bs = np.empty((1024, 64), np.int64)
    Bn = np.empty(1024, np.int64)
    hs = np.empty(1024, np.float64)
    A = np.empty(64, np.int64)
    B = np.empty(64, np.int64)
    tgt = np.empty(1024, np.int64)
    while len(hk) > 0 and len(order) < n_target:
        if hk[0] > tau_max:
            break
        pr0, i = _heap_pop(hk, hi)
        if done[i]:
            continue
        c0 = cost[i]
        if beta != 0.0:
            if pr0 > c0 - beta * (0.5 * math.log(rho[i]) + npart[i] * lx) + 1e-12:
                continue
        elif pr0 > c0:
            continue
        done[i] = 1
        rank[i] = len(order)
        order.append(i)
        n = off[i + 1] - off[i]
        for k in range(n):
            A[k] = rep[off[i] + k]
        m = _moves(geo, A, n, Tstd, Ttw, a2, ab, Bs, Bn, hs)
        nt = 0
        for mm in range(m):
            nb_ = Bn[mm]
            for k in range(nb_):
                B[k] = Bs[mm, k]
            _sort_small(B, nb_)
            if geo == 0:
                key, r = canon_root(B, nb_, tab, mult, act, codes)
                L = -1
                for k in range(nb_):
                    dd = _depth(B[k])
                    if dd > L:
                        L = dd
                Bt = B
            else:
                Bt = np.empty(nb_, np.int64)
                key, r, L = canon_canopy(B, nb_, tab, mult, act, codes, Bt)
                _sort_small(Bt, nb_)
            j = np.int64(-1)
            if key in key2id:
                j = key2id[key]
            if j < 0:
                d = _diag(geo, Bt, nb_, Tstd, Ttw, a2, b2)
                j = np.int64(len(cost))
                key2id[key] = j
                for k in range(nb_):
                    rep.append(Bt[k])
                off.append(len(rep))
                cost.append(1e300)
                done.append(0)
                rank.append(-1)
                rho.append(r)
                npart.append(nb_)
                lev.append(L)
                diag.append(d)
            # accumulate (merge duplicates within this row)
            found = False
            for t in range(nt):
                if tgt[t] == j:
                    vals[len(vals) - nt + t] += hs[mm]
                    hmax[t] = max(hmax[t], abs(hs[mm]))
                    found = True
                    break
            if not found:
                tgt[nt] = j
                hmax[nt] = abs(hs[mm])
                rows.append(i)
                cols.append(j)
                vals.append(hs[mm])
                nt += 1
        # relax
        base = len(vals) - nt
        for t in range(nt):
            j = tgt[t]
            if done[j] or lev[j] > lmax or npart[j] > pmax:
                continue
            if lev[j] <= full or (lev[j] <= full2 and npart[j] <= fullp):
                w = floor_
            elif mode == 0:
                w = max(math.log(max(diag[j] - E0, 1e-3) / hmax[t]), floor_)
            else:
                hl = abs(vals[base + t]) * math.sqrt(rho[i] / rho[j])
                if hl < 1e-300:
                    continue
                w = max(math.log(max(diag[j] - E0, dmin) / hl), floor_)
            if c0 + w < cost[j]:
                cost[j] = c0 + w
                pr = c0 + w
                if beta != 0.0:
                    pr -= beta * (0.5 * math.log(rho[j]) + npart[j] * lx)
                _heap_push(hk, hi, pr, j)
    return len(order)


@njit(cache=True)
def _li(L):
    out = np.empty(len(L), np.int64)
    for k in range(len(L)):
        out[k] = L[k]
    return out


@njit(cache=True)
def _lf(L):
    out = np.empty(len(L), np.float64)
    for k in range(len(L)):
        out[k] = L[k]
    return out


@njit(cache=True)
def _reprice(cost, done, rank, rho, diag, lev, npart, hk, hi, order, rows, cols, vals, par, base):
    """Reset Dijkstra costs: finalised states get cost base[rank]; every non-finalised state
    gets min over finalised parents of base + mode-1 hop cost; heap rebuilt.  Afterwards the
    'full' regions are switched off (par[4] = par[12] = -10)."""
    E0, dmin, floor_ = par[6], par[9], par[3]
    n = len(cost)
    for i in range(n):
        if done[i]:
            cost[i] = base[rank[i]]
        else:
            cost[i] = 1e300
    for e in range(len(rows)):
        i = rows[e]
        j = cols[e]
        if done[j]:
            continue
        hl = abs(vals[e]) * math.sqrt(rho[i] / rho[j])
        if hl < 1e-300:
            continue
        w = max(math.log(max(diag[j] - E0, dmin) / hl), floor_)
        c = cost[i] + w
        if c < cost[j]:
            cost[j] = c
    while len(hk) > 0:
        hk.pop()
        hi.pop()
    for j in range(n):
        if not done[j] and cost[j] < 1e299:
            _heap_push(hk, hi, cost[j], j)
    par[4] = -10.0
    par[12] = -10.0
    par[5] = 1.0


@njit(cache=True)
def _dump_keys(key2id, rank, n):
    """keys[r] = canonical key of the state with finalisation rank r < n."""
    out = np.zeros(n, np.int64)
    for k, i in key2id.items():
        r = rank[i]
        if r >= 0 and r < n:
            out[r] = k
    return out


@njit(cache=True)
def _dump_pairs(tab, ncodes):
    out = np.zeros((ncodes, 2), np.int64)
    for k, c in tab.items():
        out[c, 0] = k >> 32
        out[c, 1] = k & 0xFFFFFFFF
    return out


class Explorer:
    """Thin Python wrapper.  geo in {'root', 'canopy'}; full = Dfull (root) / Lfull (canopy)."""

    def __init__(self, q, geo, full=3, cost_floor=0.05, mode=0, E0=0.0, beta=0.0, dmin=0.05,
                 lmax=10**6, pmax=10**6, full2=-10, fullp=0):
        """mode 0: hop cost log((diag-E0)/|h|) per move (the originals, E0 = 0);
        mode 1: log((diag-E0)/|Ls_AB|) with the symmetrised lumped coupling (first-order
        amplitude ratio, multiplicities included).  beta > 0 orders the queue by
        cost - beta*log(sqrt(rho) x^|A|), i.e. towards states that carry f(0).
        lmax / pmax: never finalise states with level (root: max depth; canopy: LCA level)
        above lmax or with more than pmax particles (restricted principal submatrices).
        full2 / fullp: states with level <= full2 and at most fullp particles also cost
        only the floor (a second, particle-capped complete region)."""
        self.q, self.geo = q, geo
        self.P = params(q)
        self.x = self.P['x']
        self.st = new_store(geo, self.P, cost_floor, full, mode, E0, beta, dmin, lmax, pmax,
                            full2, fullp)

    def grow(self, n_target, tau_max=1e300):
        s = self.st
        return _grow(s['geo'], s['tab'], s['mult'], s['key2id'], s['rep'], s['off'], s['cost'],
                     s['done'], s['rank'], s['rho'], s['npart'], s['lev'], s['diag'], s['hk'],
                     s['hi'], s['order'], s['rows'], s['cols'], s['vals'], s['Tstd'], s['Ttw'],
                     s['par'], int(n_target), float(tau_max))

    @property
    def n(self):
        return len(self.st['order'])

    def arrays(self):
        """numpy views of the per-state data (all seen states, explorer ids)."""
        s = self.st
        key = (len(s['order']), len(s['cost']))
        if getattr(self, '_akey', None) != key:
            self._arr = dict(rank=_li(s['rank']), rho=_lf(s['rho']), npart=_li(s['npart']),
                             lev=_li(s['lev']), diag=_lf(s['diag']), cost=_lf(s['cost']),
                             order=_li(s['order']), rows=_li(s['rows']), cols=_li(s['cols']),
                             vals=_lf(s['vals']))
            self._akey = key
        return self._arr

    def reprice(self, y):
        """Two-phase growth: after solving the current (e.g. forced) set with eigenvector y
        (in finalisation order), restart Dijkstra from costs -log(|y|/max|y|), mode 1, no
        forced region.  Neighbours of unimportant forced states are then no longer cheap."""
        s = self.st
        base = -np.log(np.maximum(np.abs(y), 1e-300) / np.abs(y).max())
        _reprice(s['cost'], s['done'], s['rank'], s['rho'], s['diag'], s['lev'], s['npart'],
                 s['hk'], s['hi'], s['order'], s['rows'], s['cols'], s['vals'], s['par'], base)

    def keys_pairs(self, n):
        """Canonical keys of the first n finalised states and the code -> (e1, e2) table."""
        s = self.st
        return _dump_keys(s['key2id'], s['rank'], n), _dump_pairs(s['tab'], len(s['mult']))

    def rep(self, i):
        s = self.st
        return [s['rep'][k] for k in range(s['off'][i], s['off'][i + 1])]
