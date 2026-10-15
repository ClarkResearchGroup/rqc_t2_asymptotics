#!/usr/bin/env python3
"""
mu_bracket.py -- RIGOROUS two-sided bracket on the root-sector principal eigenvalue mu_inf of
the wall operator on the infinite rooted binary tree (mu_gap.py's operator and lumping):

    m  <=  mu_inf  <=  lambda_PF(A_T),     mu_inf := inf over finite orbit sets W of lambda_PF(A_W).

Upper bound: mu_gap.py (principal submatrix, Perron-Frobenius).
Lower bound: Collatz-Wielandt with a positive SUPERSOLUTION x of the infinite lumped operator,
A x >= m x on every orbit; then A_W x_W >= A x >= m x on W (off-diagonals of A are <= 0),
so lambda_PF(A_W) >= m for every finite W.

The supersolution (Lipschitz extension).  On the truncation T, x = x_T > 0 (computed).
Outside, x(S) = max_{k in T} x_k gamma^{h(k,S)}, with h(k,S) = graph distance in the
undirected move graph (each move flips one vertex).  Two facts:
 (1) Lipschitz: for every move S -> S', x(S') <= x(S)/gamma (S' in T or not).
 (2) Every move set from S has total weight sum_v deg_S(v) <= 2|S| (moves to the empty set,
     where x = 0, only help).
Hence for every S outside T:  (A x)(S) >= |S| x(S) (1 - 2p/gamma) >= m x(S)  whenever
|S| >= 3 and gamma >= 2p / (1 - m/3).  The only orbits with |S| <= 2 are {2} and {4,5}
(checked by enumeration in check_small()), and they are in T.  On T the inequality is
checked row by row, with x(j) for outside targets j bounded ABOVE by
    xbar(j) = max( gamma * max_{k in T adjacent to j} x_k ,  max_{k in T not adjacent} x_k gamma^{max(2, | |D_k| - |D_j| |)} ),
using h(k,j) >= | |D_k| - |D_j| |, D = the finite set of vertices flipped relative to the
half-flipped reference (|D| changes by exactly 1 per move).  Adjacency of j to T is taken
in both directions (moves T -> j, and moves j -> T, which include the irreversible removal
of an isolated flipped vertex).
m = min over T rows of [(A_TT x)_i - p sum_{j outside} deg_ij xbar(j)] / x_i, minus a
floating-point margin.  x_T is chosen as the Perron vector of A_TT - diag(c), c_i the
(self-consistently iterated) boundary loss, so the ratios are nearly uniform.

Identification of mu_inf with lim_n mu_n is numerical (mu_gap_tight.md), not proven here.
Usage: python mu_bracket.py q tau
"""
import sys, os, time, json, math
from array import array
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
import mu_gap as MG


def dsize(S):
    """|D| for the wall set S (edges named by child; root 1)."""
    S = set(S)
    if not S:
        return 0
    R = {1}
    for c in S:
        v = c
        while v >= 1 and v not in R:
            R.add(v)
            v >>= 1
    dmax = max(c.bit_length() for c in S)
    par = 0
    v = 2
    while v.bit_length() <= dmax + 1:
        par ^= (v in S)
        v <<= 1
    F1 = 1 ^ par
    cnt = 0
    for u in R:
        f = F1
        v = u
        while v > 1:
            f ^= (v in S)
            v >>= 1
        top = u
        while top > 3:
            top >>= 1
        ref = 1 if (u != 1 and top == 2) else 0
        cnt += (f != ref)
    return cnt


class WallExplorer(MG.Explorer):
    def __init__(self, q):
        self.Dsize = array('i')
        super().__init__(q)

    def _new(self, key, rep, cst):
        self.Dsize.append(dsize(rep))
        return super()._new(key, rep, cst)


def out_moves(ex, j):
    """Moves of a non-expanded state j: list of (target id | -1 unseen | -2 empty, deg)."""
    S = set(array('q', ex.reps[j]))
    code = ex._codes(S)
    cand = {x for c in S for x in (c, c >> 1)}
    cand.discard(0)
    res = []
    for v in cand:
        es = (2 * v, 2 * v + 1, v) if v > 1 else (2, 3)
        d = sum(1 for e in es if e in S)
        if d == 0:
            continue
        if d == len(es) == len(S):
            res.append((-2, d))
            continue
        key = ex._flipkey(S, code, v)
        res.append((ex.key2id.get(key, -1), d))
    return res


def check_small(maxv=31):
    """Enumerate flipped sets D within vertices 1..maxv with |D| <= 4 and list the wall-set
    sizes <= 2 that occur (as canonical keys)."""
    from itertools import combinations
    ex = MG.Explorer(2.0)
    found = {}
    verts = list(range(1, maxv + 1))
    for r in range(0, 5):
        for D in combinations(verts, r):
            Dset = set(D)
            F = lambda u: ((u != 1) and (lambda t: t == 2)(_top(u))) ^ (u in Dset)
            S = []
            for c in range(2, 2 * maxv + 2):
                if F(c) != F(c >> 1):
                    S.append(c)
            if len(S) <= 2:
                found[ex._key_of(tuple(S))] = tuple(S)
    return found


def _top(u):
    while u > 3:
        u >>= 1
    return u


def bracket(q, tau, iters=4, log=None):
    t0 = time.process_time()
    ex = WallExplorer(q)
    p = ex.p
    n = ex.grow(tau)
    A, N = ex.matrix()
    lamT, xP = MG.perron(A)
    U, _ = MG.certify(A, xP)
    gamma = 2 * p / (1 - min(lamT, U) / 3) * (1 + 1e-6)
    order = np.asarray(ex.order)
    rank = np.frombuffer(ex.rank, np.int32)
    rows = np.frombuffer(ex.rows, np.int32)
    cols = np.frombuffer(ex.cols, np.int32)
    vals = np.frombuffer(ex.vals, np.int32).astype(float)
    outm = rank[cols] < 0
    orow, ocol, oval = rank[rows[outm]], cols[outm], vals[outm]
    Oids, oinv = np.unique(ocol, return_inverse=True)
    # adjacency of each outside target j to T (both directions)
    adj = [set() for _ in range(len(Oids))]
    for r_, k in zip(orow, oinv):
        adj[k].add(int(r_))
    for k, j in enumerate(Oids):
        for tgt, d in out_moves(ex, int(j)):
            if tgt >= 0 and rank[tgt] >= 0:
                adj[k].add(int(rank[tgt]))
    Dsz = np.frombuffer(ex.Dsize, np.int32)
    DT = Dsz[order]
    DO = Dsz[Oids]
    sizesT = np.frombuffer(ex.size, np.int32)[order]
    t1 = time.process_time()

    def xbar_of(x):
        M = np.zeros(DT.max() + 1)
        np.maximum.at(M, DT, x)
        s = np.arange(len(M))
        xb = np.empty(len(Oids))
        for k in range(len(Oids)):
            a = gamma * max(x[list(adj[k])]) if adj[k] else 0.0
            dist = np.maximum(2, np.abs(s - DO[k]))
            b = np.max(M * gamma ** dist)
            xb[k] = max(a, b)
        return xb

    x = xP.copy()
    best = -np.inf
    for it in range(iters):
        xb = xbar_of(x)
        loss = np.zeros(n)
        np.add.at(loss, orow, p * oval * xb[oinv])
        ratio = (A @ x - loss) / x
        # floating point margin: (k+2) u |A| x per row
        err = (np.diff(A.indptr) + 4) * 2.3e-16 * (abs(A) @ x + loss) / x
        m = float(np.min(ratio - err))
        best = max(best, m)
        if log:
            print(json.dumps(dict(it=it, m=m, ratio_max=float(ratio.max()))), file=log, flush=True)
        c = loss / x
        Ar = (A - sp.diags(c)).tocsr()
        _, x = MG.perron(Ar, x)
        x = np.abs(x)
        x = np.maximum(x, 1e-300)
    small_ok = all(int(rank[ex.key2id[k]]) >= 0 for k in
                   (ex._key_of((2,)), ex._key_of((4, 5))))
    return dict(q=q, tau=tau, n=n, upper=min(lamT, U), lower=best, width=min(lamT, U) - best,
                gamma=gamma, small_in_T=small_ok, n_out=len(Oids),
                cpu=round(time.process_time() - t0, 1), cpu_setup=round(t1 - t0, 1))


if __name__ == '__main__':
    if sys.argv[1] == '--small':
        f = check_small()
        print(len(f), sorted(f.values()))
        sys.exit()
    q, tau = float(sys.argv[1]), float(sys.argv[2])
    print(json.dumps(bracket(q, tau, log=sys.stderr)))
