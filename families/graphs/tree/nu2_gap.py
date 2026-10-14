#!/usr/bin/env python3
"""
nu2_gap.py -- the cherry-band rate nu2(q): principal eigenvalue of the wall operator
    (A u)(S) = |S| u(S) - p sum_v |S & d(v)| u(S ^ d(v)),   S != {} (S = {} absorbing)
on the CANOPY tree, started from one wall on a leaf edge.  Same construction as
mu_gap.py (Perron upper bound, Dijkstra cost truncation, geometric extrapolation).

CANOPY TREE.  Levels 0 (leaves), 1, 2, ...; each vertex at level >= 1 has two children
one level down and one parent; leaves have degree 1.  Seen from the start leaf a_0 the
tree is a spine a_0, a_1, a_2, ... (a_l at level l) with a complete binary subtree H_l
of height l-1 hanging off a_l (H_1 is one leaf).  Edges are named by their lower
endpoint.  Vertex ids: spine a_l = (l,0), vertex j of H_l (heap index, root j=1) = (l,j);
both packed as l<<40|j.  Lumping: swaps of children inside the hanging subtrees.
A flip at a leaf with a wall removes it, so walls are absorbed and move: the sector is
a band, not a bound state.  S = {} is dropped (u({}) = 0), as in mu_gap.py.

API:  nu2_gap(q, eps) -> (estimate, upper_bound, info);  trace(q, tmax, hop)
CLI:  python nu2_gap.py q eps [-v] [--json] [--hop]   |   --trace q tmax [--hop]
Upper bound: lambda_PF of any finite lumped principal submatrix >= the n -> inf bottom
of the band (Perron-Frobenius, as in mu_gap.py); Collatz-Wielandt certificate.
"""
import sys, time, math, heapq, json
from array import array
import numpy as np
import scipy.sparse as sp
from mu_gap import perron, certify as _certify, tail_estimate


def certify(A, x):
    """Collatz-Wielandt bound, best over several support floors (a tiny floor lets
    near-zero tail entries of x spoil the ratio on large balls)."""
    best = None
    for fl in (1e-13, 1e-10, 1e-8, 1e-6, 1e-4):
        u, nR = _certify(A, x, fl)
        if best is None or u < best[0]:
            best = (u, nR)
    return best

SH = 40
MASK = (1 << SH) - 1


def inc(v):
    """Edges incident to vertex v (edges named by lower endpoint)."""
    l, j = v >> SH, v & MASK
    if j == 0:
        return (v,) if l == 0 else (v, (l - 1) << SH, l << SH | 1)
    lev = l - 1 - (j.bit_length() - 1)
    return (v,) if lev == 0 else (v, l << SH | 2 * j, l << SH | 2 * j + 1)


def ends(e):
    """The two endpoints of edge e: lower endpoint, parent."""
    l, j = e >> SH, e & MASK
    if j == 0:
        return e, (l + 1) << SH
    return e, (l << SH if j == 1 else l << SH | j >> 1)


class Explorer:
    def __init__(self, q, hop=False):
        self.p = q / (q * q + 1.0)
        self.hop = hop
        self.tab = {0: 0}
        self.key2id, self.reps, self.size = {}, [], array('i')
        self.cost, self.done = array('d'), bytearray()
        self.rank = array('i')
        self.order = []
        self.rows, self.cols, self.vals = array('i'), array('i'), array('i')
        self.heap = []
        s0 = (0,)
        self._new(self._key_of(s0), s0, 0.0)

    def _intern(self, w, a, b):
        k = (w, a, b) if a <= b else (w, b, a)
        i = self.tab.get(k)
        if i is None:
            i = len(self.tab)
            self.tab[k] = i
        return i

    def _key_of(self, S):
        """Canonical key: spine wall levels + per-hanging-subtree canonical codes."""
        spine, hang = [], {}
        for e in S:
            l, j = e >> SH, e & MASK
            if j == 0:
                spine.append(l)
            else:
                hang.setdefault(l, []).append(j)
        out = []
        for l, js in hang.items():
            act = set(js)
            for j in js:
                j >>= 1
                while j and j not in act:
                    act.add(j)
                    j >>= 1
            wall = set(js)
            code = {}
            for j in sorted(act, reverse=True):
                code[j] = self._intern(j in wall, code.get(2 * j, 0), code.get(2 * j + 1, 0))
            out.append((l, code[1]))
        out.sort()
        return (tuple(sorted(spine)), tuple(out))

    def _new(self, key, rep, cst):
        i = len(self.reps)
        self.key2id[key] = i
        self.reps.append(array('q', rep).tobytes())
        self.size.append(len(rep))
        self.cost.append(cst)
        self.done.append(0)
        self.rank.append(-1)
        heapq.heappush(self.heap, (cst, i))
        return i

    def _expand(self, i):
        S = set(array('q', self.reps[i]))
        self.reps[i] = None
        cand = set()
        for e in S:
            cand.update(ends(e))
        acc = {}
        c0 = self.cost[i]
        for v in cand:
            es = inc(v)
            d = sum(1 for e in es if e in S)
            if d == 0:
                continue
            T = S.symmetric_difference(es)
            if not T:
                continue                      # absorbed into S = {}
            key = self._key_of(T)
            j = self.key2id.get(key)
            if j is None:
                w = 1.0 if self.hop else math.log(len(T) / self.p)
                j = self._new(key, tuple(sorted(T)), c0 + w)
            elif not self.done[j]:
                w = 1.0 if self.hop else math.log(self.size[j] / self.p)
                if c0 + w < self.cost[j]:
                    self.cost[j] = c0 + w
                    heapq.heappush(self.heap, (c0 + w, j))
            acc[j] = acc.get(j, 0) + d
        for j, d in acc.items():
            self.rows.append(i); self.cols.append(j); self.vals.append(d)

    def grow(self, tau):
        h = self.heap
        while h and h[0][0] <= tau + 1e-12:
            c, i = heapq.heappop(h)
            if self.done[i] or c > self.cost[i]:
                continue
            self.done[i] = 1
            self.rank[i] = len(self.order)
            self.order.append(i)
            self._expand(i)
        return len(self.order)

    def matrix(self):
        n = len(self.order)
        rk = np.frombuffer(self.rank, np.int32).copy()
        r = rk[np.frombuffer(self.rows, np.int32)]
        c = rk[np.frombuffer(self.cols, np.int32)]
        keep = (r >= 0) & (c >= 0)
        v = np.frombuffer(self.vals, np.int32)[keep].astype(float)
        N = sp.csr_matrix((v, (r[keep], c[keep])), shape=(n, n))
        diag = np.frombuffer(self.size, np.int32)[np.asarray(self.order)].astype(float)
        return (sp.diags(diag) - self.p * N).tocsr(), N


def nu2_gap(q, eps, tmax=550.0, fac=2.0, hop=False, max_seen=8e6, log=None):
    """nu2(q) to additive accuracy eps (heuristic stopping, as in mu_gap).
    Returns (estimate, upper_bound, info); upper_bound is rigorous."""
    t0 = time.time()
    ex = Explorer(q, hop=hop)
    tau = 0.0 if hop else math.log(2 / ex.p)
    mus, ub, hist, v0, last_n = [], np.inf, [], None, 0
    status, t_last, step = 'tmax', t0, 0.0
    while time.time() - t0 + 3 * step < tmax:
        if len(ex.reps) > max_seen:
            status = 'memory'
            break
        n = ex.grow(tau)
        tau += 0.5
        if n < fac * last_n:
            continue
        last_n = n
        A, _ = ex.matrix()
        lam, x = perron(A, v0)
        v0 = x
        U, nR = certify(A, x)
        ub = min(ub, U)
        mus.append(lam)
        te = tail_estimate(mus)
        est, perr = te if te else (lam, np.inf)
        hist.append(dict(tau=tau - 0.5, n=n, mu=lam, U=U, est=est, perr=perr,
                         t=round(time.time() - t0, 3)))
        if log:
            print(json.dumps(hist[-1]), file=log, flush=True)
        step, t_last = time.time() - t_last, time.time()
        if perr < eps / 2:
            status = 'ok'
            break
    info = dict(q=q, eps=eps, status=status, seconds=time.time() - t0, tau=hist[-1]['tau'],
                orbits=last_n, predicted_error=hist[-1]['perr'], history=hist)
    return hist[-1]['est'], ub, info


def trace(q, tmax, hop=False):
    t0 = time.time()
    ex = Explorer(q, hop=hop)
    tau, v0, last = (0.0 if hop else math.log(2 / ex.p) - 1.0), None, 0
    t_last, step = t0, 0.0
    while time.time() - t0 + 3 * step < tmax:
        tau += 1.0
        n = ex.grow(tau)
        if n == last:
            continue
        last = n
        tb = time.time() - t0
        A, N = ex.matrix()
        lam, x = perron(A, v0)
        v0 = x
        U, nR = certify(A, x)
        print(json.dumps(dict(q=q, hop=hop, tau=tau, n=n, mu=lam, U=U, nR=nR,
                              seen=len(ex.reps), t_build=round(tb, 2),
                              t=round(time.time() - t0, 2))), flush=True)
        step, t_last = time.time() - t_last, time.time()


if __name__ == '__main__':
    if sys.argv[1] == '--trace':
        trace(float(sys.argv[2]), float(sys.argv[3]), hop='--hop' in sys.argv)
    else:
        q, eps = float(sys.argv[1]), float(sys.argv[2])
        est, ub, info = nu2_gap(q, eps, hop='--hop' in sys.argv,
                                log=sys.stderr if '-v' in sys.argv else None)
        if '--json' in sys.argv:
            info['history'] = [[h['n'], h['mu'], h['t']] for h in info['history']]
            print(json.dumps(dict(info, estimate=est, upper_bound=ub)))
            sys.exit()
        print(f"q={q} eps={eps:g}: nu2 ~ {est:.12f}  (upper bound {ub:.12f}; "
              f"{info['status']}, predicted error {info['predicted_error']:.1e}, "
              f"{info['orbits']} orbits, {info['seconds']:.1f} s)")
