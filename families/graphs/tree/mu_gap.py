#!/usr/bin/env python3
"""
mu_gap.py -- the infinite-n per-edge spectral gap mu(q) of the t=2 label chain
on the complete binary tree, to additive accuracy eps.  numpy/scipy only.

    mu(q) = lim_{n->inf} (n-1) (1 - lambda_1),     p = q/(q^2+1) < 1/2 for q > 1.

API:   mu_gap(q, eps) -> (estimate, upper_bound, info)
CLI:   python mu_gap.py q eps [--json] [-v]      one evaluation
       python mu_gap.py --trace q tmax [--hop]   convergence/complexity trace

MODEL.  Vertices of a tree carry labels b_v in {0,1}.  One step: pick one of the
E = n-1 edges uniformly; if its endpoints agree nothing happens; if they disagree
they are set to 00, or to 11, each with weight p (weight 1-2p leaks).  This is the
second-moment label chain of random Haar gates (local dimension q) applied to
the tree's edges, as set up in wall_reformulation_notes.md; its leading rate equals that of the mixed sector and of the
even same-sign block (checked there against the repo's edge kernels at n = 8, 10, 12 to 1e-14).  Transition matrix K = I - A/E.

WALLS.  On a tree b -> S(b) = {edges with disagreeing endpoints} is 2-to-1 onto
all edge subsets.  Collapsing an edge = flipping one endpoint v, which toggles the
edges d(v) incident to v.  With deg_S(v) = |S & d(v)|,
    (A u)(S) = |S| u(S) - p * sum_v deg_S(v) u(S ^ d(v)),     S != {} .
S = {} is absorbing and the subspace u({}) = 0 is A-invariant; mu_n is the lowest
eigenvalue there, i.e. E(1 - rho(K)) with rho the Perron root of K >= 0.

INFINITE TREE.  Take the infinite rooted binary tree (heap labels: root 1,
children 2v, 2v+1; an edge is named by its child).  Starting from the root wall
S = {2}, a "forward hop" flips a vertex with deg_S(v) >= 1.  States reachable this
way differ from the half-flipped configuration by finitely many vertex flips (the
root-edge sector).  We lump states into orbits of the tree automorphism group
(child swaps at every vertex), keyed by a hash-consed canonical subtree code.
The claim mu(q) = lowest eigenvalue of A on the root-edge sector of the infinite
tree is not proven here.  It is checked numerically: the exact p-series of that
eigenvalue (mu_series_exact.py, through p^16) matches tree-tensor-network n->inf
values to 2.3e-13 at q >= 14, and finite-height series coefficients saturate to it
(museries_tight.md); the values returned here match the TTN extrapolations of
results/muq/summary.json (see results/mu_gap/validation.txt).

TRUNCATION.  Each hop into a state T costs log(|T|/p); cost(S) = cheapest path
from the root (Dijkstra).  T(tau) = {S : cost(S) <= tau} is nested in tau and is
explored lazily.  mu_tau = lowest eigenvalue of the principal submatrix of the
lumped operator on T(tau).  (The prescribed truncation by <= r flipped vertices
and depth <= D works but is far costlier: see mu_gap_tight.md.)

SYMMETRY.  A is NOT diagonally symmetrizable: removing an isolated flipped vertex
(deg_S(v) = 3, |S| -> |S|-3) has no reverse move (deg_T(v) = 0 is not allowed), so
the zero pattern is asymmetric, also after lumping (counted by --trace: 'asym').
A diagonal similarity preserves zero patterns, so no Kolmogorov-type gauge exists.
A is self-adjoint in the G^{-1} inner product, G = (x)_v [[q^2,q],[q,q^2]]
(wall_reformulation_notes.md), but that gauge is a non-local product over all
vertices and cannot be truncated.  So: no Lanczos, no Kato-Temple.  We use
non-symmetric Arnoldi (ARPACK) instead and rely on Perron-Frobenius:

UPPER BOUND [RIGOROUS, given that the limit defining mu exists].  -A has
nonnegative off-diagonal entries.  For any finite orbit set T of walls at depth
<= D and any n with height > D, the lumped principal submatrix A_T coincides with
the one of the finite tree.  With c = E and A_n the operator on S != {},
    lambda_PF(A_T) := c - rho(c - A_T) >= c - rho(c - A_n) = mu_n,
because a principal submatrix of a nonnegative matrix, and the restriction to
Aut-invariant vectors, cannot have larger spectral radius.  Hence
mu <= lambda_PF(A_T), monotone non-increasing as T grows.  The returned bound is a
Collatz-Wielandt certificate, U = max_{i in R} (A_R x)_i / x_i for the computed
Perron vector x > 0 on a support R inside T, with a bound on floating-point
rounding added.  This holds for any x > 0, so it does not depend on the
eigensolver having converged.

LOWER BOUND.  None rigorous.  The natural certificate would be a positive
supersolution of the infinite operator, A x >= m x everywhere; we have none whose
tail is controlled (x = 1 works only on states with |S| > m/(1-2p), and the
truncation boundary contains states with |S| = 4..7 at every depth).
The stopping rule is a HEURISTIC.  Checkpoints are taken each time the orbit
count has doubled.  The last four values are extrapolated geometrically (ratio =
geometric mean of the last two difference ratios).  The predicted error is the
spread of the tail between that ratio and the larger one, plus 20% of the tail
and of the last step, and at least the change of the extrapolated value since
the previous checkpoint.  Stop when it is < eps/2.  Tuned on traces at
q = 1.5, 2, 3 (actual <= predicted error at every checkpoint); validated at
q = 1.5 ... 8 in results/mu_gap/validation.txt.

COMPLEXITY.  A hop into T costs log(|T|/p) >= log(1/p) > log 2, so every state
with cost <= tau is reachable in h <= tau/log 2 hops.  The vertices flipped along
h hops, together with the root edge, form a connected set of <= h+2 vertices
containing the root (a flipped vertex must touch a wall, and walls only touch
already-flipped vertices or the root edge); a state is a subset of that set.  So
there are < 8^(h+3) states: the state count is at most exponential in tau
(measured: x1.3 per unit of tau, about 2.6^h at hop depth h).  The work per
state is polynomial in tau, and the Arnoldi iteration count stays bounded in
practice.  The error of mu_tau decays geometrically in tau
(measured, not proven).  Hence the cost is a power of 1/eps for every fixed
q > 1; the exponent grows without bound as q -> 1 because the error ratio per
unit of tau -> 1.  Measured exponents: results/mu_gap/validation.txt.
"""
import sys, time, math, heapq, json
from array import array
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla


class Explorer:
    """Lazy Dijkstra over orbits of the root-edge sector of the infinite tree."""

    def __init__(self, q, hop=False):
        self.p = q / (q * q + 1.0)
        self.hop = hop                      # True: cost 1 per hop (plain BFS depth)
        self.tab = {0: 0}                    # hash-consed subtree codes
        self.key2id, self.reps, self.size = {}, [], array('i')
        self.cost, self.done = array('d'), bytearray()
        self.rank = array('i')              # finalisation order, -1 if not final
        self.order = []                     # ids in finalisation order
        self.rows, self.cols, self.vals = array('i'), array('i'), array('i')
        self.heap = []
        self._new(self._key_of((2,)), (2,), 0.0)

    # ---- canonical forms ------------------------------------------------
    def _intern(self, a, b):
        k = (a << 40 | b) if a <= b else (b << 40 | a)
        i = self.tab.get(k)
        if i is None:
            i = len(self.tab)
            self.tab[k] = i
        return i

    def _codes(self, S):
        """code[v] for every strict ancestor v of a wall: canonical id of the wall
        pattern strictly below v (0 = no walls).  A child entry is 2*code + wall bit."""
        act = set()
        for c in S:
            x = c >> 1
            while x and x not in act:
                act.add(x)
                x >>= 1
        code = {}
        for v in sorted(act, reverse=True):
            a, b = 2 * v, 2 * v + 1
            code[v] = self._intern(2 * code.get(a, 0) + (a in S),
                                   2 * code.get(b, 0) + (b in S))
        return code

    def _key_of(self, S):
        return self._codes(set(S))[1]

    def _flipkey(self, S, code, v):
        """Root code of S ^ d(v), updating only the path from v to the root."""
        a, b = 2 * v, 2 * v + 1
        cv = self._intern(2 * code.get(a, 0) + (a not in S), 2 * code.get(b, 0) + (b not in S))
        c, bit = v, (v not in S)
        while c > 1:
            s = c ^ 1
            cv = self._intern(2 * cv + bit, 2 * code.get(s, 0) + (s in S))
            c >>= 1
            bit = c in S
        return cv

    # ---- exploration ----------------------------------------------------
    def _new(self, key, rep, cst):
        i = len(self.reps)
        self.key2id[key] = i
        self.reps.append(array('q', rep).tobytes())   # freed once expanded
        self.size.append(len(rep))
        self.cost.append(cst)
        self.done.append(0)
        self.rank.append(-1)
        heapq.heappush(self.heap, (cst, i))
        return i

    def _expand(self, i):
        S = set(array('q', self.reps[i]))
        self.reps[i] = None
        code = self._codes(S)
        cand = {x for c in S for x in (c, c >> 1)}
        cand.discard(0)
        acc = {}
        c0 = self.cost[i]
        for v in cand:
            es = (2 * v, 2 * v + 1, v) if v > 1 else (2, 3)
            d = sum(1 for e in es if e in S)
            if d == 0 or (d == len(es) == len(S)):
                continue                    # no move, or absorbed into S = {}
            key = self._flipkey(S, code, v)
            j = self.key2id.get(key)
            if j is None:
                T = S.symmetric_difference(es)
                w = 1.0 if self.hop else math.log(len(T) / self.p)
                j = self._new(key, tuple(sorted(T)), c0 + w)
            elif not self.done[j]:
                w = 1.0 if self.hop else math.log(self.size[j] / self.p)
                if c0 + w < self.cost[j]:
                    self.cost[j] = c0 + w
                    heapq.heappush(self.heap, (c0 + w, j))
            acc[j] = acc.get(j, 0) + d
        for j, d in acc.items():
            self.rows.append(i)
            self.cols.append(j)
            self.vals.append(d)

    def grow(self, tau):
        """Finalise and expand every state with cost <= tau."""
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
        """Lumped A on the finalised set, in finalisation order (dropping the rest)."""
        n = len(self.order)
        rk = np.frombuffer(self.rank, np.int32).copy()
        r = rk[np.frombuffer(self.rows, np.int32)]
        c = rk[np.frombuffer(self.cols, np.int32)]
        keep = (r >= 0) & (c >= 0)
        v = np.frombuffer(self.vals, np.int32)[keep].astype(float)
        N = sp.csr_matrix((v, (r[keep], c[keep])), shape=(n, n))
        diag = np.frombuffer(self.size, np.int32)[np.asarray(self.order)].astype(float)
        return (sp.diags(diag) - self.p * N).tocsr(), N


def perron(A, v0=None):
    """Lowest-real-part eigenvalue of the Metzler-type matrix A (real, simple) and
    its right eigenvector, normalised positive."""
    n = A.shape[0]
    if n <= 1200:
        w, V = np.linalg.eig(A.toarray())
        k = np.argmin(w.real)
        lam, x = w[k].real, V[:, k].real
    else:
        if v0 is not None and len(v0) < n:
            v0 = np.concatenate([v0, np.full(n - len(v0), 1e-3 * np.abs(v0).min() + 1e-300)])
        w, V = sla.eigs(A, k=1, which='SR', v0=v0, ncv=min(40, n - 2),
                        tol=1e-14, maxiter=100000)
        lam, x = w[0].real, V[:, 0].real
    x = x if x.sum() > 0 else -x
    return lam, x / np.abs(x).max()


def certify(A, x, floor=1e-13):
    """Collatz-Wielandt: for x > 0 on R, lambda_PF(A) <= lambda_PF(A_RR) <= max_R (A_RR x)/x.
    Each row's floating-point error is bounded by (k+2) u (|A| x)_i, k = entries in the row."""
    R = x > floor
    xr = np.where(R, x, 0.0)
    y = A @ xr
    err = (np.diff(A.indptr) + 2) * 1.2e-16 * (abs(A) @ xr)
    return float(np.max((y[R] + err[R]) / x[R])) * (1 + 1e-15), int(R.sum())


def _geom(m):
    """Geometric extrapolation from the last 4 values of m: (estimate, spread)."""
    d = m[:-1] - m[1:]
    if len(d) < 3 or (d[-3:] <= 0).any():
        return None
    r = d[-2:] / d[-3:-1]
    rho = min(math.exp(np.log(r).mean()), 0.95)
    rh = min(r.max(), 0.95)
    tail = d[-1] * rho / (1 - rho)
    return m[-1] - tail, (d[-1] * rh / (1 - rh) - tail) + 0.2 * tail + 0.2 * d[-1]


def tail_estimate(mus):
    """HEURISTIC.  mus = mu at checkpoints whose orbit counts grow by >= 2x.
    Estimate = geometric extrapolation (ratio = geometric mean of the last two
    difference ratios); predicted error = tail spread between that ratio and the
    larger one + 20% of tail + 20% of last step, and at least the change of the
    estimate since the previous checkpoint.  Tuned on traces at q = 1.5, 2, 3:
    actual/predicted <= 1 at every checkpoint; the stop rule asks predicted < eps/2."""
    m = np.asarray(mus)
    a, b = _geom(m), _geom(m[:-1])
    if a is None or b is None:
        return None
    return a[0], max(a[1], abs(a[0] - b[0]))


def mu_gap(q, eps, tmax=550.0, fac=2.0, hop=False, max_seen=8e6, log=None):
    """mu(q) to additive accuracy eps (heuristic stopping, see module docstring).
    Returns (estimate, upper_bound, info).  upper_bound is rigorous (given the
    existence of the n -> inf limit); estimate carries the heuristic predicted error."""
    t0 = time.time()
    ex = Explorer(q, hop=hop)
    tau = 0.0 if hop else math.log(2 / ex.p)
    mus, ub, hist, v0, last_n = [], np.inf, [], None, 0
    status, t_last, step = 'tmax', t0, 0.0
    while time.time() - t0 + 3 * step < tmax:      # next checkpoint predicted <= 3x the last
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
    """Print one JSON line per checkpoint (for the complexity study)."""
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
        Nc = N.tocsr()
        asym = int(((Nc != 0).astype(int) - (Nc.T != 0).astype(int)).count_nonzero())
        print(json.dumps(dict(q=q, hop=hop, tau=tau, n=n, mu=lam, U=U, nR=nR, asym=asym,
                              seen=len(ex.reps), codes=len(ex.tab),
                              t_build=round(tb, 2), t=round(time.time() - t0, 2))), flush=True)
        step, t_last = time.time() - t_last, time.time()


if __name__ == '__main__':
    if sys.argv[1] == '--trace':
        trace(float(sys.argv[2]), float(sys.argv[3]), hop='--hop' in sys.argv)
    else:
        q, eps = float(sys.argv[1]), float(sys.argv[2])
        est, ub, info = mu_gap(q, eps, log=sys.stderr if '-v' in sys.argv else None)
        if '--json' in sys.argv:
            info['history'] = [[h['n'], h['mu'], h['t']] for h in info['history']]
            print(json.dumps(dict(info, estimate=est, upper_bound=ub)))
            sys.exit()
        print(f"q={q} eps={eps:g}: mu ~ {est:.12f}  (upper bound {ub:.12f}; "
              f"{info['status']}, predicted error {info['predicted_error']:.1e}, "
              f"{info['orbits']} orbits, {info['seconds']:.1f} s)")
