#!/usr/bin/env python3
"""
Exact rational small-p series of mu(q) = lim_n (n-1)(1-lambda_1) for the
complete binary tree, p = q/(q^2+1).

Operator (wall_reformulation_notes.md):
    (A u)(S) = |S| u(S) - p * sum_v deg_S(v) u(S ^ d(v)),   S != empty.
mu = smallest eigenvalue of A.

Method: Bloch / Rayleigh-Schrodinger perturbation theory for the LEFT
eigenvector, in exact Fractions, on the automorphism-lumped (orbit) space.
Left vectors spread only by "forward" hops S -> S^d(v) with deg_S(v) >= 1,
i.e. by flipping a vertex next to an existing wall, so the order-m left
correction lives on states at most m such hops from the model space; no
truncation is imposed -- supports grow exactly as the recursion demands.

Trees: height h (root depth 0, leaves depth h, n = 2^(h+1)-1), or h=None for
the infinite tree (no leaves).  Vertices use heap indexing (root 1, children
2v, 2v+1); an edge is named by its child vertex.  States are frozensets of
edges; orbits under Aut(tree) (child swaps at every vertex, incl. the root)
are keyed by a recursive canonical form.

Model space P: |S| = 1 orbits.  Infinite tree: only the root-edge orbit is
reachable by finitely many flips, so P is 1-dim and this is plain RS.  Finite
h: P = the h single-wall orbits (one per edge depth); generalized Bloch gives
an h x h H_eff(p), whose root eigenvalue is then expanded.

Usage: python mu_series_exact.py K [h|inf] [--json out.json]
"""
import sys, time, json
from fractions import Fraction


def canon(S):
    active = set()
    for c in S:
        x = c
        while x >= 1 and x not in active:
            active.add(x)
            x >>= 1

    def rec(v):
        parts = []
        for c in (2 * v, 2 * v + 1):
            parts.append((c in S, rec(c)) if c in active else ())
        parts.sort()
        return tuple(parts)
    return rec(1)


class Space:
    def __init__(self, h):
        self.h = h            # None = infinite
        self.key2rep = {}
        self.key2id = {}
        self.reps = []
        self.size = []        # |S|
        self.nbrs = []        # list of (target id, deg), lazily filled

    def has_children(self, v):
        return self.h is None or (v.bit_length() - 1) < self.h

    def oid(self, S):
        k = canon(S)
        i = self.key2id.get(k)
        if i is None:
            i = len(self.reps)
            self.key2id[k] = i
            self.reps.append(S)
            self.size.append(len(S))
            self.nbrs.append(None)
        return i

    def neighbours(self, i):
        nb = self.nbrs[i]
        if nb is not None:
            return nb
        S = self.reps[i]
        cand = set()
        for c in S:
            cand.add(c)
            cand.add(c >> 1)
        acc = {}
        for v in cand:
            es = []
            if v > 1:
                es.append(v)
            if self.has_children(v):
                es += [2 * v, 2 * v + 1]
            deg = sum(1 for e in es if e in S)
            if deg == 0:
                continue
            T = S.symmetric_difference(es)
            if not T:
                continue          # absorbed (empty set), dropped
            j = self.oid(frozenset(T))
            acc[j] = acc.get(j, 0) + deg
        nb = list(acc.items())
        self.nbrs[i] = nb
        return nb


def applyV(sp, x):
    """y = V x with V = -(hop-count matrix)^T: scatter -deg*x[S] onto T."""
    y = {}
    for i, xi in x.items():
        for j, d in sp.neighbours(i):
            y[j] = y.get(j, 0) - d * xi
    return y


def bloch(K, h, log=None):
    sp = Space(h)
    if h is None:
        P = [sp.oid(frozenset([2]))]
    else:
        P = [sp.oid(frozenset([1 << d])) for d in range(1, h + 1)]
    Pset = {pi: a for a, pi in enumerate(P)}
    npP = len(P)
    # Omega[m][a] = sparse column for model state a
    Omega = [[{P[a]: Fraction(1)} for a in range(npP)]]
    H = {}
    t0 = time.time()
    for m in range(1, K + 1):
        cols = [applyV(sp, Omega[m - 1][a]) for a in range(npP)]
        H[m] = [[cols[a].get(P[b], 0) for a in range(npP)] for b in range(npP)]  # H[m][b][a]
        if m == K:
            break
        newcols = []
        for a in range(npP):
            r = cols[a]
            for k in range(1, m):
                Hk = H[k]
                for b in range(npP):
                    hba = Hk[b][a]
                    if hba == 0:
                        continue
                    for i, v in Omega[m - k][b].items():
                        r[i] = r.get(i, 0) - v * hba
            out = {}
            for i, v in r.items():
                if i in Pset or v == 0:
                    continue
                s = sp.size[i]
                assert s != 1, "unexpected |S|=1 state outside P"
                out[i] = Fraction(v, 1 - s) if isinstance(v, int) else v / (1 - s)
            newcols.append(out)
        Omega.append(newcols)
        if log:
            print(f"  order {m}: |supp Omega^{m}| = {max(len(c) for c in newcols)},"
                  f" orbits seen = {len(sp.reps)}, t = {time.time()-t0:.1f}s",
                  file=log, flush=True)
    return P, H, len(sp.reps)


def root_eigen_series(H, K):
    """H_eff = I + sum_m p^m H[m]; M(p) = sum_j p^j H[j+1].  Root = index 0.
    Nondegenerate RS for the eigenvalue of M near M0[0][0] = -1 (M0 must be
    diagonal with the root entry simple).  Returns [c0..cK] of lambda."""
    n = len(H[1])
    M = [H[j + 1] for j in range(K)]
    M0 = M[0]
    for a in range(n):
        for b in range(n):
            if a != b:
                assert M0[a][b] == 0, "M0 not diagonal"
    nu0 = Fraction(M0[0][0])
    for a in range(1, n):
        assert M0[a][a] != nu0
    x = [[Fraction(1)] + [Fraction(0)] * (n - 1)]
    nu = [nu0]
    for j in range(1, K):
        rhs = [Fraction(0)] * n
        for i in range(1, j + 1):
            Mi, xv = M[i], x[j - i]
            for a in range(n):
                rhs[a] -= sum(Mi[a][b] * xv[b] for b in range(n))
        nuj = -rhs[0]
        nu.append(nuj)
        for i in range(1, j):
            for a in range(n):
                rhs[a] += nu[i] * x[j - i][a]
        xj = [Fraction(0)] * n
        for a in range(1, n):
            xj[a] = rhs[a] / (M0[a][a] - nu0)
        x.append(xj)
    return [Fraction(1)] + nu


def main():
    K = int(sys.argv[1])
    h = None if sys.argv[2] == 'inf' else int(sys.argv[2])
    out = sys.argv[sys.argv.index('--json') + 1] if '--json' in sys.argv else None
    t0 = time.time()
    P, H, norb = bloch(K, h, log=sys.stderr)
    c = root_eigen_series(H, K)
    dt = time.time() - t0
    print(f"h={h} K={K} |P|={len(P)} orbits={norb} t={dt:.1f}s")
    for k, ck in enumerate(c):
        print(f"  c{k} = {ck}  ({float(ck):.12g})")
    if out:
        with open(out, 'w') as f:
            json.dump(dict(h=h, K=K, orbits=norb, seconds=dt,
                           coeffs=[str(ck) for ck in c]), f)


if __name__ == '__main__':
    main()
