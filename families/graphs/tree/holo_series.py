#!/usr/bin/env python3
"""
holo_series.py -- exact small-p series of the per-edge gap on the HOLOGRAPHIC
tree (every internal vertex has degree 3; centre vertex with 3 branches, each a
complete binary tree; leaves of degree 1).  p = q/(q^2+1).

Wall operator (mu_gap.py docstring):
    (A u)(S) = |S| u(S) - p * sum_v deg_S(v) u(S ^ d(v)),   S != {}.
mu_n = lowest eigenvalue of A = (n-1)(1-lambda_1).

Two geometries, both lumped by automorphisms (orbits keyed by canonical forms):

  bulk      infinite 3-regular tree rooted at an edge e0 = two infinite rooted
            binary trees (sides s=0,1) whose roots are joined by e0.  Lumped by
            Aut fixing e0 setwise (child swaps everywhere + side swap).  Start
            S = {e0}.  A single wall on another edge differs from {e0} by
            infinitely many vertex flips (both sides of every edge are infinite),
            so the sector holds no other 1-wall state: plain nondegenerate RS.

  finite h  holographic tree with h layers (n = 3*2^h - 2).  Lumped by its full
            Aut (S3 on branches x child swaps).  Model space P = the h single-wall
            orbits (one per layer); generalized Bloch PT gives an h x h H_eff(p).
            Its lowest eigenvalue is the gap (Perron vector is Aut-invariant).

Bloch / RS for the LEFT eigenvector in exact Fractions, as in mu_series_exact.py.
Odd orders vanish (all degrees odd => each flip changes |S| parity); this is
asserted.  For finite h the order-p^2 matrix H[2] is not diagonal (leaf-edge and
cherry-top single walls mix at order p^2), so the eigenvalue series in s = p^2 is
done by nondegenerate RS on M(s) = sum_j s^j H[2j+2] around the lowest simple
eigenvalue of M0 = H[2], in exact arithmetic over Q(sqrt D) (D from M0).

Size cap (exact): a hop lowers |S| by at most 3, so the order-m left vector
enters H up to order K only on states with |S| <= 1 + 3(K-m); larger states are
never created.

Per-column truncation (--kfull/--cut): Bloch column a (single wall at height k above
the leaves) is computed to order N_a = K for k <= kfull, else K - cut*(k-kfull)
(floored at 2).  Any recursion step that would need an uncomputed column order
is counted ('violations'); with 0 violations the low columns are exact, and the
remaining approximation (truncated deep-column entries of H_eff) is checked by
varying kfull/cut.

Usage:
  python holo_series.py bulk K [--json out]
  python holo_series.py finite K h [--kfull k] [--cut c] [--json out]
"""
import sys, time, json
from fractions import Fraction


# ---------------------------------------------------------------- geometries
def _bin_rec(v, S, active):
    parts = []
    for c in (2 * v, 2 * v + 1):
        parts.append((c in S, _bin_rec(c, S, active)) if c in active else ())
    parts.sort()
    return tuple(parts)


def _anc(cs):
    act = set()
    for c in cs:
        x = c
        while x >= 1 and x not in act:
            act.add(x)
            x >>= 1
    return act


class Bulk:
    """Edges: 0 = e0; (s, c), c >= 2 encoded as 2*c + s.  Vertices (s, c), c >= 1."""
    name = 'bulk'

    def start(self):
        return [frozenset([0])]

    def boundary(self, s, c):
        es = [2 * (2 * c) + s, 2 * (2 * c + 1) + s]
        es.append(0 if c == 1 else 2 * c + s)
        return es

    def cand(self, S):
        out = set()
        for e in S:
            if e == 0:
                out.add((0, 1)); out.add((1, 1))
            else:
                s, c = e & 1, e >> 1
                out.add((s, c)); out.add((s, c >> 1))
        return out

    def canon(self, S):
        side = ([], [])
        for e in S:
            if e:
                side[e & 1].append(e >> 1)
        codes = []
        for s in (0, 1):
            Ss = set(side[s])
            act = _anc(Ss)
            codes.append(_bin_rec(1, Ss, act) if Ss else ())
        codes.sort()
        return (0 in S, tuple(codes))


class Holo:
    """h layers. Edges (j, c): branch j in 0..2, heap index c >= 1 (c=1: edge to
    centre), encoded 4*c + j.  Vertices: 'C' (centre) or (j, c); leaf iff
    c.bit_length() == h."""
    name = 'finite'

    def __init__(self, h):
        assert h >= 1
        self.h = h

    def start(self):
        # one rep per layer d = 1..h: edge (0, 2^(d-1))
        return [frozenset([4 * (1 << (d - 1))]) for d in range(1, self.h + 1)]

    def boundary(self, v):
        if v == 'C':
            return [4 + j for j in range(3)]
        j, c = v
        es = [4 * c + j]
        if c.bit_length() < self.h:
            es += [4 * (2 * c) + j, 4 * (2 * c + 1) + j]
        return es

    def cand(self, S):
        out = set()
        for e in S:
            j, c = e & 3, e >> 2
            out.add((j, c))
            out.add('C' if c == 1 else (j, c >> 1))
        return out

    def canon(self, S):
        br = ([], [], [])
        for e in S:
            br[e & 3].append(e >> 2)
        codes = []
        for j in range(3):
            if not br[j]:
                codes.append(())
                continue
            Ss = set(br[j])
            act = _anc(Ss)
            codes.append((1 in Ss, _bin_rec(1, Ss, act)))
        codes.sort()
        return tuple(codes)


class Space:
    def __init__(self, geo):
        self.geo = geo
        self.key2id, self.reps, self.size, self.nbrs = {}, [], [], []

    def oid(self, S):
        k = self.geo.canon(S)
        i = self.key2id.get(k)
        if i is None:
            i = len(self.reps)
            self.key2id[k] = i
            self.reps.append(S); self.size.append(len(S)); self.nbrs.append(None)
        return i

    def neighbours(self, i, cap=None):
        """Hops S -> T (T != {}), with multiplicity deg_S(v).  If cap is given
        and binding (cap < |S|+1), only targets with |T| <= cap, uncached."""
        if cap is not None and cap >= self.size[i] + 1:
            cap = None
        nb = self.nbrs[i]
        if nb is not None and cap is None:
            return nb
        S, geo = self.reps[i], self.geo
        acc = {}
        for v in geo.cand(S):
            es = geo.boundary(*v) if isinstance(geo, Bulk) else geo.boundary(v)
            deg = sum(1 for e in es if e in S)
            if deg == 0:
                continue
            if cap is not None and len(S) + len(es) - 2 * deg > cap:
                continue
            T = S.symmetric_difference(es)
            if not T:
                continue                      # absorbed
            j = self.oid(frozenset(T))
            acc[j] = acc.get(j, 0) + deg
        nb = list(acc.items())
        if cap is None:
            self.nbrs[i] = nb
        return nb


def applyV(sp, x, cap=None):
    """y = V x; with cap, only targets of size <= cap (a hop lowers |S| by <= 3,
    so the order-m left vector matters only on |S| <= 1 + 3(K - m))."""
    y = {}
    for i, xi in x.items():
        if cap is not None and sp.size[i] - 3 > cap:
            continue
        for j, d in sp.neighbours(i, cap):
            y[j] = y.get(j, 0) - d * xi
    return y


# ---------------------------------------------------------------- Bloch
def bloch(K, geo, Ncol=None, log=None):
    sp = Space(geo)
    P = [sp.oid(S) for S in geo.start()]
    nP = len(P)
    assert len(set(P)) == nP
    Pset = {pi: a for a, pi in enumerate(P)}
    N = Ncol or [K] * nP
    Omega = [[{P[a]: Fraction(1)} for a in range(nP)]]
    H = {}
    viol = 0
    t0 = time.time()
    for m in range(1, K + 1):
        cap = 1 + 3 * (K - m)
        cols = [applyV(sp, Omega[m - 1][a], cap) if m <= N[a] else None for a in range(nP)]
        H[m] = [[(cols[a].get(P[b], 0) if cols[a] is not None else 0)
                 for a in range(nP)] for b in range(nP)]
        if m == K:
            break
        newcols = []
        for a in range(nP):
            if m >= N[a]:
                newcols.append(None)
                continue
            r = cols[a]
            for k in range(1, m):
                Hk = H[k]
                for b in range(nP):
                    hba = Hk[b][a]
                    if hba == 0:
                        continue
                    col = Omega[m - k][b]
                    if col is None:
                        viol += 1
                        continue
                    for i, v in col.items():
                        if sp.size[i] <= cap:
                            r[i] = r.get(i, 0) - v * hba
            out = {}
            for i, v in r.items():
                if i in Pset or v == 0:
                    continue
                s = sp.size[i]
                assert s != 1, "unexpected 1-wall state outside P"
                out[i] = Fraction(v, 1 - s) if isinstance(v, int) else v / (1 - s)
            newcols.append(out)
        Omega.append(newcols)
        if log:
            sz = max((len(c) for c in newcols if c is not None), default=0)
            print(f"  order {m}: max|supp| = {sz}, orbits = {len(sp.reps)},"
                  f" viol = {viol}, t = {time.time()-t0:.1f}s", file=log, flush=True)
    return P, H, len(sp.reps), viol


# ---------------------------------------------------------------- Q(sqrt D)
class QD:
    D = 1
    __slots__ = ('a', 'b')

    def __init__(self, a, b=0):
        self.a = Fraction(a); self.b = Fraction(b)

    @staticmethod
    def c(x):
        return x if isinstance(x, QD) else QD(x)

    def __add__(s, o): o = QD.c(o); return QD(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o): o = QD.c(o); return QD(s.a - o.a, s.b - o.b)
    def __rsub__(s, o): return QD.c(o) - s
    def __neg__(s): return QD(-s.a, -s.b)
    def __mul__(s, o):
        o = QD.c(o)
        return QD(s.a * o.a + QD.D * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = QD.c(o)
        n = o.a * o.a - QD.D * o.b * o.b
        return s * QD(o.a / n, -o.b / n)
    def iszero(s): return s.a == 0 and s.b == 0
    def __float__(s): return float(s.a) + float(s.b) * QD.D ** 0.5
    def __repr__(s):
        if s.b == 0 or QD.D == 1:
            return str(s.a + (s.b if QD.D == 1 else 0))
        return f"{s.a} + ({s.b})*sqrt({QD.D})"


def solve(Mat, rhs):
    """Gaussian elimination over QD; Mat square nonsingular."""
    n = len(Mat)
    A = [[QD.c(x) for x in row] + [QD.c(rhs[i])] for i, row in enumerate(Mat)]
    for col in range(n):
        piv = next(r for r in range(col, n) if not A[r][col].iszero())
        A[col], A[piv] = A[piv], A[col]
        inv = QD(1) / A[col][col]
        A[col] = [x * inv for x in A[col]]
        for r in range(n):
            if r != col and not A[r][col].iszero():
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[col])]
    return [A[i][n] for i in range(n)]


def nullvec(Mat):
    """One nonzero null vector of a square QD matrix with 1-dim kernel."""
    n = len(Mat)
    A = [[QD.c(x) for x in row] for row in Mat]
    pivcols, r = [], 0
    for col in range(n):
        piv = next((i for i in range(r, n) if not A[i][col].iszero()), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = QD(1) / A[r][col]
        A[r] = [x * inv for x in A[r]]
        for i in range(n):
            if i != r and not A[i][col].iszero():
                f = A[i][col]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        pivcols.append(col); r += 1
    free = [c for c in range(n) if c not in pivcols]
    assert len(free) == 1, f"kernel dim {len(free)}"
    fc = free[0]
    v = [QD(0)] * n
    v[fc] = QD(1)
    for i, pc in enumerate(pivcols):
        v[pc] = -A[i][fc]
    return v


def lowest_eig_series(H, K):
    """lambda(p) = 1 + s*nu(s), s = p^2, for the lowest eigenvalue of
    H_eff = I + sum_m p^m H[m].  Returns (D, [nu_0, nu_1, ...]) with nu_j in
    Q(sqrt D); the p-series is c_0 = 1, c_{2j+2} = nu_j, odd c = 0."""
    import sympy as sy
    n = len(H[1])
    for m in H:
        if m % 2:
            assert all(H[m][b][a] == 0 for a in range(n) for b in range(n)), f"odd order {m} nonzero"
    J = K // 2 - 1
    M = [H[2 * j + 2] for j in range(J + 1)]
    M0 = sy.Matrix(M[0])
    x = sy.Symbol('x')
    cp = M0.charpoly(x).as_expr()
    roots = [(float(r), r) for r in sy.Poly(cp, x).all_roots() if abs(sy.im(r.evalf())) < 1e-30]
    nu0f, nu0s = min(roots)
    fac = [f for f, mult in sy.factor_list(cp)[1] if abs(complex(f.subs(x, nu0s).evalf())) < 1e-20]
    f = sy.Poly(fac[0], x)
    mult = [mm for ff, mm in sy.factor_list(cp)[1] if sy.Poly(ff, x) == f][0]
    assert mult == 1, "lowest eigenvalue of M0 not simple"
    if f.degree() == 1:
        QD.D = 1
        a0, b0 = f.all_coeffs()
        nu0 = QD(Fraction(str(-b0 / a0)))
    else:
        assert f.degree() == 2, f"min poly degree {f.degree()}"
        A2, B2, C2 = [sy.Rational(c) for c in f.all_coeffs()]
        disc = B2 * B2 - 4 * A2 * C2
        # write disc = r^2 * D with D squarefree integer
        num, den = sy.fraction(disc)
        Dint = int(num * den)
        sf = sy.factorint(Dint)
        D = 1; sq = 1
        for pr, e in sf.items():
            D *= pr ** (e % 2); sq *= pr ** (e // 2)
        QD.D = D
        rcoef = sy.Rational(sq, den)              # sqrt(disc) = rcoef*sqrt(D)
        # lowest root: (-B - sign(A)*sqrt(disc)) / 2A
        sgn = 1 if A2 > 0 else -1
        nu0 = QD(Fraction(str(-B2 / (2 * A2))), Fraction(str(-sgn * rcoef / (2 * A2))))
        assert abs(float(nu0) - nu0f) < 1e-9, (float(nu0), nu0f)
    Mq = [[[QD(Fraction(v)) for v in row] for row in Mj] for Mj in M]
    shifted = [[Mq[0][i][k] - (nu0 if i == k else 0) for k in range(n)] for i in range(n)]
    r = nullvec(shifted)
    l = nullvec([[shifted[k][i] for k in range(n)] for i in range(n)])
    lr = sum((l[i] * r[i] for i in range(n)), QD(0))
    l = [li / lr for li in l]
    # bordered system [[M0-nu0, r],[l, 0]]
    B = [shifted[i] + [r[i]] for i in range(n)] + [l + [QD(0)]]
    xs = [r]
    nu = [nu0]
    for j in range(1, J + 1):
        Mx = [QD(0)] * n
        for i in range(1, j + 1):
            Mi, xv = Mq[i], xs[j - i]
            for a in range(n):
                Mx[a] = Mx[a] + sum((Mi[a][b] * xv[b] for b in range(n)), QD(0))
        nuj = sum((l[a] * Mx[a] for a in range(n)), QD(0))
        nu.append(nuj)
        rhs = [-Mx[a] for a in range(n)]
        for i in range(1, j + 1):
            for a in range(n):
                rhs[a] = rhs[a] + nu[i] * xs[j - i][a]
        y = solve(B, rhs + [QD(0)])
        xs.append(y[:n])
    return QD.D, nu


def height_cols(h, K, kfull, cut):
    """N_a for layer d = a+1; height above leaves k = h - d."""
    N = []
    for d in range(1, h + 1):
        k = h - d
        N.append(K if k <= kfull else max(2, K - cut * (k - kfull)))
    return N


def main():
    mode = sys.argv[1]
    K = int(sys.argv[2])
    out = sys.argv[sys.argv.index('--json') + 1] if '--json' in sys.argv else None
    t0 = time.time()
    if mode == 'bulk':
        P, H, norb, viol = bloch(K, Bulk(), log=sys.stderr)
        c = [Fraction(1)] + [Fraction(H[m][0][0]) for m in range(1, K + 1)]
        res = dict(mode='bulk', K=K, orbits=norb, seconds=time.time() - t0,
                   coeffs=[str(x) for x in c])
        print(f"bulk K={K} orbits={norb} t={time.time()-t0:.1f}s")
        for k, ck in enumerate(c):
            print(f"  c{k} = {ck}  ({float(ck):.12g})")
    else:
        h = int(sys.argv[3])
        kfull = int(sys.argv[sys.argv.index('--kfull') + 1]) if '--kfull' in sys.argv else 99
        cut = int(sys.argv[sys.argv.index('--cut') + 1]) if '--cut' in sys.argv else 4
        N = height_cols(h, K, kfull, cut)
        P, H, norb, viol = bloch(K, Holo(h), Ncol=N, log=sys.stderr)
        H2 = [[str(H[2][b][a]) for a in range(h)] for b in range(h)]
        D, nu = lowest_eig_series(H, K)
        coeffs = ['1'] + ['0'] * K
        for j, v in enumerate(nu):
            coeffs[2 * j + 2] = (str(v.a) if v.b == 0 else [str(v.a), str(v.b)])
        res = dict(mode='finite', h=h, n=3 * 2 ** h - 2, K=K, Ncol=N, violations=viol,
                   orbits=norb, seconds=time.time() - t0, sqrtD=D, H2=H2,
                   coeffs=coeffs, coeffs_float=[1.0] + [0.0] * K)
        for j, v in enumerate(nu):
            res['coeffs_float'][2 * j + 2] = float(v)
        print(f"finite h={h} n={3*2**h-2} K={K} N={N} viol={viol} orbits={norb} t={time.time()-t0:.1f}s")
        print("  H2 (rows b, cols a; layer 1 = centre):")
        for row in H2:
            print("   ", row)
        for j, v in enumerate(nu):
            print(f"  c{2*j+2} = {v}  ({float(v):.12g})")
    if out:
        with open(out, 'w') as f:
            json.dump(res, f)


if __name__ == '__main__':
    main()
