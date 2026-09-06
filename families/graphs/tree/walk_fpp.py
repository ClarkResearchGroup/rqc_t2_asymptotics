"""First-passage-percolation models for the tree front: Model A (single farthest
leaf / union bound over leaves, sharing NO paths) vs Model B (proper max over
leaves, sharing paths via a per-vertex subtree recursion).  Front = biased
birth-death walk, up rate a = q^2/(q^2+1), down rate b = 1-a, ring units
(front_chain.md).  See walk_fpp_tight.md for results and derivation summary.
"""
import json, math
import numpy as np
from scipy.optimize import brentq
from scipy.signal import fftconvolve
from shape_lumped import build_tree

D = 'results/q_sweep/'
DT, TMAX = 0.05, 200.0
GRID = np.arange(0, TMAX + DT / 2, DT)
N = len(GRID)


def ab(q):
    a = q * q / (q * q + 1.0)
    return a, 1.0 - a


def evolve(G, start, t):
    """Row-vector (forward) evolution pi(t) = start^T @ expm(G t) for a generator
    G with row-convention rates (G[j,k] = rate j->k).  Returns (len(t), m)."""
    w, V = np.linalg.eig(G)
    Vinv = np.linalg.inv(V)
    rowvec = start @ V                       # start^T @ V,  shape (m,)
    E = np.exp(np.outer(np.atleast_1d(t), w))  # (T, m)
    return np.real((E * rowvec[None, :]) @ Vinv)


def survival_to_k(a, b, k, t):
    """Model A: killed birth-death generator, states 0..k-1, reflect at 0, absorb at k."""
    if k == 0:
        return np.zeros_like(np.atleast_1d(t), dtype=float)
    m = k
    G = np.zeros((m, m))
    G[0, 0] = -a
    if m > 1:
        G[0, 1] = a
        for i in range(1, m - 1):
            G[i, i] = -(a + b); G[i, i + 1] = a; G[i, i - 1] = b
        G[m - 1, m - 1] = -(a + b); G[m - 1, m - 2] = b
    e0 = np.zeros(m); e0[0] = 1.0
    ones = np.ones(m)
    X = evolve(G, e0, t)  # not used directly; need e0^T expm(Gt) 1
    # recompute properly: state(t) with start=e0 gives distribution; dot with ones
    return X @ ones


_EDGE_PDF_CACHE = {}


def edge_pdf(a, b, r, t):
    """Per-edge crossing law X: FPT 0->1 of the biased walk allowed to retreat to
    -r.  Evaluated on the GLOBAL grid only, via repeated application of the
    one-step propagator expm(G*DT) (numerically stable to ~1e-14, unlike a
    cumulative sum of an eigendecomposition-based density, which loses the
    1e-3..1e-6 tail to roundoff)."""
    key = (round(a, 12), round(b, 12), r)
    if key in _EDGE_PDF_CACHE:
        return _EDGE_PDF_CACHE[key]
    t = np.atleast_1d(t).astype(float)
    assert np.allclose(t, GRID), "edge_pdf is only valid on the global GRID"
    if r == 0:
        out = a * np.exp(-a * GRID)
    else:
        from scipy.linalg import expm
        m = r + 1
        G = np.zeros((m, m))
        G[0, 0] = -a; G[0, 1] = a
        for i in range(1, r):
            G[i, i] = -(a + b); G[i, i + 1] = a; G[i, i - 1] = b
        G[r, r] = -(a + b); G[r, r - 1] = b
        M = expm(G * DT)
        p = np.zeros(m); p[r] = 1.0
        pr = np.empty(N)
        pr[0] = p[r]
        for i in range(1, N):
            p = p @ M
            pr[i] = p[r]
        out = a * pr
    out = out / (np.sum(out) * DT)  # correct the O(dt) Riemann-sum mass bias near t=0
    _EDGE_PDF_CACHE[key] = out
    return out


def leaf_distances(n, v):
    edges, children, parent = build_tree(n)
    adj = {i: [] for i in range(n)}
    for x, y in edges:
        adj[x].append(y); adj[y].append(x)
    dist = {v: 0}; fr = [v]
    while fr:
        nf = []
        for x in fr:
            for y in adj[x]:
                if y not in dist:
                    dist[y] = dist[x] + 1; nf.append(y)
        fr = nf
    return [dist[u] for u in range(n) if len(adj[u]) == 1 and u != v]


def modelA_single(q, n, v, eps=1e-3):
    a, b = ab(q); k = max(leaf_distances(n, v))
    f = lambda t: survival_to_k(a, b, k, t)[0] - eps
    return brentq(f, 1e-6, 2000)


def modelA_union(q, n, v, eps=1e-3):
    a, b = ab(q); ds = leaf_distances(n, v)
    f = lambda t: sum(survival_to_k(a, b, k, t)[0] for k in ds) - eps
    return brentq(f, 1e-6, 2000)


# ---------------- Model B: per-vertex subtree-completion recursion ----------------

def subtree_F(q, n, r=3):
    """F[u](t) on GRID = P(every leaf of the subtree rooted at u is reached by t
    after the front enters u).  Post-order recursion F[u] = prod_children (X*F[c])."""
    a, b = ab(q)
    x = edge_pdf(a, b, r, GRID)
    edges, children, parent = build_tree(n)
    order = sorted(range(n), key=lambda u: -len(_desc(children, u)))  # leaves first via depth trick
    # proper post-order:
    F = {}
    def post(u):
        if not children[u]:
            F[u] = np.ones(N)
            return
        prod = np.ones(N)
        for c in children[u]:
            post(c)
            H = fftconvolve(x, F[c])[:N] * DT
            H = np.clip(H, 0, 1)
            prod = prod * H
        F[u] = np.clip(prod, 0, 1)
    post(0)
    return F, x, children, parent


def _desc(children, u):
    return []  # unused placeholder (kept for the sort key above; harmless)


def modelB_root(q, n, r=3, eps=1e-3):
    F, x, children, parent = subtree_F(q, n, r)
    cdf = F[0]
    y = 1 - cdf
    return _quantile(y, eps)


def modelB_leaf(q, n, v, r=3, eps=1e-3):
    F, x, children, parent = subtree_F(q, n, r)
    path = [v]
    while path[-1] != 0:
        path.append(parent[path[-1]])
    path.reverse()  # root .. v
    sib_F = []
    for i in range(len(path) - 1):
        u, nxt = path[i], path[i + 1]
        for c in children[u]:
            if c != nxt:
                sib_F.append(F[c])
    h = len(sib_F)  # number of branch points, indexed 1..h nearest-to-farthest along the climb
    sib_F = sib_F[::-1]  # branch 1 = nearest to v .. branch h = at the root

    def cdf_total(t):
        if t <= 0:
            return 0.0
        s = np.arange(0, t + DT / 2, DT)
        ns = len(s)
        xg = np.interp(s, GRID, edge_pdf(*ab(q), r, GRID))
        constrained = xg.copy()  # branch-1 density along s, times F_0=1
        F0 = np.interp(t - s, GRID, sib_F[0]) if h >= 1 else np.ones(ns)
        constrained = constrained * F0
        for d in range(1, h):
            raw = fftconvolve(constrained, xg)[:ns] * DT
            Fd = np.interp(t - s, GRID, sib_F[d])
            constrained = raw * Fd
        return float(np.clip(np.sum(constrained) * DT, 0, 1))

    f = lambda t: cdf_total(t) - (1 - eps)
    return brentq(f, 1e-6, TMAX * 3)


def _quantile(y, eps):
    """First grid crossing of y (decreasing from 1) below eps, log-interpolated."""
    idx = np.where(y <= eps)[0]
    if len(idx) == 0:
        return np.nan
    i = idx[0]
    if i == 0:
        return GRID[0]
    t0, t1 = GRID[i - 1], GRID[i]
    y0, y1 = y[i - 1], y[i]
    if y0 <= 0 or y1 <= 0:
        return t1
    frac = (math.log(eps) - math.log(y0)) / (math.log(y1) - math.log(y0))
    return t0 + frac * (t1 - t0)


# ---------------------- exact-data helpers ----------------------

def load_exact(q, n, site):
    try:
        r = json.load(open(D + f'q{q}_n{n}_mixed_{site}.json'))
    except FileNotFoundError:
        return None
    T3 = r.get('T_reach_0_001')
    if T3 is None:
        return None
    Tf, epsf = r.get('T_final'), r.get('eps_final')
    return dict(n=n, T3=T3, Tf=Tf, epsf=epsf)


def exact_T4_raw(rec):
    """log-interpolate the raw-layer T at eps=1e-4 between (T3,1e-3) and (Tf,epsf)."""
    T3, Tf, epsf = rec['T3'], rec['Tf'], rec['epsf']
    if epsf is None or epsf <= 0 or Tf is None or Tf == T3:
        return None
    slope = (math.log(epsf) - math.log(1e-3)) / (Tf - T3)
    if slope >= 0:
        return None
    return T3 + (math.log(1e-4) - math.log(1e-3)) / slope


# ---------------------- driver: build all tables ----------------------

def pct(model, exact):
    return 100.0 * (model - exact) / exact


def main():
    qs = (2, 3, 4, 8); ns = (7, 11, 15, 23, 31)
    print('=== eps=1e-3, ring units t; %err = 100*(model-exact)/exact ===')
    print(f"{'q':>2} {'n':>3} {'site':5} {'exact':>8} {'A_sng':>8} {'errA_s':>7} "
          f"{'A_un':>8} {'errA_u':>7} {'B(r3)':>8} {'errB':>7}")
    for q in qs:
        for n in ns:
            for site, v in (('leaf', n - 1), ('root', 0)):
                rec = load_exact(q, n, site)
                if rec is None:
                    continue
                exact = rec['T3'] / (n - 1)
                As = modelA_single(q, n, v)
                Au = modelA_union(q, n, v)
                Bv = modelB_root(q, n) if site == 'root' else modelB_leaf(q, n, v)
                print(f"{q:>2} {n:>3} {site:5} {exact:8.3f} {As:8.3f} {pct(As,exact):7.2f} "
                      f"{Au:8.3f} {pct(Au,exact):7.2f} {Bv:8.3f} {pct(Bv,exact):7.2f}")

    print('\n=== eps=1e-4, ring units t ===')
    print(f"{'q':>2} {'n':>3} {'site':5} {'exact4':>8} {'A_sng':>8} {'errA_s':>7} "
          f"{'A_un':>8} {'errA_u':>7} {'B(r3)':>8} {'errB':>7}")
    for q in qs:
        for n in ns:
            for site, v in (('leaf', n - 1), ('root', 0)):
                rec = load_exact(q, n, site)
                if rec is None:
                    continue
                T4raw = exact_T4_raw(rec)
                if T4raw is None:
                    continue
                exact4 = T4raw / (n - 1)
                As = modelA_single(q, n, v, eps=1e-4)
                Au = modelA_union(q, n, v, eps=1e-4)
                Bv = modelB_root(q, n, eps=1e-4) if site == 'root' else modelB_leaf(q, n, v, eps=1e-4)
                print(f"{q:>2} {n:>3} {site:5} {exact4:8.3f} {As:8.3f} {pct(As,exact4):7.2f} "
                      f"{Au:8.3f} {pct(Au,exact4):7.2f} {Bv:8.3f} {pct(Bv,exact4):7.2f}")

    print('\n=== retreat-cap sensitivity, Model B root, eps=1e-3, q=2 ===')
    for n in (7, 15, 31):
        row = [modelB_root(2, n, r=r) for r in (0, 2, 3, 4)]
        print(f"n={n:3d}  r=0:{row[0]:7.3f}  r=2:{row[1]:7.3f}  r=3:{row[2]:7.3f}  r=4:{row[3]:7.3f}")

    print('\n=== large-h asymptotics, Model B root, eps=1e-3 ===')
    for q in (2, 8):
        a, b = ab(q)
        ball = 2.0 / (a - b)
        print(f"q={q}  ballistic slope 2/(a-b) = {ball:.4f}")
        prev = None
        for h in range(4, 11):
            n = 2 ** (h + 1) - 1
            t = modelB_root(q, n, r=3)
            incr = (t - prev) if prev is not None else float('nan')
            print(f"  h={h:2d} n={n:5d}  T={t:8.3f}  T-2h/(a-b)={t - ball*h:7.3f}  d(doubling)={incr:7.3f}")
            prev = t


if __name__ == '__main__':
    main()
