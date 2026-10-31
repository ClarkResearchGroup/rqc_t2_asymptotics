#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
degree_scan.py -- independent test of "degree decides the gap" (graphs/hypercube
side-investigation; the hypothesis under test is  lim_m n(1-lambda_1) = 6/5 on Q_m).

WHAT IT COMPUTES.  For a regular graph G on n sites (edge_averaged layer: ONE
uniformly random edge of G per layer = one Haar 2-site gate, q = 2, same-sign
sector), the top non-unit eigenvalue lambda_1 of the one-layer label kernel K in
EACH parity class (even / odd), and R = n (1 - lambda_1) for the slowest class
(= min of the two R).  The slowest class is the larger lambda_1.

THE OPERATOR.  K = mean over edges e of K_e, K_e the 4x4 edge kernel
(shared.kernels.edge_kernel(2,'same'): given the pair's two bits: equal ->
00 w.p. 0.9, 11 w.p. 0.1; differing -> 01 / 10 w.p. 1/2).  K_e is idempotent and
reversible w.r.t. pi, so K is a mean of orthogonal projections of S = D^1/2 K
D^-1/2: spectrum in [0,1].  pi = iid bits with P(bit=1)=1/4, restricted to the
parity class (shared.kernels.stationary).  The matvec is shared.solvers.
layer_matvec on spec = [[e] for e in edges]; eigenpairs by shared.solvers.
eigenpairs (ARPACK Lanczos, per-pair residual measured with one extra matvec).
The unit (Haar) mode is NOT deflated: it is FOUND, counted (must be exactly 1 per
class) and discarded -- a connected graph is irreducible per class.

LABELS.  Every number: EXACT = ARPACK Lanczos to the stated residual (route
'arpack', tol 1e-12, per-pair residual in the record); 'approximate' / 'conditional'
only where stated (R_trial_nu is the product-measure degree-two trial of
theory/gap_upper_bound.tex Prop gbdeg2: APPROXIMATE, not parity-exact, not a bound).

GATES (stage gates, written to results/degree_scan.json['gates']):
  G1 arbitrary-edge-list route vs an INDEPENDENT dense build (own 4x4 edge table
     from the problem statement, own pi propto 3^(n-|b|), own eigh) on random
     3-regular graphs at n = 8, both parity classes.
  G2 Q_4 (n=16) via this script vs results/spectrum.json fourier (exact Z_2^4
     translation blocks).
  G3 K_n (n=12) vs the exact weight-chain quotient (an invariant subspace of K,
     so lambda_1(full) >= lambda_1(chain) must hold).

STAGES / usage  (each invocation is < 120 s; results merge into the JSON, an
existing key is skipped unless --force, --budget stops starting new graphs):
  python degree_scan.py gates
  python degree_scan.py scan --n 16 --groups rr,circ,cayley,prod,dense [--budget 100]
        [--keys n16/bip_rr_d5_s101,...  --force]
  python degree_scan.py summary
  python degree_scan.py verify      # every record's stored edges/hash vs a fresh catalogue
  python degree_scan.py backfill    # attach edges+hash to records that predate them (F-hc-59)

PROVENANCE (F-hc-59).  Every record stores its edge list (`edges`), `edges_sha256`
(of the sorted i<j list, see edges_hash) and `code_stamp` (SAMPLER_VERSION, networkx,
numpy).  `scan` treats a stored record as STALE, and recomputes it, if its
seed_used or edges_sha256 differs from a fresh catalogue call; `verify` reports the
same.  Regeneration from scratch (each call < 120 s, resumable, merges into the JSON):
  for n in 12 16 18 20:  python degree_scan.py scan --n $n --groups rr,circ,cayley,tf,prod,dense
  python degree_scan.py gates ; python degree_scan.py kn ; python degree_scan.py summary
(the n = 20 dense group, 3 graphs, was never run: no record.)  `backfill` exists only
because 137 records predate the edge fields; it refuses any record whose seed_used or
graph invariants (d, |E|, tbar, c4/edge, adj_lam2) differ from the catalogue graph.

DEFINITIONS (stated once).  d = degree (regular graphs only).  tbar = mean number
of triangles through an edge (= number of common neighbours of the endpoints, edge
average) = tr(A^3)/(2|E|);  tau = tbar/d (so tau(K_n) = (n-2)/(n-1), tau(Q_m)=0).
c4_per_edge = mean number of 4-cycles through an edge = 4 C4/|E|, with C4 =
(tr A^4 - 2 sum d_i^2 + sum d_i)/8;  c4_dens = c4_per_edge/(d-1)^2.
adj_gap = d - lambda_2(A) (lambda_2 = 2nd largest adjacency eigenvalue, so the
Laplacian gap), adj_gap_norm = adj_gap/d.
deficit = 6/5 - R;  d_deficit = d * deficit;  c_tau = 12/(25 - 10 tau).
"""

import argparse
import hashlib
import itertools
import json
import os
import sys
import time

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS',
           'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS', 'RQC_NUMBA_THREADS'):
    os.environ.setdefault(_v, '4')

import numpy as np                                                  # noqa: E402
import networkx as nx                                               # noqa: E402

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                                     # noqa: E402
from shared import solvers as SV                                    # noqa: E402
from families.graphs.hypercube import ensemble as E                 # noqa: E402

Q = 2
OUT = os.path.join(_HERE, 'results', 'degree_scan.json')
SPECTRUM_JSON = os.path.join(_HERE, 'results', 'spectrum.json')
SIX_FIFTHS = 1.2
TOL = 1e-12
#: Stamp every record with the sampler it came from.  Bump when ANY graph sampler in
#: `catalogue` changes the graph it returns for a given (n, d, seed).
#: v1 (before 2026-10-31): bipartite sampler had no `comp` branch (d random perfect
#: matchings for every d).  v2: `comp` branch for d > h//2 (samples the complement).
SAMPLER_VERSION = 'v2: g_random_bipartite_regular samples the (h-d)-regular complement when d > h//2'
EXACT_LABEL = ('EXACT: ARPACK Lanczos (shared.solvers.eigenpairs, tol 1e-12), '
               'per-pair residual ||S v - lam v|| in the record; unit mode found '
               'once per class and discarded')


# ------------------------------------------------------------------ graphs
def _clean(n, edges):
    """ Sorted unique (i<j) python-int edge list; no loops. """
    s = set()
    for i, j in edges:
        i, j = int(i), int(j)
        if i != j:
            s.add((min(i, j), max(i, j)))
    return sorted(s)


def edges_hash(n, edges):
    """ sha256 hex of the canonical edge list (sorted unique i<j pairs, with n). """
    es = _clean(n, edges)
    return hashlib.sha256((f'n={n};' + ';'.join(f'{i}-{j}' for i, j in es)).encode()).hexdigest()


def code_stamp():
    return dict(sampler_version=SAMPLER_VERSION, networkx=nx.__version__, numpy=np.__version__)


def g_circulant(n, S):
    return _clean(n, [(i, (i + s) % n) for i in range(n) for s in S])


def g_cayley_z2(n, gens):
    return _clean(n, [(v, v ^ g) for v in range(n) for g in gens])


def g_cartesian(sizes_edges):
    """ Cartesian product of graphs given as (n_i, edges_i). """
    sizes = [s for s, _ in sizes_edges]
    n = int(np.prod(sizes))
    idx = lambda t: int(np.ravel_multi_index(t, sizes))
    es = []
    for pos, (_, e_i) in enumerate(sizes_edges):
        for t in itertools.product(*[range(s) for s in sizes]):
            for (a, b) in e_i:
                if t[pos] == a:
                    u = list(t)
                    u[pos] = b
                    es.append((idx(t), idx(tuple(u))))
    return n, _clean(n, es)


def g_complete(n):
    return list(itertools.combinations(range(n), 2))


def g_k2(): return (2, [(0, 1)])
def g_kk(k): return (k, g_complete(k))
def g_cyc(k): return (k, [(i, (i + 1) % k) for i in range(k)])


def g_shrikhande():
    """ Cay(Z_4 x Z_4, {+-(1,0), +-(0,1), +-(1,1)}), srg(16,6,2,2). """
    es = []
    for a in range(4):
        for b in range(4):
            v = 4 * a + b
            for (da, db) in ((1, 0), (0, 1), (1, 1)):
                es.append((v, 4 * ((a + da) % 4) + (b + db) % 4))
    return _clean(16, es)


def g_complete_bipartite(n):
    h = n // 2
    return [(i, h + j) for i in range(h) for j in range(h)]


def g_cocktail(n):
    return [(i, j) for i, j in itertools.combinations(range(n), 2) if j != (i ^ 1)]


def g_random_regular(n, d, seed):
    """ networkx.random_regular_graph, connected; the (re-)seed used is returned. """
    s = seed
    while True:
        G = nx.random_regular_graph(d, n, seed=s)
        if nx.is_connected(G):
            return _clean(n, G.edges()), s
        s += 1000


def g_random_bipartite_regular(n, d, seed):
    """ d-regular bipartite (triangle-free) graph on halves {0..h-1},{h..n-1}: union
    of d random perfect matchings (rejected if a pair repeats or if disconnected). """
    h = n // 2
    comp = d > h // 2          # sample the (h-d)-regular complement instead (rejection is cheap there)
    dd = h - d if comp else d
    s = seed
    while True:
        rng = np.random.default_rng(s)
        es = set()
        for _ in range(dd):
            p = rng.permutation(h)
            es.update((i, h + int(p[i])) for i in range(h))
        if len(es) == h * dd:
            if comp:
                es = {(i, h + j) for i in range(h) for j in range(h)} - es
            G = nx.Graph(sorted(es))
            if G.number_of_nodes() == n and nx.is_connected(G):
                return sorted(es), s
        s += 1000


def stats(n, edges):
    A = np.zeros((n, n))
    for i, j in edges:
        A[i, j] = A[j, i] = 1.0
    deg = A.sum(1)
    d = float(deg.max())
    A2 = A @ A
    A3 = A2 @ A
    A4 = A2 @ A2
    nE = len(edges)
    tbar = float(np.trace(A3) / (2 * nE))
    C4 = (np.trace(A4) - 2 * (deg ** 2).sum() + deg.sum()) / 8.0
    c4e = float(4 * C4 / nE)
    ev = np.sort(np.linalg.eigvalsh(A))[::-1]
    G = nx.Graph(edges)
    G.add_nodes_from(range(n))
    return dict(d=int(d), regular=bool(np.allclose(deg, d)), n_edges=nE,
                connected=bool(nx.is_connected(G)), bipartite=bool(nx.is_bipartite(G)),
                tbar=tbar, tau=float(tbar / d), c4_per_edge=c4e,
                c4_dens=float(c4e / (d - 1) ** 2) if d > 1 else None,
                adj_lam2=float(ev[1]), adj_gap=float(d - ev[1]),
                adj_gap_norm=float((d - ev[1]) / d), adj_lam_min=float(ev[-1]))


def trial_R_nu(d, tbar):
    """ min over beta of nR_nu(beta), eq:gbdeg2 of gap_upper_bound.tex
    (product measure; APPROXIMATE, not parity-exact, not a bound). """
    a0, a1 = 9 / 40.0, 9 / 80.0
    a2 = 9 / 160.0 * (0.25 + d - 1 - tbar / 4.0)
    b0, b2 = 3 / 16.0, 9 * d / 512.0
    bs = np.linspace(-3.0 / d, 1.0 / d, 400001)
    f = (a0 + a1 * bs + a2 * bs ** 2) / (b0 + b2 * bs ** 2)
    i = int(np.argmin(f))
    return float(f[i]), float(bs[i])


# ------------------------------------------------------------------ solver
def top_levels(n, edges, parity, k=6, ncv=None, tol=TOL, seed=1):
    """ Top non-unit eigenvalue of the parity-`parity` same-sign block of the
    one-layer kernel of the graph with the given edge list. """
    spec = [[(int(i), int(j))] for i, j in edges]
    pi = K.stationary(n, Q, 'same', parity)
    live = pi > 0
    N = int(live.sum())
    mv, _ = SV.layer_matvec(spec, 'layer', n, Q, 'same')
    cnt = [0]

    def mv2(w):
        cnt[0] += 1
        return mv(w)

    t0 = time.time()
    stat_resid = float(np.abs(mv(pi) - pi).max())     # pi K = pi (rows carry probability)
    v0 = np.random.default_rng(seed).standard_normal(N)
    ncv = ncv or min(N, max(6 * k, 36))
    lam, V, res, _ = SV.eigenpairs(mv2, pi, k, ncv=ncv, tol=tol, v0=v0)
    n_unit = int((lam > 1 - 1e-9).sum())
    ex = lam[n_unit:]
    lam1 = float(ex[0])
    mult = int((np.abs(ex - lam1) < 1e-8).sum())
    return dict(parity=parity, N_live=N, lam1=lam1, R=float(n * (1 - lam1)),
                n_unit_found=n_unit, mult_in_k=mult,
                multiplet_truncated=bool(mult >= len(ex)),
                next_distinct=(float(ex[mult]) if mult < len(ex) else None),
                resid_top=float(res[n_unit]), resid_max=float(res.max()),
                stat_resid=stat_resid, matvecs=cnt[0], k=k, ncv=ncv,
                wall_s=time.time() - t0)


def solve_graph(n, edges):
    out = {}
    for par, nm in ((0, 'even'), (1, 'odd')):
        out[nm] = top_levels(n, edges, par)
    return out


def full_record(n, name, family, params, edges):
    st = stats(n, edges)
    rec = dict(n=n, name=name, family=family, params=params, **st)
    rec['edges'] = [[int(i), int(j)] for i, j in _clean(n, edges)]
    rec['edges_sha256'] = edges_hash(n, edges)
    rec['code_stamp'] = code_stamp()
    if not (st['regular'] and st['connected']):
        rec['skipped'] = 'not regular or not connected'
        return rec
    sol = solve_graph(n, edges)
    rec['even'], rec['odd'] = sol['even'], sol['odd']
    Re, Ro = sol['even']['R'], sol['odd']['R']
    R = min(Re, Ro)
    rec['R'] = R
    rec['slowest_class'] = 'even' if Re <= Ro else 'odd'
    rec['R_even'], rec['R_odd'] = Re, Ro
    d = st['d']
    rec['deficit'] = SIX_FIFTHS - R
    rec['d_deficit'] = d * rec['deficit']
    rec['c_tau'] = 12.0 / (25.0 - 10.0 * st['tau'])
    rec['d_deficit_over_c_tau'] = rec['d_deficit'] / rec['c_tau']
    Rt, bt = trial_R_nu(d, st['tbar'])
    rec['R_trial_nu'] = Rt
    rec['beta_trial_nu'] = bt
    rec['R_trial_minus_R'] = Rt - R
    rec['exact_label'] = EXACT_LABEL
    rec['route'] = 'arpack'
    rec['sanity'] = dict(
        unit_once=bool(sol['even']['n_unit_found'] == 1 and sol['odd']['n_unit_found'] == 1),
        resid_max=max(sol['even']['resid_max'], sol['odd']['resid_max']),
        stat_resid=max(sol['even']['stat_resid'], sol['odd']['stat_resid']),
        R_below_6_5=bool(R < SIX_FIFTHS))
    return rec


# ------------------------------------------------------------------ json io
def load():
    if os.path.exists(OUT):
        with open(OUT) as f:
            return json.load(f)
    return {}


def merge_write(path, value):
    """ cur[path[0]][path[1]] = value  (atomic replace). """
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    cur = load()
    cur.setdefault('meta', {})
    cur['meta'].update(dict(
        file='families/graphs/hypercube/degree_scan.py', q=Q,
        layer_rule='edge_averaged (one uniformly random edge of G per layer)',
        sector='same-sign (2,0), parity classes separately',
        python=sys.executable, tol=TOL, updated=time.strftime('%Y-%m-%d %H:%M:%S')))
    d = cur
    for p in path[:-1]:
        d = d.setdefault(p, {})
    d[path[-1]] = value
    tmp = OUT + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(cur, f, indent=1, default=float)
    os.replace(tmp, OUT)


# ------------------------------------------------------------------ catalogue
def catalogue(n, groups):
    """ yields (name, family, params, edges) for the requested groups. """
    if 'rr' in groups:
        ds = {12: (3, 4, 5, 6, 8, 10), 16: (3, 4, 5, 6, 8, 10, 12),
              18: (3, 4, 6, 8), 20: (3, 4, 5, 6)}.get(n, (3, 4, 6))
        for d in ds:
            for s in (101, 102, 103):
                if n >= 18 and s != 101 and d not in (3, 4):
                    continue
                es, used = g_random_regular(n, d, s)
                yield (f'rr_d{d}_s{s}', 'random_regular', dict(d=d, seed=s, seed_used=used), es)
    if 'circ' in groups:
        sets = {12: [(1,), (1, 6), (1, 2), (1, 3), (1, 5), (1, 2, 6), (1, 2, 3), (1, 3, 6),
                     (1, 2, 3, 4), (1, 2, 3, 4, 6), (1, 2, 3, 4, 5)],
                16: [(1,), (1, 8), (1, 2), (1, 4), (1, 6), (1, 2, 8), (1, 2, 3), (1, 2, 4),
                     (1, 3, 5), (1, 2, 3, 8), (1, 2, 3, 4), (1, 2, 3, 4, 8),
                     (1, 2, 3, 4, 5, 6), (1, 2, 3, 4, 5, 6, 7)],
                18: [(1, 3), (1, 3, 5), (1, 2, 3)],
                20: [(1, 3), (1, 3, 5), (1, 2, 3)]}[n]
        for S in sets:
            es = g_circulant(n, S)
            yield (f'circ_{"_".join(map(str, S))}', 'circulant', dict(S=list(S)), es)
    if 'cayley' in groups and n == 16:
        for nm, gens in (('Q4', (1, 2, 4, 8)),
                         ('clebsch_folded5cube', (1, 2, 4, 8, 15)),
                         ('Q4_plus_w2', (1, 2, 4, 8, 3)),
                         ('Q4_plus_2w2', (1, 2, 4, 8, 3, 12)),
                         ('Q4_plus_3w2', (1, 2, 4, 8, 3, 12, 5)),
                         ('Q4_plus_w4_w2', (1, 2, 4, 8, 15, 3)),
                         ('w1_w2', (1, 2, 4, 8, 3, 5, 6, 9, 10, 12)),
                         ('w1_w2_w3', tuple(g for g in range(1, 16) if bin(g).count('1') < 4))):
            yield (f'z2cay_{nm}', 'cayley_Z2^4', dict(gens=list(gens)), g_cayley_z2(16, gens))
        yield ('shrikhande', 'special', {}, g_shrikhande())
    if 'tf' in groups:
        # triangle-free (tau = 0 exactly) regular graphs: the cleanest test of c(0) = 12/25
        ds = {12: (3, 4, 5), 16: (3, 4, 5, 6, 7), 18: (3, 4, 6), 20: (3, 4, 5)}[n]
        for d in ds:
            for sd in ((101, 102) if n <= 16 else (101,)):
                es, used = g_random_bipartite_regular(n, d, sd)
                yield (f'bip_rr_d{d}_s{sd}', 'random_bipartite_regular', dict(d=d, seed=sd, seed_used=used), es)
        if n == 16:
            odd = [g for g in range(1, 16) if bin(g).count('1') % 2 == 1]
            for d in (5, 6, 7):
                gens = (1, 2, 4, 8, 7, 11, 13)[:d]
                yield (f'z2cay_oddweight_d{d}', 'cayley_Z2^4', dict(gens=list(gens)), g_cayley_z2(16, gens))
    if 'prod' in groups:
        if n == 16:
            yield ('K4box K4 (Hamming H(2,4))', 'cartesian', {}, g_cartesian([g_kk(4), g_kk(4)])[1])
            yield ('K2box K8', 'cartesian', {}, g_cartesian([g_k2(), g_kk(8)])[1])
            yield ('K2boxK2boxK4', 'cartesian', {}, g_cartesian([g_k2(), g_k2(), g_kk(4)])[1])
            yield ('C8box K2 (prism)', 'cartesian', {}, g_cartesian([g_cyc(8), g_k2()])[1])
            yield ('C4box C4 (=Q4)', 'cartesian', {}, g_cartesian([g_cyc(4), g_cyc(4)])[1])
            yield ('C4box K4', 'cartesian', {}, g_cartesian([g_cyc(4), g_kk(4)])[1])
            yield ('K2box K2box K2 box K2 (=Q4)', 'cartesian', {},
                   g_cartesian([g_k2()] * 4)[1])
        if n == 12:
            yield ('K3box K4', 'cartesian', {}, g_cartesian([g_kk(3), g_kk(4)])[1])
            yield ('K2box K6', 'cartesian', {}, g_cartesian([g_k2(), g_kk(6)])[1])
            yield ('K2boxK2boxK3', 'cartesian', {}, g_cartesian([g_k2(), g_k2(), g_kk(3)])[1])
            yield ('C6box K2 (hex prism)', 'cartesian', {}, g_cartesian([g_cyc(6), g_k2()])[1])
            yield ('icosahedron', 'special', {}, _clean(12, nx.icosahedral_graph().edges()))
        if n == 18:
            yield ('C9box K2 (prism)', 'cartesian', {}, g_cartesian([g_cyc(9), g_k2()])[1])
            yield ('K3box K3 box K2', 'cartesian', {}, g_cartesian([g_kk(3), g_kk(3), g_k2()])[1])
    if 'dense' in groups:
        yield (f'K_{n // 2},{n // 2}', 'complete_bipartite', dict(d=n // 2), g_complete_bipartite(n))
        yield (f'cocktail_party_{n // 2}', 'cocktail_party', dict(d=n - 2), g_cocktail(n))
        yield (f'K_{n}', 'complete', dict(d=n - 1), g_complete(n))


def stale_reason(rec, params, edges, n):
    """ None if the stored record `rec` is the record the current catalogue would
    build for this key; else a short reason (F-hc-59). """
    if rec.get('params', {}).get('seed_used') != params.get('seed_used'):
        return f'seed_used stored {rec.get("params", {}).get("seed_used")} != fresh {params.get("seed_used")}'
    if 'edges_sha256' not in rec:
        return None            # predates the stamp: `backfill` checks and stamps it
    if rec['edges_sha256'] != edges_hash(n, edges):
        return 'edges_sha256 differs from fresh catalogue'
    return None


def stage_scan(n, groups, budget, force, keys=None):
    t_start = time.time()
    cur = load().get('records', {})
    for name, fam, params, edges in catalogue(n, groups):
        key = f'n{n}/{name}'
        if keys is not None and key not in keys:
            continue
        if key in cur and not force:
            why = stale_reason(cur[key], params, edges, n)
            if why is None:
                continue
            print(f'  {key:42s} STALE ({why}); recomputing', flush=True)
        if time.time() - t_start > budget:
            print(f'  [budget {budget}s reached; re-run to resume; stopped before {key}]', flush=True)
            return False
        t0 = time.time()
        rec = full_record(n, name, fam, params, edges)
        merge_write(('records', key), rec)
        cur[key] = rec
        if 'skipped' in rec:
            print(f'  {key:42s} SKIPPED {rec["skipped"]}', flush=True)
            continue
        print(f'  {key:42s} d={rec["d"]:2d} tau={rec["tau"]:.3f} c4/e={rec["c4_per_edge"]:6.2f} '
              f'gapA={rec["adj_gap"]:.3f}  R_even={rec["R_even"]:.5f} R_odd={rec["R_odd"]:.5f} '
              f'R={rec["R"]:.5f}({rec["slowest_class"][0]}) d*def={rec["d_deficit"]:.3f} '
              f'c(tau)={rec["c_tau"]:.3f} resid={rec["sanity"]["resid_max"]:.0e} '
              f'({time.time() - t0:.1f}s)', flush=True)
    return True


ALL_GROUPS = ['rr', 'circ', 'cayley', 'tf', 'prod', 'dense']
INV_KEYS = ('d', 'n_edges', 'tbar', 'c4_per_edge', 'adj_lam2')


def _fresh_catalogue():
    out = {}
    for n in (12, 16, 18, 20):
        for g in ALL_GROUPS:
            for name, fam, params, edges in catalogue(n, [g]):
                out[f'n{n}/{name}'] = (n, params, edges)
    return out


def stage_verify():
    """ Every stored record against a fresh catalogue: seed_used, edges_sha256, and
    (when `edges` is stored) the edge list itself.  Exit status 1 on any mismatch. """
    recs = load().get('records', {})
    fresh = _fresh_catalogue()
    bad, unstamped, absent = [], [], []
    for key, rec in recs.items():
        if key not in fresh:
            absent.append(key)
            continue
        n, params, edges = fresh[key]
        why = stale_reason(rec, params, edges, n)
        if why is None and 'edges' in rec and [tuple(e) for e in rec['edges']] != _clean(n, edges):
            why = 'stored edges differ from fresh catalogue'
        if why:
            bad.append((key, why))
        elif 'edges_sha256' not in rec:
            unstamped.append(key)
    print(f'verify: {len(recs)} records, {len(bad)} STALE, {len(unstamped)} unstamped (no hash), '
          f'{len(absent)} not in catalogue')
    for k, w in bad:
        print('  STALE', k, w)
    for k in absent:
        print('  not in catalogue', k)
    return not bad and not absent


def stage_backfill():
    """ Attach edges / edges_sha256 / code_stamp to records that predate them.  A record
    is stamped only if seed_used AND the stored graph invariants equal the fresh
    catalogue graph's (so the stored R belongs to that graph); otherwise it is left
    alone and reported -- re-run it with `scan --keys K --force`. """
    D = load()
    recs = D.get('records', {})
    fresh = _fresh_catalogue()
    done, refused = [], []
    for key, rec in recs.items():
        if 'edges_sha256' in rec or key not in fresh:
            continue
        n, params, edges = fresh[key]
        why = stale_reason(rec, params, edges, n)
        if why is None:
            st = stats(n, edges)
            for f in INV_KEYS:
                if abs(float(rec[f]) - float(st[f])) > 1e-9 * max(1.0, abs(float(rec[f]))):
                    why = f'invariant {f}: stored {rec[f]} != fresh {st[f]}'
                    break
        if why:
            refused.append((key, why))
            continue
        rec['edges'] = [[int(i), int(j)] for i, j in _clean(n, edges)]
        rec['edges_sha256'] = edges_hash(n, edges)
        rec['code_stamp'] = dict(code_stamp(), backfilled=time.strftime('%Y-%m-%d'),
                                 backfill_check='seed_used and d, n_edges, tbar, c4_per_edge, adj_lam2 equal the catalogue graph')
        done.append(key)
    D['records'] = recs
    D.setdefault('meta', {})['updated'] = time.strftime('%Y-%m-%d %H:%M:%S')
    tmp = OUT + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(D, f, indent=1, default=float)
    os.replace(tmp, OUT)
    print(f'backfill: stamped {len(done)}, refused {len(refused)}')
    for k, w in refused:
        print('  REFUSED', k, w)


# ------------------------------------------------------------------ gates
def dense_independent(n, edges, parity):
    """ Own dense build: 4x4 edge table from the problem statement (equal pair ->
    00 w.p. .9, 11 w.p. .1; differing -> 01/10 w.p. 1/2), own pi propto 3^(n-|b|)
    on the parity class, own eigh.  Returns the descending spectrum of the block. """
    N = 1 << n
    ek = np.array([[.9, 0, 0, .1], [0, .5, .5, 0], [0, .5, .5, 0], [.9, 0, 0, .1]])
    Kd = np.zeros((N, N))
    for b in range(N):
        for (i, j) in edges:
            pi_, pj = n - 1 - i, n - 1 - j
            row = (((b >> pi_) & 1) << 1) | ((b >> pj) & 1)
            base = b & ~((1 << pi_) | (1 << pj))
            for col in range(4):
                if ek[row, col] != 0.0:
                    Kd[b, base | ((col >> 1) << pi_) | ((col & 1) << pj)] += ek[row, col] / len(edges)
    w = np.array([bin(b).count('1') for b in range(N)])
    idx = np.flatnonzero((w & 1) == parity)
    pi = 3.0 ** (n - w[idx])
    pi = pi / pi.sum()
    B = Kd[np.ix_(idx, idx)]
    F = pi[:, None] * B
    rev = float(np.abs(F - F.T).max())
    rows = float(np.abs(B.sum(1) - 1).max())
    d_ = np.sqrt(pi)
    S = d_[:, None] * B / d_[None, :]
    lam = np.sort(np.linalg.eigvalsh((S + S.T) / 2))[::-1]
    # Haar gate (auditor class 3): every row of B^T must converge to THIS class's pi
    BT = np.linalg.matrix_power(B, 4096)
    decay = float(np.abs(BT - pi[None, :]).max())
    return lam, rev, rows, decay


def weight_chain_top(n, parity):
    """ K_n: exact weight-chain (S_n-lumped) kernel, own construction.  A weight-k
    label: pick a uniform pair; (0,0) -> k+2 w.p. .1 ; (1,1) -> k-2 w.p. .9 ;
    differing -> unchanged.  Returns descending spectrum on the parity class. """
    ks = [k for k in range(n + 1) if k % 2 == parity]
    m = len(ks)
    P = np.zeros((m, m))
    npair = n * (n - 1) / 2.0
    for a, k in enumerate(ks):
        p00 = (n - k) * (n - k - 1) / 2.0 / npair
        p11 = k * (k - 1) / 2.0 / npair
        if a + 1 < m:
            P[a, a + 1] += 0.1 * p00
        if a - 1 >= 0:
            P[a, a - 1] += 0.9 * p11
        P[a, a] += 1 - P[a].sum()
    # pi(k) propto C(n,k) 3^(n-k) on the class; symmetrise
    from math import lgamma, log
    from scipy.linalg import eigvalsh_tridiagonal
    lp = np.array([lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1) + (n - k) * log(3.0) for k in ks])
    # detailed balance in log space (pi underflows at large n): log pi_{a+1}/pi_a = log P[a,a+1]/P[a+1,a]
    up, dn = np.array([P[a, a + 1] for a in range(m - 1)]), np.array([P[a + 1, a] for a in range(m - 1)])
    rev = float(np.abs((lp[1:] - lp[:-1]) - (np.log(up) - np.log(dn))).max()) if m > 1 else 0.0
    # symmetrise with the GEOMETRIC mean of the off-diagonals (no pi ratios), as spectrum.eigh_block
    lam = eigvalsh_tridiagonal(np.diag(P), np.sqrt(up * dn))
    return np.sort(lam)[::-1], rev


def stage_gates():
    g = {}
    # G1: arbitrary edge list vs independent dense build, n = 8
    g1 = []
    for d, seed in ((3, 1), (3, 2), (4, 3), (5, 4)):
        es, used = g_random_regular(8, d, seed)
        for par in (0, 1):
            lam_d, rev, rows, decay = dense_independent(8, es, par)
            sol = top_levels(8, es, par, k=6, ncv=40)
            g1.append(dict(d=d, seed=used, parity=par,
                           dense_lam=[float(x) for x in lam_d[:3]],
                           arpack_lam1=sol['lam1'],
                           abs_diff=abs(sol['lam1'] - float(lam_d[1])),
                           dense_unit_err=float(abs(lam_d[0] - 1)),
                           dense_reversibility_err=rev, dense_rowsum_err=rows, dense_decay_to_class_pi_err=decay,
                           arpack_resid=sol['resid_top']))
    g['G1_arbitrary_edges_vs_independent_dense_n8'] = dict(
        rows=g1, max_abs_diff=max(r['abs_diff'] for r in g1), n_cases=len(g1))
    # G2: Q_4 vs spectrum.json fourier
    g2 = {}
    if os.path.exists(SPECTRUM_JSON):
        with open(SPECTRUM_JSON) as f:
            SJ = json.load(f)
        es = [tuple(map(int, e)) for e in E.edges(16)]
        for par in (0, 1):
            ref = SJ['fourier']['n16'][f'same_parity{par}']['top'][0]['value']
            sol = top_levels(16, es, par)
            g2[f'parity{par}'] = dict(fourier_exact=ref, this_script=sol['lam1'],
                                      abs_diff=abs(ref - sol['lam1']),
                                      R_this=sol['R'], resid=sol['resid_top'])
    g['G2_Q4_vs_fourier_exact'] = g2
    # G3: K_n vs weight chain
    g3 = {}
    for n in (8, 12):
        es = g_complete(n)
        for par in (0, 1):
            lam_c, rev = weight_chain_top(n, par)
            sol = top_levels(n, es, par, k=6, ncv=40)
            g3[f'n{n}_parity{par}'] = dict(
                chain_lam1=float(lam_c[1]), chain_R=float(n * (1 - lam_c[1])),
                full_lam1=sol['lam1'], full_R=sol['R'],
                full_minus_chain=sol['lam1'] - float(lam_c[1]),
                chain_reversibility_err=rev, full_ge_chain=bool(sol['lam1'] >= lam_c[1] - 1e-10),
                full_resid=sol['resid_top'])
    g['G3_Kn_vs_weight_chain'] = g3
    merge_write(('gates',), g)
    print('G1 max |ARPACK - dense| =', g['G1_arbitrary_edges_vs_independent_dense_n8']['max_abs_diff'])
    for k_, v in g2.items():
        print('G2', k_, 'diff', v['abs_diff'], 'R', v['R_this'])
    for k_, v in g3.items():
        print('G3', k_, 'chain R', v['chain_R'], 'full R', v['full_R'], 'ok', v['full_ge_chain'])


# ------------------------------------------------------------------ K_n limit
def stage_kn():
    """ K_n: n(1-lambda_1) from the exact S_n-lumped weight chain (own construction,
    gate G3: equals the full ARPACK top at n = 8, 12 and, below, at 16, 18).  For n > 18
    the chain top is CONDITIONAL on the full top being S_n-symmetric (verified n <= 18). """
    D = load()
    rows = {}
    for n in (8, 12, 16, 18, 32, 64, 128, 256, 512, 1024):
        r = {}
        for par, nm in ((0, 'even'), (1, 'odd')):
            lam, rev = weight_chain_top(n, par)
            r[nm] = dict(R=float(n * (1 - lam[1])), rev_err=rev)
        r['R_min'] = min(r['even']['R'], r['odd']['R'])
        r['six_fifths_minus_4_over_5n'] = SIX_FIFTHS - 0.8 / n
        key = f'n{n}/K_{n}'
        if key in D.get('records', {}):
            r['arpack_R_even'] = D['records'][key]['R_even']
            r['arpack_R_odd'] = D['records'][key]['R_odd']
        r['route'] = ('exact: full ARPACK = chain (gate)' if n <= 18 else
                      'conditional: weight chain only (assumes symmetric top)')
        rows[str(n)] = r
        print(f'  K_{n:<5d} R_even={r["even"]["R"]:.7f} R_odd={r["odd"]["R"]:.7f} '
              f'6/5-4/(5n)={r["six_fifths_minus_4_over_5n"]:.7f}  {r["route"]}'
              + (f'  ARPACK even={r["arpack_R_even"]:.7f}' if 'arpack_R_even' in r else ''))
    merge_write(('kn_limit',), rows)


# ------------------------------------------------------------------ summary
#: Imported (task statement; [I]) hypercube anchors, NOT recomputed here except Q_4 (gate G2).
HC_ANCHOR = {4: (0.869, 1.2), 8: (0.789, 1.104), 16: (0.98432, 1.0035), 32: (1.05863, 1.0586)}


def _spearman(x, y):
    from scipy.stats import spearmanr
    r = spearmanr(x, y)
    return float(r.correlation)


def stage_summary():
    D = load()
    recs = [r for r in D.get('records', {}).values() if 'R' in r]
    out = {'by_n': {}, 'guards': {}, 'notes': {}}
    # ---- guards over every record
    out['guards'] = dict(
        n_records=len(recs),
        all_R_below_6_5=all(r['R'] < SIX_FIFTHS for r in recs),
        max_R=max(r['R'] for r in recs),
        unit_mode_found_once_per_class=all(r['sanity']['unit_once'] for r in recs),
        max_resid=max(r['sanity']['resid_max'] for r in recs),
        max_stat_resid=max(r['sanity']['stat_resid'] for r in recs),
        any_multiplet_truncated=any(r[c]['multiplet_truncated'] for r in recs for c in ('even', 'odd')),
        trial_nu_above_R_everywhere=all(r['R_trial_nu'] >= r['R'] - 1e-12 for r in recs),
        min_R_trial_minus_R=min(r['R_trial_minus_R'] for r in recs),
        slowest_class_counts={c: sum(1 for r in recs if r['slowest_class'] == c) for c in ('even', 'odd')},
        min_ratio_d_deficit_over_c_tau=min(r['d_deficit_over_c_tau'] for r in recs),
        max_ratio_d_deficit_over_c_tau=max(r['d_deficit_over_c_tau'] for r in recs))
    for n in sorted({r['n'] for r in recs}):
        rs = sorted([r for r in recs if r['n'] == n], key=lambda r: (r['d'], r['name']))
        rows = [{k: r[k] for k in ('name', 'family', 'd', 'tau', 'tbar', 'c4_per_edge', 'c4_dens',
                                   'adj_gap', 'adj_gap_norm', 'R_even', 'R_odd', 'R', 'slowest_class',
                                   'deficit', 'd_deficit', 'c_tau', 'd_deficit_over_c_tau',
                                   'R_trial_nu', 'R_trial_minus_R')} for r in rs]
        agg = {}
        for r in rs:
            agg.setdefault(r['d'], []).append(r)
        per_d = []
        for d in sorted(agg):
            lst = agg[d]
            Rs = [x['R'] for x in lst]
            t0s = [x for x in lst if x['tau'] == 0 and x['adj_gap'] >= 1.5]
            per_d.append(dict(
                d=d, count=len(lst), R_min=min(Rs), R_mean=float(np.mean(Rs)), R_max=max(Rs),
                R_spread=max(Rs) - min(Rs),
                tau0_gap_ge_1p5=(dict(count=len(t0s), R_min=min(x['R'] for x in t0s),
                                      R_max=max(x['R'] for x in t0s),
                                      d_deficit_min=min(x['d_deficit'] for x in t0s),
                                      d_deficit_max=max(x['d_deficit'] for x in t0s)) if t0s else None),
                d_deficit_over_c_tau_mean=float(np.mean([x['d_deficit_over_c_tau'] for x in lst])),
                d_times_trial_minus_R_mean=float(np.mean([x['d'] * x['R_trial_minus_R'] for x in lst]))))
        # rank correlations over the whole n (graphs with different d, tau, gap)
        corr = dict(
            spearman_R_vs_d=_spearman([r['d'] for r in rs], [r['R'] for r in rs]),
            spearman_R_vs_tau=_spearman([r['tau'] for r in rs], [r['R'] for r in rs]),
            spearman_R_vs_adj_gap_norm=_spearman([r['adj_gap_norm'] for r in rs], [r['R'] for r in rs]),
            spearman_R_vs_c4_dens=_spearman([r['c4_dens'] for r in rs if r['c4_dens'] is not None],
                                            [r['R'] for r in rs if r['c4_dens'] is not None]))
        out['by_n'][str(n)] = dict(rows=rows, per_d=per_d, rank_correlations=corr)
    # ---- equal (n, d): is the hypercube atypical?
    q4 = D['records'].get('n16/z2cay_Q4')
    if q4:
        peers = [r for r in recs if r['n'] == 16 and r['d'] == 4 and r['name'] != 'z2cay_Q4'
                 and 'Q4' not in r['name'] and '=Q4' not in r['name']]
        out['Q4_vs_peers_n16_d4'] = dict(
            Q4=dict(R=q4['R'], tau=q4['tau'], adj_gap=q4['adj_gap'], c4_per_edge=q4['c4_per_edge']),
            peers=[dict(name=r['name'], R=r['R'], tau=r['tau'], adj_gap=r['adj_gap'],
                        c4_per_edge=r['c4_per_edge']) for r in sorted(peers, key=lambda r: r['R'])],
            n_peers_with_R_above_Q4=sum(1 for r in peers if r['R'] > q4['R']),
            n_peers=len(peers),
            random_4regular_R_range=[min(r['R'] for r in peers if r['family'] == 'random_regular'),
                                     max(r['R'] for r in peers if r['family'] == 'random_regular')])
    # ---- n-dependence at fixed (d, tau = 0), random bipartite regular, seed 101
    seq = {}
    for r in recs:
        if r['family'] == 'random_bipartite_regular' and r['params'].get('seed') == 101:
            seq.setdefault(r['d'], {})[r['n']] = dict(R=r['R'], d_deficit=r['d_deficit'],
                                                      d_times_trial_minus_R=r['d'] * r['R_trial_minus_R'],
                                                      adj_gap=r['adj_gap'])
    out['bipartite_random_regular_R_by_d_and_n'] = {str(d): {str(n): v for n, v in sorted(m.items())}
                                                   for d, m in sorted(seq.items())}
    out['hypercube_anchors_imported'] = {
        str(n): dict(R_even=a, R_odd=b, m=int(np.log2(n)), m_times_deficit=int(np.log2(n)) * (SIX_FIFTHS - min(a, b)))
        for n, (a, b) in HC_ANCHOR.items()}
    out['notes'] = dict(
        labels='every R is EXACT: ARPACK Lanczos tol 1e-12, per-pair residual in records; '
               'R_trial_nu is APPROXIMATE (product-measure degree-two trial, gap_upper_bound.tex '
               'Prop gbdeg2, not parity-exact); anchors are IMPORTED from the task statement',
        scope='n in {12,16,18,20}; d <= n-1; regular connected graphs only; same-sign sector')
    merge_write(('summary',), out)
    # ---- console
    print('guards:', json.dumps(out['guards']))
    for n in sorted(out['by_n']):
        B = out['by_n'][n]
        print(f'\n=== n = {n} === rank corr of R with: d {B["rank_correlations"]["spearman_R_vs_d"]:.2f}  '
              f'tau {B["rank_correlations"]["spearman_R_vs_tau"]:.2f}  adjgap/d '
              f'{B["rank_correlations"]["spearman_R_vs_adj_gap_norm"]:.2f}  c4dens {B["rank_correlations"]["spearman_R_vs_c4_dens"]:.2f}')
        print('  d  cnt   Rmin    Rmax   | tau=0&gap>=1.5: cnt Rmin Rmax d*def_min d*def_max | <d*def/c(tau)> <d*(Rtrial-R)>')
        for p in B['per_d']:
            t = p['tau0_gap_ge_1p5']
            ts = (f'{t["count"]:3d} {t["R_min"]:.4f} {t["R_max"]:.4f} {t["d_deficit_min"]:.3f} {t["d_deficit_max"]:.3f}'
                  if t else '  -')
            print(f'  {p["d"]:2d} {p["count"]:3d} {p["R_min"]:.4f} {p["R_max"]:.4f} | {ts} | '
                  f'{p["d_deficit_over_c_tau_mean"]:.2f} {p["d_times_trial_minus_R_mean"]:.3f}')
    print('\nQ4 vs peers (n=16, d=4):', json.dumps(out.get('Q4_vs_peers_n16_d4'), indent=None)[:900])
    print('\nbipartite random regular R(d, n):', json.dumps(out['bipartite_random_regular_R_by_d_and_n'])[:1500])


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('stage', choices=('gates', 'scan', 'summary', 'kn', 'verify', 'backfill'))
    ap.add_argument('--n', type=int, default=16)
    ap.add_argument('--groups', default='rr,circ,cayley,prod,dense')
    ap.add_argument('--budget', type=float, default=100.0)
    ap.add_argument('--force', action='store_true')
    ap.add_argument('--keys', default=None, help='comma list of full keys, e.g. n12/bip_rr_d4_s101')
    a = ap.parse_args()
    t0 = time.time()
    if a.stage == 'gates':
        stage_gates()
    elif a.stage == 'scan':
        keys = set(a.keys.split(',')) if a.keys else None
        done = stage_scan(a.n, set(a.groups.split(',')), a.budget, a.force, keys)
        print('complete' if done else 'INCOMPLETE (budget)')
    elif a.stage == 'kn':
        stage_kn()
    elif a.stage == 'verify':
        ok = stage_verify()
        print(f'verify done in {time.time() - t0:.1f}s')
        sys.exit(0 if ok else 1)
    elif a.stage == 'backfill':
        stage_backfill()
    else:
        stage_summary()
    print(f'{a.stage} done in {time.time() - t0:.1f}s -> {OUT}')
