#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact Stab(vertex)-lumped label chain for graphs/hypercube: the production route
for the rows that are NOT fixed by the whole automorphism group (the mixed-sector
single-zero row, the same-sector odd weight-1 row), up to n = 32.

WHAT IT IS.  The label chain K of one layer (one uniformly random edge of Q_m, one
Haar gate; 1 layer = 1 gate) commutes with every graph automorphism acting on label
bits (`lem:equivariance`).  The query label b has exactly one distinguished vertex
v = n-1 (site n-1 = label bit 0): b = (1<<n)-2 has its only zero there, b = 1 has
its only one there.  Both are fixed by Stab(v) in Aut(Q_m), which for the all-ones
vertex v = n-1 is the group S_m of coordinate permutations (order m! = 120 at
n = 32; no translation, because t = v XOR sigma(v) = 0).  The row of b is constant
on Stab(v)-orbits of labels at every depth and propagates EXACTLY on the orbit chain

    M[O, O'] = sum_{a' in O'} K(rep_O, a')            (mass-carrying)

(`PATTERN 10`: masses, never representatives).  Because the lumping group is
Stab(b) itself, every Stab(b)-fixed eigenmode of K is a mode of the lumped chain and
is therefore LABEL-COMPLETE at b (unlike the Aut-lumped chain of lumped_aut.py,
which sees only the Aut-invariant modes; audit F-hc-12).

GAUGE.  M is reversible w.r.t. Pi_O = |O| pi(rep_O).  In the density gauge
e = d/Pi (d = m_t - Pi the mass deviation) the propagation of the row of b is just

    e_0 = delta_b/Pi_b - 1,     e_{t+1} = M e_t,     e -= sum(Pi e)   (every step)

(derivation: Pi_O M[O,O'] = Pi_O' M[O',O]).  Readouts, all exact for the row of b:

    L1   = sum_O Pi_O |e_O|   (= sum_a |w_t(a) - pi(a)| = 2 TVD)
    rel  = max_O |e_O|        (= max_a |w_t - pi|/pi over the support of pi)
    diag = |e_b|              (b is a singleton Stab(b)-orbit)

so no transpose of the CSR is ever stored.  Block-wise reductions in a fixed order:
the numbers are bit-identical for every thread count.

CASES (`--case`).
    mixed       sector (1,1), all labels except the absorbing all-ones label, query
                b = (1<<n)-2 (the strong rows' argmax; certified, README).  Haar row
                pi(a) = 3^(n-|a|)/(4^n - 1).
    same_odd    sector (2,0), odd-parity labels, query b = 1 (weight 1).  Haar row
                of the odd class (label_weight_row of lumped_aut).  This is the
                label-complete odd-class D that lumped_aut cannot give (F-hc-12).
    same_even   sector (2,0), even-parity labels, query b = 0 (fixed by all of Aut;
                used only as a gate against the Aut-lumped chain, n <= 16).

THE ABSORBING ALL-ONES LABEL (CONVENTIONS section 11).  In the mixed sector the
all-ones label is a SECOND stationary measure (identity Pauli), unreachable from any
other label (asserted at build time: no target of a live row is outside the listed
live orbits).  It is a singleton orbit with Haar row delta; for a query row b !=
all-ones it carries w_t = 0 and pi = 0, so it contributes exactly 0 to L1, rel and
diag.  It is excluded from the live chain (whose rows then sum to 1), counted in the
Burnside total, and its row is checked to be delta in the dense gates.

EXACT WEIGHTS.  Every kernel entry is a rational with denominator `den` (5 mixed,
10 same, q = 2) and the layer averages over Ne edges: M[i,j] = num[i,j]/D with
D = den*Ne (400 mixed, 800 same at n = 32) and small integer numerators (the CSR
stores them as uint8/uint16 with the diagonal numerator separately; int32 column
indices; no weight is ever a rounded float).  Row sums are asserted to be EXACTLY D.

MEMORY.  Nothing 2^n-long is allocated.  Per orbit: uint32 rep, uint8 stabiliser,
float64 Pi; CSR 5 bytes per stored off-diagonal entry (mixed; 6 same).  The CSR is
built in row chunks written to disk (`chunk_*.npz`, atomic rename; the chain stage
resumes where it stopped) and loaded into preallocated arrays.

TABLE-FREE CANONICALISER of lumped_aut (byte lookup tables, uint32, ng x 1 KB):
imported, not copied.  canonical(a) = min over Stab(v) of g.a.

STAGES (separate processes at n = 32; stage state lives in WORKDIR):
    enum     canonical labels (orbit minima) + stabiliser sizes; asserts orbit count =
             Burnside and sum |O| = size of the label space.
    chain    chunked CSR; asserts exact row sums, no target outside the listed orbits.
    check    loads the CSR: pi-detailed balance on EVERY stored entry, Pi sums to 1,
             symmetrised-operator dot test, unit-mode residual.
    spec     top eigenvalues of S = Pi^(1/2) M Pi^(-1/2) with the unit mode deflated
             (dense eigh when small, Lanczos otherwise), residuals, c_i(b), visibility,
             D = ln(lam1/lam_next)/ln(1/lam1) for the top mode alone AND the top pair
             as one cluster, amplitudes and kappa_C.  F-hc-23: visibility is judged per
             cluster of unseparated Ritz values against its OWN noise floor
             (resid/gap)^2 (visible / invisible / undetermined / edge; no absolute
             threshold); D and lam_next are None, with `D_status`, unless the solver
             CONVERGED, the top cluster is certified and no undetermined cluster sits
             between it and the first visible one (a bracket [D_lower, D_upper] is given
             otherwise).  Exit code 4 if ARPACK did not fully converge.
    curve    L1, rel, diag per depth until L1 < STOP_L1 and rel < STOP_REL; resumable.
    crosscheck  (no matvec; reads the JSON) the listed spectrum against the exact diag curve.
             PRIMARY (rank-free, F-hc-46): diag(T) minus the listed modes' c_diag*lam^T must decay
             no slower than the lowest listed level (tail rate fitted over the last 200 gates
             above 1e-10 relative; fires at lowest level + 5e-4).  SECONDARY: matrix pencil on the
             tail (lam_1 must agree; no pencil node may lie above the spec eigenvalue of its rank,
             spec members closer than the tolerance merged first).  The pencil alone is blind to a
             missing even/odd pair in the mixed case (F-hc-46).  An n = 32 D is quotable only if
             spec `D_status` is "determined" AND this status is "consistent".
    gates    (n = 8, 16) dense / generic-route / rational / spectrum comparisons.
    summary  per-stage wall and peak RSS into the JSON record.
    all      enum, chain, check, spec, curve, crosscheck, gates, summary in one process
             (n <= 16).

USAGE
    python lumped_stab.py --n 32 --case mixed --stage enum   (then chain, check, ...)
    python lumped_stab.py --n 16 --case mixed --stage all
Work files (gitignored) go to results/lumped_stab/n{n}_{case}/, the record to
results/lumped_stab_n{n}_{case}.json (merged stage by stage; every stage carries its
own wall_s and peak_rss_MB).  `--threads` caps numba (default 4).
"""

import argparse
import datetime
import glob
import itertools
import json
import os
import resource
import socket
import sys
import time
from fractions import Fraction
from math import factorial

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS',
           'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS', 'RQC_NUMBA_THREADS'):
    # NUMBA_NUM_THREADS must be fixed before numba is imported (the launcher sets
    # it for the 12-thread remote runs); the laptop default is 4.
    if _v == 'NUMBA_NUM_THREADS' and 'numba' in sys.modules:
        continue
    os.environ.setdefault(_v, '4')

import numpy as np                                                  # noqa: E402
import scipy                                                        # noqa: E402
import scipy.sparse as sp                                           # noqa: E402
import numba                                                        # noqa: E402
from numba import njit, prange                                      # noqa: E402

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import kernels as K                                     # noqa: E402
from shared import solvers as SV                                    # noqa: E402
from shared import orbits as OB                                     # noqa: E402
from families.graphs.hypercube import ensemble as E                 # noqa: E402
from families.graphs.hypercube import lumped_aut as LA              # noqa: E402

# numba resolves these as plain globals (module attribute access inside njit is avoided)
_parity = LA._parity
_is_canon = LA._is_canon
_canon = LA._canon

Q = 2
RESULTS = os.path.join(_HERE, 'results')
WORKDIR = os.path.join(RESULTS, 'lumped_stab')
EPS_LIST = (1e-1, 1e-2, 1e-3, 1e-5, 1e-6, 1e-10)
STOP_L1 = 1e-14                 # curve stops when L1 < STOP_L1 AND rel < STOP_REL
STOP_REL = 1e-4
TMAX = 20000
# Label-visibility rule (F-hc-23).  There is NO absolute threshold: a cluster of modes is
# judged against its OWN measured noise floor (residual over gap), never against a number
# calibrated to one solver.
VIS_MARGIN = 100.0              # visible iff cluster weight > VIS_MARGIN * its noise floor
INVIS_REL = 1e-14               # invisible iff weight <= floor AND floor <= INVIS_REL * (largest
                                # cluster weight): the floor is below the double-precision
                                # resolution of every curve this module computes
LINK_ABS = 1e-9                 # eigenvalues closer than this are one (degenerate) eigenvalue
LINK_RESID = 10.0               # two Ritz values closer than LINK_RESID*max residual are
                                # unresolved by the solver (same cluster)
EPS_RESID = 2.2e-16             # residuals are never taken below machine epsilon
PENCIL_EFOLDS = (9, 14, 20)    # diag-curve tail windows for the matrix-pencil cross-check, in
                                # e-folds of the top mode: W = ceil(k / ln(1/lam1)) gates
PENCIL_SV_FLOOR = 1e-12         # Hankel singular values below this (relative) are noise
PENCIL_RMAX = 6
PENCIL_TOL = 1e-4               # pencil root vs spec eigenvalue agreement (measured 1e-7..4e-5 at n=16)
# Residual test (F-hc-46): diag(T) - sum_listed c_diag lam^T must decay no slower than the lowest
# listed level.  Rank-free: it does not count modes, so an even/odd pair is no problem.
RESID_REL_FLOOR = 1e-10         # |R|/diag below this is not used: two decades above the float floor
                                # (the auditor measured <= 2e-12 on the n = 32 records for T >= 900;
                                # on n = 4 the complete spectrum reproduces the curve to 2e-14)
RESID_WINDOW = 200              # the rate is fitted over the last RESID_WINDOW gates above the floor
RESID_MIN_POINTS = 20           # fewer points above the floor: INCONCLUSIVE, never 'consistent'
RESID_TOL = 5e-4                # fire iff fitted tail rate > lowest listed level + RESID_TOL.  The
                                # clean records (n = 8, 16, 32; mixed, same_odd, same_even) sit BELOW
                                # the lowest listed level, by 2.7e-3 at the smallest (n = 16 odd; n = 32:
                                # 3.4e-3 mixed, 4.6e-3 odd), so the tolerance is noise margin only.  A
                                # missed mode within RESID_TOL of the lowest listed level is below the
                                # test's resolution (and sits in the 'edge' cluster).
DENSE_MAX = 4000                # lumped chains up to this size use dense eigh
BLK = 4096                      # fixed reduction block (thread-count independent sums)
ROUTE = 'lumped_stab'

CASES = {
    'mixed': dict(sector='mixed', parity=None, label=lambda n: (1 << n) - 2,
                  desc='mixed (1,1) sector, single-zero label b = (1<<n)-2, '
                       'live labels (all-ones absorbing label excluded)'),
    'same_odd': dict(sector='same', parity=1, label=lambda n: 1,
                     desc='same-sign (2,0) sector, odd class, weight-1 label b = 1'),
    'same_even': dict(sector='same', parity=0, label=lambda n: 0,
                      desc='same-sign (2,0) sector, even class, b = 0 (gate case)'),
}

EXACT_LABEL = (
    'exact: Stab(v)-lumped mass-carrying label chain (lem:equivariance), v = n-1 the '
    'vertex of the query label, Stab(v) = S_m coordinate permutations; integer '
    'transition numerators over a common denominator (row sums exactly D), float64 '
    'propagation in the density gauge e = d/Pi with the deviation re-projected every '
    'step, no truncation and no fit; eigenvalues = dense eigh / Lanczos of the '
    'pi-symmetrised lumped chain with residuals recorded, all label-complete at the '
    'query label (the lumping group is its stabiliser)')
DEPTH_UNIT = ('T counts gates: layer rule edge_averaged, 1 layer = 1 gate (one '
              'uniformly random edge, one Haar gate), so n_times_gap = n(1 - lam1) '
              'is per gate')

#: Same shape as an entry of `ensemble.routes()`.
ROUTE_ENTRY = {
    'what': 'Stab(v)-lumped label chain (v = vertex of the query label), mixed single-'
            'zero row and same-sign odd weight-1 row; integer-weight CSR, chunked',
    'valid_n': (4, 8, 16, 32),
    'exact': True,
    'note': 'orbits (all labels): 80 at n=8, 3984 at n=16, 37333248 at n=32 (Burnside).',
}


# ----------------------------------------------------------------- utilities
def peak_rss_mb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return float(r) / (1 << 20) if sys.platform == 'darwin' else float(r) / 1024.0


def set_threads(req):
    numba.set_num_threads(max(1, min(int(req), numba.config.NUMBA_NUM_THREADS)))
    return numba.get_num_threads()


def _check_n(n):
    E.m_of(n)
    if n > 32:
        raise ValueError('lumped_stab: labels are held as uint32, n <= 32')
    return n.bit_length() - 1


def case_info(case):
    if case not in CASES:
        raise ValueError(f'case {case!r}: choose from {sorted(CASES)}')
    return CASES[case]


def paths(n, case, workdir=WORKDIR):
    d = os.path.join(workdir, f'n{n}_{case}')
    os.makedirs(d, exist_ok=True)
    return d


def default_json(n, case):
    return os.path.join(RESULTS, f'lumped_stab_n{n}_{case}.json')


def _provenance(n, case):
    m = n.bit_length() - 1
    c = case_info(case)
    return dict(
        family='hypercube', n=n, m=m, case=case, case_desc=c['desc'],
        sector=c['sector'], parity=c['parity'], q=Q, route=ROUTE, exact=True,
        exact_label=EXACT_LABEL, layer_rule=E.LAYER_RULE,
        group='Stab_Aut(Q_m)(vertex n-1) = S_m (coordinate permutations)',
        group_order=factorial(m), query_label=int(c['label'](n)),
        generated_by='families/graphs/hypercube/lumped_stab.py',
        depth_unit=DEPTH_UNIT, host=socket.gethostname(),
        versions=dict(python=sys.version.split()[0], numpy=np.__version__,
                      scipy=scipy.__version__, numba=numba.__version__),
        numba_threads=numba.get_num_threads(),
        peak_rss_note='ru_maxrss of the stage process (stages are separate processes; '
                      'for --stage all it is cumulative)')


def merge_write(json_path, n, case, keys, value, refresh_provenance=True):
    """ Set json[keys...] = value (nested), refresh provenance, write atomically.  With
    refresh_provenance=False an existing record keeps its host/versions/thread fields (a stage
    that only re-reads the record, like `crosscheck`, must not relabel a remote run as local). """
    if json_path is None:
        return
    rec = {}
    if os.path.exists(json_path):
        with open(json_path) as f:
            rec = json.load(f)
    if refresh_provenance or 'host' not in rec:
        rec.update(_provenance(n, case))
    rec['updated'] = datetime.datetime.now().isoformat(timespec='seconds')
    d = rec
    for k in keys[:-1]:
        d = d.setdefault(k, {})
    d[keys[-1]] = value
    os.makedirs(os.path.dirname(json_path), exist_ok=True)
    tmp = json_path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(rec, f, indent=1)
    os.replace(tmp, json_path)


def _log(msg):
    print(f'[{datetime.datetime.now().strftime("%H:%M:%S")}] {msg}', flush=True)


# ------------------------------------------------------------- group, Burnside
def stab_group(n):
    """ Stab_Aut(Q_m)(vertex n-1) as an (m!, n) int64 array of vertex permutations,
    identity first.  Certified twice: the filter of the full group (order and edge
    preservation asserted by `lumped_aut.group`), and set-equality with the m!
    coordinate permutations built here independently. """
    m = _check_n(n)
    G = LA.group(n)
    v = n - 1
    S = G[G[:, v] == v]
    assert len(S) == factorial(m), (len(S), factorial(m))
    ref = set()
    for sigma in itertools.permutations(range(m)):
        ref.add(tuple(sum(((x >> i) & 1) << sigma[i] for i in range(m)) for x in range(n)))
    assert {tuple(g.tolist()) for g in S} == ref, 'Stab(v) != coordinate permutations'
    assert (S[0] == np.arange(n)).all()
    return S


def burnside_total(G, n):
    """ Number of G-orbits on ALL 2^n labels: (1/|G|) sum_g 2^(#cycles of g). """
    tot = 0
    for g in G:
        seen = np.zeros(n, bool)
        c = 0
        for v0 in range(n):
            if not seen[v0]:
                u = v0
                while not seen[u]:
                    seen[u] = True
                    u = int(g[u])
                c += 1
        tot += 2 ** c
    assert tot % len(G) == 0
    return tot // len(G)


def burnside_expected(G, n, case):
    c = case_info(case)
    if c['sector'] == 'mixed':
        return burnside_total(G, n) - 1            # live orbits (all-ones removed)
    return LA.burnside_count(G, n, c['parity'])


def label_space_size(n, case):
    c = case_info(case)
    return (1 << n) - 1 if c['sector'] == 'mixed' else 1 << (n - 1)


# --------------------------------------------------------- numba: enumeration
@njit(parallel=True, cache=True)
def _count_pass(tab, n, nchunks, counts, fill, offsets, reps, parity):
    """ Canonical labels (orbit minima).  parity < 0: every label; else only labels
    of that popcount parity.  Chunk c of 2^n/nchunks labels is visited in a
    scattered order so threads see a similar mix of cheap and expensive chunks. """
    N = np.int64(1) << n
    csz = N // nchunks
    ng = tab.shape[2]
    for c in prange(nchunks):
        cid = (c * 2579) % nchunks
        acc = np.empty(ng, dtype=np.uint32)
        lo = cid * csz
        k = 0
        for i in range(csz):
            a = lo + i
            if parity >= 0 and _parity(a) != parity:
                continue
            if _is_canon(a, tab, acc):
                if fill:
                    reps[offsets[cid] + k] = a
                k += 1
        counts[cid] = k


# ----------------------------------------------------------- numba: chain rows
@njit(cache=True)
def _find(ct, reps, bucket, shift):
    """ Index of label ct in the sorted reps (via a top-bits bucket table), or -1. """
    h = ct >> shift
    lo = np.int64(bucket[h])
    hi = np.int64(bucket[h + 1])
    while lo < hi:
        mid = (lo + hi) >> 1
        if np.int64(reps[mid]) < ct:
            lo = mid + 1
        else:
            hi = mid
    if lo < reps.shape[0] and np.int64(reps[lo]) == ct:
        return lo
    return -1


@njit(parallel=True, cache=True)
def _build_chunk(lo, hi, reps, tab, mi, mj, nk, bucket, shift,
                 out_cols, out_nums, cnt, diag, rowtot, miss):
    """ Rows lo..hi-1.  Per row: for each edge and each non-staying kernel column the
    target label is canonicalised through the full group and located in `reps`;
    duplicate targets are merged (integer numerators), targets equal to the row
    itself go to the diagonal numerator.  `miss[r]` counts targets that are not a
    listed orbit (must stay 0). """
    Ne = mi.shape[0]
    Wm = out_cols.shape[1]
    ng = tab.shape[2]
    for r in prange(hi - lo):
        i = lo + r
        acc = np.empty(ng, dtype=np.uint32)
        cs = np.empty(Wm, dtype=np.int32)
        ns = np.empty(Wm, dtype=np.int32)
        rep = np.int64(reps[i])
        stay = 0
        s = 0
        for e in range(Ne):
            bi = 1 if (rep & mi[e]) != 0 else 0
            bj = 1 if (rep & mj[e]) != 0 else 0
            c = 2 * bi + bj
            base = rep & ~(mi[e] | mj[e])
            for col in range(4):
                w = nk[c, col]
                if w == 0:
                    continue
                if col == c:
                    stay += w
                    continue
                t = base
                if (col >> 1) & 1:
                    t |= mi[e]
                if col & 1:
                    t |= mj[e]
                ct = np.int64(_canon(t, tab, acc))
                k = _find(ct, reps, bucket, shift)
                if k < 0:
                    miss[r] += 1
                    stay += w
                    continue
                if k == i:
                    stay += w
                    continue
                cs[s] = k
                ns[s] = w
                s += 1
        order = np.argsort(cs[:s])
        m = 0
        prev = -1
        for q in range(s):
            o = order[q]
            kk = cs[o]
            if kk != prev:
                out_cols[r, m] = kk
                out_nums[r, m] = ns[o]
                m += 1
                prev = kk
            else:
                out_nums[r, m - 1] += ns[o]
        tot = stay
        for q in range(m):
            tot += out_nums[r, q]
        cnt[r] = m
        diag[r] = stay
        rowtot[r] = tot


@njit(parallel=True, cache=True)
def _compact(out_cols, out_nums, cnt, offs, indices, data):
    for r in prange(cnt.shape[0]):
        o = offs[r]
        for q in range(cnt[r]):
            indices[o + q] = out_cols[r, q]
            data[o + q] = out_nums[r, q]


# ------------------------------------------------------- numba: cost-projection samplers
@njit(parallel=True, cache=True)
def _count_blocks(tab, starts, bsz, parity, counts):
    """ Canonical labels among the bsz consecutive labels starting at each start. """
    ng = tab.shape[2]
    for c in prange(starts.shape[0]):
        acc = np.empty(ng, dtype=np.uint32)
        k = 0
        for i in range(bsz):
            a = starts[c] + i
            if parity >= 0 and _parity(a) != parity:
                continue
            if _is_canon(a, tab, acc):
                k += 1
        counts[c] = k


@njit(parallel=True, cache=True)
def _canon_many(labels, tab, out):
    ng = tab.shape[2]
    for i in prange(labels.shape[0]):
        acc = np.empty(ng, dtype=np.uint32)
        out[i] = np.int64(_canon(labels[i], tab, acc))


@njit(parallel=True, cache=True)
def _row_stats(reps, tab, mi, mj, nk, nnz, ntargets, stabs):
    """ Per sampled canonical rep: number of distinct non-self target orbits (= the CSR
    row length the chain stage would store), number of non-staying (edge, column)
    targets, and the stabiliser order.  Same loop as `_build_chunk` minus the lookup. """
    Ne = mi.shape[0]
    ng = tab.shape[2]
    for r in prange(reps.shape[0]):
        acc = np.empty(ng, dtype=np.uint32)
        cs = np.empty(4 * Ne, dtype=np.int64)
        rep = reps[r]
        s = 0
        for e in range(Ne):
            bi = 1 if (rep & mi[e]) != 0 else 0
            bj = 1 if (rep & mj[e]) != 0 else 0
            c = 2 * bi + bj
            base = rep & ~(mi[e] | mj[e])
            for col in range(4):
                if nk[c, col] == 0 or col == c:
                    continue
                t = base
                if (col >> 1) & 1:
                    t |= mi[e]
                if col & 1:
                    t |= mj[e]
                ct = np.int64(_canon(t, tab, acc))
                if ct != rep:
                    cs[s] = ct
                    s += 1
        arr = np.sort(cs[:s])
        m = 0
        prev = -1
        for q in range(s):
            if arr[q] != prev:
                m += 1
                prev = arr[q]
        nnz[r] = m
        ntargets[r] = s
        _, cnt = _canon_stab(rep, tab, acc)
        stabs[r] = cnt


@njit(parallel=True, cache=True)
def _fill_random_csr(indptr, indices, data, seed_off, N):
    """ Synthetic CSR (uniform random columns, entries 1..3) for the matvec benchmark. """
    for i in prange(indptr.shape[0] - 1):
        x = np.uint64(i + seed_off) * np.uint64(0x9E3779B97F4A7C15) + np.uint64(12345)
        for p in range(indptr[i], indptr[i + 1]):
            x ^= x >> np.uint64(12)
            x ^= x << np.uint64(25)
            x ^= x >> np.uint64(27)
            y = x * np.uint64(0x2545F4914F6CDD1D)
            indices[p] = np.int32(y % np.uint64(N))
            data[p] = np.uint8(1 + (y >> np.uint64(40)) % np.uint64(3))


# ------------------------------------------------------------ numba: the operator
@njit(parallel=True, cache=True)
def _matvec(indptr, indices, data, diag, D, e, out):
    """ out = M e,  M[i,j] = num_ij/D, M[i,i] = diag_i/D. """
    N = out.shape[0]
    nb = (N + BLK - 1) // BLK
    for b in prange(nb):
        lo = b * BLK
        hi = min(N, lo + BLK)
        for i in range(lo, hi):
            acc = np.float64(diag[i]) * e[i]
            for p in range(indptr[i], indptr[i + 1]):
                acc += np.float64(data[p]) * e[indices[p]]
            out[i] = acc / D


@njit(parallel=True, cache=True)
def _block_dot(a, b, part):
    N = a.shape[0]
    nb = part.shape[0]
    for k in prange(nb):
        lo = k * BLK
        hi = min(N, lo + BLK)
        s = 0.0
        for i in range(lo, hi):
            s += a[i] * b[i]
        part[k] = s


@njit(parallel=True, cache=True)
def _project_and_read(e, Pi, proj, pl1, prel):
    """ e -= proj (constant);  block partials of sum Pi|e| and max|e|. """
    N = e.shape[0]
    nb = pl1.shape[0]
    for k in prange(nb):
        lo = k * BLK
        hi = min(N, lo + BLK)
        s = 0.0
        mx = 0.0
        for i in range(lo, hi):
            v = e[i] - proj
            e[i] = v
            av = abs(v)
            s += Pi[i] * av
            if av > mx:
                mx = av
        pl1[k] = s
        prel[k] = mx


@njit(parallel=True, cache=True)
def _db_residual(indptr, indices, data, Pi, out):
    """ out[i] = max over the row of |Pi_i n_ij - Pi_j n_ji| / max(.,.); a stored
    entry with no transpose partner counts as 1. """
    N = indptr.shape[0] - 1
    for i in prange(N):
        worst = 0.0
        for p in range(indptr[i], indptr[i + 1]):
            j = indices[p]
            f = Pi[i] * np.float64(data[p])
            lo = indptr[j]
            hi = indptr[j + 1] - 1
            found = -1
            while lo <= hi:
                mid = (lo + hi) // 2
                cm = indices[mid]
                if cm == i:
                    found = mid
                    break
                elif cm < i:
                    lo = mid + 1
                else:
                    hi = mid - 1
            if found < 0:
                rel = 1.0
            else:
                g = Pi[j] * np.float64(data[found])
                den = max(abs(f), abs(g))
                rel = abs(f - g) / den if den > 0.0 else 0.0
            if rel > worst:
                worst = rel
        out[i] = worst


@njit(parallel=True, cache=True)
def _scale(x, s, out):
    for i in prange(x.shape[0]):
        out[i] = x[i] * s[i]


@njit(parallel=True, cache=True)
def _unscale(x, s, out):
    for i in prange(x.shape[0]):
        out[i] = x[i] / s[i]


# ------------------------------------------------------------------- Haar weights
def orbit_pi(n, case, reps, stab, ng):
    """ Pi_O = |O| pi(rep_O), |O| = |G|/|Stab_O|, normalised to sum exactly 1.
    Returns (Pi, raw sum - 1).  mixed: pi(a) = 3^(n-|a|)/(4^n-1) (closed form of
    `shared.kernels.stationary`, evaluated per weight); same: lumped_aut's
    `label_weight_row`. """
    c = case_info(case)
    wt = np.bitwise_count(reps.astype(np.uint64)).astype(float)
    if c['sector'] == 'mixed':
        pi = 3.0 ** (n - wt) / (4.0 ** n - 1.0)
    else:
        pi = LA.label_weight_row(n, wt, c['parity'])
    Pi = (ng / stab.astype(float)) * pi
    s = float(Pi.sum())
    return Pi / s, s - 1.0


# ------------------------------------------------------------------ kernel numerators
def int_kernel(sector, q=Q):
    """ (nk, den): the 4x4 edge kernel as integers over the common denominator den. """
    kern = np.asarray(K.edge_kernel(q, sector), dtype=float)
    for den in range(1, 1001):
        x = kern * den
        if np.abs(x - np.rint(x)).max() < 1e-12:
            return np.rint(x).astype(np.int64), den
    raise AssertionError('edge kernel has no small common denominator')


# --------------------------------------------------------------------- stage enum
def load_reps(n, case, workdir=WORKDIR):
    z = np.load(os.path.join(paths(n, case, workdir), 'reps.npz'))
    return z['reps'], z['stab'].astype(np.int64), int(z['ng'])


def query_orbit(n, case, reps, stab, ng):
    lab = int(case_info(case)['label'](n))
    i = int(np.searchsorted(reps, lab))
    assert i < len(reps) and int(reps[i]) == lab, f'query label {lab} is not a canonical rep'
    assert int(stab[i]) == ng, 'query label is not fixed by the whole lumping group'
    return lab, i


def run_enum(n, case, workdir=WORKDIR, json_path=None, threads=4):
    t0 = time.time()
    _check_n(n)
    thr = set_threads(threads)
    c = case_info(case)
    G = stab_group(n)
    ng = len(G)
    tab = LA.build_tables(G, n)
    rng = np.random.default_rng(12345)
    for a in rng.integers(0, 1 << n, size=64):
        for g in rng.integers(0, ng, size=8):
            ref = int(OB.bit_permute(np.array([a], dtype=np.int64), G[g], n)[0])
            assert LA.table_image(tab, int(a), int(g)) == ref, 'table != bit_permute'
    t_tab = time.time() - t0
    parity = -1 if c['sector'] == 'mixed' else c['parity']
    N = 1 << n
    nchunks = min(N, 4096 if n >= 20 else 16)
    counts = np.zeros(nchunks, dtype=np.int64)
    dummy = np.zeros(1, dtype=np.int64)
    _count_pass(tab, n, nchunks, counts, False, counts, dummy, parity)
    t_count = time.time() - t0
    _log(f'enum count pass done: {int(counts.sum())} canonical labels, {t_count:.0f} s')
    offs = np.concatenate([[0], np.cumsum(counts)[:-1]]).astype(np.int64)
    reps = np.zeros(int(counts.sum()), dtype=np.int64)
    c2 = np.zeros(nchunks, dtype=np.int64)
    _count_pass(tab, n, nchunks, c2, True, offs, reps, parity)
    assert (c2 == counts).all()
    assert len(reps) < 2 or np.all(np.diff(reps) > 0), 'reps not strictly increasing'
    t_fill = time.time() - t0
    n_all = len(reps)
    if c['sector'] == 'mixed':
        assert int(reps[-1]) == N - 1, 'all-ones must be the last canonical label'
        reps = reps[:-1]
    stab = np.zeros(len(reps), dtype=np.int64)
    LA._stab_sizes(reps, tab, stab)
    assert (ng % stab == 0).all() and (stab >= 1).all()
    burn = burnside_expected(G, n, case)
    orbit_sum = int(np.sum(ng // stab))
    assert len(reps) == burn, f'orbit count {len(reps)} != Burnside {burn}'
    assert orbit_sum == label_space_size(n, case), \
        f'sum of orbit sizes {orbit_sum} != {label_space_size(n, case)}'
    if c['sector'] == 'same':
        assert (np.bitwise_count(reps.astype(np.uint64)) & 1 == c['parity']).all()
    lab, b = query_orbit(n, case, reps, stab, ng)
    d = paths(n, case, workdir)
    np.savez(os.path.join(d, 'reps.npz'), reps=reps.astype(np.uint32),
             stab=stab.astype(np.uint8 if ng < 256 else np.uint16), ng=ng)
    rec = dict(n_orbits=len(reps), burnside=burn, sum_orbit_sizes=orbit_sum,
               expected_labels=label_space_size(n, case), group_order=ng,
               all_ones_orbit_excluded=bool(c['sector'] == 'mixed'),
               n_orbits_incl_all_ones=n_all if c['sector'] == 'mixed' else len(reps),
               n_trivial_stabiliser=int(np.sum(stab == 1)), max_stabiliser=int(stab.max()),
               query_label=lab, query_orbit=b, query_orbit_size=1,
               table_MB=tab.nbytes / 2 ** 20,
               checks='orbit count = Burnside; sum |O| = label-space size; table action '
                      '= shared.orbits.bit_permute on 512 samples; group = S_m both by '
                      'order+filter and by explicit coordinate permutations',
               threads=thr, wall_s=time.time() - t0, peak_rss_MB=peak_rss_mb(),
               wall_split_s=dict(tables=t_tab, count_pass=t_count - t_tab,
                                 fill_pass=t_fill - t_count,
                                 stab=time.time() - t0 - t_fill))
    merge_write(json_path, n, case, ['enum'], rec)
    return rec


# -------------------------------------------------------------------- stage chain
def chunk_rows_default(n):
    return 1 << 19 if n >= 32 else 1 << 20


def run_chain(n, case, workdir=WORKDIR, json_path=None, threads=4, chunk_rows=None,
              resume=True):
    t0 = time.time()
    _check_n(n)
    thr = set_threads(threads)
    c = case_info(case)
    G = stab_group(n)
    ng = len(G)
    tab = LA.build_tables(G, n)
    reps, stab, ng_f = load_reps(n, case, workdir)
    assert ng_f == ng
    N = len(reps)
    d = paths(n, case, workdir)
    K.assert_reversible(Q, c['sector'], c['parity'] or 0)
    nk, den = int_kernel(c['sector'])
    es = E.edges(n)
    Ne = len(es)
    D = den * Ne
    mi = np.array([1 << (n - 1 - i) for i, j in es], dtype=np.int64)
    mj = np.array([1 << (n - 1 - j) for i, j in es], dtype=np.int64)
    nflip = int(max(sum(1 for col in range(4) if col != cc and nk[cc, col] != 0)
                    for cc in range(4)))
    Wm = Ne * nflip
    max_off = Ne * int(max(nk[cc, col] for cc in range(4) for col in range(4) if col != cc))
    dt_data = np.uint8 if max_off <= 255 else np.uint16
    CH = chunk_rows or chunk_rows_default(n)
    CH = min(CH, N)
    nchunks_rows = (N + CH - 1) // CH
    B = min(22, n)
    shift = n - B
    bucket = np.searchsorted(reps.astype(np.int64),
                             np.arange((1 << B) + 1, dtype=np.int64) << shift).astype(np.int32)
    t_setup = time.time() - t0
    miss_total = 0
    nnz_total = 0
    done = 0
    for ci in range(nchunks_rows):
        lo, hi = ci * CH, min(N, (ci + 1) * CH)
        fn = os.path.join(d, f'chunk_{ci:05d}.npz')
        if resume and os.path.exists(fn):
            z = np.load(fn)
            nnz_total += int(z['cnt'].astype(np.int64).sum())
            done += 1
            continue
        R = hi - lo
        out_cols = np.zeros((R, Wm), dtype=np.int32)
        out_nums = np.zeros((R, Wm), dtype=np.uint16)
        cnt = np.zeros(R, dtype=np.uint16)
        diag = np.zeros(R, dtype=np.uint16)
        rowtot = np.zeros(R, dtype=np.int32)
        miss = np.zeros(R, dtype=np.int8)
        _build_chunk(lo, hi, reps, tab, mi, mj, nk, bucket, shift,
                     out_cols, out_nums, cnt, diag, rowtot, miss)
        assert int(miss.sum()) == 0, f'chunk {ci}: {int(miss.sum())} targets outside the listed orbits'
        assert (rowtot == D).all(), f'chunk {ci}: integer row sums != D = {D}'
        offs = np.zeros(R + 1, dtype=np.int64)
        np.cumsum(cnt, out=offs[1:])
        nnz = int(offs[-1])
        indices = np.zeros(nnz, dtype=np.int32)
        data = np.zeros(nnz, dtype=dt_data)
        _compact(out_cols, out_nums, cnt, offs[:-1], indices, data)
        if dt_data == np.uint8:
            assert int(out_nums.max()) <= 255
        del out_cols, out_nums
        tmp = fn + '.tmp.npz'
        np.savez(tmp, indices=indices, data=data, cnt=cnt, diag=diag)
        os.replace(tmp, fn)
        nnz_total += nnz
        done += 1
        if ci % 4 == 0 or ci == nchunks_rows - 1:
            _log(f'chain chunk {ci + 1}/{nchunks_rows} rows {hi}/{N} nnz {nnz_total} '
                 f'({nnz_total / hi:.1f}/row) elapsed {time.time() - t0:.0f} s '
                 f'rss {peak_rss_mb():.0f} MB')
    meta = dict(n=n, case=case, N=N, D=D, den=den, Ne=Ne, chunk_rows=CH,
                nchunks=nchunks_rows, nnz=nnz_total, data_dtype=np.dtype(dt_data).name,
                nk=nk.tolist(), max_possible_offdiag=max_off)
    with open(os.path.join(d, 'chain_meta.json'), 'w') as f:
        json.dump(meta, f)
    t_build = time.time() - t0
    rec = dict(rows=N, edges=Ne, kernel_denominator=den, D=D, kernel_numerators=nk.tolist(),
               width_slots=Wm, nnz=nnz_total, nnz_per_row=nnz_total / N,
               data_dtype=meta['data_dtype'], chunk_rows=CH, chunks=nchunks_rows,
               csr_bytes_per_nnz=4 + np.dtype(dt_data).itemsize,
               csr_GB=nnz_total * (4 + np.dtype(dt_data).itemsize) / 1e9,
               targets_outside=0, row_sums_exact='every row: diag + sum(num) == D (integers)',
               checks='every target is a listed live orbit; integer row sums == D; edge kernel '
                      'reversible (shared.kernels.assert_reversible)',
               threads=thr, wall_s=time.time() - t0, peak_rss_MB=peak_rss_mb(),
               wall_split_s=dict(setup=t_setup, build_and_write=t_build - t_setup))
    merge_write(json_path, n, case, ['chain'], rec)
    return rec


class Chain:
    """ The lumped chain in memory: CSR (int32 columns, small-integer numerators),
    diagonal numerators, Pi, query orbit. """

    def __init__(self, n, case, workdir=WORKDIR):
        d = paths(n, case, workdir)
        with open(os.path.join(d, 'chain_meta.json')) as f:
            meta = json.load(f)
        self.meta = meta
        self.n, self.case = n, case
        self.reps, self.stab, self.ng = load_reps(n, case, workdir)
        N = self.N = len(self.reps)
        assert meta['N'] == N
        self.D = float(meta['D'])
        files = [os.path.join(d, f'chunk_{ci:05d}.npz') for ci in range(meta['nchunks'])]
        cnts = []
        for fn in files:
            z = np.load(fn)
            cnts.append(z['cnt'].astype(np.int64))
        cnt = np.concatenate(cnts)
        assert len(cnt) == N
        self.indptr = np.zeros(N + 1, dtype=np.int64)
        np.cumsum(cnt, out=self.indptr[1:])
        nnz = int(self.indptr[-1])
        assert nnz == meta['nnz']
        self.indices = np.empty(nnz, dtype=np.int32)
        self.data = np.empty(nnz, dtype=np.dtype(meta['data_dtype']))
        self.diag = np.empty(N, dtype=np.uint16)
        pos = 0
        row = 0
        for fn in files:
            z = np.load(fn)
            ind, dat, dg = z['indices'], z['data'], z['diag']
            self.indices[pos:pos + len(ind)] = ind
            self.data[pos:pos + len(dat)] = dat
            self.diag[row:row + len(dg)] = dg
            pos += len(ind)
            row += len(dg)
        assert pos == nnz and row == N
        self.Pi, self.pi_sum_err = orbit_pi(n, case, self.reps, self.stab, self.ng)
        self.lab, self.b = query_orbit(n, case, self.reps, self.stab, self.ng)
        self.nblocks = (N + BLK - 1) // BLK

    def matvec(self, e, out=None):
        if out is None:
            out = np.empty(self.N)
        _matvec(self.indptr, self.indices, self.data, self.diag, self.D, e, out)
        return out

    def to_csr(self):
        """ scipy float64 CSR (small n only: for gates and tests). """
        M = sp.csr_matrix((self.data.astype(float) / self.D, self.indices, self.indptr),
                          shape=(self.N, self.N))
        return (M + sp.diags(self.diag.astype(float) / self.D)).tocsr()


# -------------------------------------------------------------------- stage check
def run_check(n, case, workdir=WORKDIR, json_path=None, threads=4, chain=None):
    t0 = time.time()
    thr = set_threads(threads)
    ch = chain or Chain(n, case, workdir)
    t_load = time.time() - t0
    N = ch.N
    assert abs(ch.pi_sum_err) < 1e-12, f'sum Pi - 1 = {ch.pi_sum_err}'
    dbr = np.zeros(N)
    _db_residual(ch.indptr, ch.indices, ch.data, ch.Pi, dbr)
    db = float(dbr.max())
    assert db < 1e-12, f'pi-detailed balance residual {db}'
    # exact unit mode and the dot test of the symmetrised operator
    s = np.sqrt(ch.Pi)
    one = np.ones(N)
    unit = float(np.abs(ch.matvec(one) - one).max())
    assert unit < 1e-14, f'M 1 != 1: {unit}'
    rng = np.random.default_rng(7)
    x, y = rng.standard_normal(N), rng.standard_normal(N)

    def Sx(v):
        return s * ch.matvec(v / s)
    sym_dot = float(abs(y @ Sx(x) - x @ Sx(y)) / (np.linalg.norm(x) * np.linalg.norm(y)))
    top = s / np.linalg.norm(s)
    top_res = float(np.linalg.norm(Sx(top) - top))
    assert sym_dot < 1e-13, f'S not symmetric: dot test {sym_dot}'
    rec = dict(rows=N, nnz=int(ch.indptr[-1]), pi_sum_err_before_normalising=ch.pi_sum_err,
               detailed_balance_rel_resid=db,
               detailed_balance_scope='every stored off-diagonal entry (i,j): '
                                      'Pi_i n_ij == Pi_j n_ji, partner located by binary search',
               unit_mode_max_abs_err=unit, sym_dot_test_rel=sym_dot, top_mode_residual=top_res,
               checks='detailed balance on every stored entry; M 1 = 1; dot test of '
                      'S = Pi^1/2 M Pi^-1/2; S sqrt(Pi) = sqrt(Pi)',
               threads=thr, wall_s=time.time() - t0, peak_rss_MB=peak_rss_mb(),
               wall_split_s=dict(load=t_load, checks=time.time() - t0 - t_load))
    merge_write(json_path, n, case, ['check'], rec)
    return rec


# ---------------------------------------------------------------------- stage spec
def cluster_amplitudes(V, lam, Pi, b, idx, chunk=1 << 22):
    """ Late-time amplitudes of the modes `idx` (treated as ONE cluster) in the three
    readouts.  d_i(O) = V_bi V_Oi sqrt(Pi_O/Pi_b) is the mode-i contribution to the
    mass deviation at orbit O (derivation: M = Pi^-1/2 S Pi^1/2).
        A_L1_i   = sum_O |d_i(O)|                   (mode alone)
        s_L1_i   = sum_O sgn(d_top(O)) d_i(O)       (signed, project convention: f = sign
                   of the top mode's row at late time; kappa_C uses this)
        sc_L1_i  = sum_O sgn(sum_j d_j(O)) d_i(O)   (signed, equal-rate cluster-sum
                   convention; sum_i sc_L1_i = sum_O |sum_j d_j(O)|)
        A_rel_i  = max_O |d_i(O)|/Pi_O
        s_rel_i  = d_i(O*)/Pi_O*, O* = argmax_O |d_top(O)|/Pi_O  (top-mode argmax)
        c_diag_i = V_bi^2/Pi_b                      (all positive)
    kappa_C = sum|s_i| / |sum s_i| per readout (PATTERN 17).  The cluster is basis-
    dependent inside an exact multiplet; here the modes are the computed eigenvectors
    and `idx[0]` is the top one. """
    N = V.shape[0]
    sb = np.sqrt(Pi[b])
    k = len(idx)
    Vb = np.array([V[b, i] for i in idx])
    A_L1, sL1, scL1, A_rel = np.zeros(k), np.zeros(k), np.zeros(k), np.zeros(k)
    best = (-1.0, -1, None)
    cl_L1, cl_rel = 0.0, 0.0                 # basis-free cluster totals (see below)
    for lo in range(0, N, chunk):
        hi = min(N, lo + chunk)
        sq = np.sqrt(Pi[lo:hi])
        dmat = np.stack([Vb[a] * V[lo:hi, i] * sq / sb for a, i in enumerate(idx)], axis=1)
        A_L1 += np.abs(dmat).sum(axis=0)
        sL1 += (np.sign(dmat[:, 0])[:, None] * dmat).sum(axis=0)
        scL1 += (np.sign(dmat.sum(axis=1))[:, None] * dmat).sum(axis=0)
        r = np.abs(dmat) / Pi[lo:hi, None]
        A_rel = np.maximum(A_rel, r.max(axis=0))
        tot = dmat.sum(axis=1)
        cl_L1 += float(np.abs(tot).sum())
        cl_rel = max(cl_rel, float((np.abs(tot) / Pi[lo:hi]).max()))
        j = int(np.argmax(r[:, 0]))
        if r[j, 0] > best[0]:
            best = (float(r[j, 0]), lo + j, dmat[j] / Pi[lo + j])
    s_rel = best[2]
    kap = lambda x: float(np.abs(x).sum() / abs(x.sum())) if x.sum() != 0 else float('inf')
    return dict(
        modes=[int(i) for i in idx], c_return=[float(v * v) for v in Vb],
        c_diag=[float(v * v / Pi[b]) for v in Vb],
        A_L1=[float(a) for a in A_L1], s_L1=[float(a) for a in sL1],
        sc_L1_clustersum_sign=[float(a) for a in scL1],
        A_rel=[float(a) for a in A_rel], s_rel=[float(a) for a in s_rel],
        argmax_orbit_rel=int(best[1]),
        # BASIS-FREE cluster totals: functions of the projector onto span(modes) only,
        # so they are numbers even when the modes are an unresolved near-degenerate
        # multiplet (n = 32 mixed: the even/odd top pair is split by 7.6e-8).
        # cluster_c_diag = sum_i c_diag_i; cluster_A_L1 = sum_O |sum_i d_i(O)| (= the sum
        # of sc_L1_clustersum_sign); cluster_A_rel = max_O |sum_i d_i(O)|/Pi_O.
        cluster_c_diag=float(sum(v * v for v in Vb) / Pi[b]),
        cluster_A_L1=cl_L1, cluster_A_rel=cl_rel,
        kappa_C=dict(L1=kap(sL1), rel=kap(s_rel), diag=1.0,
                     L1_clustersum_sign=kap(scL1)))


def mode_clusters(ev, resid):
    """ Single-linkage groups of the descending eigenvalue list `ev`: modes i-1 and i
    share a cluster iff ev[i-1] - ev[i] <= max(LINK_ABS, LINK_RESID * max(resid[i-1],
    resid[i])), i.e. the solver cannot separate them.  Returns a list of index lists. """
    cl = [[0]]
    for i in range(1, len(ev)):
        link = max(LINK_ABS, LINK_RESID * max(resid[i - 1], resid[i]))
        if ev[i - 1] - ev[i] <= link:
            cl[-1].append(i)
        else:
            cl.append([i])
    return cl


def cluster_states(ev, c, resid, clusters, complete=False):
    """ Visibility state of every cluster at the query label, from its OWN noise floor.

    weight  C = sum_{i in cluster} c_i = |P_cluster e_b|^2 (projector-only, so it is a
            number even when the members are an unresolved multiplet);
    floor   (resid_F / gap)^2, resid_F = sqrt(sum resid_i^2) over the members, gap = the
            distance to the nearest returned eigenvalue outside the cluster (Davis-Kahan
            sin-theta: the b-component of the Ritz subspace is wrong by <= resid_F/gap);
    visible       C > VIS_MARGIN * floor   (the weight cannot be noise);
    invisible     C <= floor AND floor <= INVIS_REL * max_cluster_weight (zero to within a
                  detection limit below the double-precision resolution of every curve);
    edge          the last returned cluster unless the solver returned the whole spectrum
                  (`complete`): its lower neighbour is not returned, so its gap (and a
                  possible truncation of a multiplet) is unknown;
    undetermined  anything else.  Never treated as visible, never as invisible. """
    wts = [float(sum(c[i] for i in m)) for m in clusters]
    wref = max(wts) if wts else 0.0
    out = []
    for j, m in enumerate(clusters):
        i0, i1 = m[0], m[-1]
        gaps = []
        if i0 > 0:
            gaps.append(float(ev[i0 - 1] - ev[i0]))
        if i1 + 1 < len(ev):
            gaps.append(float(ev[i1] - ev[i1 + 1]))
        gap = min(gaps) if gaps else float('inf')
        rF = float(np.sqrt(sum(max(float(resid[i]), EPS_RESID) ** 2 for i in m)))
        floor = (rF / gap) ** 2 if 0 < gap < float('inf') else float('inf')
        w = wts[j]
        if j == len(clusters) - 1 and not complete:
            state = 'edge'
        elif w > VIS_MARGIN * floor:
            state = 'visible'
        elif w <= floor and floor <= INVIS_REL * wref:
            state = 'invisible'
        else:
            state = 'undetermined'
        out.append(dict(members=[int(i) for i in m], lam_top=float(ev[i0]),
                        lam_bottom=float(ev[i1]), weight=w,
                        resid_F=rF, gap=None if gap == float('inf') else gap,
                        c_floor=None if floor == float('inf') else float(floor),
                        state=state))
    return out


def _Dof(lam1, lam_next):
    return (float(np.log(lam1 / lam_next) / np.log(1 / lam1))
            if lam_next is not None and lam_next > 0 and 0 < lam1 < 1 else None)


def _D_below(lam1, cls, start_j, who):
    """ D from the first visible cluster at index >= start_j.  Determined only if no
    undetermined/edge cluster sits between the top and that visible cluster; otherwise
    D is None and the bracket [D_lower, D_upper] is given (D too LARGE is the failure
    mode: D_upper assumes every undetermined cluster is invisible, D_lower that the
    first one is visible). """
    vis_lam, und = None, []
    for j in range(start_j, len(cls)):
        s = cls[j]['state']
        if s == 'visible':
            vis_lam = cls[j]['lam_top']
            break
        if s in ('undetermined', 'edge'):
            und.append(cls[j])
    if vis_lam is not None and not und:
        return dict(lam_next=vis_lam, D=_Dof(lam1, vis_lam), D_upper=None, D_lower=None,
                    status=f'determined: next visible cluster at {vis_lam:.12g}, no '
                           f'undetermined cluster above it')
    d_up = _Dof(lam1, vis_lam) if vis_lam is not None else None
    d_lo = _Dof(lam1, und[0]['lam_top']) if und else None
    why = (f'{len(und)} undetermined/edge cluster(s) above '
           f'{"the first visible one (" + format(vis_lam, ".9g") + ")" if vis_lam else "any visible one"}; '
           f'first at {und[0]["lam_top"]:.9g} (weight {und[0]["weight"]:.2e}, floor '
           f'{und[0]["c_floor"]}, state {und[0]["state"]})') if und else \
        'no visible cluster among the returned modes (raise k)'
    return dict(lam_next=None, D=None, D_upper=d_up, D_lower=d_lo,
                status=f'UNDETERMINED ({who}): {why}')


def label_visibility(ev, V, b, Pi, pair=True, resid=None, converged=True,
                     solver_status='converged', complete=False):
    """ Label-complete visibility at the query orbit (F-hc-23 rule; see `cluster_states`).
    Every mode of the lumped chain is fixed by Stab(b), so c_i = V[b,i]^2 is the full
    weight at the label (b is a singleton orbit), but it is only as good as the Ritz
    vector: modes are grouped into clusters the solver cannot separate and judged by the
    cluster weight against the cluster's own noise floor (residual / gap)^2.

    D1_PATTERN15 = ln(lam1/lam_next)/ln(1/lam1) for the top eigenvalue alone, lam_next =
    the first VISIBLE cluster below it.  It is a number only if (a) the solver CONVERGED
    (otherwise every D/lam_next field is None: never a D from a partial set), (b) the top
    cluster is certified visible and is one eigenvalue (pure ties within LINK_ABS), and
    (c) no undetermined/edge cluster lies between the top and the first visible one.
    Otherwise None, with `D_status` saying why and `D1_bracket` giving [D_lower, D_upper].
    `pair` (mixed case: the even/odd same-sign parity blocks are the two members,
    prop:mixedparity): D_top_pair_as_cluster = D with lam_next = the first visible cluster
    below the top PAIR, under the same rules (`D_pair_status`).  For the same-sign cases
    the second eigenvalue is NOT a partner of the first, so no pair fields. """
    k = len(ev)
    resid = np.zeros(k) if resid is None else np.asarray(resid, float)
    c = np.array([float(V[b, i]) ** 2 for i in range(k)])
    lam1 = float(ev[0])
    cls = cluster_states(ev, c, resid, mode_clusters(ev, resid), complete=complete)
    cof = {i: j for j, cl in enumerate(cls) for i in cl['members']}
    mode_state = [cls[cof[i]]['state'] for i in range(k)]
    out = dict(c_return=[float(x) for x in c], c_diag=[float(x / Pi[b]) for x in c],
               visible=[s == 'visible' for s in mode_state], vis_state=mode_state,
               c_floor=[cls[cof[i]]['c_floor'] for i in range(k)],     # of the mode's cluster
               cluster_of=[int(cof[i]) for i in range(k)], clusters=cls,
               visibility_rule=(
                   f'cluster weight C vs own floor (resid_F/gap)^2: visible iff C > '
                   f'{VIS_MARGIN:g}*floor; invisible iff C <= floor <= {INVIS_REL:g}*max C; '
                   f'last cluster = edge; else undetermined.  Clusters: Ritz values within '
                   f'max({LINK_ABS:g}, {LINK_RESID:g}*resid).  No absolute threshold.'))
    top = cls[0]
    ties_only = all(float(ev[i] - ev[i2]) <= LINK_ABS
                    for i, i2 in zip(top['members'][:-1], top['members'][1:]))
    if not converged:
        msg = (f'NULL: the eigensolver did not fully converge ({solver_status}); no D or '
               f'lam_next is computed from a partial set (F-hc-23)')
        out.update(lam_next_visible=None, D1_PATTERN15=None, D1_bracket=None, D_status=msg)
        if pair:
            out.update(lam_next_visible_below_top_pair=None, D_top_pair_as_cluster=None,
                       D_pair_status=msg,
                       top_pair_splitting=(float(ev[0] - ev[1]) if k > 1 else None),
                       top_pair_resolved=None)
        return out
    # --- the top eigenvalue alone
    if top['state'] != 'visible':
        r1 = dict(lam_next=None, D=None, D_upper=None, D_lower=None,
                  status=f'UNDETERMINED: the top cluster is not certified visible at the '
                         f'query label (state {top["state"]}, weight {top["weight"]:.3e}, '
                         f'floor {top["c_floor"]})')
    elif not ties_only:
        r1 = dict(lam_next=None, D=None, D_upper=None, D_lower=None,
                  status=f'UNDETERMINED: the top cluster has {len(top["members"])} members '
                         f'that the solver does not separate (spacing > {LINK_ABS:g} but '
                         f'<= {LINK_RESID:g}*resid); the single-mode D needs them resolved '
                         f'(same-sign blocks)')
    else:
        r1 = _D_below(lam1, cls, 1, 'top eigenvalue alone')
    out.update(lam_next_visible=r1['lam_next'], D1_PATTERN15=r1['D'],
               D1_bracket=([r1['D_lower'], r1['D_upper']]
                           if (r1['D_lower'] is not None or r1['D_upper'] is not None) else None),
               D_status=r1['status'])
    if pair:
        out['top_pair_splitting'] = float(ev[0] - ev[1]) if k > 1 else None
        if k < 3:
            r2 = dict(lam_next=None, D=None, D_upper=None, D_lower=None,
                      status='UNDETERMINED: fewer than 3 modes returned')
            out['top_pair_resolved'] = None
        else:
            j0, j1 = cof[0], cof[1]
            members = sorted(set(cls[j0]['members']) | set(cls[j1]['members']))
            out['top_pair_resolved'] = bool(j0 != j1)
            if members != [0, 1]:
                r2 = dict(lam_next=None, D=None, D_upper=None, D_lower=None,
                          status=f'UNDETERMINED: the top two modes are not an isolated pair '
                                 f'(their clusters hold modes {members})')
            elif cls[j0]['state'] != 'visible' or cls[j1]['state'] != 'visible':
                r2 = dict(lam_next=None, D=None, D_upper=None, D_lower=None,
                          status=f'UNDETERMINED: the pair is not certified visible '
                                 f'(states {cls[j0]["state"]}, {cls[j1]["state"]})')
            else:
                r2 = _D_below(lam1, cls, max(j0, j1) + 1, 'top pair as one cluster')
        out.update(lam_next_visible_below_top_pair=r2['lam_next'],
                   D_top_pair_as_cluster=r2['D'],
                   D_pair_bracket=([r2.get('D_lower'), r2.get('D_upper')]
                                   if (r2.get('D_lower') is not None or r2.get('D_upper') is not None)
                                   else None),
                   D_pair_status=r2['status'])
    return out


def top_pair_note(resolved):
    """ The caveat on the per-mode fields of the mixed top pair, or None when there is none
    (F-hc-49: it used to be written unconditionally, next to top_pair_resolved True, and told
    readers to discard per-mode fields that were valid to residual 2.5e-15). """
    if resolved is True:
        return None
    return (f'top_pair_resolved {resolved}: the two Ritz vectors may be an arbitrary rotation '
            f'inside the 2-d top eigenspace, so per-mode fields (c_return, c_diag, A_*, s_*, '
            f'kappa_C) are basis-dependent; use the cluster_* totals (projector-only).  The '
            f'individual eigenvalues are then known from the same-sign blocks (lumped_aut n=32: '
            f'even Aut-invariant top, odd Aut-invariant top; or this module with --case '
            f'same_odd / same_even).')


def run_spec(n, case, workdir=WORKDIR, json_path=None, threads=4, k=12, ncv=None,
             tol=None, method='auto', chain=None, maxiter=None):
    """ Top-k eigenvalues of S = Pi^1/2 M Pi^-1/2 with the unit mode deflated.

    method 'dense' (N <= DENSE_MAX): eigh, exact to rounding.  Otherwise Lanczos
    (ARPACK, which='LA').  `tol` default: 1e-13 below n = 32, 1e-7 at n = 32.  The 1e-7 was set
    on an ESTIMATE (not measured) that the mixed top pair, split by d ~ 7.6e-8 at n = 32, needs
    a Krylov polynomial of degree ~ sqrt((lam1-lam3)(lam1-lam_min))/d ~ 1e6 to separate, so that
    it would stay an unresolved 2-d invariant subspace (Ritz vectors with residual up to d/2) and a
    tolerance below that would not terminate.  OBSERVED at n = 32 mixed (tol 1e-7, ncv 28,
    seeded v0, record lumped_stab_n32_mixed.json): converged in 274 matvecs, the top pair WAS
    resolved (true residuals 2.5e-15, `top_pair_resolved` True), so the estimate is refuted for
    the top pair.  What stayed unseparated is the k = 4 pair (split 2.4e-11, residuals 7.7e-8 and
    4.8e-9): accepted as ONE cluster at tol 1e-7.  Whether a tighter tol would terminate was not
    tested.  The TRUE residual of every returned vector is recomputed and recorded, and
    `top_pair_resolved` says whether the two top Ritz values fall in different clusters (spacing >
    max(LINK_ABS, LINK_RESID * residual)); `top_pair_note` is written only when it is not True.
    `maxiter` caps ARPACK restarts (default unlimited below n = 32, 80 at n = 32).  On
    non-convergence the converged subset is still recorded (`top`, `residual`) and `status`
    says so, but EVERY D / lam_next field is None and `D_status` / `D_pair_status` say why
    (F-hc-23): a partial set can miss the true next mode, which makes D too large.  Visibility is
    judged per cluster against its own measured noise floor (see `label_visibility`); the
    diag-curve cross-check (`run_crosscheck`: residual test first, F-hc-46) must also pass before an
    n = 32 D is quoted. """
    from scipy.sparse.linalg import eigsh, LinearOperator, ArpackNoConvergence
    t0 = time.time()
    thr = set_threads(threads)
    ch = chain or Chain(n, case, workdir)
    t_load = time.time() - t0
    N, b = ch.N, ch.b
    Pi = ch.Pi
    s = np.sqrt(Pi)
    top = s / np.linalg.norm(s)
    e_buf, y_buf = np.empty(N), np.empty(N)
    calls = [0, time.time()]

    def Sx(x):
        _unscale(x, s, e_buf)
        ch.matvec(e_buf, y_buf)
        out = np.empty(N)
        _scale(y_buf, s, out)
        return out

    if method == 'auto':
        method = 'dense' if N <= DENSE_MAX else 'eigsh'
    if tol is None:
        tol = 1e-13 if n < 32 else 1e-7
    if maxiter is None and n >= 32:
        maxiter = 80
    asym = None
    status = 'converged'
    complete = False
    if method == 'dense':
        Md = ch.to_csr().toarray()
        Sd = (s[:, None] * Md) / s[None, :]
        asym = float(np.abs(Sd - Sd.T).max())
        ev, V = np.linalg.eigh((Sd + Sd.T) / 2 - np.outer(top, top))
        # the deflated unit mode (eigenvalue 0, vector `top`) is not a mode: drop the
        # eigenvector with the largest overlap with `top` among the zero eigenvalues
        zero = [i for i in range(len(ev)) if abs(ev[i]) < 1e-9]
        unit = [max(zero, key=lambda i: abs(V[:, i] @ top))] if zero and \
            max(abs(V[:, i] @ top) for i in zero) ** 2 > 0.5 else []
        o = [i for i in np.argsort(-ev) if i not in unit][:k]
        complete = len(o) == N - len(unit)                      # the whole spectrum was returned
        ev, V = ev[o], V[:, o]
        meth = 'dense eigh of (S - top top^T)'
        n_matvec = None
    else:
        def mv(x):
            calls[0] += 1
            if calls[0] % 20 == 0:
                el = time.time() - calls[1]
                _log(f'spec matvec {calls[0]}  {el / 20:.2f} s/matvec  rss {peak_rss_mb():.0f} MB')
                calls[1] = time.time()
            x = np.asarray(x).ravel()
            return Sx(x) - top * (top @ x)
        L = LinearOperator((N, N), matvec=mv, dtype=float)
        v0 = np.random.default_rng(11).standard_normal(N)
        ncv_ = ncv or min(N - 1, 2 * k + 4)
        try:
            ev, V = eigsh(L, k=k, which='LA', tol=tol, ncv=ncv_, v0=v0, maxiter=maxiter)
        except ArpackNoConvergence as ex:
            ev, V = ex.eigenvalues, ex.eigenvectors
            status = f'NOT fully converged: {len(ev)} of {k} Ritz pairs met tol={tol:g} ' \
                     f'in maxiter={maxiter}'
        o = np.argsort(-ev)
        ev, V = ev[o], V[:, o]
        meth = (f'eigsh (Lanczos, which=LA, tol={tol:g}, ncv={ncv_}, maxiter={maxiter}, '
                f'seeded v0) of (S - top top^T)')
        n_matvec = calls[0]
    t_eig = time.time() - t0 - t_load
    if len(ev) == 0:        # nothing converged: a record with the status, every D field None
        rec = dict(rows=N, method=meth, status=status, k=0, spectrum_complete=False,
                   n_matvec=n_matvec, tol=tol, top=[], residual=[], lam1=None,
                   D1_PATTERN15=None, lam_next_visible=None, D_top_pair_as_cluster=None,
                   D_status='NULL: no Ritz pair converged; no D or lam_next (F-hc-23)',
                   threads=thr, wall_s=time.time() - t0, peak_rss_MB=peak_rss_mb(),
                   wall_split_s=dict(load=t_load, eigensolve=t_eig))
        merge_write(json_path, n, case, ['spec'], rec)
        return rec
    # residual of the operator that was diagonalised: S with the unit mode deflated
    resid = [float(np.linalg.norm(Sx(V[:, i]) - top * (top @ V[:, i]) - ev[i] * V[:, i]))
             for i in range(len(ev))]
    lam1 = float(ev[0])
    mixed = case_info(case)['sector'] == 'mixed'
    vis = label_visibility(ev, V, b, Pi, pair=mixed, resid=resid,
                           converged=(status == 'converged'), solver_status=status,
                           complete=complete)
    single = cluster_amplitudes(V, ev, Pi, b, [0])
    rec = dict(rows=N, method=meth, status=status, k=len(ev), spectrum_complete=complete,
               n_matvec=n_matvec, tol=tol,
               top=[float(x) for x in ev], residual=resid, lam1=lam1,
               n_times_gap=float(n * (1 - lam1)), sym_asym_max_abs=asym,
               query_label=ch.lab, query_orbit=b,
               label_visibility='computed: the lumping group is Stab(query label), so every '
                                'mode of the lumped chain is fixed by it and the listed modes '
                                'are label-complete at b (b is a singleton orbit)',
               top_mode_amplitudes=single,
               label='eigenvalues of the Stab(v)-lumped chain (exact up to the recorded '
                     'residuals); lam1 is the top mode visible at the query label',
               **vis)
    if mixed and len(ev) > 1:
        rec['top_pair_amplitudes'] = cluster_amplitudes(V, ev, Pi, b, [0, 1])
        note = top_pair_note(vis.get('top_pair_resolved'))
        if note is not None:
            rec['top_pair_note'] = note
    rec.update(threads=thr, wall_s=time.time() - t0, peak_rss_MB=peak_rss_mb(),
               wall_split_s=dict(load=t_load, eigensolve=t_eig,
                                 post=time.time() - t0 - t_load - t_eig))
    merge_write(json_path, n, case, ['spec'], rec)
    return rec


# -------------------------------------------------------------------- stage curve
def reach_table(T, curves):
    out = {}
    for name, Ecurve in curves.items():
        out[name] = {f'{tg:g}': SV.depth_to_reach(T, Ecurve, tg) for tg in EPS_LIST}
    return out


def propagate(ch, stop_l1=STOP_L1, stop_rel=STOP_REL, tmax=TMAX, ckpt=None,
              ckpt_every=100, max_wall=None, log_every=25):
    """ Exact lumped deviation propagation of the row of b in the density gauge.
    Returns dict(T, L1, rel, diag, finished, step_wall).  Resumes from `ckpt`
    (an .npz holding e and the curve so far) if it exists; writes it every
    `ckpt_every` steps and on a wall-budget stop (returns finished=False). """
    N, b, Pi = ch.N, ch.b, ch.Pi
    nb = ch.nblocks
    pl1, prel, part = np.zeros(nb), np.zeros(nb), np.zeros(nb)
    L1, REL, DG = [], [], []
    t = 0
    if ckpt and os.path.exists(ckpt):
        z = np.load(ckpt)
        e = z['e'].copy()
        L1, REL, DG = z['L1'].tolist(), z['rel'].tolist(), z['diag'].tolist()
        t = len(L1)
        _log(f'curve: resumed from {ckpt} at T = {t}')
    else:
        e = -np.ones(N)
        e[b] += 1.0 / Pi[b]
    nxt = np.empty(N)
    t_start = time.time()
    step_times = []
    finished = False
    while t < tmax:
        ts = time.time()
        _matvec(ch.indptr, ch.indices, ch.data, ch.diag, ch.D, e, nxt)
        e, nxt = nxt, e
        _block_dot(e, Pi, part)
        proj = float(part.sum())
        _project_and_read(e, Pi, proj, pl1, prel)
        t += 1
        L1.append(float(pl1.sum()))
        REL.append(float(prel.max()))
        DG.append(float(abs(e[b])))
        step_times.append(time.time() - ts)
        if t % log_every == 0:
            _log(f'curve T={t} L1={L1[-1]:.3e} rel={REL[-1]:.3e} diag={DG[-1]:.3e} '
                 f'{np.mean(step_times[-log_every:]):.2f} s/step')
        if L1[-1] < stop_l1 and REL[-1] < stop_rel:
            finished = True
            break
        if ckpt and (t % ckpt_every == 0):
            np.savez(ckpt + '.tmp.npz', e=e, L1=L1, rel=REL, diag=DG)
            os.replace(ckpt + '.tmp.npz', ckpt)
        if max_wall is not None and time.time() - t_start > max_wall:
            if ckpt:
                np.savez(ckpt + '.tmp.npz', e=e, L1=L1, rel=REL, diag=DG)
                os.replace(ckpt + '.tmp.npz', ckpt)
            break
    if finished and ckpt and os.path.exists(ckpt):
        os.remove(ckpt)
    return dict(T=np.arange(1, t + 1, dtype=float), L1=np.array(L1), rel=np.array(REL),
                diag=np.array(DG), finished=finished,
                step_wall=float(np.mean(step_times)) if step_times else None)


_LATE_RATIO_NOTE = {
    'mixed': ('DIAGNOSTIC, NOT A RATE ESTIMATE for the L1 readout on mixed rows (F-hc-49): the mixed '
              'L1 tail is lam1^T (a + b T) (tunnelling between the even/odd members of the top pair), '
              'so its local ratio sits about 1/(T - T0) above lam1 until T >> 1/split (split 7.6e-8 '
              'at n = 32, so 1/split ~ 1e7); at n = 32 L1_last50 = 0.96770 against lam1 = 0.96692 '
              'with spread 3e-5.  A window flat to its own spread is not a rate.  The rate is lam1 '
              'from the spec stage; rel_last50 is a diagnostic of the same kind.'),
    'same': ('diagnostic only: mean one-step ratio over the last 50 gates; a flat window is not a '
             'rate.  The rate is lam1 from the spec stage.'),
}


def local_rate(x, T, k=50):
    """ per-step ratio x[T]/x[T-1] averaged over the last k steps and its spread. """
    r = x[1:] / x[:-1]
    r = r[-k:]
    return float(r.mean()), float(r.max() - r.min())


def run_curve(n, case, workdir=WORKDIR, json_path=None, threads=4, chain=None,
              stop_l1=STOP_L1, stop_rel=STOP_REL, tmax=TMAX, max_wall=None):
    t0 = time.time()
    thr = set_threads(threads)
    ch = chain or Chain(n, case, workdir)
    t_load = time.time() - t0
    ckpt = os.path.join(paths(n, case, workdir), 'curve_ckpt.npz') if n >= 32 else None
    res = propagate(ch, stop_l1, stop_rel, tmax, ckpt=ckpt, max_wall=max_wall)
    if not res['finished'] and (res['T'].size == 0 or res['T'][-1] < tmax):
        _log('curve: wall budget reached, checkpoint written; rerun the stage to resume (exit 3)')
        return dict(finished=False, T_done=int(res['T'][-1]), checkpoint=ckpt)
    T, L1, REL, DG = res['T'], res['L1'], res['rel'], res['diag']
    reach = reach_table(T, dict(L1=L1, rel=REL, diag=DG))
    r1, spread1 = local_rate(L1, T)
    rr, spreadr = local_rate(REL, T)
    c = case_info(case)
    rec = dict(row=f'{c["desc"]}',
               n_orbits=ch.N, T_final=int(T[-1]), stop_l1=stop_l1, stop_rel=stop_rel,
               reached_stop=bool(L1[-1] < stop_l1 and REL[-1] < stop_rel),
               eps_final=dict(L1=float(L1[-1]), rel=float(REL[-1]), diag=float(DG[-1])),
               eps_unit='L1 = sum_a|w_T(a)-pi(a)| = 2*TVD; rel = max_a |w_T-pi|/pi; '
                        'diag = |w_T(b)-pi(b)|/pi(b)',
               T_reach=reach,
               T_reach_note='first depth with E <= eps, interpolated in log E '
                            '(shared.solvers.depth_to_reach); T in gates',
               late_per_step_ratio=dict(
                   L1_last50=r1, L1_spread=spread1, rel_last50=rr, rel_spread=spreadr,
                   L1_is_rate=(False if c['sector'] == 'mixed' else None),
                   note=_LATE_RATIO_NOTE[c['sector']]),
               rel_over_L1_final=float(REL[-1] / L1[-1]),
               mean_step_wall_s=res['step_wall'],
               curve=dict(T=T.tolist(), L1=L1.tolist(), rel=REL.tolist(), diag=DG.tolist()),
               threads=thr, wall_s=time.time() - t0, peak_rss_MB=peak_rss_mb(),
               wall_split_s=dict(load=t_load, propagate=time.time() - t0 - t_load))
    merge_write(json_path, n, case, ['curve'], rec)
    return rec


# ------------------------------------------------------------- stage crosscheck
def pencil_fit(y, window, rmax=PENCIL_RMAX):
    """ Matrix-pencil (Prony) fit of the last `window` points of y_T = sum_i a_i rho_i^T.
    `y` is the diag curve |e_b(T)| = sum_i c_i lam_i^T / Pi_b, a sum with POSITIVE
    coefficients whose nodes are the eigenvalues visible at b (the spectral moments of
    e_b).  The fit uses r = the number of Hankel singular values above
    max(PENCIL_SV_FLOOR, 100 * noise plateau) (the noise plateau = median singular
    value), capped at `rmax`; its nodes are the Gauss-quadrature (Ritz) nodes of that
    positive measure, so by Cauchy interlacing the j-th largest node is <= the j-th
    largest visible eigenvalue (up to noise and the negligible negative-eigenvalue
    terms in the tail).  Returns None if the tail is unusable.  The data are rescaled by
    rho0^-k so the Hankel matrix is O(1). """
    from scipy.linalg import hankel
    y = np.abs(np.asarray(y, float))[-window:]
    if len(y) < 16 or not np.all(y > 0) or not np.all(np.isfinite(y)):
        return None
    rho0 = (y[-1] / y[0]) ** (1.0 / (len(y) - 1))
    z = y / rho0 ** np.arange(len(y))
    L = len(z) // 2
    H = hankel(z[:len(z) - L], z[len(z) - L - 1:])
    _, sv, Vt = np.linalg.svd(H, full_matrices=False)
    srel = sv / sv[0]
    noise = float(np.median(srel))
    r = int(np.sum(srel > max(PENCIL_SV_FLOOR, 100 * noise)))
    r = min(max(r, 1), rmax)
    Vr = Vt[:r].T
    roots = np.linalg.eigvals(np.linalg.pinv(Vr[:-1]) @ Vr[1:]) * rho0
    n_cplx = int(np.sum(np.abs(roots.imag) > 1e-6 * np.abs(roots)))
    roots = np.sort(roots.real)[::-1]
    return dict(window=int(len(y)), rank=int(r), roots=[float(x) for x in roots],
                n_complex_dropped_imag=n_cplx, sv_rel=[float(x) for x in srel[:rmax + 2]],
                noise_plateau=noise)


def residual_test(spec, diag, T=None, tol=RESID_TOL, rel_floor=RESID_REL_FLOOR,
                  window=RESID_WINDOW, min_points=RESID_MIN_POINTS):
    """ Rank-free completeness test of the listed spectrum against the exact diag curve (F-hc-46).

    The diag curve is diag(T) = sum_i c_diag,i lam_i^T over ALL modes visible at b, so
        R(T) = diag(T) - sum_{listed i} c_diag,i lam_i^T
    is the sum over the UNLISTED modes (plus the round-off of the listed ones).  The listed
    modes are the top-k of the spectrum, so every unlisted mode lies at or below the lowest
    listed level lam_min, and R(T) (positive weights) decays no slower than lam_min^T.  A mode
    the eigensolver missed BETWEEN listed levels decays slower than that: it makes R's tail rate
    exceed lam_min.  The test counts nothing, so an even/odd pair that the matrix pencil sees as
    one node (the F-hc-46 blind spot: delete the k=1 pair and the pencil still agrees) cannot hide
    a missing member: the missing member's c_diag lam^T stays in R.

    Procedure (all numbers recorded).  R/diag is evaluated on every gate; the window is the last
    `window` gates up to the LAST gate with |R|/diag > `rel_floor` (below that, R is within two
    decades of the float floor and is not used); the tail rate is exp of the
    least-squares slope of log|R| over the window's gates that are above the floor.  FAILED iff
    rate > lam_min + `tol`.  INCONCLUSIVE if the spec has no c_diag, the curve is unusable, or
    fewer than `min_points` gates are above the floor.  If no gate is above the floor the
    listed modes reproduce the curve to `rel_floor` everywhere: passed (the only case in which
    a complete small spectrum, n = 4, lands).

    What a pass means (and does not): an unlisted mode with eigenvalue above lam_min + tol
    carries at most `rel_resid_at_window_start` of diag(T_start) and `rel_resid_at_window_end`
    (~ rel_floor) of diag(T_end), because R contains it with positive weight.  Weight below
    that is invisible here (a mode there changes D only through a weight that small).  Per-mode
    c_diag inside an UNRESOLVED cluster are basis dependent, but the sum over the cluster is
    not, and the members differ by less than the eigenvalue error, so R does not care.
    `T` defaults to 1, 2, ...  (the curve stores e_T after T gates, T = 1 first). """
    ev = np.asarray(spec.get('top') or [], float)
    c = spec.get('c_diag')
    out = dict(rule=(f'R(T) = diag(T) - sum_listed c_diag lam^T; fit the last {window} gates up to the '
                     f'last gate with |R|/diag > {rel_floor:g}; FAILED iff fitted rate > lowest listed '
                     f'level + {tol:g}'),
               tol=tol, rel_floor=rel_floor, window_max=window, min_points=min_points)
    if len(ev) == 0 or c is None or len(c) != len(ev):
        out.update(status='INCONCLUSIVE: the spec record has no per-mode c_diag', passed=False)
        return out
    c = np.asarray(c, float)
    y = np.asarray(diag, float)
    Tg = np.arange(1, len(y) + 1) if T is None else np.rint(np.asarray(T, float)).astype(np.int64)
    if len(Tg) != len(y) or (T is not None and not np.allclose(T, Tg)):
        out.update(status='INCONCLUSIVE: curve depths are not integer gate counts', passed=False)
        return out
    lam_min = float(ev.min())
    out['lam_min_listed'] = lam_min
    model = np.zeros(len(y))
    for ci, li in zip(c, ev):
        model += ci * np.power(float(li), Tg)
    ok = np.isfinite(y) & (y > 0)
    R = y - model
    rel = np.full(len(y), np.inf)
    rel[ok] = np.abs(R[ok]) / y[ok]
    above = np.where(ok & (rel > rel_floor))[0]
    out['n_gates'] = int(len(y))
    out['n_above_floor'] = int(len(above))
    out['rel_resid_max'] = float(rel[ok].max()) if ok.any() else None
    if len(above) == 0:
        out.update(status=f'passed: the listed modes reproduce the curve to {rel_floor:g} (relative) at '
                          f'every gate', passed=True, rate=None, fired=False)
        return out
    e = int(above[-1])
    s0 = max(0, e - window + 1)
    sel = np.arange(s0, e + 1)
    sel = sel[ok[sel] & (rel[sel] > rel_floor)]
    out.update(T_start=int(Tg[sel[0]]), T_end=int(Tg[e]), n_points=int(len(sel)),
               rel_resid_at_window_start=float(rel[sel[0]]), rel_resid_at_window_end=float(rel[e]),
               resid_sign_changes=int(np.sum(np.diff(np.sign(R[sel])) != 0)))
    if len(sel) < min_points:
        out.update(status=f'INCONCLUSIVE: only {len(sel)} gates above the {rel_floor:g} floor in the '
                          f'final window (need {min_points})', passed=False, rate=None, fired=None)
        return out
    slope = float(np.polyfit(Tg[sel].astype(float), np.log(np.abs(R[sel])), 1)[0])
    rate = float(np.exp(slope))
    fired = bool(rate > lam_min + tol)
    out.update(rate=rate, rate_minus_lam_min=rate - lam_min, fired=fired, passed=not fired)
    if fired:
        out['status'] = (f'FAILED: the listed modes leave a residual decaying at {rate:.6g} > lowest '
                         f'listed level {lam_min:.6g} + {tol:g} (gates {out["T_start"]}..{out["T_end"]}, '
                         f'residual/diag {out["rel_resid_at_window_start"]:.2e} -> '
                         f'{out["rel_resid_at_window_end"]:.2e}): A MODE WAS MISSED (or a listed c_diag/'
                         f'lam is wrong); rate ~ the missed eigenvalue')
    else:
        out['status'] = (f'passed: residual tail rate {rate:.6g} <= lowest listed level {lam_min:.6g} + '
                         f'{tol:g} (gates {out["T_start"]}..{out["T_end"]}, residual/diag '
                         f'{out["rel_resid_at_window_start"]:.2e} -> {out["rel_resid_at_window_end"]:.2e})')
    return out


def merge_close(lam, merge):
    """ Merge consecutive (descending) eigenvalues whose spacing is < `merge` into one atom,
    chain-wise, keeping the TOP member (the lenient value for an upper-bound comparison).
    Returns (tops, sizes).  Used before the pencil's rank matching: the pencil cannot resolve
    members closer than its comparison tolerance, so counting them twice shifts every later rank
    by a rung and blinds the rank test (F-hc-46). """
    tops, sizes, last = [], [], None
    for x in lam:
        x = float(x)
        if tops and last - x < merge:
            sizes[-1] += 1
        else:
            tops.append(x)
            sizes.append(1)
        last = x
    return np.array(tops), sizes


def crosscheck_spec_curve(spec, diag, windows=None, tol=PENCIL_TOL, T=None, merge=None,
                          resid_tol=RESID_TOL):
    """ Cross-check of the spec's list of eigenvalues against the exact diag curve (no matvec).
    Two parts; BOTH must pass for status 'consistent' (= `quotable_D` True, together with the
    spec's own D_status).

    1. PRIMARY, rank-free (F-hc-46): `residual_test` -- the diag curve minus the listed modes'
       contribution must decay no slower than the lowest listed level.  It sees a missed pair or a
       missed single pair member anywhere between the listed levels.  This is the licence for an
       n = 32 D; the pencil below is not.
    2. SECONDARY, matrix pencil on the diag tail (3 windows, W = ceil(k/ln(1/lam1)) gates):
         lam1 check      |rho_1 - lam_1| <= tol;
         missed mode     rho_j > lam'_j + tol for some j >= 2, where lam' is the spec list with
                         members closer than `merge` (default `tol`) merged into one atom.
       WITHOUT the merge the check is blind in the mixed case: an even/odd pair is one pencil
       node but two spec entries, so pencil node j is compared with the spec eigenvalue one rung
       higher and "node above its rank" cannot fire below the top pair (F-hc-46: deleting the k=1
       pair still reported 'consistent').  The pencil check is one-sided and heuristic (rank-
       truncated nodes are not Gauss nodes of the measure): a failure is a flag, a pass proves
       nothing about completeness, and it cannot see a missing single member of a pair (the
       residual test does).
    `T` (depths of `diag`) defaults to 1, 2, ... (what `propagate` writes). """
    ev = np.array(spec['top'], float)
    state = spec.get('vis_state') or ['visible'] * len(ev)
    merge = tol if merge is None else merge
    if windows is None:
        windows = [int(np.ceil(k / np.log(1 / ev[0]))) for k in PENCIL_EFOLDS]
    lam = np.array([ev[i] for i in range(len(ev)) if state[i] != 'invisible'])
    lam_m, sizes = merge_close(lam, merge)
    res = residual_test(spec, diag, T=T, tol=resid_tol)
    out = dict(residual_test=res,
               spec_lam=[float(x) for x in lam[:PENCIL_RMAX]],
               spec_lam_merged=[float(x) for x in lam_m[:PENCIL_RMAX]],
               spec_lam_merged_sizes=[int(x) for x in sizes[:PENCIL_RMAX]],
               merge_rule=f'consecutive spec eigenvalues closer than {merge:g} are one atom '
                          f'(top member kept) before pencil rank matching',
               tolerance=tol, windows=[],
               window_rule=f'W = ceil(k/ln(1/lam1)) gates, k = {PENCIL_EFOLDS} e-folds of the top mode')
    flags = []
    if res['status'].startswith('FAILED'):
        flags.append('residual test ' + res['status'])
    for w in windows:
        if w > len(diag):
            continue
        f = pencil_fit(diag, w)
        if f is None:
            out['windows'].append(dict(window=int(w), status='tail unusable (non-positive/non-finite)'))
            continue
        rho = f['roots']
        d1 = rho[0] - lam[0] if len(lam) else None
        exc = [float(rho[j] - lam_m[j]) if j < len(lam_m) else None for j in range(len(rho))]
        f['rho1_minus_lam1'] = d1
        f['excess_rho_j_minus_lam_j'] = exc          # against the MERGED list lam'
        bad_l1 = d1 is None or abs(d1) > tol
        bad_missed = [j + 1 for j in range(1, len(rho)) if exc[j] is None or exc[j] > tol]
        f['lam1_ok'] = not bad_l1
        f['missed_mode_at_rank'] = bad_missed
        out['windows'].append(f)
        if bad_l1:
            flags.append(f'window {w}: pencil rho_1 - spec lam_1 = {d1:+.2e} (> {tol:g})')
        if bad_missed:
            flags.append(f'window {w}: pencil node(s) {bad_missed} lie above the (merged) spec '
                         f'eigenvalue of that rank by > {tol:g}: A MODE WAS MISSED')
    used = [w for w in out['windows'] if 'roots' in w]
    out['n_windows_used'] = len(used)
    out['pencil_lam1'] = used[0]['roots'][0] if used else None
    out['pencil_lam_next'] = used[0]['roots'][1] if used and len(used[0]['roots']) > 1 else None
    out['flags'] = flags
    if flags:
        out['status'] = 'FAILED: ' + '; '.join(flags)
    elif not res.get('passed'):
        out['status'] = 'INCONCLUSIVE: residual test ' + res['status']
    elif not used:
        out['status'] = 'INCONCLUSIVE: no usable pencil tail window (residual test ' + res['status'] + ')'
    elif max(w['rank'] for w in used) < 2:
        out['status'] = 'INCONCLUSIVE: fewer than 2 pencil nodes resolved; lam_1 agrees'
    else:
        out['status'] = ('consistent: residual test ' + res['status'] + f'; pencil lam_1 within {tol:g} '
                         f'of the spec and no pencil node above the merged spec eigenvalue of its rank '
                         f'(windows {[w["window"] for w in used]}, ranks {[w["rank"] for w in used]})')
    out['quotable_D'] = bool(out['status'].startswith('consistent'))
    out['note'] = ('primary = residual test (rank-free; a failure proves a missed mode or a wrong '
                   'listed lam/c_diag, a pass bounds what an unlisted mode above the lowest listed '
                   'level can weigh by residual_test.rel_resid_at_window_start at gate T_start).  '
                   'secondary = pencil (heuristic, one-sided).  The spec D fields are quotable only if '
                   'the spec D_status is "determined" AND this status is "consistent".')
    return out


def run_crosscheck(n, case, json_path=None, spec=None, curve=None):
    """ Stage `crosscheck`: spec record x diag curve (read from the JSON record when not
    passed in), no matvec.  Writes json['crosscheck']. """
    t0 = time.time()
    if spec is None or curve is None:
        jp = json_path or default_json(n, case)
        with open(jp) as f:
            rec = json.load(f)
        spec, curve = rec['spec'], rec['curve']['curve']
    if not spec.get('top'):
        out = dict(status='INCONCLUSIVE: the spec stage returned no eigenvalues',
                   quotable_D=False)
    else:
        out = crosscheck_spec_curve(spec, curve['diag'], T=curve.get('T'))
    out.update(spec_status=spec.get('status'), spec_D_status=spec.get('D_status'),
               computed_on=socket.gethostname(), wall_s=time.time() - t0,
               peak_rss_MB=peak_rss_mb())
    merge_write(json_path, n, case, ['crosscheck'], out, refresh_provenance=False)
    return out


# ------------------------------------------------------------------------- gates
GATE_TOL = 1e-12
GATE_TOL_RATIONAL = 1e-13
GATE_DENSE_DEPTHS = {8: 336, 16: 150}      # live dense 2^n comparison depth per n
DENSE_JSON = {('mixed', n): os.path.join(RESULTS, 'exact_dense', f'hypercube_probe_mixed_n{n}.json')
              for n in (4, 8, 16)}


def dense_curve(n, case, tmax, stop_l1=STOP_L1, stop_rel=STOP_REL):
    """ The query row by dense 2^n propagation through the shared layer applier
    (`shared.solvers.layer_matvec`), independent of every lumped object here.
    (n <= 16 only: allocates 2^n.)  Returns L1, rel, diag. """
    c = case_info(case)
    if c['sector'] == 'mixed':
        pi = K.stationary(n, Q, 'mixed')
    else:
        pi = K.stationary(n, Q, 'same', c['parity'])
    b = int(c['label'](n))
    matvec, _ = SV.layer_matvec(E.layers(n), 'layer', n, Q, c['sector'])
    w = -pi.copy()
    w[b] += 1.0
    live = pi > 0
    L1, REL, DG = [], [], []
    for _ in range(tmax):
        w = matvec(w)
        w -= w.sum() * pi
        aw = np.abs(w)
        L1.append(float(aw.sum()))
        REL.append(float((aw[live] / pi[live]).max()))
        DG.append(float(aw[b] / pi[b]))
        if L1[-1] < stop_l1 and REL[-1] < stop_rel:
            break
    return np.array(L1), np.array(REL), np.array(DG)


def rational_curve(ch, tmax=4):
    """ Query-row L1, rel, diag for T = 1..tmax in EXACT Fraction arithmetic on the
    lumped chain: numerators are the stored integers, Pi_O = |O| pi(rep) is exact
    (3^(n-w) or the same-sector weight, both rational).  Independent of every float
    routine in this module.  Small n only. """
    n, c = ch.n, case_info(ch.case)
    N = ch.N
    den_pi = []
    wt = np.bitwise_count(ch.reps.astype(np.uint64)).astype(int)
    for o in range(N):
        mult = Fraction(ch.ng // int(ch.stab[o]))
        if c['sector'] == 'mixed':
            den_pi.append(mult * Fraction(3 ** (n - int(wt[o]))))
        else:
            # tr_a ~ (3/2)^(n-w) (1/2)^w (up to the class-wide constant): 3^(n-w)
            den_pi.append(mult * Fraction(3 ** (n - int(wt[o]))))
    tot = sum(den_pi)
    Pi = [p / tot for p in den_pi]
    rows = []
    for i in range(N):
        lo, hi = int(ch.indptr[i]), int(ch.indptr[i + 1])
        rows.append([(int(ch.indices[p]), int(ch.data[p])) for p in range(lo, hi)])
    D = int(ch.D)
    diag = [int(x) for x in ch.diag]
    b = ch.b
    e = [Fraction(-1)] * N
    e[b] += 1 / Pi[b]
    L1, REL, DG = [], [], []
    for _ in range(tmax):
        ne = [Fraction(diag[i]) * e[i] + sum(Fraction(nm) * e[j] for j, nm in rows[i])
              for i in range(N)]
        ne = [x / D for x in ne]
        pr = sum(Pi[i] * ne[i] for i in range(N))
        e = [x - pr for x in ne]
        L1.append(float(sum(Pi[i] * abs(e[i]) for i in range(N))))
        REL.append(float(max(abs(x) for x in e)))
        DG.append(float(abs(e[b])))
    return np.array(L1), np.array(REL), np.array(DG)


def max_rel_diff(a, b, floor=1e-30):
    return LA.max_rel_diff(a, b, floor)


def shared_orbits_chain_gate(n, case, ch):
    """ Compare this module's chain with the generic route
    `shared.orbits.build_lumped_chain` (an INDEPENDENT canonicaliser that allocates
    2^n): same representatives, orbit sizes, Haar masses and transfer matrix.
    n <= 16. """
    c = case_info(case)
    G = stab_group(n)
    gens = [g for g in G]
    canon, reps_all, counts_all, orbit_of = OB.canonical_labels(n, gens)
    b = int(c['label'](n))
    chain = OB.build_lumped_chain(n, E.edges(n), G, Q, c['sector'], b)
    keep = np.ones(len(reps_all), bool)
    if c['sector'] == 'mixed':
        keep[reps_all == (1 << n) - 1] = False
    else:
        keep &= (np.bitwise_count(reps_all.astype(np.uint64)) & 1) == c['parity']
    sel = np.flatnonzero(keep)
    ok_reps = bool(np.array_equal(reps_all[sel].astype(np.int64), ch.reps.astype(np.int64)))
    ok_sizes = bool(np.array_equal(counts_all[sel], ch.ng // ch.stab))
    Mref = chain.M.toarray()[np.ix_(sel, sel)]
    dM = float(np.abs(Mref - ch.to_csr().toarray()).max())
    pm = chain.pi_mass[sel]
    dPi = float(np.abs(pm / pm.sum() - ch.Pi).max()) if c['sector'] == 'mixed' else \
        float(np.abs(pm - ch.Pi).max())
    return dict(reference='shared.orbits.canonical_labels + build_lumped_chain (2^n-table '
                          'canonicaliser, independent of the byte-table one)',
                same_representatives=ok_reps, same_orbit_sizes=ok_sizes,
                max_abs_diff_transfer=dM, max_abs_diff_Pi=dPi,
                passed=bool(ok_reps and ok_sizes and dM < 1e-14 and dPi < 1e-14))


def run_gates(n, case, workdir=WORKDIR, json_path=None, threads=4, chain=None):
    """ Reduced-route-vs-generic overlap (CONVENTIONS section 11) at n = 8, 16:
    live dense 2^n propagation; the recorded exact-dense JSON (mixed); the generic
    shared.orbits lumped route; exact Fractions (T <= 4, n = 8 only; 16 is too slow in
    Fractions); the recorded spectrum (mixed). Written by this function, never by hand. """
    t0 = time.time()
    set_threads(threads)
    if n not in (8, 16):
        raise ValueError('gates are defined for n in (8, 16)')
    ch = chain or Chain(n, case, workdir)
    c = case_info(case)
    res = propagate(ch, tmax=TMAX)
    cur = dict(L1=res['L1'], rel=res['rel'], diag=res['diag'])
    out = dict(recorded_by='written by lumped_stab.run_gates on every run '
                           '(families/graphs/hypercube/lumped_stab.py); no hand edits',
               date=datetime.date.today().isoformat(), depth_unit=DEPTH_UNIT)
    ok = True
    td = GATE_DENSE_DEPTHS[n]
    dl1, drel, ddg = dense_curve(n, case, td)
    k = len(dl1)
    dd = {nm: max_rel_diff(cur[nm][:k], ref)
          for nm, ref in (('L1', dl1), ('rel', drel), ('diag', ddg))}
    p = max(dd.values()) <= GATE_TOL
    ok &= p
    out['vs_shared_dense_route'] = dict(
        reference='dense 2^n propagation of the query row through '
                  'shared.solvers.layer_matvec (lumped_stab.dense_curve)',
        depths=f'T=1..{k}', max_rel_diff=dd, floor='compared wherever both E > 1e-30',
        tolerance=GATE_TOL, passed=bool(p))
    djp = DENSE_JSON.get((c['sector'], n)) if case == 'mixed' else None
    if djp and os.path.exists(djp):
        with open(djp) as f:
            dj = json.load(f)
        kk = min(len(dj['curve']['T']), len(res['T']))
        dj_d = {nm: max_rel_diff(cur[nm][:kk], dj['curve'][nm][:kk]) for nm in cur}
        reach = reach_table(res['T'], cur)
        dj_r = {}
        for eps in ('0.1', '0.01', '0.001'):  # all three are inside both curves
            dj_r[f'L1_{eps}'] = abs(reach['L1'][eps] - dj['T_reach_L1'][eps]) / dj['T_reach_L1'][eps]
            dj_r[f'rel_{eps}'] = abs(reach['rel'][eps] - dj['T_reach_rel'][eps]) / dj['T_reach_rel'][eps]
        p = bool(max(dj_d.values()) <= GATE_TOL and max(dj_r.values()) <= GATE_TOL)
        ok &= p
        out['vs_exact_dense_json'] = dict(
            reference=os.path.relpath(djp, _ROOT) + ' (exact dense 2^n deviation-gauge '
                      'propagation, cluster/laptop exact_dense.py)',
            depths=f'T=1..{kk} (common range; reference has {len(dj["curve"]["T"])}, '
                   f'this run {len(res["T"])}: the stops differ)', max_rel_diff=dj_d,
            T_reach_rel_diff_max=max(dj_r.values()), floor='compared wherever both E > 1e-30',
            tolerance=GATE_TOL, passed=p)
    else:
        out['vs_exact_dense_json'] = dict(status='not applicable or reference file absent')
    if n == 8:
        rl1, rrel, rdg = rational_curve(ch, 4)
        rr = {nm: max_rel_diff(cur[nm][:4], ref)
              for nm, ref in (('L1', rl1), ('rel', rrel), ('diag', rdg))}
        p = max(rr.values()) <= GATE_TOL_RATIONAL
        ok &= p
        out['vs_exact_rational'] = dict(
            reference='python Fractions on the integer-numerator lumped chain, Pi exact '
                      '(lumped_stab.rational_curve)', depths='T=1..4', max_rel_diff=rr,
            tolerance=GATE_TOL_RATIONAL, passed=bool(p))
    g = shared_orbits_chain_gate(n, case, ch)
    ok &= g['passed']
    out['vs_shared_orbits_chain'] = g
    if case == 'mixed':
        with open(os.path.join(RESULTS, 'spectrum.json')) as f:
            sj = json.load(f)
        ref = sj['lumped'][f'n{n}']['single_zero_mixed']['blocks']['mixed']['spectrum']['top']
        refv = [float(x['value']) for x in ref for _ in range(int(x.get('mult', 1)))]
        sp_rec = run_spec(n, case, workdir, None, threads, chain=ch, method='dense')
        got = sp_rec['top']
        kk2 = min(len(refv), len(got), 6)
        dl = max(abs(a - b2) for a, b2 in zip(got[:kk2], refv[:kk2]))
        p = dl <= 1e-11
        ok &= p
        out['vs_recorded_spectrum'] = dict(
            reference='results/spectrum.json lumped.n%d.single_zero_mixed (dense eigh, shared '
                      'orbit chain, spectrum.py)' % n,
            top_compared=kk2, max_abs_diff=dl, tolerance=1e-11, passed=bool(p))
    out['status'] = ('[V] verified numerically: reduced (Stab-lumped) route vs the generic '
                     'dense 2^n route and the generic lumped route on a non-empty overlap '
                     f'(n = {n}; CONVENTIONS section 11)' if ok else
                     '[FAILED] see the per-comparison `passed` flags')
    out['passed'] = bool(ok)
    out['wall_s'] = time.time() - t0
    merge_write(json_path, n, case, ['gates'], out)
    return out


# ------------------------------------------------------------------------ summary
def run_summary(n, case, json_path=None):
    jp = json_path or default_json(n, case)
    with open(jp) as f:
        rec = json.load(f)
    walls = {}
    for st in ('enum', 'chain', 'check', 'spec', 'curve'):
        r = rec.get(st)
        if r:
            walls[st] = dict(wall_s=r['wall_s'], peak_rss_MB=r['peak_rss_MB'])
    walls['total_wall_s'] = float(sum(v['wall_s'] for v in walls.values()))
    walls['max_peak_rss_MB'] = float(max(v['peak_rss_MB'] for v in walls.values()
                                         if isinstance(v, dict) and 'peak_rss_MB' in v))
    merge_write(jp, n, case, ['walls'], walls)
    return walls


# ----------------------------------------------------------------------------- main
def run_all(n, case, workdir=WORKDIR, json_path=None, threads=4, gates=True):
    out = {}
    out['enum'] = run_enum(n, case, workdir, json_path, threads)
    out['chain'] = run_chain(n, case, workdir, json_path, threads)
    ch = Chain(n, case, workdir)
    out['check'] = run_check(n, case, workdir, json_path, threads, chain=ch)
    out['spec'] = run_spec(n, case, workdir, json_path, threads, chain=ch)
    out['curve'] = run_curve(n, case, workdir, json_path, threads, chain=ch)
    out['crosscheck'] = run_crosscheck(n, case, json_path, out['spec'], out['curve']['curve'])
    if gates and n in (8, 16):
        out['gates'] = run_gates(n, case, workdir, json_path, threads, chain=ch)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--n', type=int, required=True)
    ap.add_argument('--case', default='mixed', choices=sorted(CASES))
    ap.add_argument('--stage', required=True,
                    choices=('enum', 'chain', 'check', 'spec', 'curve', 'crosscheck', 'gates',
                             'summary', 'all'))
    ap.add_argument('--workdir', default=WORKDIR)
    ap.add_argument('--no-json', action='store_true')
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--chunk-rows', type=int, default=None)
    ap.add_argument('--k', type=int, default=12)
    ap.add_argument('--ncv', type=int, default=None)
    ap.add_argument('--tol', type=float, default=None)
    ap.add_argument('--maxiter', type=int, default=None)
    ap.add_argument('--method', default='auto', choices=('auto', 'dense', 'eigsh'))
    ap.add_argument('--stop-l1', type=float, default=STOP_L1)
    ap.add_argument('--stop-rel', type=float, default=STOP_REL)
    ap.add_argument('--max-wall', type=float, default=None,
                    help='curve: checkpoint and exit 3 after this many seconds')
    a = ap.parse_args()
    jp = None if a.no_json else default_json(a.n, a.case)
    n, case, wd, th = a.n, a.case, a.workdir, a.threads
    if a.stage == 'enum':
        rec = run_enum(n, case, wd, jp, th)
    elif a.stage == 'chain':
        rec = run_chain(n, case, wd, jp, th, chunk_rows=a.chunk_rows)
    elif a.stage == 'check':
        rec = run_check(n, case, wd, jp, th)
    elif a.stage == 'spec':
        rec = run_spec(n, case, wd, jp, th, k=a.k, ncv=a.ncv, tol=a.tol, method=a.method,
                       maxiter=a.maxiter)
        if rec['status'] != 'converged':        # job runners see a non-zero exit (record is written)
            print(json.dumps({k_: v for k_, v in rec.items() if k_ in ('status', 'D_status', 'top')}))
            sys.exit(4)
    elif a.stage == 'curve':
        rec = run_curve(n, case, wd, jp, th, stop_l1=a.stop_l1, stop_rel=a.stop_rel,
                        max_wall=a.max_wall)
        if rec.get('finished') is False:
            print(json.dumps(rec))
            sys.exit(3)
        rec = {k_: v for k_, v in rec.items() if k_ != 'curve'}
    elif a.stage == 'crosscheck':
        rec = run_crosscheck(n, case, jp)
    elif a.stage == 'gates':
        rec = run_gates(n, case, wd, jp, th)
    elif a.stage == 'summary':
        rec = run_summary(n, case, jp)
    else:
        rec = {k_: {kk: vv for kk, vv in v.items() if kk != 'curve'}
               for k_, v in run_all(n, case, wd, jp, th).items()}
    print(json.dumps(rec, indent=1))


if __name__ == '__main__':
    main()
