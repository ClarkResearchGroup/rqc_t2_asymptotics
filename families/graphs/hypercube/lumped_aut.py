#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact Aut(Q_m)-lumped label chain for graphs/hypercube, same-sign sector,
q = 2, edge_averaged layer: the production route that reaches n = 32.

WHAT IT IS.  The label chain K of one layer (one uniformly random edge of Q_m,
one Haar gate) is equivariant under every graph automorphism g of Q_m acting
on label bits (`lem:equivariance`).  The query row b = 0 (the all-zero label)
is fixed by the whole group, so its row is constant on Aut(Q_m)-orbits of
labels at every depth and propagates EXACTLY on the orbit chain

    M[O, O'] = sum_{a' in O'} K(rep_O, a')            (mass-carrying)

by  m_{t+1} = m_t M  (row vector times M).  No representative-valued
recursion anywhere (`PATTERN 10`).  Deviation gauge (`PATTERN 12`): the vector
carried is  d_t = m_t - Pi,  Pi_O = |O| pi(rep_O), and it is re-projected
(d -= (sum d) Pi) every step.  Readouts, all exact for the b=0 row:

    L1   = sum_a |w_t(a)|     = sum_O |d_O|              (= 2 TVD)
    rel  = max_a |w_t(a)|/pi  = max_O |d_O| / Pi_O
    diag = |w_t(b)|/pi(b)     = |d_{O(b)}| / Pi_{O(b)}   (O(0) is a singleton)

ROUTE NAME / LABEL (every number written by this module carries them).
    route       'lumped_aut'
    exact       True  -- orbit counts, chain, curves: float64, no truncation,
                         no fit.  Eigenvalues: Lanczos (eigsh, tol 1e-13) or
                         dense eigh of the pi-symmetrised lumped chain with
                         residuals recorded; they are the eigenvalues of the
                         Aut-INVARIANT sector only, i.e. exactly the modes
                         that can be visible at an Aut-fixed row (b = 0, even
                         class).  They are NOT the class-wide top eigenvalues;
                         each spec record carries `class_top_status`, set per
                         (n, parity) from the comparison with the class top
                         (equal at n=4 even and n=8, 16 both; NOT at n=4 odd).
    sector      same-sign (2,0) only.  Mixed (1,1) = even + odd stacked
                (`prop:mixedparity`), verified separately at n <= 16.

BUILT FROM THE REPO'S OWN PIECES (so an independent scratch copy stays an
independent check):
    group            ensemble.automorphism_generators(n), closed with
                     shared.orbits.close_group; order checked = 2^m m!.
    edges            ensemble.edges(n);  site i = bit n-1-i of the label
                     (shared.orbits convention F117).
    edge kernel      shared.kernels.edge_kernel(2, 'same'), asserted
                     reversible (shared.kernels.assert_reversible).
    Haar row pi      closed form of shared.kernels.stationary, evaluated per
                     Hamming weight (stationary() itself allocates 2^n and
                     refuses at n = 32).  Pinned equal to stationary() at
                     n <= 16 in tests/test_hypercube_lumped_aut.py.
    depth readout    shared.solvers.depth_to_reach.

TABLE-FREE CANONICALISER.  Nothing 2^n-long is allocated, so n = 32 is
reachable.  canonical(a) = min over the FULL group of g.a, computed from
per-byte lookup tables  tab[j, x, g] = image of byte j equal to x under g
(uint32, (n/8) x 256 x |G| entries = 15 MB at n = 32); the images of a label
are the bitwise OR of one table row per byte, vectorised over g.

STAGES (separate processes at n = 32, each well inside the 600 s cap; at
n <= 16 `--stage all` runs them in one process):
    enum   canonical labels (orbit minima) of one parity class + stabiliser
           sizes.  Asserts: orbit count = Burnside; sum of orbit sizes =
           2^(n-1); table action = shared.orbits.bit_permute on a sample.
    chain  lumped CSR rows (duplicates merged).  Asserts: every target is a
           listed orbit, rows sum to 1, pi-detailed balance Pi_O M[O,O'] =
           Pi_O' M[O',O], sum Pi = 1.
    spec   top eigenvalues of S = Pi^(1/2) M Pi^(-1/2) with the unit mode
           deflated (Aut-invariant sector of the parity class).  EVEN class
           only: also the weight c = V[b]^2 of each at b = 0 (visible iff
           c > 1e-20), lam_next_visible and D1 -- b = 0 is fixed by the whole
           group, so these are label-complete (asserted: stab[b] == |G|).  The
           ODD class has no b = 0; its natural query label is the weight-1 label
           (rep 1), whose stabiliser has order |G|/n, so the Aut-invariant modes
           are NOT label-complete there (modes fixed by Stab(v) but not by Aut
           also have amplitude at it): no c / visibility / lam_next / D1 is
           recorded for the odd class (F-hc-12).  Only its Aut-invariant
           eigenvalues are.  Every spec record carries `class_top_status`.
    curve  even class, b = 0: L1, rel, diag per depth until rel < stop_rel;
           depth_to_reach at eps in EPS_LIST.
    summary  (no numerics) collect every stage's wall_s / peak_rss_MB into the
           `walls` block of the JSON record.
    gates  (n = 16, 32) write the `gates` block: n = 16 live comparison of the
           b = 0 curve with the generic dense 2^n route, the recorded dense
           JSON and exact Fraction arithmetic; n = 32 comparison with the
           reference values REF32_SCRATCH recorded inline below.  Written by
           this module, never by hand.

USAGE
    python lumped_aut.py --n 32 --stage enum  --parity 0   (then 1)
    python lumped_aut.py --n 32 --stage chain --parity 0   (then 1)
    python lumped_aut.py --n 32 --stage spec  --parity 0   (then 1)
    python lumped_aut.py --n 32 --stage curve
    python lumped_aut.py --n 32 --stage gates   (after spec and curve)
    python lumped_aut.py --n 16 --stage all     (includes gates)
Work files (npz, gitignored) go to results/lumped_aut/; the record goes to
results/lumped_aut_n{n}.json, merged stage by stage, every stage carrying its
own wall_s and peak_rss_MB.

MEASURED (this laptop, Apple arm64, 4 numba threads): the `walls` block of
results/lumped_aut_n{16,32}.json (after `--stage summary`).
"""

import argparse
import datetime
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
    # NUMBA_NUM_THREADS must not change once numba is imported (numba raises on
    # the next compile); then `_threads()` below caps the pool instead.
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

Q = 2
SECTOR = 'same'
RESULTS = os.path.join(_HERE, 'results')
WORKDIR = os.path.join(RESULTS, 'lumped_aut')
MAX_THREADS = 4
VISIBLE_C = 1e-20                  # a mode with c = V[b]^2 below this is not visible at b
EPS_LIST = (1e-1, 1e-2, 1e-3, 1e-5, 1e-10)
STOP_REL = 1e-12                   # curve stops when rel < this
DENSE_MAX = 2500                   # lumped chains up to this size use dense eigh

ROUTE = 'lumped_aut'
EXACT_LABEL = (
    'exact: Aut(Q_m)-lumped mass-carrying label chain (lem:equivariance), '
    'float64, no truncation and no fit; curve = exact lumped deviation-gauge '
    'propagation of the b=0 row; eigenvalues = Lanczos/dense eigh of the '
    'pi-symmetrised lumped chain with residuals recorded, Aut-invariant '
    'sector only (the modes visible at an Aut-fixed row), not the class-wide '
    'top eigenvalues (see class_top_status in each spec record); label '
    'visibility / D1 only for the even class (b = 0 is Aut-fixed), not for the '
    'odd class (its query label 1 is fixed only by a subgroup)')
DEPTH_UNIT = ('T counts gates: layer rule edge_averaged, 1 layer = 1 gate (one '
              'uniformly random edge, one Haar gate), so n_times_gap = n(1 - lam1) '
              'is per gate')

#: Same shape as an entry of `ensemble.routes()`; the coordinator can merge it.
ROUTE_ENTRY = {
    'what': 'Aut(Q_m)-lumped label chain, same-sign sector, rows b fixed by '
            'the whole group (b = 0); table-free min-image canonicaliser',
    'valid_n': (4, 8, 16, 32),
    'exact': True,
    'note': 'orbits: 222/180 (even/odd) at n=16, 616126/612032 at n=32. '
            'Cost is orbits x edges x |Aut| table lookups; no 2^n array.',
}


# ----------------------------------------------------------------- utilities
def _threads():
    """ Pin numba to <= MAX_THREADS (a no-op if numba started with fewer). """
    numba.set_num_threads(min(MAX_THREADS, numba.config.NUMBA_NUM_THREADS))
    return numba.get_num_threads()


def peak_rss_mb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return float(r) / (1 << 20) if sys.platform == 'darwin' else float(r) / 1024.0


def _check_n(n):
    E.m_of(n)                                   # raises unless n in 4, 8, 16, 32 (power of 2, m >= 2)
    if n > 32:
        raise ValueError('lumped_aut: labels are held as uint32, n <= 32')
    return n.bit_length() - 1


def _paths(n, parity, workdir):
    os.makedirs(workdir, exist_ok=True)
    stem = os.path.join(workdir, f'n{n}_p{parity}')
    return stem + '_reps.npz', stem + '_chain.npz'


def _provenance(n):
    m = n.bit_length() - 1
    return dict(
        family='hypercube', n=n, m=m, sector=SECTOR, q=Q, route=ROUTE,
        exact=True, exact_label=EXACT_LABEL, layer_rule=E.LAYER_RULE,
        group='Aut(Q_m) = Z_2^m x| S_m', group_order=(1 << m) * factorial(m),
        generated_by='families/graphs/hypercube/lumped_aut.py',
        depth_unit=DEPTH_UNIT,
        host=socket.gethostname(),
        versions=dict(python=sys.version.split()[0], numpy=np.__version__,
                      scipy=scipy.__version__, numba=numba.__version__),
        numba_threads=numba.get_num_threads(),
        peak_rss_note='ru_maxrss of the stage process (stages are separate '
                      'processes; for --stage all it is cumulative)')


def merge_write(json_path, n, keys, value):
    """ Set json[keys...] = value (nested), refresh the provenance block, write
    atomically.  `json_path` None -> do nothing. """
    if json_path is None:
        return
    rec = {}
    if os.path.exists(json_path):
        with open(json_path) as f:
            rec = json.load(f)
    rec.update(_provenance(n))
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


def default_json(n):
    return os.path.join(RESULTS, f'lumped_aut_n{n}.json')


# --------------------------------------------------------- group and tables
def group(n):
    """ Aut(Q_m) as an (|G|, n) int64 array of vertex permutations: the closure
    of `ensemble.automorphism_generators(n)` under `shared.orbits.close_group`.
    Asserts |G| = 2^m m! and that every element preserves the edge set. """
    m = _check_n(n)
    G = OB.close_group(E.automorphism_generators(n), n)
    assert len(G) == (1 << m) * factorial(m), (len(G), (1 << m) * factorial(m))
    eset = {tuple(e) for e in E.edges(n)}
    for g in G:
        for a, b in eset:
            x, y = int(g[a]), int(g[b])
            assert (min(x, y), max(x, y)) in eset, 'not a graph automorphism'
    return G


def build_tables(G, n):
    """ tab[j, x, g] (uint32): label bits 8j..8j+7 equal to x, mapped by g.
    Label bit B is site v = n-1-B (shared.orbits convention); g moves site v's
    bit to site G[g, v], i.e. to bit n-1-G[g, v]. """
    NB = (n + 7) // 8
    ng = len(G)
    tab = np.zeros((NB, 256, ng), dtype=np.uint32)
    x = np.arange(256)
    for B in range(n):
        v = n - 1 - B
        j, bit = divmod(B, 8)
        img = np.left_shift(np.uint32(1),
                            (n - 1 - G[:, v]).astype(np.uint32)).astype(np.uint32)
        sel = ((x >> bit) & 1).astype(bool)
        tab[j, sel, :] |= img[None, :]
    return tab


def table_image(tab, a, g):
    """ Python-side image of label `a` under group element index `g`. """
    img = np.uint32(0)
    for j in range(tab.shape[0]):
        img |= tab[j, (a >> (8 * j)) & 255, g]
    return int(img)


# --------------------------------------------------------- numba: canonicaliser
@njit(cache=True)
def _parity(a):
    a ^= a >> 16
    a ^= a >> 8
    a ^= a >> 4
    a ^= a >> 2
    a ^= a >> 1
    return a & 1


@njit(cache=True)
def _fill_images(a, tab, acc):
    """ acc[g] = image of label a under every group element g. """
    NB = tab.shape[0]
    ng = tab.shape[2]
    for g in range(ng):
        acc[g] = tab[0, a & 255, g]
    for j in range(1, NB):
        bj = (a >> (8 * j)) & 255
        for g in range(ng):
            acc[g] |= tab[j, bj, g]


@njit(cache=True)
def _is_canon(a, tab, acc):
    """ True iff no group image of `a` is smaller than `a`.  The first 16
    group elements are scanned with early exit (a non-canonical label almost
    always dies there); only survivors pay for the full vectorised scan. """
    NB = tab.shape[0]
    ng = tab.shape[2]
    a32 = np.uint32(a)
    nfirst = min(ng, 16)
    for g in range(nfirst):
        img = tab[0, a & 255, g]
        for j in range(1, NB):
            img |= tab[j, (a >> (8 * j)) & 255, g]
        if img < a32:
            return False
    _fill_images(a, tab, acc)
    best = a32
    for g in range(nfirst, ng):
        v = acc[g]
        if v < best:
            best = v
    return best == a32


@njit(cache=True)
def _canon(a, tab, acc):
    """ min over the full group of the image of `a` (uint32). """
    ng = tab.shape[2]
    _fill_images(a, tab, acc)
    best = np.uint32(a)
    for g in range(ng):
        v = acc[g]
        if v < best:
            best = v
    return best


@njit(cache=True)
def _canon_stab(a, tab, acc):
    """ (canonical label, #group elements fixing a). """
    ng = tab.shape[2]
    _fill_images(a, tab, acc)
    a32 = np.uint32(a)
    best = a32
    for g in range(ng):
        v = acc[g]
        if v < best:
            best = v
    cnt = 0
    for g in range(ng):
        if acc[g] == a32:
            cnt += 1
    return best, cnt


@njit(parallel=True, cache=True)
def _count_pass(tab, n, nchunks, counts, fill, offsets, reps, parity):
    """ Canonical labels of the given parity.  Chunk c of 2^n/nchunks labels is
    visited in a scattered order (odd multiplier is a bijection mod 2^k) so the
    threads see a similar mix of cheap and expensive chunks. """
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
            if _parity(a) != parity:
                continue
            if _is_canon(a, tab, acc):
                if fill:
                    reps[offsets[cid] + k] = a
                k += 1
        counts[cid] = k


@njit(parallel=True, cache=True)
def _stab_sizes(reps, tab, out):
    ng = tab.shape[2]
    for i in prange(reps.shape[0]):
        acc = np.empty(ng, dtype=np.uint32)
        b, c = _canon_stab(reps[i], tab, acc)
        out[i] = c


# --------------------------------------------------------- numba: chain rows
@njit(parallel=True, cache=True)
def _build_rows(reps, tab, mi, mj, kern, cols, vals, miss):
    """ Row i: slot 0 = diagonal (all staying mass), slots 1.. = one slot per
    (edge, non-staying kernel column).  Targets are canonicalised through the
    full group; `miss[i]` counts targets whose canonical label is not a listed
    orbit (must stay 0: parity and group are both conserved). """
    N = reps.shape[0]
    Ne = mi.shape[0]
    W = cols.shape[1]
    ng = tab.shape[2]
    for i in prange(N):
        acc = np.empty(ng, dtype=np.uint32)
        r = reps[i]
        stay = 0.0
        slot = 1
        for e in range(Ne):
            bi = 1 if (r & mi[e]) != 0 else 0
            bj = 1 if (r & mj[e]) != 0 else 0
            c = 2 * bi + bj
            base = r & ~(mi[e] | mj[e])
            for col in range(4):
                w = kern[c, col]
                if w == 0.0:
                    continue
                if col == c:
                    stay += w / Ne
                    continue
                t = base
                if (col >> 1) & 1:
                    t |= mi[e]
                if col & 1:
                    t |= mj[e]
                ct = np.int64(_canon(t, tab, acc))
                k = np.searchsorted(reps, ct)
                if k >= N or reps[k] != ct:
                    miss[i] += 1
                    k = i
                cols[i, slot] = k
                vals[i, slot] = w / Ne
                slot += 1
        cols[i, 0] = i
        vals[i, 0] = stay
        for s in range(slot, W):
            cols[i, s] = i
            vals[i, s] = 0.0


@njit(parallel=True, cache=True)
def _row_counts(cols, counts):
    N, W = cols.shape
    for i in prange(N):
        order = np.argsort(cols[i], kind='mergesort')
        c = 0
        prev = -1
        for s in range(W):
            cc = cols[i, order[s]]
            if cc != prev:
                c += 1
                prev = cc
        counts[i] = c


@njit(parallel=True, cache=True)
def _row_fill(cols, vals, indptr, indices, data):
    """ Sort each row by column (stable) and merge duplicate columns. """
    N, W = cols.shape
    for i in prange(N):
        order = np.argsort(cols[i], kind='mergesort')
        p = indptr[i] - 1
        prev = -1
        for s in range(W):
            o = order[s]
            cc = cols[i, o]
            if cc != prev:
                p += 1
                indices[p] = cc
                data[p] = vals[i, o]
                prev = cc
            else:
                data[p] += vals[i, o]


@njit(parallel=True, cache=True)
def _db_residual(indptr, indices, data, pi, out):
    """ out[i] = max over the row of |Pi_i M_ij - Pi_j M_ji| / max(.,.); a
    nonzero entry with no transpose partner counts as 1. """
    N = indptr.shape[0] - 1
    for i in prange(N):
        worst = 0.0
        for p in range(indptr[i], indptr[i + 1]):
            j = indices[p]
            f = pi[i] * data[p]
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
                rel = 1.0 if data[p] != 0.0 else 0.0
            else:
                g = pi[j] * data[found]
                den = max(abs(f), abs(g))
                rel = abs(f - g) / den if den > 0.0 else 0.0
            if rel > worst:
                worst = rel
        out[i] = worst


# ------------------------------------------------------------- Haar weights
def label_weight_row(n, w, parity, q=Q):
    """ pi(a) for a label of Hamming weight `w` in parity class `parity`: the
    closed form of `shared.kernels.stationary(n, q, 'same', parity)`, evaluated
    per weight so no 2^n array is built.  (`stationary` itself refuses n = 32.) """
    w = np.asarray(w, dtype=float)
    D = float(q) ** n
    tr = D * ((q + 1) / 2.0) ** (n - w) * ((q - 1) / 2.0) ** w
    norm = D * (D + 1) / 2 if parity == 0 else D * (D - 1) / 2
    return tr / norm


def orbit_pi(n, reps, stab, ng, parity):
    """ Pi_O = |O| pi(rep_O), |O| = |G| / |Stab|.  Returns (Pi normalised to
    sum exactly 1, raw sum - 1 before normalising). """
    wt = np.bitwise_count(reps.astype(np.uint64)).astype(float)
    Pi = (ng / stab.astype(float)) * label_weight_row(n, wt, parity)
    s = float(Pi.sum())
    return Pi / s, s - 1.0


# --------------------------------------------------------------------- enum
def burnside_count(G, n, parity):
    """ Number of Aut-orbits on labels of the given parity class: Burnside over
    the cycle type of each element.  A fixed label is constant on cycles, so
    2^c(g) of them; those of even weight are all of them if every cycle has
    even length, else exactly half.  parity 1 is the complement. """
    tot = 0
    for g in G:
        seen = np.zeros(n, bool)
        c = 0
        all_even = True
        for v in range(n):
            if not seen[v]:
                L = 0
                u = v
                while not seen[u]:
                    seen[u] = True
                    u = int(g[u])
                    L += 1
                c += 1
                if L % 2:
                    all_even = False
        even_fixed = (2 ** c + (2 ** c if all_even else 0)) // 2
        tot += even_fixed if parity == 0 else 2 ** c - even_fixed
    assert tot % len(G) == 0
    return tot // len(G)


def run_enum(n, parity, workdir=WORKDIR, json_path=None):
    t0 = time.time()
    _check_n(n)
    thr = _threads()
    G = group(n)
    ng = len(G)
    tab = build_tables(G, n)
    # table action == shared.orbits.bit_permute (bit convention F117), sampled
    rng = np.random.default_rng(12345)
    for a in rng.integers(0, 1 << n, size=64):
        for g in rng.integers(0, ng, size=8):
            ref = int(OB.bit_permute(np.array([a], dtype=np.int64), G[g], n)[0])
            assert table_image(tab, int(a), int(g)) == ref, 'table != bit_permute'
    t_tab = time.time() - t0

    N = 1 << n
    nchunks = min(N, 4096 if n >= 20 else 16)
    counts = np.zeros(nchunks, dtype=np.int64)
    dummy = np.zeros(1, dtype=np.int64)
    _count_pass(tab, n, nchunks, counts, False, counts, dummy, parity)
    t_count = time.time() - t0
    offs = np.concatenate([[0], np.cumsum(counts)[:-1]]).astype(np.int64)
    reps = np.zeros(int(counts.sum()), dtype=np.int64)
    c2 = np.zeros(nchunks, dtype=np.int64)
    _count_pass(tab, n, nchunks, c2, True, offs, reps, parity)
    assert (c2 == counts).all()
    assert len(reps) < 2 or np.all(np.diff(reps) > 0), 'reps not strictly increasing'
    t_fill = time.time() - t0
    stab = np.zeros(len(reps), dtype=np.int64)
    _stab_sizes(reps, tab, stab)
    assert (ng % stab == 0).all() and (stab >= 1).all()
    assert (np.bitwise_count(reps.astype(np.uint64)) & 1 == parity).all()

    burn = burnside_count(G, n, parity)
    orbit_sum = int(np.sum(ng // stab))
    assert len(reps) == burn, f'orbit count {len(reps)} != Burnside {burn}'
    assert orbit_sum == N // 2, f'sum of orbit sizes {orbit_sum} != 2^(n-1)'
    reps_path, _ = _paths(n, parity, workdir)
    np.savez(reps_path, reps=reps, stab=stab, ng=ng)
    rec = dict(parity=parity, n_orbits=len(reps), burnside=burn,
               sum_orbit_sizes=orbit_sum, expected_labels=N // 2,
               group_order=ng, n_trivial_stabiliser=int(np.sum(stab == 1)),
               max_stabiliser=int(stab.max()), table_MB=tab.nbytes / 2 ** 20,
               checks='orbit count = Burnside; sum |O| = 2^(n-1); '
                      'table action = shared.orbits.bit_permute on 512 samples',
               threads=thr, wall_s=time.time() - t0, peak_rss_MB=peak_rss_mb(),
               wall_split_s=dict(tables=t_tab, count_pass=t_count - t_tab,
                                 fill_pass=t_fill - t_count,
                                 stab=time.time() - t0 - t_fill))
    merge_write(json_path, n, ['enum', 'even' if parity == 0 else 'odd'], rec)
    return rec


# -------------------------------------------------------------------- chain
def load_reps(n, parity, workdir=WORKDIR):
    reps_path, _ = _paths(n, parity, workdir)
    z = np.load(reps_path)
    return z['reps'].astype(np.int64), z['stab'].astype(np.int64), int(z['ng'])


def run_chain(n, parity, workdir=WORKDIR, json_path=None):
    t0 = time.time()
    _check_n(n)
    thr = _threads()
    G = group(n)
    ng = len(G)
    tab = build_tables(G, n)
    reps, stab, ng_f = load_reps(n, parity, workdir)
    assert ng_f == ng
    N = len(reps)

    K.assert_reversible(Q, SECTOR, parity)               # edge-level detailed balance
    kern = np.ascontiguousarray(K.edge_kernel(Q, SECTOR), dtype=float)
    es = E.edges(n)
    mi = np.array([1 << (n - 1 - i) for i, j in es], dtype=np.int64)
    mj = np.array([1 << (n - 1 - j) for i, j in es], dtype=np.int64)
    nflip = int(max(sum(1 for col in range(4) if col != c and kern[c, col] != 0.0)
                    for c in range(4)))
    W = 1 + len(es) * nflip
    cols = np.zeros((N, W), dtype=np.int32)
    vals = np.zeros((N, W))
    miss = np.zeros(N, dtype=np.int8)
    t_setup = time.time() - t0
    _build_rows(reps, tab, mi, mj, kern, cols, vals, miss)
    t_build = time.time() - t0
    assert int(miss.sum()) == 0, f'{int(miss.sum())} targets outside the listed orbits'

    counts = np.zeros(N, dtype=np.int64)
    _row_counts(cols, counts)
    indptr = np.zeros(N + 1, dtype=np.int64)
    np.cumsum(counts, out=indptr[1:])
    indices = np.zeros(int(indptr[-1]), dtype=np.int32)
    data = np.zeros(int(indptr[-1]))
    _row_fill(cols, vals, indptr, indices, data)
    del cols, vals
    t_comp = time.time() - t0

    M = sp.csr_matrix((data, indices, indptr), shape=(N, N))
    rowsum_err = float(np.abs(np.asarray(M.sum(axis=1)).ravel() - 1.0).max())
    assert rowsum_err < 1e-13, f'row sums off by {rowsum_err}'
    Pi, pi_sum_err = orbit_pi(n, reps, stab, ng, parity)
    assert abs(pi_sum_err) < 1e-12, f'sum Pi - 1 = {pi_sum_err}'
    dbr = np.zeros(N)
    _db_residual(indptr, indices, data, Pi, dbr)
    db_resid = float(dbr.max())
    assert db_resid < 1e-12, f'pi-detailed balance residual {db_resid}'
    _, chain_path = _paths(n, parity, workdir)
    np.savez(chain_path, indptr=indptr, indices=indices, data=data)
    rec = dict(parity=parity, rows=N, width_slots=W, nnz=int(indptr[-1]),
               nnz_per_row=float(indptr[-1]) / N, rowsum_err=rowsum_err,
               pi_sum_err_before_normalising=pi_sum_err,
               detailed_balance_rel_resid=db_resid, targets_outside=0,
               pflip=[float(kern[c, 3 - c]) for c in range(4)],
               edges=len(es), checks='every target is a listed orbit; row sums = 1; '
               'pi-detailed balance on every nonzero; sum Pi = 1; edge kernel reversible',
               threads=thr, wall_s=time.time() - t0, peak_rss_MB=peak_rss_mb(),
               wall_split_s=dict(setup=t_setup, build_rows=t_build - t_setup,
                                 merge_rows=t_comp - t_build,
                                 checks_and_save=time.time() - t0 - t_comp))
    merge_write(json_path, n, ['chain', 'even' if parity == 0 else 'odd'], rec)
    return rec


def load_chain(n, parity, workdir=WORKDIR):
    reps, stab, ng = load_reps(n, parity, workdir)
    _, chain_path = _paths(n, parity, workdir)
    z = np.load(chain_path)
    N = len(reps)
    M = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=(N, N))
    Pi, _ = orbit_pi(n, reps, stab, ng, parity)
    return reps, stab, ng, M, Pi


# --------------------------------------------------------------------- spec
def query_orbit(reps, parity):
    """ (label, orbit index) of the query row: b = 0 for the even class, the
    weight-1 label (canonical rep 1) for the odd class. """
    lab = 0 if parity == 0 else 1
    i = int(np.searchsorted(reps, lab))
    assert reps[i] == lab, f'query label {lab} is not a canonical rep'
    return lab, i


def label_visibility(ev, V, b, stab, ng):
    """ Visibility of the listed Aut-invariant modes at orbit b: c = V[b]^2,
    visible iff c > VISIBLE_C, the next visible eigenvalue below lam1 and
    D1 = ln(lam1/lam_next) / ln(1/lam1).  Label-complete ONLY when the query
    label is fixed by the whole group: a label with a smaller stabiliser also
    sees modes that are fixed by Stab(v) but not by Aut, which are not in this
    sector (F-hc-12; n = 16, label 1: D1 is 3.7x too large).  Hence the
    assert. """
    assert stab[b] == ng, (f'orbit {b} has stabiliser order {int(stab[b])} != |G| = {ng}: '
                           'the Aut-invariant modes are not label-complete there')
    c_at_b = V[b, :] ** 2
    lam1 = float(ev[0])
    vis = [i for i in range(len(ev)) if c_at_b[i] > VISIBLE_C]
    nxt = [float(ev[i]) for i in vis if ev[i] < lam1 - 1e-9]
    D1 = (float(np.log(lam1 / nxt[0]) / np.log(1 / lam1))
          if nxt and nxt[0] > 0 and 0 < lam1 < 1 else None)
    return dict(c_at_query=[float(c) for c in c_at_b],
                visible=[bool(c > VISIBLE_C) for c in c_at_b],
                lam_next_visible=nxt[0] if nxt else None, D1_PATTERN15=D1)


# CLASS-wide top eigenvalues of the same-sign (2,0) sector, per (n, parity), copied
# from results/spectrum.json `summary.blocks[*].lambda1` for block same_parity{0,1}
# [exact: dense 2^n eigh at n = 4, 8; Z_2^m-Fourier blocks, ARPACK-confirmed, at
# n = 16].  There is no class-wide spectrum at n = 32.  A test re-reads
# spectrum.json (when present) and checks this table against it.
CLASS_TOP_REF = {
    (4, 0): 0.7828427124746191, (4, 1): 0.6999999999999996,
    (8, 0): 0.9013752193868138, (8, 1): 0.8620303780939655,
    (16, 0): 0.9384799196109654, (16, 1): 0.9372807752641105,
}
CLASS_TOP_TOL = 1e-9              # spectrum.json meta.degen_tol


def class_top_status(n, parity, lam1=None):
    """ Text status of `lam1` / `top` / `n_times_gap` as a CLASS-wide claim
    (F-hc-13, F-hc-19).  lam1 is always the top of the Aut-invariant sector.
    For (n, parity) in CLASS_TOP_REF the status comes from the comparison of
    `lam1` with the class top, not from a blanket statement: it says "equals the
    class top" or "does NOT equal the class top".  `lam1` None -> no comparison
    is made and the status says so.  n = 32: no class spectrum, conditional. """
    head = 'lam1 is the top of the Aut-invariant sector of this parity class; '
    ref = CLASS_TOP_REF.get((n, parity))
    if ref is None:
        s = head + ('it is the class top only CONDITIONALLY on the class top lying in '
                    'the Aut-invariant sector (UNVERIFIED at n = 32: the non-trivial '
                    'Aut isotypic sectors are not computed).  Quote it as '
                    '"Aut-invariant top", or as "class top, conditional".  The '
                    'comparison at small n is mixed: Aut-invariant top = class top at '
                    'n = 4 even and at n = 8, 16 both parities, but NOT at n = 4 odd '
                    '(F-hc-19), so "Aut-symmetric at n <= 16" is not a clean induction.')
    elif lam1 is None:
        s = head + (f'no comparison with the class top {ref:.10g} was made for this '
                    f'record (n = {n}, parity {parity}).')
    elif abs(lam1 - ref) <= CLASS_TOP_TOL:
        s = head + (f'at n = {n}, parity {parity} it equals the class top '
                    f'{ref:.10g} (|diff| = {abs(lam1 - ref):.1e} <= {CLASS_TOP_TOL:g}; '
                    'exact spectrum.json class top, dense/momentum-block route); '
                    'verified for this (n, parity) only.')
    else:
        s = head + (f'at n = {n}, parity {parity} it does NOT equal the class top: '
                    f'Aut-invariant top {lam1:.10g} < class top {ref:.10g} '
                    '(spectrum.json, exact), so the class-top mode has no Aut-invariant '
                    'eigenvector; quote lam1 as "Aut-invariant top" only (F-hc-19).')
    if parity == 0:
        s += (' For the b = 0 row it is unconditional: b = 0 is fixed by the whole '
              'group, so lam1 is the top mode visible there.')
    else:
        s += (' The even/odd split compares two Aut-invariant sectors, not two '
              'class tops.')
    return s


def run_spec(n, parity, workdir=WORKDIR, json_path=None, k=10):
    from scipy.sparse.linalg import eigsh, LinearOperator
    t0 = time.time()
    _check_n(n)
    thr = _threads()
    reps, stab, ng, M, Pi = load_chain(n, parity, workdir)
    N = len(reps)
    s = np.sqrt(Pi)
    top = s / np.linalg.norm(s)
    lab, b = query_orbit(reps, parity)

    def Sx(x):
        return s * (M @ (x / s))

    rng = np.random.default_rng(7)
    xs, ys = rng.standard_normal(N), rng.standard_normal(N)
    sym_dot = float(abs(ys @ Sx(xs) - xs @ Sx(ys))
                    / (np.linalg.norm(xs) * np.linalg.norm(ys)))
    unit_check = float(np.linalg.norm(Sx(top) - top))
    if N <= DENSE_MAX:
        Sd = (s[:, None] * M.toarray()) / s[None, :]
        asym = float(np.abs(Sd - Sd.T).max())
        ev, V = np.linalg.eigh((Sd + Sd.T) / 2 - np.outer(top, top))
        o = np.argsort(-ev)[:k]
        ev, V = ev[o], V[:, o]
        method = 'dense eigh of (S - top top^T)'
    else:
        asym = None

        def mv(x):
            return Sx(x) - top * (top @ x)
        L = LinearOperator((N, N), matvec=mv, dtype=float)
        ev, V = eigsh(L, k=k, which='LA', tol=1e-13, ncv=min(N - 1, 60))
        o = np.argsort(-ev)
        ev, V = ev[o], V[:, o]
        method = 'eigsh (Lanczos, which=LA, tol=1e-13, ncv=60) of (S - top top^T)'
    resid = [float(np.linalg.norm(Sx(V[:, i]) - ev[i] * V[:, i])) for i in range(len(ev))]
    lam1 = float(ev[0])
    rec = dict(parity=parity, n_orbits=N, method=method, top=[float(e) for e in ev],
               residual=resid, lam1=lam1,
               n_times_gap=float(n * (1 - lam1)), sym_asym_max_abs=asym,
               sym_dot_test_rel=sym_dot, unit_mode_residual=unit_check,
               label='eigenvalues of the Aut-invariant sector of this parity '
                     'class (exact up to the recorded residuals)',
               class_top_status=class_top_status(n, parity, lam1))
    if stab[b] == ng:
        # query label fixed by the whole group (even class, b = 0): label-complete
        rec.update(query_label=lab, query_orbit=b,
                   label_visibility='computed: query label is fixed by the whole '
                                    'group (stabiliser order = |G|), so the '
                                    'Aut-invariant modes are label-complete',
                   **label_visibility(ev, V, b, stab, ng))
    else:
        rec.update(label_visibility=(
            f'NOT computed: the natural odd query label ({lab}, weight 1) has '
            f'stabiliser order {int(stab[b])} = |G|/{ng // int(stab[b])}, not |G|, '
            'so the Aut-invariant modes listed here are not label-complete there '
            '(Aut-invariant sector only).  c, visibility, lam_next and D1 at that '
            'label need the Stab(v)-lumped chain (about 2^(n-1)/|Stab| orbits).'))
    rec.update(threads=thr, wall_s=time.time() - t0, peak_rss_MB=peak_rss_mb())
    merge_write(json_path, n, ['spec', 'even' if parity == 0 else 'odd'], rec)
    return rec


# -------------------------------------------------------------------- curve
def propagate(M, Pi, b, stop_rel=STOP_REL, tmax=20000):
    """ Exact lumped deviation-gauge propagation of the row delta_b.  Returns
    T, L1, rel, diag (arrays).  d_0 = e_b - Pi; d_{t+1} = M^T d_t; every step
    d -= (sum d) Pi.  Stops when rel < stop_rel. """
    MT = M.T.tocsr()
    d = -Pi.copy()
    d[b] += 1.0
    T, L1, REL, DG = [], [], [], []
    for t in range(1, tmax + 1):
        d = MT @ d
        d -= d.sum() * Pi
        ad = np.abs(d)
        T.append(t)
        L1.append(float(ad.sum()))
        REL.append(float((ad / Pi).max()))
        DG.append(float(ad[b] / Pi[b]))
        if REL[-1] < stop_rel:
            break
    return np.array(T, float), np.array(L1), np.array(REL), np.array(DG)


def reach_table(T, curves):
    out = {}
    for name, Ecurve in curves.items():
        out[name] = {f'{tg:g}': SV.depth_to_reach(T, Ecurve, tg) for tg in EPS_LIST}
    return out


def run_curve(n, workdir=WORKDIR, json_path=None, stop_rel=STOP_REL, tmax=20000):
    t0 = time.time()
    _check_n(n)
    thr = _threads()
    reps, stab, ng, M, Pi = load_chain(n, 0, workdir)
    lab, b = query_orbit(reps, 0)
    assert lab == 0 and stab[b] == ng, 'b = 0 must be a singleton orbit (fixed by the whole group)'
    T, L1, REL, DG = propagate(M, Pi, b, stop_rel, tmax)
    reach = reach_table(T, dict(L1=L1, rel=REL, diag=DG))
    rec = dict(parity=0, row='zero (b = 0, all-zero label), same-sign, even class',
               n_orbits=len(reps), T_final=int(T[-1]), stop_rel=stop_rel,
               reached_stop=bool(REL[-1] < stop_rel), eps_final=dict(
                   L1=float(L1[-1]), rel=float(REL[-1]), diag=float(DG[-1])),
               eps_unit='L1 = sum_a|w_T(a)| = 2*TVD; rel = max_a |w_T|/pi; '
                        'diag = |w_T(b)|/pi(b)',
               T_reach=reach,
               T_reach_note='first depth with E <= eps, interpolated in log E '
                            '(shared.solvers.depth_to_reach)',
               curve=dict(T=T.tolist(), L1=L1.tolist(), rel=REL.tolist(),
                          diag=DG.tolist()),
               threads=thr, wall_s=time.time() - t0, peak_rss_MB=peak_rss_mb())
    merge_write(json_path, n, ['curve', 'even_b0'], rec)
    return rec


# -------------------------------------------------------------------- gates
# The `gates` block of the JSON record is written by run_gates (never by hand).
GATE_N = (16, 32)
GATE_DENSE_DEPTHS = 150      # n = 16 vs the shared dense route: T = 1..150
GATE_RATIONAL_T = 4          # n = 16 vs exact Fraction arithmetic: T = 1..4
GATE_TOL_N16 = 1e-12         # relative, vs dense routes
GATE_TOL_RATIONAL = 1e-13    # relative, vs exact Fractions
GATE_TOL_N32 = dict(curve=1e-10, T_reach=1e-9, lam=1e-12)       # n = 32 vs REF32_SCRATCH
DENSE_JSON_N16 = os.path.join(RESULTS, 'exact_dense', 'hypercube_zero_same_n16.json')

#: n = 32 reference values from an INDEPENDENT IMPLEMENTATION OF THE SAME ROUTE
#: (Aut-lumped chain, same factorisation / min-image canonicaliser / Burnside /
#: eigsh deflation as this module; different group construction, edge kernel,
#: Haar row and interpolation).  Recorded by Adam Auditor, round 3, 2026-10-21,
#: from the scratch chain aut32.py; the scratch files are not kept, so the values
#: are copied here.  top = first 8 Aut-invariant eigenvalues per parity;
#: T_reach = depth_to_reach per readout and eps; curve = readouts at the depths
#: curve_T (the b = 0 row).  Agreement certifies the PORT, not the lumping.
REF32_SCRATCH = {'orbits': {'even': 616126, 'odd': 612032},
 'top': {'even': [0.966917811228085,
                  0.940802861254534,
                  0.9254053678090127,
                  0.9234015518921904,
                  0.9115467377504775,
                  0.9087527187371094,
                  0.904386394131077,
                  0.8970226671909096],
         'odd': [0.9669177355175324,
                 0.9407495161321533,
                 0.9252778855134962,
                 0.9206928966762403,
                 0.9092514585948579,
                 0.9040104017736044,
                 0.9006708711695967,
                 0.8929606710485836]},
 'T_reach': {'L1': {'0.1': 111.36049191919855,
                    '0.01': 180.66184067399098,
                    '0.001': 249.2273098349584,
                    '1e-05': 386.1363588117023,
                    '1e-10': 728.3578971935274},
             'rel': {'0.1': 173.57722767081842,
                     '0.01': 239.15397631649938,
                     '0.001': 307.15475930191093,
                     '1e-05': 443.9665943371482,
                     '1e-10': 786.1858185873846},
             'diag': {'0.1': 173.57722767081842,
                      '0.01': 239.15397631649938,
                      '0.001': 307.15475930191093,
                      '1e-05': 443.9665943371482,
                      '1e-10': 786.1858185873846}},
 'curve_T': [1, 2, 5, 10, 25, 50, 100, 200, 300, 400, 600, 800, 924],
 'curve': {'L1': [1.9960265484946405,
                  1.9751919713129884,
                  1.9411368035864216,
                  1.8266281440138166,
                  1.3417807545103535,
                  0.6838197003506225,
                  0.1447135584478813,
                  0.0052279244321204715,
                  0.00018130977155837353,
                  6.272611201227159e-06,
                  7.505252358068535e-09,
                  8.980021492308516e-12,
                  1.385424460001385e-13],
           'rel': [4478.732538826504,
                   4036.358950617383,
                   2976.8774704116904,
                   1830.6933795338805,
                   477.0047728548036,
                   64.93740235772518,
                   2.5223699857250224,
                   0.03869040291615758,
                   0.0012728725960265649,
                   4.38968758268562e-05,
                   5.251181727796544e-08,
                   6.28302422911206e-11,
                   9.6933569986222e-13],
           'diag': [4478.732538826504,
                    4036.358950617383,
                    2976.8774704116904,
                    1830.6933795338805,
                    477.0047728548036,
                    64.93740235772518,
                    2.5223699857250224,
                    0.03869040291615758,
                    0.0012728725960265649,
                    4.38968758268562e-05,
                    5.251181727796544e-08,
                    6.28302422911206e-11,
                    9.6933569986222e-13]}}
REF32_SOURCE = ('Adam Auditor round 3, 2026-10-21: independent scratch implementation '
                'of the same route (own itertools group, own n=2 Weingarten edge '
                'kernel, own 3^(n-w) Haar row, own interpolation); scratch files not kept')


def max_rel_diff(a, b, floor=1e-30):
    """ max |a - b| / |b| over the common length, where both exceed `floor`. """
    a, b = np.asarray(a), np.asarray(b)
    k = min(len(a), len(b))
    a, b = a[:k], b[:k]
    m = (a > floor) & (b > floor)
    return float((np.abs(a - b)[m] / np.abs(b)[m]).max())


def gate_dense_curve(n, tmax, stop_rel=STOP_REL):
    """ b = 0 deviation curve by dense 2^n propagation through the shared layer
    applier (`shared.solvers.layer_matvec`, row-carrying).  Independent of the
    lumped chain; the generic route of the reduced-vs-generic overlap
    (n <= 16 only: allocates 2^n). """
    pi = K.stationary(n, 2, 'same', 0)
    matvec, _ = SV.layer_matvec(E.layers(n), 'layer', n, 2, 'same')
    w = -pi.copy()
    w[0] += 1.0
    live = pi > 0
    L1, REL, DG = [], [], []
    for _ in range(tmax):
        w = matvec(w)
        w -= w.sum() * pi
        aw = np.abs(w)
        L1.append(float(aw.sum()))
        REL.append(float((aw[live] / pi[live]).max()))
        DG.append(float(aw[0] / pi[0]))
        if REL[-1] < stop_rel:
            break
    return np.array(L1), np.array(REL), np.array(DG)


def gate_rational_curve(reps, stab, ng, M, tmax=GATE_RATIONAL_T):
    """ b = 0 deviation curve (L1, rel for T = 1..tmax) in EXACT Fraction
    arithmetic on the n = 16 lumped chain (its entries are k/320; asserted).
    Pi is exact too: |O| 3^(n - w).  Independent of every dense route. """
    n, N = 16, len(reps)
    Mc = M.tocoo()
    rows = {}
    for i, j, v in zip(Mc.row, Mc.col, Mc.data):
        x = Fraction(float(v)).limit_denominator(3200)
        assert abs(float(x) - v) < 1e-14 and (x * 320).denominator == 1
        rows.setdefault(int(i), []).append((int(j), x))
    wt = np.bitwise_count(reps.astype(np.uint64))
    pe = [Fraction(ng // int(stab[o])) * Fraction(3 ** (n - int(wt[o]))) for o in range(N)]
    tot = sum(pe)
    pe = [p / tot for p in pe]
    d = [-p for p in pe]
    d[0] += 1
    L1, REL = [], []
    for _ in range(tmax):
        nd = [Fraction(0)] * N
        for i in range(N):
            if d[i] != 0:
                for j, x in rows[i]:
                    nd[j] += d[i] * x
        s = sum(nd)
        d = [a - s * p for a, p in zip(nd, pe)]
        L1.append(float(sum(abs(a) for a in d)))
        REL.append(float(max(abs(a) / p for a, p in zip(d, pe))))
    return np.array(L1), np.array(REL)


def _gates_n16(workdir):
    reps, stab, ng, M, Pi = load_chain(16, 0, workdir)
    lab, b = query_orbit(reps, 0)
    assert lab == 0 and stab[b] == ng
    T, L1, REL, DG = propagate(M, Pi, b)
    cur = dict(L1=L1, rel=REL, diag=DG)
    reach = reach_table(T, cur)
    out = {}
    ok = True

    dl1, drel, ddg = gate_dense_curve(16, GATE_DENSE_DEPTHS)
    ref = dict(L1=dl1, rel=drel, diag=ddg)
    dd = {k: max_rel_diff(cur[k][:GATE_DENSE_DEPTHS], ref[k]) for k in cur}
    p_dense = max(dd.values()) <= GATE_TOL_N16
    ok &= p_dense
    out['n16_vs_shared_dense_route'] = dict(
        reference='dense 2^n propagation of the b=0 row through '
                  'shared.solvers.layer_matvec (lumped_aut.gate_dense_curve; '
                  'tests: test_n16_curve_vs_exact_dense (i))',
        depths=f'T=1..{GATE_DENSE_DEPTHS}', max_rel_diff=dd,
        floor='compared wherever both E > 1e-30', tolerance=GATE_TOL_N16,
        passed=bool(p_dense))

    if os.path.exists(DENSE_JSON_N16):
        with open(DENSE_JSON_N16) as f:
            dj = json.load(f)
        same_len = len(dj['curve']['T']) == len(T) == dj['T_final']
        dj_d = {k: max_rel_diff(cur[k], dj['curve'][k]) for k in cur}
        dj_r = {}
        for eps in ('0.1', '0.01', '0.001'):
            dj_r[f'L1_{eps}'] = abs(reach['L1'][eps] - dj['T_reach_L1'][eps]) / abs(dj['T_reach_L1'][eps])
            dj_r[f'rel_{eps}'] = abs(reach['rel'][eps] - dj['T_reach_rel'][eps]) / abs(dj['T_reach_rel'][eps])
        p = bool(same_len and max(dj_d.values()) <= GATE_TOL_N16
                 and max(dj_r.values()) <= GATE_TOL_N16)
        ok &= p
        out['n16_vs_exact_dense_json'] = dict(
            reference='results/exact_dense/hypercube_zero_same_n16.json (exact '
                      'dense 2^n propagation of the b=0 row; tests: '
                      'test_n16_curve_vs_exact_dense (ii))',
            depths=f'T=1..{len(T)} (all; same length as the reference: {bool(same_len)})',
            max_rel_diff=dj_d, T_reach_rel_diff_max=max(dj_r.values()),
            floor='compared wherever both E > 1e-30', tolerance=GATE_TOL_N16,
            passed=p)
    else:
        out['n16_vs_exact_dense_json'] = dict(
            status='not run: results/exact_dense/hypercube_zero_same_n16.json absent')

    rl1, rrel = gate_rational_curve(reps, stab, ng, M, GATE_RATIONAL_T)
    tt = GATE_RATIONAL_T
    rr = dict(L1=max_rel_diff(L1[:tt], rl1), rel=max_rel_diff(REL[:tt], rrel))
    p = max(rr.values()) <= GATE_TOL_RATIONAL
    ok &= p
    out['n16_vs_exact_rational'] = dict(
        reference='python Fractions on the lumped chain (entries k/320), Pi '
                  'exact (lumped_aut.gate_rational_curve; tests: '
                  'test_n16_curve_vs_exact_rational)',
        depths=f'T=1..{tt}', max_rel_diff=rr, tolerance=GATE_TOL_RATIONAL,
        passed=bool(p))
    if os.path.exists(DENSE_JSON_N16):
        out['n16_vs_exact_rational']['dense_json_vs_rational_max_rel_diff_L1'] = \
            max_rel_diff(dj['curve']['L1'][:tt], rl1)

    out['status'] = ('[V] verified numerically: reduced (Aut-lumped) route vs the '
                     'generic dense 2^n route on a non-empty overlap (n = 16; '
                     'CONVENTIONS section 11), plus exact Fraction arithmetic'
                     if ok else '[FAILED] see the per-comparison `passed` flags')
    out['passed'] = bool(ok)
    return out


def _gates_n32(path):
    R = REF32_SCRATCH
    with open(path) as f:
        rec = json.load(f)
    tol = GATE_TOL_N32
    orbits_equal = bool((rec['enum']['even']['n_orbits'], rec['enum']['odd']['n_orbits'])
                        == (R['orbits']['even'], R['orbits']['odd']))
    lam = {par: max(abs(a - b) for a, b in zip(rec['spec'][par]['top'], R['top'][par]))
           for par in ('even', 'odd')}
    got = rec['curve']['even_b0']
    reach = max(abs(got['T_reach'][r][e] - v)
                for r, d in R['T_reach'].items() for e, v in d.items())
    assert all(got['curve']['T'][t - 1] == t for t in R['curve_T'])
    cur = {k: max(abs(got['curve'][k][t - 1] - v) / abs(v)
                  for t, v in zip(R['curve_T'], R['curve'][k])) for k in R['curve']}
    ok = bool(orbits_equal and max(lam.values()) <= tol['lam'] and reach <= tol['T_reach']
              and max(cur.values()) <= tol['curve'])
    return dict(
        status=('[V] port vs an independent implementation of the SAME Aut-lumped '
                'route; certifies the port, NOT the lumping.  Generic-route overlap '
                'at n = 32 pending hc_z32 (F-hc-9).' if ok else
                '[FAILED] see `comparison` and the `passed` flag'),
        what_it_certifies='the port. Both implementations share the Aut-lumped '
                          'factorisation, the byte-table min-image canonicaliser, '
                          'the Burnside count and the eigsh deflation, so this '
                          'cannot test the lumping itself (lem:equivariance); '
                          'they differ in group construction, edge kernel, Haar '
                          'row and interpolation.',
        reference=dict(source=REF32_SOURCE, values=R),
        comparison=dict(
            orbits_equal=orbits_equal,
            top8_max_abs_diff=lam,
            T_reach_max_abs_diff=reach,
            T_reach_entries='15 = 3 readouts (L1, rel, diag) x 5 eps',
            curve_checkpoint_max_rel_diff=cur,
            curve_checkpoint_depths=R['curve_T']),
        tolerances=dict(tol),
        passed=ok)


def run_gates(n, workdir=WORKDIR, json_path=None):
    """ Write the `gates` block of the JSON record: what the b=0 results were
    compared with, the measured differences and a pass flag.  n = 16: live
    comparison (dense routes, exact Fractions).  n = 32: the existing record
    (read from json_path, or the default path) against REF32_SCRATCH, which
    needs the enum, spec and curve stages to have run. """
    t0 = time.time()
    _check_n(n)
    if n not in GATE_N:
        raise ValueError(f'gates are defined for n in {GATE_N} only')
    block = dict(
        recorded_by='written by lumped_aut.run_gates on every run (families/'
                    'graphs/hypercube/lumped_aut.py); no hand edits',
        date=datetime.date.today().isoformat(),
        depth_unit=DEPTH_UNIT)
    block.update(_gates_n16(workdir) if n == 16 else _gates_n32(json_path or default_json(n)))
    block['wall_s'] = time.time() - t0
    merge_write(json_path, n, ['gates'], block)
    return block


# ------------------------------------------------------------------ summary
def run_summary(n, json_path=None):
    """ Gather per-stage wall_s and peak_rss_MB into rec['walls'] (no numerics). """
    jp = json_path or default_json(n)
    with open(jp) as f:
        rec = json.load(f)
    walls = {}
    for st in ('enum', 'chain', 'spec'):
        for par in ('even', 'odd'):
            r = rec.get(st, {}).get(par)
            if r:
                walls[f'{st}_{par}'] = dict(wall_s=r['wall_s'], peak_rss_MB=r['peak_rss_MB'])
    c = rec.get('curve', {}).get('even_b0')
    if c:
        walls['curve_even_b0'] = dict(wall_s=c['wall_s'], peak_rss_MB=c['peak_rss_MB'])
    walls['total_wall_s'] = float(sum(v['wall_s'] for v in walls.values()))
    walls['max_peak_rss_MB'] = float(max(v['peak_rss_MB'] for k, v in walls.items()
                                         if isinstance(v, dict)))
    merge_write(jp, n, ['walls'], walls)
    return walls


# --------------------------------------------------------------------- main
def run_all(n, workdir=WORKDIR, json_path=None, parities=(0, 1)):
    out = {}
    for p in parities:
        out[f'enum{p}'] = run_enum(n, p, workdir, json_path)
        out[f'chain{p}'] = run_chain(n, p, workdir, json_path)
        out[f'spec{p}'] = run_spec(n, p, workdir, json_path)
    if 0 in parities:
        out['curve'] = run_curve(n, workdir, json_path)
    if n in GATE_N and tuple(parities) == (0, 1) and (n == 16 or json_path is not None):
        out['gates'] = run_gates(n, workdir, json_path)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--n', type=int, required=True)
    ap.add_argument('--stage', required=True,
                    choices=('enum', 'chain', 'spec', 'curve', 'gates', 'summary', 'all'))
    ap.add_argument('--parity', type=int, choices=(0, 1), default=0)
    ap.add_argument('--workdir', default=WORKDIR)
    ap.add_argument('--no-json', action='store_true')
    ap.add_argument('--stop-rel', type=float, default=STOP_REL)
    args = ap.parse_args()
    jp = None if args.no_json else default_json(args.n)
    if args.stage == 'enum':
        rec = run_enum(args.n, args.parity, args.workdir, jp)
    elif args.stage == 'chain':
        rec = run_chain(args.n, args.parity, args.workdir, jp)
    elif args.stage == 'spec':
        rec = run_spec(args.n, args.parity, args.workdir, jp)
    elif args.stage == 'curve':
        rec = run_curve(args.n, args.workdir, jp, stop_rel=args.stop_rel)
        rec = {k: v for k, v in rec.items() if k != 'curve'}
    elif args.stage == 'gates':
        rec = run_gates(args.n, args.workdir, jp)
        rec = {k: v for k, v in rec.items() if k != 'reference'}
    elif args.stage == 'summary':
        rec = run_summary(args.n, jp)
    else:
        rec = {k: {kk: vv for kk, vv in v.items() if kk != 'curve'}
               for k, v in run_all(args.n, args.workdir, jp).items()}
    print(json.dumps(rec, indent=1))


if __name__ == '__main__':
    main()
