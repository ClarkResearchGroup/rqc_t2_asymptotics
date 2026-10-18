#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exact all-label argmax check for graphs/cycle at n > 12, using the ring's
dihedral symmetry: the layer (uniform mixture over the n ring edges) commutes
with rotations and reflections of the sites, so L1(T) of row b equals that of
every label in its dihedral orbit.  One propagation per orbit representative
gives T_reach(1e-3) for ALL 2^n labels (exact, float64, no truncation).

Usage: argmax_orbits.py --n 16 --sector same --chunk 0 --nchunks 6 --outdir D
Chunk i handles reps[i::nchunks].  Output D/cycle_argmax_<sector>_n<n>_c<i>of<k>.json
holds [b, orbit_size, T_reach] for each representative.  Merge with --merge.
"""
import argparse
import glob
import json
import os
import socket
import sys
import time

if __name__ == '__main__':
    os.environ.setdefault('RQC_USE_NUMBA', '1')
    os.environ.setdefault('RQC_NUMBA_THREADS', '1')

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
for p in (_ROOT, _HERE):
    if p not in sys.path:
        sys.path.insert(0, p)

from shared import kernels as K                         # noqa: E402
from shared import kernels_numba as KN                  # noqa: E402
from shared import registry as R                        # noqa: E402
from shared import solvers as SV                        # noqa: E402
import exact_dense as ED                                # noqa: E402

Q = 2
EPS = 1e-3


def orbit_reps(n):
    """ (reps, sizes): canonical (min) label of each dihedral orbit. """
    N = 1 << n
    lab = np.arange(N, dtype=np.int64)
    mask = N - 1
    # bit reversal
    rev = np.zeros(N, dtype=np.int64)
    for i in range(n):
        rev |= ((lab >> i) & 1) << (n - 1 - i)
    best = lab.copy()
    for base in (lab, rev):
        cur = base.copy()
        for _ in range(n):
            best = np.minimum(best, cur)
            cur = ((cur << 1) | (cur >> (n - 1))) & mask
    reps, counts = np.unique(best, return_counts=True)
    return reps, counts


def canon(b, n):
    mask = (1 << n) - 1
    rv = int(format(b, f'0{n}b')[::-1], 2)
    return min(min(((x << k) | (x >> (n - k))) & mask for k in range(n))
               for x in (b, rv))


def run_chunk(a):
    n, sector, q = a.n, a.sector, Q
    cell = R.translate('cycle')
    mod = R.load(cell)
    spec = mod.layers(n)
    reps, sizes = orbit_reps(n)
    sel = np.arange(a.chunk, len(reps), a.nchunks)
    N = 1 << n
    shape = (2,) * n
    if sector == 'same':
        pis = {0: K.stationary(n, q, 'same', 0), 1: K.stationary(n, q, 'same', 1)}
    else:
        pis = {None: K.stationary(n, q, 'mixed')}
    w = np.empty(N)
    buf = np.empty(N)
    rows = []
    t0 = time.perf_counter()
    for idx in sel:
        b = int(reps[idx])
        pi = pis[bin(b).count('1') & 1] if sector == 'same' else pis[None]
        if pi[b] <= 0:
            continue
        ED._init(w, pi)
        w[b] += 1.0
        Ts, Es = [], []
        for t in range(1, a.tmax + 1):
            KN.apply_layer_numba(w.reshape(shape), spec, q, sector,
                                 out=buf.reshape(shape), parallel=False)
            w, buf = buf, w
            s = ED._total(w)
            l1, _ = ED._reproject(w, pi, s)
            Ts.append(t)
            Es.append(l1)
            if l1 <= EPS * 0.5:
                break
        tr = SV.depth_to_reach(np.array(Ts, float), np.array(Es), EPS)
        rows.append([b, int(sizes[idx]), tr])
    out = dict(family='cycle', n=n, sector=sector, chunk=a.chunk,
               nchunks=a.nchunks, eps=EPS, exact=True,
               route='dense_2n_deviation_numba, dihedral orbit reps',
               dtype='float64', wall_s=time.perf_counter() - t0,
               peak_mem_MB=__import__('resource').getrusage(
                   __import__('resource').RUSAGE_SELF).ru_maxrss / 1024.0,
               host=socket.gethostname(), rows=rows)
    os.makedirs(a.outdir, exist_ok=True)
    p = os.path.join(a.outdir, f'cycle_argmax_{sector}_n{n}_c{a.chunk}of{a.nchunks}.json')
    with open(p, 'w') as f:
        json.dump(out, f)
    print(f'wrote {p} ({len(rows)} reps, {out["wall_s"]:.0f}s)')


def merge(a):
    n, sector = a.n, a.sector
    fs = sorted(glob.glob(os.path.join(
        a.outdir, f'cycle_argmax_{sector}_n{n}_c*of*.json')))
    rows = [r for f in fs for r in json.load(open(f))['rows']]
    nlab = sum(r[1] for r in rows)
    best = max(r[2] for r in rows)
    arg = [r for r in rows if r[2] >= best*(1 - 1e-9)]
    probe = canon((1 << n) - 2, n)
    pr = [r for r in rows if r[0] == probe]
    print(f'n={n} {sector}: files={len(fs)} labels covered={nlab} '
          f'max T_reach={best:.3f} argmax reps={[(format(r[0], f"0{n}b"), r[1]) for r in arg]} '
          f'probe T_reach={pr[0][2] if pr else None}')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, required=True)
    ap.add_argument('--sector', required=True, choices=('same', 'mixed'))
    ap.add_argument('--chunk', type=int, default=0)
    ap.add_argument('--nchunks', type=int, default=1)
    ap.add_argument('--tmax', type=int, default=20000)
    ap.add_argument('--outdir', default=os.path.join(
        _ROOT, 'results', 'exact_weekend_2026-10-16', 'argmax'))
    ap.add_argument('--merge', action='store_true')
    a = ap.parse_args()
    merge(a) if a.merge else run_chunk(a)
