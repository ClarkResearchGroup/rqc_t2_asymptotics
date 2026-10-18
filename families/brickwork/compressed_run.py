#!/usr/bin/env python3
"""Production driver for families/brickwork/compressed.py.  Modes (key=value args):
  classes cell= n= sector= chunk= nchunks= T= out= [cols=32]
      exhaustive max over ALL input labels, via class patterns z (2^(n/2)), reduced by the
      chain reflection (open) / dihedral group of pair rotations+reflection (periodic).
      Stores per-depth max and argmax of relative and additive (=2*TVD) over this chunk.
  single cell= n= labels=0[,dom] T_cap= eps_stop= out=
      same-sign sector, input z of the listed labels; anticoncentration from label 0.
"""
import json, math, os, resource, socket, sys, time
import numpy as np
import numba as nb
_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, _ROOT)
from families.brickwork import compressed as C                     # noqa: E402
from families.brickwork.exact_push import ens_of                   # noqa: E402


def meta(extra):
    d = dict(host=socket.gethostname(), peak_rss_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6,
             numba_threads=nb.get_num_threads(), time=time.strftime('%F %T'))
    d.update(extra); return d


def orbit_reps(m, periodic, mixed):
    z = np.arange(1 << m, dtype=np.uint64)
    def rev(x):
        r = np.zeros_like(x)
        for i in range(m):
            r |= ((x >> np.uint64(i)) & np.uint64(1)) << np.uint64(m - 1 - i)
        return r
    def rot(x, s):
        mask = np.uint64((1 << m) - 1)
        return ((x << np.uint64(s)) | (x >> np.uint64(m - s))) & mask
    canon = np.minimum(z, rev(z))
    if periodic:
        for s in range(1, m):
            canon = np.minimum(canon, np.minimum(rot(z, s), rot(rev(z), s)))
    keep = z == canon
    if mixed:
        keep &= z != np.uint64((1 << m) - 1)
    return z[keep].astype(np.int64)


def classes(cell, n, sector, chunk, nchunks, T, out, q=2, cols=32):
    t0 = time.time()
    m = n//2
    reps = orbit_reps(m, cell == 'periodic', sector == 'mixed')
    sel = reps[chunk::nchunks]
    bestr = np.zeros(T); bestp = np.zeros(T); argr = np.zeros(T, np.int64); argp = np.zeros(T, np.int64)
    for i in range(0, len(sel), cols):
        zs = sel[i:i+cols]
        rel, add, _ = C.run(cell, n, q, sector, zs, T)
        for arr, best, arg in ((rel, bestr, argr), (add, bestp, argp)):
            j = arr.argmax(1)
            v = arr[np.arange(T), j]
            upd = v > best
            best[upd] = v[upd]; arg[upd] = np.asarray(zs)[j[upd]]
        print(f'  {i+len(zs)}/{len(sel)} {time.time()-t0:.0f}s', flush=True)
    np.savez(out, rel=bestr, arg_rel=argr, add=bestp, arg_add=argp,
             meta=json.dumps(meta(dict(route='compressed_classes', exact=True,
                 label='exact float64, no truncation; max over ALL 2^n labels via 2^(n/2) pair-label '
                       'patterns reduced by reflection (open) / dihedral (periodic) symmetry',
                 cell=cell, n=n, q=q, sector=sector, chunk=chunk, nchunks=nchunks, T=T,
                 n_reps_total=len(reps), n_reps_chunk=len(sel), wall_s=time.time()-t0))))
    print('wrote', out, f'{time.time()-t0:.1f}s', flush=True)


def single(cell, n, labels, T_cap, eps_stop, out, q=2):
    t0 = time.time()
    ens = ens_of(cell)
    lab = [int(ens.dominant_label(n)) if x == 'dom' else int(x) for x in labels.split(',')]
    zs = [C.z_of_label(n, 'same', b) for b in lab]
    eng = C.CEngine(cell, n, q, 'same', zs)
    hist, below = [], 0
    for t in range(1, T_cap + 1):
        t1 = time.time()
        if t > 1:
            eng.step()
        rel, pos = eng.read()
        d0 = eng.diag0()
        hist.append(dict(T=t, relative=rel.tolist(), additive=(2*pos).tolist(), diag0=float(d0[0]),
                         layer_s=time.time()-t1))
        below = below + 1 if abs(d0[0]) < eps_stop else 0
        print(f'  T={t} diag0={d0[0]:.4e} rel={rel[0]:.4e} {time.time()-t1:.1f}s', flush=True)
        if below >= 3:
            break
    json.dump(dict(route='compressed_single', exact=True,
                   label='exact float64 compressed (2^(n/2)) propagation, same-sign sector; '
                         'anticoncentration = diag of the label-0 column (input z=0 only matters for '
                         'label 0, whose output a=0 is index 0); relative/additive are row functionals of '
                         'each listed input label',
                   cell=cell, n=n, q=q, query_labels=lab, eps_stop=eps_stop, curve=hist,
                   wall_s=time.time()-t0, **meta({})), open(out, 'w'))
    print('wrote', out, flush=True)


if __name__ == '__main__':
    mode = sys.argv[1]
    kw = dict(a.split('=', 1) for a in sys.argv[2:])
    conv = {'n': int, 'chunk': int, 'nchunks': int, 'T': int, 'T_cap': int, 'eps_stop': float, 'cols': int, 'q': int}
    kw = {k: conv.get(k, str)(v) for k, v in kw.items()}
    os.makedirs(os.path.dirname(os.path.abspath(kw['out'])), exist_ok=True)
    {'classes': classes, 'single': single}[mode](**kw)
