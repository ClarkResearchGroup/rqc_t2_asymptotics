#!/usr/bin/env python3
"""Merge compressed_run.py class chunks: python compressed_agg.py merge <dir> <cell> <n> <sector> [out.json]"""
import glob, json, sys
import numpy as np
def merge(d, cell, n, sector):
    fs = sorted(glob.glob(f'{d}/cc_{cell}_n{n}_{sector}_c*.npz'))
    ps = [np.load(f) for f in fs]; ms = [json.loads(str(p['meta'])) for p in ps]
    assert fs and len(fs) == ms[0]['nchunks'], f'{cell} {n} {sector}: {len(fs)} chunks'
    rel = np.stack([p['rel'] for p in ps]); add = np.stack([p['add'] for p in ps])
    ir, ia = rel.argmax(0), add.argmax(0); T = rel.shape[1]; ar = np.arange(T)
    curve = [dict(T=t+1, relative=float(rel[ir[t], t]), arg_relative_z=int(ps[ir[t]]['arg_rel'][t]),
                  additive=float(add[ia[t], t]), arg_additive_z=int(ps[ia[t]]['arg_add'][t])) for t in range(T)]
    return dict(route='compressed_classes', exact=True, label=ms[0]['label'], cell=cell, n=n, q=ms[0]['q'],
                sector=sector, T=T, n_reps_total=ms[0]['n_reps_total'],
                wall_s_total=sum(m['wall_s'] for m in ms), peak_rss_gb=max(m['peak_rss_gb'] for m in ms),
                hosts=sorted(set(m['host'] for m in ms)), curve=curve)
if __name__ == '__main__':
    _, d, cell, n, sector = sys.argv[1:6]
    o = merge(d, cell, int(n), sector)
    p = sys.argv[6] if len(sys.argv) > 6 else f'{d}/merged_{cell}_n{n}_{sector}.json'
    json.dump(o, open(p, 'w')); print('wrote', p)
