#!/usr/bin/env python3
"""Merge exact_push.py dense_classes chunks; compare to stored tn_classes.json / forms.json.
Usage: exact_push_agg.py merge cell n sector dir [out.json]  |  validate dir ns...
"""
import glob, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
CELLDIR = {'open': 'open_boundary', 'periodic': 'periodic_boundary'}


def load(d, cell, n, sector):
    fs = sorted(glob.glob(f'{d}/dc_{cell}_n{n}_{sector}_c*.npz'))
    parts = [np.load(f) for f in fs]
    ms = [json.loads(str(p['meta'])) for p in parts]
    nch = ms[0]['nchunks']
    assert len(fs) == nch, f'{cell} n={n} {sector}: {len(fs)}/{nch} chunks'
    rows = np.concatenate([p['rows'] for p in parts])
    rel = np.concatenate([p['rel'] for p in parts], 1)
    pos = np.concatenate([p['pos'] for p in parts], 1)
    return rows, rel, 2*pos, ms


def merge(d, cell, n, sector, q=2):
    rows, rel, add, ms = load(d, cell, n, sector)
    T = rel.shape[0]
    out = dict(cell=cell, n=n, q=q, sector=sector, T=T, n_classes=len(rows),
               route='dense_classes', exact=True,
               label=ms[0]['label'], wall_s_total=sum(m['wall_s'] for m in ms),
               peak_rss_gb=max(m['peak_rss_gb'] for m in ms),
               hosts=sorted(set(m['host'] for m in ms)),
               class_function_dev=max(m['class_function_dev'] for m in ms),
               curve=[])
    for t in range(T):
        i, j = int(np.argmax(rel[t])), int(np.argmax(add[t]))
        out['curve'].append(dict(T=t + 1, relative=float(rel[t, i]), arg_relative=int(rows[i]),
                                 additive=float(add[t, j]), arg_additive=int(rows[j])))
    out['lam_layer'] = lam_layer(cell, n, q)
    return out


def lam_layer(cell, n, q=2):
    import sys
    sys.path.insert(0, os.path.abspath(os.path.join(HERE, '..', '..')))
    from families.brickwork.exact_push import ens_of
    return math.sqrt(ens_of(cell).predicted_period_lam1(n, q))


def rule_plateau(vals):
    """ the _mixed_amp rule: argmin of |A_i/A_{i-1}-1| over the series. """
    d = [abs(vals[i]/vals[i-1] - 1.0) for i in range(1, len(vals))]
    b = 1 + int(np.argmin(d))
    return b, d[b-1]


def validate(d, ns, cells=('open', 'periodic')):
    res = []
    for cell in cells:
        st = json.load(open(f'{HERE}/{CELLDIR[cell]}/results/tn_classes.json'))
        fm = json.load(open(f'{HERE}/{CELLDIR[cell]}/reference/forms.json'))['stages']
        for n in ns:
            try:
                s = merge(d, cell, n, 'same'); m = merge(d, cell, n, 'mixed')
            except AssertionError as e:
                print('SKIP', e); continue
            cur = st['curves'].get(str(n))
            row = dict(cell=cell, n=n)
            if cur:
                dw = da = ds = dsa = 0.0
                for r in cur:
                    t = r['T'] - 1
                    if t >= s['T']: break
                    if r['relative_weak'] > 1e-7:
                        dw = max(dw, abs(s['curve'][t]['relative']/r['relative_weak'] - 1))
                        da = max(da, abs(s['curve'][t]['additive']/r['additive_weak'] - 1))
                    if 'relative_strong' in r and r['relative_strong'] > 1e-7:
                        ds = max(ds, abs(m['curve'][t]['relative']/r['relative_strong'] - 1))
                        ref = max(s['curve'][t]['additive'], m['curve'][t]['additive'])
                        dsa = max(dsa, abs(ref/r['additive_strong'] - 1))
                row.update(max_rel_diff_relative_weak=dw, max_rel_diff_additive_weak=da,
                           max_rel_diff_relative_strong=ds, max_rel_diff_additive_strong=dsa,
                           stored_tn_depth=len(cur))
            # forms.json mixed amplitude (q=2), plateau rule over odd depths
            mm = [r for r in fm.get('mixed_amp', []) if r['n'] == n and r['q'] == 2]
            if mm:
                lam = lam_layer(cell, n)
                ser = [(c['T'], c['relative']/lam**c['T']) for c in m['curve'] if c['T'] % 2 == 1]
                ser = [x for x in ser if x[0] >= 5]
                b, conv = rule_plateau([x[1] for x in ser])
                row.update(A_rel_new=ser[b][1], A_rel_stored=mm[0]['A_rel_mixed'],
                           A_rel_rel_diff=ser[b][1]/mm[0]['A_rel_mixed'] - 1, plateau_T=ser[b][0])
            res.append(row)
            print(json.dumps(row), flush=True)
    return res


if __name__ == '__main__':
    if sys.argv[1] == 'merge':
        _, _, cell, n, sector, d = sys.argv[:6]
        o = merge(d, cell, int(n), sector)
        p = sys.argv[6] if len(sys.argv) > 6 else f'{d}/merged_{cell}_n{n}_{sector}.json'
        json.dump(o, open(p, 'w')); print('wrote', p)
    elif sys.argv[1] == 'validate':
        res = validate(sys.argv[2], [int(x) for x in sys.argv[3:]])
        json.dump(res, open(f'{sys.argv[2]}/validation.json', 'w'), indent=1)
