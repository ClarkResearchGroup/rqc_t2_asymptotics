#!/usr/bin/env python3
"""
root_local_run.py -- driver for root_local.py (sector sub(2)).  One (q, h) per call.
Writes results/root_local/run_q{q}_h{h}.json (convergence history, per checkpoint:
lowest S=+1 eigenvalue, w_R = G(0)^2, residual, mass by depth) and snapshots
results/root_local/snap_q{q}_h{h}_{k}.npz (keys, y, rho, npart, dmax and the code table)
at every doubling of the orbit count, for root_local_mc.py.
Usage: python root_local_run.py q h [tmax] [Dfull] [E0]   (h = 'inf' or a height;
E0 > 0 shifts the cost to log((diag - E0)/|h|) and tags the outputs h{h}E{E0})
"""
import os, sys, json, time
import numpy as np
import root_local as RL

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results', 'root_local')
os.makedirs(OUT, exist_ok=True)


def snapshot(ex, V, modes, fn):
    order = ex.order
    m = int(np.argmax([(mm['S'] or 0) > 0.5 for mm in modes]))     # lowest S=+1 mode
    y = V[:, m]
    keys = np.array([ex.canon(ex.reps[i])[0] for i in order], dtype=np.int64)
    rho = np.array(ex.rho)[order]
    npart = np.array(ex.npart)[order]
    g = np.sqrt(rho) * ex.x ** npart
    if y @ g < 0:
        y = -y
    np.savez_compressed(fn, keys=keys, y=y / np.linalg.norm(y), rho=rho, npart=npart,
                        dmax=np.array(ex.dmax)[order], pairs=np.array(ex.pairs, dtype=np.int64),
                        lam=modes[m]['lam'], q=ex.q)
    return m


def main():
    q = float(sys.argv[1])
    hs = sys.argv[2]
    hmax = None if hs == 'inf' else int(hs)
    tmax = float(sys.argv[3]) if len(sys.argv) > 3 else 540
    Dfull = int(sys.argv[4]) if len(sys.argv) > 4 else (3 if hmax is None or hmax > 3 else -1)
    E0 = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
    qs = f'{q:g}'
    if E0:
        hs = f'{hs}E{E0:g}'
    t0 = time.time()
    ex = RL.RootExplorer(q, hmax, sector='sub2', Dfull=Dfull, E0=E0)
    hist, v0, last, snap_n, k = [], None, 0, 0, 0
    for tau in np.arange(0.5, 200.0, 0.5):
        tb = time.time()
        n = ex.grow(tau)
        if n == last:
            if not ex.heap:
                break
            continue
        last = n
        r, V = RL.solve(ex, k=2, v0=v0, with_S=True)
        v0 = V[:, 0]
        r.update(tau=float(tau), t=round(time.time() - t0, 2), seen=len(ex.reps))
        if n >= 2 * snap_n or not ex.heap:
            m = snapshot(ex, V, r['modes'], os.path.join(OUT, f'snap_q{qs}_h{hs}_{k}.npz'))
            r['snap'] = k
            r['snap_mode'] = m
            snap_n, k = n, k + 1
        hist.append(r)
        mm = r['modes']
        print(json.dumps(dict(tau=float(tau), n=n, t=r['t'], lam=[x['lam'] for x in mm],
                              w=[x['w'] for x in mm], S=[x['S'] for x in mm],
                              resid=mm[0]['resid'], maxdepth=mm[0]['maxdepth'])), flush=True)
        json.dump(dict(q=q, hmax=hmax, Dfull=Dfull, hist=hist),
                  open(os.path.join(OUT, f'run_q{qs}_h{hs}.json'), 'w'))
        dt = time.time() - tb
        if time.time() - t0 + 3.5 * dt > tmax or not ex.heap:
            break
    # final snapshot if the last checkpoint was not one
    if 'snap' not in hist[-1]:
        m = snapshot(ex, V, hist[-1]['modes'], os.path.join(OUT, f'snap_q{qs}_h{hs}_{k}.npz'))
        hist[-1]['snap'] = k
        hist[-1]['snap_mode'] = m
        json.dump(dict(q=q, hmax=hmax, Dfull=Dfull, hist=hist),
                  open(os.path.join(OUT, f'run_q{qs}_h{hs}.json'), 'w'))


if __name__ == '__main__':
    main()
