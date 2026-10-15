#!/usr/bin/env python3
"""
root_local_analyze.py -- w_R and E|f1|, a_R from root_local runs, with truncation errors.

w_R: the last checkpoint's G(0)^2 plus a depth-tail estimate.  G(0) = sum_D g_D over the
deepest-member depth D.  Rows D <= Dc are taken as converged (they change by < 1e-6 between
the last two checkpoints); the tail beyond is extrapolated geometrically from the ratio
r = g_Dc / g_(Dc-1) [HEURISTIC]: missing = g_Dc r/(1-r) - sum_{D>Dc} g_D, error = 50% of it
plus the last checkpoint step.
E|f1| = E_pi|G|: root_local_mc on the last snapshot (MC error) and on the previous one
(truncation drift); error = max(2 MC se, drift).  a_R = G(0) E|G|.
MC results are read from results/root_local/mc.jsonl (root_local_mc.py lines).
Usage: python root_local_analyze.py  -> results/root_local/summary.json
"""
import os, sys, json, glob, math
import numpy as np
import root_local_mc as MC

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, 'results', 'root_local')

EXACT = {}          # (q, n) -> (w, Eabs) from weak_anatomy
for fn in glob.glob(os.path.join(HERE, 'results', 'weak', 'anatomy_n*_q*.json')):
    r = json.load(open(fn))
    EXACT[(r['q'], r['n'])] = (r['modes'][0]['w'], r['modes'][0]['Eabs'], r['modes'][0]['gap'])


def w_estimate(hist, finite=False):
    """Depth-row tail model for G(0) = sum_D g_D (D = depth of the deepest member).
    Rows that moved < 2e-4 (relative) over the last two checkpoints count as converged;
    Dc = deepest converged row.  Tail D > Dc [HEURISTIC]:
      upper: constant ratio g_Dc/g_(Dc-1) (observed ratios fall with D);
      lower: the computed value (w rises with truncation in every run).
    Reported w = midpoint, error = half-width.  Finite trees: the leaf rows converge
    slowly, so only the last value and its last step are meaningful there."""
    last, prev = hist[-1]['modes'][0], hist[-2]['modes'][0]
    g = {int(k): v for k, v in last['f0_by_dmax'].items()}
    gp = {int(k): v for k, v in prev['f0_by_dmax'].items()}
    Ds = sorted(g)
    Dc = 1
    for d in Ds:
        if d >= 1 and abs(g[d] - gp.get(d, 0.0)) <= 2e-4 * abs(g[d]) and Dc == d - 1:
            Dc = d
    f0 = last['f0']
    deeper = sum(v for d, v in g.items() if d > Dc)
    r1 = g[Dc] / g[Dc - 1]
    tail_u = 0.0 if finite else g[Dc] * r1 / (1 - r1)
    f0u = f0 + max(tail_u - deeper, 0.0)
    lo, hi = f0 * f0, f0u * f0u
    return dict(f0=f0, w_last=lo, Dc=Dc, ratio=r1, f0_upper=f0u, w_lo=lo, w_hi=hi,
                w=0.5 * (lo + hi), w_err=0.5 * (hi - lo) if not finite else abs(last['w'] - prev['w']),
                lam=last['lam'],
                n_orbits=hist[-1]['n'], resid=last['resid'], step_w=abs(last['w'] - prev['w']))


def load_mc():
    """results/root_local/mc.jsonl (root_local_mc.py output lines), keyed by snapshot."""
    out = {}
    fn = os.path.join(D, 'mc.jsonl')
    if os.path.exists(fn):
        for line in open(fn):
            if line.strip():
                r = json.loads(line)
                out.setdefault(os.path.basename(r['snap']), []).append(r)
    return out


def main():
    MCR = load_mc()
    out = {'inf': {}, 'finite': {}, 'checks': {}}
    for fn in sorted(glob.glob(os.path.join(D, 'run_q*_h*.json'))):
        tag = os.path.basename(fn)[4:-5]                 # e.g. q2_hinf, q2_h4E0.3
        R = json.load(open(fn))
        q, h = R['q'], R['hmax']
        hist = R['hist']
        if len(hist) < 3:
            continue
        est = w_estimate(hist, finite=h is not None)
        snaps = sorted(glob.glob(os.path.join(D, f'snap_{tag}_*.npz')),
                       key=lambda s: int(s.rsplit('_', 1)[1][:-4]))
        mcs = []
        for sf in snaps[-2:]:
            full = [r for r in MCR.get(os.path.basename(sf), []) if r['Dmc'] is None]
            if full:
                mcs.append(max(full, key=lambda r: r['N']))
        rec = dict(est, tag=tag, mc=mcs)
        if mcs:
            # control-variate se is optimistic for rare large |G| (seed scatter at q=8,
            # n=31 was ~1.5x it), so: error = max(2 se, drift between the last two snapshots)
            Eabs = mcs[-1]['E_abs']
            Eerr = max(2 * mcs[-1]['se'], abs(mcs[-1]['E_abs'] - mcs[0]['E_abs']))
            f0 = math.sqrt(est['w'])
            rec.update(E_abs=Eabs, E_abs_err=Eerr, a_R=f0 * Eabs,
                       a_R_err=f0 * Eabs * math.hypot(Eerr / Eabs, 0.5 * est['w_err'] / est['w']))
        if h is not None:
            n = 2 ** (h + 1) - 1
            rec['n'] = n
            if (int(q), n) in EXACT:
                rec['exact_w'], rec['exact_Eabs'], rec['exact_gap'] = EXACT[(int(q), n)]
        if 'E' in tag:                                   # cost-shift cross-check runs
            out['checks'][tag] = rec
        elif tag.endswith('hinf'):
            out['inf'][str(int(q))] = rec
        else:
            out['finite'][tag] = rec
        line = (f"{tag:12s} lam={est['lam']:.9f} w={est['w']:.5f}+-{est['w_err']:.5f} "
                f"(last {est['w_last']:.5f}, step {est['step_w']:.1e}, Dc={est['Dc']})")
        if mcs:
            line += f" E|G|={rec['E_abs']:.5f}+-{rec['E_abs_err']:.5f} a_R={rec['a_R']:.5f}+-{rec['a_R_err']:.5f}"
        if 'exact_w' in rec:
            line += f" | exact gap={rec['exact_gap']:.6f} w={rec['exact_w']:.5f} E|f|={rec['exact_Eabs']:.5f}"
        print(line, flush=True)
    json.dump(out, open(os.path.join(D, 'summary.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
