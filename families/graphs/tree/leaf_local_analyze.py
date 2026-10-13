#!/usr/bin/env python3
"""
leaf_local_analyze.py -- summarise results/leaf_local/run_q*_Linf_f3.json:
nu2 upper bound (last truncated eigenvalue; Rayleigh-Ritz), Temple-type estimate
eta - r^2/(lam2 - eta) (lam2 = truncated 2nd eigenvalue: an ESTIMATE, not a bound),
geometric extrapolation of lam and omega over the last checkpoints, and the per-level
f(0) contributions c_L with their ratios.  Writes results/leaf_local/summary.json.
"""
import json, glob, os, math
import numpy as np

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'leaf_local')


def geom(m):
    m = np.asarray(m)
    d = m[1:] - m[:-1]
    if len(d) < 3 or d[-1] == 0:
        return m[-1], abs(d[-1]) if len(d) else np.inf
    r = d[-2:] / d[-3:-1]
    if (r <= 0).any() or (r >= 1).any():
        return m[-1], 3 * abs(d[-1])
    rho = math.exp(np.log(r).mean())
    tail = d[-1] * rho / (1 - rho)
    return m[-1] + tail, abs(tail) + abs(d[-1] * max(r) / (1 - max(r)) - tail)


out = {}
for fn in sorted(glob.glob(os.path.join(D, 'run_q*_Linf_f3.json'))):
    R = json.load(open(fn))
    H = R['history']
    q = R['q']
    lam = [h['modes'][0]['lam'] for h in H]
    om = [h['modes'][0]['omega'] for h in H]
    last = H[-1]['modes']
    eta, r = last[0]['eta'], last[0]['resid']
    lam2 = last[1]['lam'] if len(last) > 1 else None
    temple = eta - r * r / (lam2 - eta) if lam2 else None
    le, lerr = geom(lam)
    oe, oerr = geom(om)
    cL = {int(k): v for k, v in last[0]['f0_by_level'].items()}
    ratios = {L: cL[L + 1] / cL[L] for L in sorted(cL) if L + 1 in cL and cL[L] > 1e-12}
    out[q] = dict(orbits=H[-1]['n'], tau=H[-1]['tau'], t=H[-1]['t'], upper=lam[-1],
                  lam_extrap=le, lam_extrap_err=lerr, temple_est=temple, resid=r, lam2=lam2,
                  omega_last=om[-1], omega_extrap=oe, omega_extrap_err=oerr,
                  c_by_level=cL, c_ratio=ratios)
    print(f"q={q:g}: orbits={H[-1]['n']} nu2 <= {lam[-1]:.8f}; extrap {le:.8f} +- {lerr:.1e}; "
          f"Temple-est {temple:.8f} (r={r:.1e}, lam2={lam2:.4f})")
    print(f"      omega_inf: last {om[-1]:.4f}, extrap {oe:.4f} +- {oerr:.4f};  "
          f"c_L: " + ' '.join(f'{L}:{v:.4f}' for L, v in sorted(cL.items()) if L < 8))
    print('      c_(L+1)/c_L: ' + ' '.join(f'{L}:{v:.3f}' for L, v in sorted(ratios.items()) if L < 7))
json.dump(out, open(os.path.join(D, 'summary.json'), 'w'), indent=1)
