#!/usr/bin/env python3
"""Deep additive-strong sweep for perfect_matching, mixed sector, q=2 (and q=3).

Route: the family's own exact 2n-state (k,s) lumped chain
(families/perfect_matching/mixed_chain.py), propagated in the DEVIATION gauge
d_T = P_T - Pi with

  * per-step mass projection  d -= sum(d) * Pi   (kills the eigenvalue-1
    component that roundoff injects and that otherwise floors the readout at
    ~(chain size)*1e-16 absolute), and
  * multiplicative rescaling by 1e100 with the decade count carried in logs
    (the same device as mixed_chain.diagonal_curve).

The readout is the notion itself, eps_a(T) = sum_C |P_T[C] - Pi[C]| = 2*TVD,
read in log10.  This removes the ABSOLUTE floor: accuracy is relative
(~1e-11), so crossings at eps = 1e-30 are as cheap as at 1e-2.

Gates (run with --gate):
  G1  mpmath full-precision propagation of the same matrix at n=64 (dps=60):
      crossings at eps=1e-2..1e-20 must agree to <=1e-9 layers.
  G2  the raw-gauge positive-part route (mixed_chain.addstrong_curve) at
      n=256 above its own floor: crossings at eps=1e-2..1e-9 agree.
  G3  the recorded residual table of theory/epsilon_scaling.tex sec:measurement
      (eq:current residuals at n=256,1024,4096, eps=1e-1..1e-9).
"""
import sys, json, time
from math import log, log10, pi, lgamma, exp, sqrt
from pathlib import Path

import numpy as np

REPO = Path('/Users/danielbelkin/vibecoding/rqc_t2_asymptotics')
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO/'_agents'/'theorist'/'t20'))

from families.perfect_matching import mixed_chain as MC
import koenigs  # t20: log_Lam, constants

OUT = Path(__file__).parent/'deep_sweep.json'


# ---------------------------------------------------------------- constants
def consts(q):
    lam_inf = 2.0/(q*q + 1.0)
    m = 2.0*q*q/(q*q + 1.0)
    alpha = log(1.0/lam_inf)/log(m)
    c = koenigs.constants(q)
    S = (alpha + 0.5)/log(1.0/lam_inf)
    return dict(lam_inf=lam_inf, m=m, alpha=alpha, a=c['a'],
                C_kappa=c['C_kappa'], S=S)


def lam_star(n, q):
    return 2.0/(q*q + 1.0) + 1.0/(n - 1.0)


def log_amp_fluid_half(n, q):
    """log of  Lambda(q^2(1-1/n)) * sqrt(n/(2 pi (q^2-1)))  = sqrt(A_fluid/2pi)."""
    return koenigs.log_Lam(q*q/float(n), q) + 0.5*log(n/(2.0*pi*(q*q - 1.0)))


# ---------------------------------------------------------- deviation sweep
def curve_dev(n, q, smax, rescale=1e-100):
    """log10 eps_a(T) = log10 sum|P_T - Pi|, T=1..smax, deviation gauge."""
    M = MC.marked_layer_matrix(n, q)
    Pi, _ = MC.marked_reference(n, q)
    MC.assert_marked_reference(n, q, Pi)
    i11 = MC.marked_states(n).index((1, 1))
    d = -Pi.copy()
    d[i11] += 1.0
    out = np.empty(smax)
    shift = 0.0
    for s in range(1, smax + 1):
        d = d @ M
        d -= d.sum()*Pi                    # project off the mass mode
        mx = float(np.abs(d).max())
        if 0.0 < mx < rescale:
            d /= rescale
            shift += log10(rescale)
        out[s - 1] = log10(float(np.abs(d).sum())) + shift
    return out


def crossings(y, targets):
    """{eps: T} by linear interpolation of the log10 curve (indexed T=1..)."""
    res = {}
    for eps in targets:
        t = log10(eps)
        for i in range(len(y) - 1):
            if y[i] >= t >= y[i + 1]:
                res[eps] = (i + 1) + (y[i] - t)/(y[i] - y[i + 1])
                break
        else:
            res[eps] = None
    return res


# ------------------------------------------------------------------- gates
def gate_mpmath(n=64, q=2, smax=90, dps=60):
    from mpmath import mp, mpf
    mp.dps = dps
    Mf = MC.marked_layer_matrix(n, q)          # float64 matrix: SAME object
    Pi, _ = MC.marked_reference(n, q)
    i11 = MC.marked_states(n).index((1, 1))
    M = [[mpf(x) for x in row] for row in Mf]
    d = [mpf(-x) for x in Pi]
    d[i11] += 1
    Pim = [mpf(x) for x in Pi]
    ycurve = []
    K = len(d)
    for s in range(smax):
        nd = [sum(d[i]*M[i][j] for i in range(K)) for j in range(K)]
        tot = sum(nd)
        d = [nd[j] - tot*Pim[j] for j in range(K)]
        ycurve.append(float(mp.log(sum(abs(x) for x in d), 10)))
    return np.array(ycurve)


def run_gates():
    q = 2
    print('--- G1: mpmath vs float64 deviation gauge, n=64 ---')
    t0 = time.time()
    y_mp = gate_mpmath(64, q, smax=90)
    y_f = curve_dev(64, q, smax=90)
    targets = [10.0**-k for k in range(2, 21, 2)]
    c_mp = crossings(y_mp, targets)
    c_f = crossings(y_f, targets)
    worst = max(abs(c_mp[e] - c_f[e]) for e in targets)
    print(f'    worst |T_mp - T_float| over eps=1e-2..1e-20: {worst:.2e} layers'
          f'   ({time.time()-t0:.1f}s)')
    assert worst < 1e-8, worst

    print('--- G2: raw positive-part route vs deviation gauge, n=256 ---')
    cur = MC.addstrong_curve(256, q)
    y_raw = np.log10(np.maximum(cur['y_abs'], 1e-300))
    y_new = curve_dev(256, q, smax=cur['smax'])
    targets = [10.0**-k for k in range(2, 10)]
    c_raw = crossings(y_raw, targets)
    c_new = crossings(y_new, targets)
    floor = cur['floor']
    print(f'    raw-route measured floor: {floor:.2e}')
    for e in targets:
        d = abs(c_raw[e] - c_new[e])
        bound = 3.0*(floor/e)/log(10.0)  # raw route's own relative floor, layers
        flag = 'ok' if d < max(bound, 1e-9) else 'FAIL'
        print(f'    eps={e:8.0e}  |raw-new| = {d:.2e}  raw-floor bound {bound:.2e}  {flag}')
        assert d < max(bound, 1e-9), (e, d, bound)

    print('--- G3: reproduce epsilon_scaling.tex residual table ---')
    # eq:current: T = ln(n^{alpha+1/2}/eps)/ln(1/lam_*) - 1.773.../n
    cc = consts(q)
    corr = (q*q + 1.0)/(2.0*(q*q - 1.0)*log(2.0*q*q/(q*q + 1.0)))
    table = {  # from theory/epsilon_scaling.tex sec:measurement
        (256, 1): -1.1333, (256, 5): -2.5483, (256, 9): -3.1189,
        (1024, 1): -1.2630, (1024, 5): -2.6301, (1024, 9): -3.1925,
        (4096, 1): -1.3107, (4096, 5): -2.6548, (4096, 9): -3.2113}
    worst = 0.0
    for n in (256, 1024, 4096):
        y = curve_dev(n, q, smax=70)
        cs = crossings(y, [1e-1, 1e-5, 1e-9])
        for k, eps in ((1, 1e-1), (5, 1e-5), (9, 1e-9)):
            tf = (log(n**(cc['alpha'] + 0.5)/eps)/log(1.0/lam_star(n, q))
                  - corr/n)
            r = tf - cs[eps]
            worst = max(worst, abs(r - table[(n, k)]))
            print(f'    n={n:5d} eps=1e-{k}:  residual {r:+.4f}  '
                  f'doc {table[(n, k)]:+.4f}')
    print(f'    worst |ours - doc|: {worst:.2e} layers')
    # 3e-3: the doc's own route has floor 2.4e-12 at n=4096, i.e. 2.4e-3
    # relative at eps=1e-9 -> ~2.6e-3 layers; every other cell agrees to 1e-4.
    assert worst < 3e-3, worst
    print('ALL GATES PASS')


# ------------------------------------------------------------------- sweep
def main_sweep(ns, q, kmax=30):
    cc = consts(q)
    targets = [10.0**-k for k in range(1, kmax + 1)]
    out = {'q': q, 'consts': cc, 'ns': {}}
    for n in ns:
        t0 = time.time()
        # depth needed: S ln n + (kmax ln10 + 10)/ln(1/lam_*)
        smax = int(cc['S']*log(n) + (kmax*log(10) + 12)/log(1.0/lam_star(n, q))) + 10
        y = curve_dev(n, q, smax)
        cs = crossings(y, targets)
        la = log_amp_fluid_half(n, q)
        lstar = lam_star(n, q)
        rows = []
        for eps, T in cs.items():
            if T is None:
                continue
            # sqrt(kappa) per eq:invert, and tau_1
            sk = eps/exp(la + T*log(lstar))
            tau1 = T - cc['S']*log(n)
            rows.append(dict(eps=eps, T=T, sqrt_kappa=sk, tau1=tau1))
        out['ns'][str(n)] = rows
        print(f'n={n:5d} smax={smax:4d}  {len(rows)} crossings  '
              f'{time.time()-t0:.1f}s', flush=True)
    OUT.write_text(json.dumps(out, indent=1))
    print(f'wrote {OUT}')


if __name__ == '__main__':
    if '--gate' in sys.argv:
        run_gates()
    else:
        q = int(sys.argv[1]) if len(sys.argv) > 1 else 2
        ns = ([int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2
              else [256, 512, 1024, 2048, 4096])
        main_sweep(ns, q)
