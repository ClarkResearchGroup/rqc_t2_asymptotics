#!/usr/bin/env python3
"""
constants.py -- the five a-priori constants of the tree's T2 chain at one q >= 2:
    mu, w_R, a_R   (root sector, engine geometry 'root', cost mode 1, no forced region)
    nu2, omega     (canopy, geometry 'canopy', level <= 3 forced then repriced by amplitude)
Each eigenvalue comes with its Rayleigh-Ritz upper bound (rigorous) and an extrapolated
estimate (heuristic error); f(0)^2 functionals with an extrapolated estimate (heuristic);
a_R = sqrt(w_R) * E_pi|f1| with E_pi|f1| by Monte Carlo (root_local_mc.py) on a smaller
truncation (|E|G| - E|G'|| <= ||G - G'||_2).
Usage: python constants.py q [tmax_root] [tmax_canopy] [mc_samples]
"""
import sys, os, json, math, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import io
import numpy as np
import engine as E, solve as S, trace as T, analyze as A


def quick_E0(q, geo, full):
    ex = E.Explorer(q, geo, full=full)
    ex.grow(3000)
    r, _ = S.solve(ex)
    return r['lam']


def traced(geo, q, tmax, **kw):
    buf = io.StringIO()
    T.run(geo, q, tmax, out=buf, **kw)
    return [json.loads(l) for l in buf.getvalue().splitlines()]


def main(q, tmax_root=300, tmax_can=300, Ns=1e6):
    res = {}
    E0 = quick_E0(q, 'root', 0)
    L = traced('root', q, tmax_root, mode=1, E0=E0, full=0)
    up, est, err = A.lam_extrap(L)
    w, werr = A.f0_extrap(L)
    res.update(mu=est, mu_err=err, mu_upper=up, w_R=w, w_R_err=werr, root_N=L[-1]['N'])
    E0 = quick_E0(q, 'canopy', 3)
    L = traced('canopy', q, tmax_can, mode=1, E0=E0, full=3, two_phase=1)
    up, est, err = A.lam_extrap(L)
    om, omerr = A.f0_extrap(L)
    res.update(nu2=est, nu2_err=err, nu2_upper=up, omega=om, omega_err=omerr, canopy_N=L[-1]['N'])
    if Ns > 0:
        import root_local_mc as MC
        ex = E.Explorer(q, 'root', mode=1, E0=res['mu'], full=0)
        ex.grow(60000)
        r, y = S.solve(ex)
        fn = os.path.join(HERE, 'results', f'snap_const_q{q:g}.npz')
        T.save_snapshot(ex, ex.n, y, fn)
        snap = dict(np.load(fn)); snap['q'] = float(snap['q'])
        m = MC.mc(snap, int(Ns), None, 0, tmax=1e9)
        trunc = r['resid'] / max(1e-3, 0.5)          # ||G - G_exact||_2 <~ resid / gap
        Eabs, Eerr = m['E_abs'], 2 * m['se'] + trunc
        res.update(E_abs_f1=Eabs, E_abs_f1_err=Eerr, a_R=math.sqrt(res['w_R']) * Eabs,
                   a_R_err=math.sqrt(res['w_R']) * Eerr + Eabs * res['w_R_err'] / (2 * math.sqrt(res['w_R'])))
    return res


if __name__ == '__main__':
    q = float(sys.argv[1])
    a = [float(x) for x in sys.argv[2:]]
    t0 = time.process_time()
    r = main(q, *a)
    r['cpu'] = round(time.process_time() - t0, 1)
    print(json.dumps(r, indent=1))
