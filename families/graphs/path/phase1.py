#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 1.1 and 1.2 for `graphs/path`: the exact weak-relative-error
curve, how far it reaches, and whether the asymptotic regime has appeared.

No approximation is introduced anywhere in this file.

SECTOR.  Same-sign only.  `relative_weak` *is* the same-sign sector by
definition (`PATTERN.md` section 0.1), so this is the notion's scope and not a
restriction being smuggled in.  The mixed sector is `relative_strong`'s problem
and is deferred with the rest of section D.

THE GAUGE, AND WHY THE ADDITIVE ONE (`PATTERN.md` section 0.6 item 6).  We carry
the deviation `w_b = R_b - pi_b` rather than the row, so the one subtraction
against the reference happens ONCE, exactly, in the initial condition, instead
of once per depth against an already-decayed row.  `R_b` and `pi` agree to
`1e-12` by depth ~25 here, so a functional of the deviation read off `R_b` is a
catastrophic cancellation.

Of the two gauges the item offers, the ADDITIVE one is the right choice here for
a reason that is not the usual one.  The usual reason is that the ratio gauge
needs `A6`, which fails for brickwork -- but `A6` holds at every depth on this
family (measured, `phase0.stage_oracles`), so that argument does not apply.  The
reason it is still right: the ratio-gauge recursion is `u -> K u`, with `K`
acting as a map on FUNCTIONS, and `shared.kernels.apply_layer` carries ROWS.
Using it for the function direction would need a transposed applier -- which is
section 0.6 item 1's error, measured on this family at exactly `0.00e+00` on
every diagonal readout (`reference/phase0.json`).  The additive recursion
`w_{t+1} = w_t K` is the row direction, needs only `pi K = pi`, and uses the
audited applier unchanged.  **Reaching for the conditionally-licensed gauge and
writing a new applier to use it would have traded a real assumption for a silent
bug.**

THE REPROJECTION IS NOT A MICRO-OPTIMISATION.  `w . 1 = 0` is exact in exact
arithmetic and not in floating point: `pi` itself is known only to `eps_mach`, so
each step injects an `O(eps_mach)` component along the stationary direction, and
that component is multiplied by `lambda = 1` every step -- alone among the modes
it never decays.  The guard is one line, `w -= w.sum() * pi`, and without it the
curve flattens onto a CLEAN CONSTANT which passes the plateau test.  A too-clean
plateau is a symptom, not a reassurance.

READOUT.  `eps_r = max over b, a  |R_b(a)/pi_b(a) - 1| = max |w_b(a)| / pi_b(a)`,
over the full pair set within each parity class.  **Not** the diagonal: the
diagonal collapse needs `A1''`, whose status on this family is undeclared, and
the pair max is affordable at these sizes, so nothing is assumed that can simply
be computed.  Both are recorded, and their ratio is the collapse being TESTED.
"""

import json
import os
import sys
import time

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from shared import budget                                          # noqa: E402
from shared import kernels as K                                    # noqa: E402
from shared import notions as N                                    # noqa: E402
from families.graphs.path import ensemble                          # noqa: E402

EPS_TARGETS = (1e-1, 1e-2, 1e-3)

#: How far above the roundoff floor a value must sit to be usable.  Argmax
#: labels and tie counts are invalid anywhere below it: every class ties at
#: roundoff, so a bare argmax reports index order as a finding.
FLOOR_MARGIN = 100.0


def lambda_1(n, q):
    """ The subdominant eigenvalue IN CLOSED FORM -- no eigensolve, at any `n`.

    `1 - e_1` with `e_k = (1 - 2c cos(k pi/n))/(n-1)`, `c = q/(q^2+1)`; the
    `|S| = 1` case of the free-fermion spectrum -- the proposition of that name
    in `theory_working_notes.tex` (`prop:ff`); the eigenvalue itself is boxed in
    `theory.tex` under "Dominant eigenspace".
    Verified there as a whole-multiset match to `2.9e-14` for `q in {2,3}`,
    `n = 4..12`.  Used here only to normalise the plateau test, so the curve
    itself never depends on it.
    """
    c = q/(q*q + 1.0)
    return 1.0 - (1.0 - 2.0*c*np.cos(np.pi/n))/(n - 1.0)


def curve(n, q, max_depth=4000, stop_at=1e-4, deadline=None):
    """ The exact `eps_r(T)` curve, every depth, in the additive gauge.

    Returns `(depths, eps_pair, eps_diag, tvd)`.  Runs until `eps_r < stop_at`
    or `max_depth`, whichever first -- `PATTERN.md` rule 10, don't scan deep:
    past the crossing every notion is pure `lambda_*^T` and tells you nothing.
    """
    Nl = 1 << n
    par = np.bitwise_count(np.arange(Nl, dtype=np.int64)) & 1
    pis = [K.stationary(n, q, 'same', p) for p in (0, 1)]
    #: `pi_b` per row, per `A7`: TWO references, one per parity block. Reaching
    #: for "the" stationary measure is wrong in this sector.
    pib = np.stack([pis[par[b]] for b in range(Nl)])            # (rows, labels)

    # initial condition: the ONE exact subtraction.
    W = (np.eye(Nl) - pib)                                       # w_b(a)
    S = np.ascontiguousarray(W.T).reshape((2,)*n + (Nl,))        # columns = rows

    support = pib > 0
    pib_safe = np.where(support, pib, 1.0)
    depths, ep, ed, tv = [], [], [], []
    for T in range(1, max_depth + 1):
        S = K.apply_layer(S, ensemble.layers(n), q, 'same')
        W = S.reshape(Nl, Nl).T
        # reproject: w . 1 = 0, exactly, every step.  See the module docstring.
        drift = W.sum(axis=1)
        W -= drift[:, None]*pib
        S = np.ascontiguousarray(W.T).reshape((2,)*n + (Nl,))

        ratio = np.where(support, np.abs(W)/pib_safe, 0.0)
        depths.append(T)
        ep.append(float(ratio.max()))
        ed.append(float(np.abs(np.diag(ratio)).max()))
        tv.append(float(np.maximum(W, 0.0).sum(axis=1).max()))
        if ep[-1] < stop_at:
            break
        if deadline is not None and budget.remaining(deadline) < 5.0:
            break
    return (np.array(depths), np.array(ep), np.array(ed), np.array(tv))


def floor_and_plateau(n, q, depths, eps):
    """ `PATTERN.md` section 0.6 item 6: BOTH guards, always.

    Returns the largest depth whose value is usable, plus the diagnostics.
    The plateau is primary: roundoff is not monotone in depth and can drift back
    above a bare floor while remaining pure noise, whereas a surviving
    stationary component is a CLEAN CONSTANT and passes the plateau test -- so a
    too-clean plateau is a symptom, not a reassurance.
    """
    floor = N.row_functional_floor(n)
    usable = eps > FLOOR_MARGIN*floor
    lam = lambda_1(n, q)
    scaled = eps/lam**depths                    # flat <=> single exponential
    tail = slice(max(0, len(eps) - 20), len(eps))
    drift = (float(np.ptp(scaled[tail])/np.abs(np.median(scaled[tail])))
             if len(eps) > 5 else float('nan'))
    return dict(floor=floor, floor_margin=FLOOR_MARGIN,
                last_usable_depth=int(depths[usable][-1]) if usable.any() else 0,
                min_eps_kept=float(eps[usable].min()) if usable.any() else None,
                plateau_relative_drift_last20=drift,
                plateau_scaled_median=float(np.median(scaled[tail])))


def depth_to_reach(depths, eps, target):
    """ First depth with `eps <= target`, linearly interpolated in `log eps`.

    Interpolated because the deliverable's currency is layers and a depth
    quantised to integers puts a `+-0.5`-layer staircase into every slope.
    Returns `None` if the curve never reaches the target -- reported as a
    missing row, never as the last depth.
    """
    hit = np.where(eps <= target)[0]
    if len(hit) == 0 or hit[0] == 0:
        return None
    j = hit[0]
    y0, y1 = np.log(eps[j-1]), np.log(eps[j])
    t = (np.log(target) - y0)/(y1 - y0)
    return float(depths[j-1] + t*(depths[j] - depths[j-1]))


def stage_reach(ns, q=2, verbose=True, deadline=None, out_path=None):
    """ Phase 1.1: run the general `2^n` route across `n`, cheapest first,
    checkpointing after every `n` so a 120 s window always yields rows. """
    rows = []
    for n in ns:
        if deadline is not None and budget.remaining(deadline) < 10.0:
            if verbose:
                print(f'  [checkpoint] stopping before n={n}: '
                      f'{budget.remaining(deadline):.0f}s left')
            break
        t0 = time.time()
        depths, ep, ed, tv = curve(n, q, deadline=deadline)
        fp = floor_and_plateau(n, q, depths, ep)
        rec = dict(n=n, q=q, sector='same', route='dense_2n_deviation',
                   max_depth_run=int(depths[-1]),
                   eps_at_max_depth=float(ep[-1]),
                   lambda_1_closed_form=lambda_1(n, q),
                   collapse_ratio_max=float(np.max(ep/np.where(ed > 0, ed, 1))),
                   cost_seconds=round(time.time() - t0, 3), **fp)
        for tgt in EPS_TARGETS:
            rec[f'T_reach_{tgt:g}'] = depth_to_reach(depths, ep, tgt)
        rows.append(rec)
        if verbose:
            reach = '  '.join(
                f'{t:g}:{rec[f"T_reach_{t:g}"]:.2f}'
                if rec[f'T_reach_{t:g}'] is not None else f'{t:g}:--'
                for t in EPS_TARGETS)
            print(f'  n={n:2d}: depths 1..{depths[-1]}, T_reach {reach}, '
                  f'plateau drift {fp["plateau_relative_drift_last20"]:.2e}, '
                  f'pair/diag {rec["collapse_ratio_max"]:.4f}, '
                  f'{rec["cost_seconds"]:.1f}s')
        if out_path:
            with open(out_path, 'w') as f:
                json.dump(rows, f, indent=1, sort_keys=True)
    return rows


def stage_slopes(rows, verbose=True):
    """ Phase 1.2: is the asymptotic regime here?

    `PATTERN.md` asks for `dT/d ln n`, fitted over the largest half-decade, and
    says the three `eps` slopes AGREEING is the test.  **`dT/dn` is reported
    beside it**, because agreement of the three slopes says the family has *a*
    common scaling and says nothing about which functional form it is -- and on
    this family the closed-form gap is `Theta(1/n)`, so `T ~ n` is what the
    spectrum predicts and `T ~ ln n` is what the step's coordinate assumes.
    Reporting only the fit the step names would hide that in a number.
    """
    out = {}
    ns = np.array([r['n'] for r in rows], float)
    for tgt in EPS_TARGETS:
        key = f'T_reach_{tgt:g}'
        T = np.array([r[key] if r[key] is not None else np.nan for r in rows])
        ok = np.isfinite(T)
        if ok.sum() < 3:
            out[f'{tgt:g}'] = dict(note='fewer than 3 usable sizes')
            continue
        half = ns[ok] >= ns[ok].max()/np.sqrt(10.0)   # largest half-decade
        if half.sum() < 3:
            half = np.ones(ok.sum(), bool)
        x_log, x_lin, y = np.log(ns[ok])[half], ns[ok][half], T[ok][half]
        s_log = float(np.polyfit(x_log, y, 1)[0])
        s_lin = float(np.polyfit(x_lin, y, 1)[0])
        r_log = float(np.corrcoef(x_log, y)[0, 1])
        r_lin = float(np.corrcoef(x_lin, y)[0, 1])
        out[f'{tgt:g}'] = dict(slope_dT_dlnn=s_log, slope_dT_dn=s_lin,
                               r_lnn=r_log, r_n=r_lin,
                               fitted_over_n=[float(x_lin.min()),
                                              float(x_lin.max())])
        if verbose:
            print(f'  eps={tgt:g}: dT/d ln n = {s_log:8.3f} (r={r_log:.5f})   '
                  f'dT/dn = {s_lin:7.3f} (r={r_lin:.5f})   '
                  f'fitted over n in [{x_lin.min():.0f}, {x_lin.max():.0f}]')
    got = [out[f'{t:g}'].get('slope_dT_dlnn') for t in EPS_TARGETS]
    got = [g for g in got if g is not None]
    if len(got) >= 2:
        spread = (max(got) - min(got))/abs(np.mean(got))
        out['slope_agreement_relative_spread_lnn'] = float(spread)
        lin = [out[f'{t:g}']['slope_dT_dn'] for t in EPS_TARGETS
               if 'slope_dT_dn' in out[f'{t:g}']]
        out['slope_agreement_relative_spread_n'] = float(
            (max(lin) - min(lin))/abs(np.mean(lin)))
        if verbose:
            print(f'  three-slope relative spread: {spread:.3f} in ln n, '
                  f'{out["slope_agreement_relative_spread_n"]:.3f} in n '
                  f'(PATTERN 1.2 wants ~0.01)')
    return out


def run(ns=(4, 5, 6, 7, 8, 9, 10), q=2, verbose=True):
    deadline = budget.hard_cap()
    # cost model: one layer costs (n-1) * 2^n * (rows = 2^n) and the depth to
    # reach 1e-3 grows like n.  Calibrated on measured 55.8 ms/layer at n=10.
    est = sum(55.8e-3*((n - 1)/9)*(4.0**(n - 10))*(40*n) for n in ns)
    token = budget.predict('graphs/path Phase 1.1 + 1.2', max(est, 1.0), ns=list(ns))
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    os.makedirs(d, exist_ok=True)
    if verbose:
        print('== Phase 1.1: exact curve, additive deviation gauge, all rows ==')
    rows = stage_reach(ns, q, verbose, deadline,
                       out_path=os.path.join(d, 'path__relative_weak__same.json'))
    if verbose:
        print('== Phase 1.2: has the asymptotic regime appeared? ==')
    slopes = stage_slopes(rows, verbose)
    b = budget.check(token)
    return dict(family='graphs/path', sector='same', notion='relative_weak',
                q=q, route='dense_2n_deviation', status='[V]',
                generated_by='families/graphs/path/phase1.py', code_version=1,
                interpreter=sys.executable, budget=b, reach=rows, slopes=slopes)


if __name__ == '__main__':
    res = run()
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    p = os.path.join(d, 'phase1.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\n-> {p}')
