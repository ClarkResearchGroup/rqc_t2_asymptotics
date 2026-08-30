#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` section 0.7's three-part self-check, and section C's `chi^2` bridge,
for `graphs/complete`.

WHY THIS FILE EXISTS.  0.7 lists three readings and says of the third --- *"the
two depth-to-reach slopes stand in the ratio exactly 2"* --- **"Nobody has run
this yet; it is the cheapest outstanding check in this section."**  This family
has the relative and the additive readouts coming out of one propagation over
`n = 8..256`, so all three are free here.  Reading 2 has been run on
`perfect_matching`; readings 1 and 3 are run here for the first time.

THE FORMS BEING CHECKED, restated so the depth arguments are visible --- writing
them at a common argument is the available mistake and it gives the
pointwise-ratio notion twice its true decay rate:

    one-parameter family   D(s)     = A lambda^s
    relative               eps_r(t) = e^{D(t)} - 1        ~  A lambda^t
    additive               Err(T)   = erf(sqrt(D(2T)/2)/2) ~  sqrt(A/2pi) lambda^T

so both have depth slope `ln lambda` --- **one power, not two** --- and the whole
separation between the notions is in the amplitude:
`eps_r/Err -> sqrt(2 pi A)`.

AND THE FAILURE BRANCH OF THIS CHECK IS DANGEROUS, which is why the result is
reported rather than acted on.  0.7: *"a self-check whose failure branch is
'your convention is wrong' is dangerous exactly when its own prediction is
wrong."*  If a slope comes out a clean multiple of a prediction, the prediction
gets checked before any convention is touched.

CARRY THE READOUT WITH THE NUMBER.  `eps_a = 2 max_b TVD_b` here, with the
`(1/2) sum |.|` form of TVD, so `eps_a = max_b sum_O |P[O] - Pi[O]|`.  On this
family both readouts have the same argmax label in the same-sign sector
(`h = 0`, measured in `phase1.py`), so one row serves both and no cross-label
comparison is being smuggled in.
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

from shared import budget as cap                                   # noqa: E402
from families.graphs.complete import chains                        # noqa: E402
from families.graphs.complete import phase1                        # noqa: E402
from families.graphs.complete import amplitude                     # noqa: E402


def curves(n, q=2, sector='same', h=0, eps_stop=1e-12):
    """ `eps_r`, `TVD` and the DIAGONAL ratio for one row, at every depth.

    The diagonal ratio is `K^T(b,b)/pi_b(b) - 1`, and on this family it needs no
    special handling: `b`'s own orbit is `(h, 0)`, whose multiplicity is
    `C(h,h) C(n-h,0) = 1`, so the class mass there IS the per-label probability.

    Support and the ratio follow `phase1.row_curve` -- structural support on the
    log reference, quotient by log SUBTRACTION, `DynamicRangeExceeded` above
    `n ~ 2470` (SP2-a).  The diagonal entry goes the same way: at `n = 2500`,
    `Pi[ib]` is `0.0` and the old `w[ib]/Pi[ib]` returned `inf` or `nan`
    depending on the numerator's own underflow.
    """
    W = chains.orbit_transition_sparse(n, h, q, sector)
    log_pi = chains.log_reference_masses(n, h, q, sector)
    Pi = np.exp(log_pi)
    sup = chains.structural_support(log_pi)
    lc, le, d = chains.support_gate(n, h, sector, log_pi)
    if d > 1e-9:
        raise AssertionError(
            f'support gate failed at n={n} h={h} {sector}: the reference is '
            f'supported on exp({lc:.6f}) labels, the class has exp({le:.6f})')
    ib = int(np.flatnonzero((chains.orbit_states(n, h)[0] == h)
                            & (chains.orbit_states(n, h)[1] == 0))[0])
    w = chains.initial_masses(n, h) - Pi
    Ts, er, tv, dg = [], [], [], []
    for T in range(1, 400*max(n, 4) + 1):
        w = W.T @ w
        w -= w.sum()*Pi
        e = chains.relative_error_row(w, log_pi, sup, n=n)
        Ts.append(T)
        er.append(e)
        tv.append(float(np.abs(w).sum()))          # = 2 * TVD = eps_a for one b
        dg.append(float(np.sign(w[ib])
                        * np.exp(np.log(abs(w[ib])) - log_pi[ib]))
                  if w[ib] != 0.0 else 0.0)
        if e < eps_stop:
            break
    return (np.array(Ts), np.array(er), np.array(tv), np.array(dg))


def stage_selfcheck(ns, verbose=True):
    """ Readings 1 and 2 of 0.7, per `n`, over the band 0.7 names. """
    out = []
    for n in ns:
        lam1, v, _, _ = amplitude.dominant_mode(n, 2, 0)
        A = float(abs(v[0])*np.abs(v).max())
        T, er, ea, dg = curves(n)
        band = np.flatnonzero((er < 1e-1) & (er > 1e-3))
        deep = np.flatnonzero((er < 1e-8) & (er > 1e-10))
        if band.size < 5 or deep.size < 5:
            continue

        def slope(y, idx):
            return float(np.polyfit(T[idx], np.log(y[idx]), 1)[0])

        rec = dict(n=n, q=2, sector='same', h=0, lambda_1=lam1, amplitude=A,
                   ln_lambda_1=float(np.log(lam1)),
                   slope_relative_band=slope(er, band),
                   slope_additive_band=slope(ea, band),
                   slope_relative_deep=slope(er, deep),
                   slope_additive_deep=slope(ea, deep),
                   ratio_band_mean=float((er[band]/ea[band]).mean()),
                   ratio_band_spread=float(
                       np.ptp(er[band]/ea[band])/(er[band]/ea[band]).mean()),
                   ratio_deep_mean=float((er[deep]/ea[deep]).mean()),
                   ratio_deep_spread=float(
                       np.ptp(er[deep]/ea[deep])/(er[deep]/ea[deep]).mean()),
                   sqrt_2piA=float(np.sqrt(2*np.pi*A)))
        out.append(rec)
        if verbose:
            print(f'  n={n:>4}: ln lam_1 {rec["ln_lambda_1"]:+.6f}; slopes '
                  f'(deep) rel {rec["slope_relative_deep"]:+.6f} add '
                  f'{rec["slope_additive_deep"]:+.6f};  eps_r/eps_a = '
                  f'{rec["ratio_deep_mean"]:.4f} (spread '
                  f'{rec["ratio_deep_spread"]:.1e}) vs sqrt(2 pi A) = '
                  f'{rec["sqrt_2piA"]:.4f}, ratio '
                  f'{rec["ratio_deep_mean"]/rec["sqrt_2piA"]:.4f}')
    return out


def stage_slope_ratio(ns, targets=(1e-3, 1e-6), verbose=True):
    """ READING 3, which 0.7 records as never having been run.

    `dT/d ln n` on the relative readout should be exactly twice the additive
    one, for ANY amplitude law, because the additive readout sees `sqrt(A)`.
    It holds only insofar as `lambda_*` has stopped moving with `n`, so at finite
    `n` it is a convergence diagnostic rather than an identity -- and the two
    slopes must be read over a **common window of `n`**, which is what makes it
    a per-pair table rather than one number.
    """
    out = []
    data = {}
    for n in ns:
        T, er, ea, _ = curves(n)
        data[n] = {}
        for tgt in targets:
            data[n][tgt] = (phase1.depth_to_reach(T, er, tgt),
                            phase1.depth_to_reach(T, ea, tgt))
    for a, b in zip(ns[:-1], ns[1:]):
        for tgt in targets:
            (r0, a0), (r1, a1) = data[a][tgt], data[b][tgt]
            if None in (r0, a0, r1, a1):
                continue
            dln = np.log(b/a)
            sr, sa = (r1 - r0)/dln, (a1 - a0)/dln
            rec = dict(n_window=[a, b], target=tgt,
                       slope_relative=float(sr), slope_additive=float(sa),
                       ratio=float(sr/sa))
            out.append(rec)
            if verbose:
                print(f'  n {a:>3}->{b:>3} at eps={tgt:g}: dT/dln n = '
                      f'{sr:9.3f} (relative) / {sa:9.3f} (additive), ratio '
                      f'{sr/sa:.5f}  [prediction: 2]')
    return out


def stage_definition_gate(verbose=True):
    """ Gate MY `eps_a` against `shared.notions`' own definition.

    This file asserts a factor-of-two defect in `PATTERN.md` 0.7, so the
    convention I am asserting it from has to be the project's and not mine.
    `shared.notions` computes `tvd = sum (K-H)^+` per row and
    `additive_error = 2 max_b tvd`; this stage checks my mass-carrying
    `sum_O |P[O] - Pi[O]|` equals that, on the dense `2^n` route, at every
    depth.  Cheap and decisive: if it disagrees the defect report is mine.
    """
    from shared import notions as NN
    from shared import kernels as KK
    from families.graphs.complete import phase0
    out = []
    for n in (6, 8):
        for sector in ('same', 'mixed'):
            Kd = phase0.production_kernel(n, 2, sector)
            H = KK.haar_kernel(n, 2, sector)
            P = np.eye(1 << n)
            T, er, ea, _ = curves(n, 2, sector, 0, eps_stop=-1.0)
            for t in range(1, 7):
                P = P @ Kd
                tvd, pair, diag = NN.row_functionals(P, H)
                b = 0                       # the all-zeros query row
                rec = dict(n=n, q=2, sector=sector, T=t,
                           shared_eps_a_row=float(2.0*tvd[b]),
                           mine=float(ea[t - 1]),
                           shared_pair_row=float(pair[b]),
                           mine_eps_r=float(er[t - 1]))
                rec['d_additive'] = abs(rec['shared_eps_a_row'] - rec['mine'])
                rec['d_relative'] = abs(rec['shared_pair_row']
                                        - rec['mine_eps_r'])
                out.append(rec)
                assert rec['d_additive'] < 1e-12 and rec['d_relative'] < 1e-10, \
                    'my readout is not shared.notions\' readout'
            if verbose:
                sel = [r for r in out if r['n'] == n and r['sector'] == sector]
                print(f'  n={n} {sector:>5}: |mine - shared.notions| over '
                      f'T=1..6 -- additive '
                      f'{max(r["d_additive"] for r in sel):.1e}, relative '
                      f'{max(r["d_relative"] for r in sel):.1e}')
    return out


def stage_repaired_diagnostic(ns, targets=(1e-3, 1e-6, 1e-9), verbose=True):
    """ A replacement for reading 3 that survives an `n`-dependent `lambda_*`.

    WHY READING 3 CANNOT WORK HERE, and the reason is structural rather than
    numerical.  With `T(eps) = [C + ln(1/eps)]/g`, `g = -ln lambda_1`, and
    `C_rel = ln A` against `C_add = (1/2) ln A + const`,

        dT/d ln n  =  (dC/d ln n)/g  +  (C + ln(1/eps)) d(1/g)/d ln n .

    The predicted ratio of exactly 2 comes from the FIRST term alone and needs
    the second to vanish, i.e. `lambda_*` to have stopped moving with `n`.  For
    every `graphs/*` family one layer is one gate, so `g ~ 1.2/n` and
    `d(1/g)/d ln n ~ n/1.2` --- the second term never stops dominating.  So
    reading 3 is **structurally unavailable to any one-gate-per-layer family**,
    and that follows from the depth-normalisation fact 0.7 itself states two
    paragraphs earlier.

    What IS available is the difference rather than the ratio.  The `g` in the
    denominator is common, so

        (T_rel(eps) - T_add(eps)) * (-ln lambda_1)  =  ln (eps_r/Err)

    exactly, for every `eps` and every `n`, with no requirement on `lambda_*`.
    Under 0.7's form the right-hand side is `ln sqrt(2 pi A)`.  This stage
    measures the left-hand side and prints BOTH candidate right-hand sides,
    because that is also what settles the factor of two in reading 2.
    """
    out = []
    for n in ns:
        lam1, v, _, _ = amplitude.dominant_mode(n, 2, 0)
        A = float(abs(v[0])*np.abs(v).max())
        g = -np.log(lam1)
        T, er, ea, _ = curves(n)
        for tgt in targets:
            Tr = phase1.depth_to_reach(T, er, tgt)
            Ta = phase1.depth_to_reach(T, ea, tgt)
            if Tr is None or Ta is None:
                continue
            lhs = float((Tr - Ta)*g)
            rec = dict(n=n, q=2, target=tgt, amplitude=A,
                       measured=lhs,
                       ln_sqrt_2piA=float(np.log(np.sqrt(2*np.pi*A))),
                       ln_half_sqrt_2piA=float(
                           np.log(np.sqrt(2*np.pi*A)/2)))
            rec['residual_vs_full'] = lhs - rec['ln_sqrt_2piA']
            rec['residual_vs_half'] = lhs - rec['ln_half_sqrt_2piA']
            out.append(rec)
            if verbose:
                print(f'  n={n:>4} eps={tgt:g}: (T_rel-T_add)(-ln lam_1) = '
                      f'{lhs:.6f};  ln sqrt(2 pi A) = '
                      f'{rec["ln_sqrt_2piA"]:.6f} (residual '
                      f'{rec["residual_vs_full"]:+.4f});  '
                      f'ln[sqrt(2 pi A)/2] = '
                      f'{rec["ln_half_sqrt_2piA"]:.6f} (residual '
                      f'{rec["residual_vs_half"]:+.4f})')
    return out


def stage_chi2_bridge(ns, verbose=True):
    """ Section C Phase 1b: `eps_a(T) <= sqrt(eps_r^diag(2T))`, as an assertion.

    WHAT IT CAN AND CANNOT CATCH, so the green tick is not overread.  It catches
    a **transposed applier**, and that is the whole list.  It provably cannot
    catch a dropped class multiplicity (that under-reports the left side, and an
    under-report satisfies an upper bound trivially) and it is blind to a wrong
    reference row that sits on both sides.  `gate.py` runs the positive guards
    for those two.
    """
    out = []
    for n in ns:
        T, er, ea, dg = curves(n)
        worst, at = -np.inf, None
        for i, t in enumerate(T):
            j = 2*t - 1
            if j >= len(T):
                break
            rhs = np.sqrt(abs(dg[j]))
            if ea[i] <= 0 or rhs <= 0:
                continue
            slack = float(ea[i]/rhs)
            if slack > worst:
                worst, at = slack, int(t)
        rec = dict(n=n, q=2, sector='same', h=0,
                   worst_ratio_lhs_over_rhs=worst, at_depth=at,
                   holds=bool(worst <= 1.0))
        out.append(rec)
        if verbose:
            print(f'  n={n:>4}: max over T of eps_a(T)/sqrt(chi2_diag(2T)) = '
                  f'{worst:.6f} at T={at}  '
                  f'{"HOLDS" if rec["holds"] else "VIOLATED"}')
        assert rec['holds'], 'the chi^2 bridge fails -- suspect a transposed applier'
    return out


def main():
    t0 = time.time()
    ns = [int(x) for x in (sys.argv[1:] or ['8', '12', '16', '24', '32', '48',
                                            '64', '96', '128'])]
    print(f'PREDICT: one n+1-state sparse depth curve per n, run to 1e-12 '
          f'(~2x the Phase 1 depth), largest n={max(ns)}. The chi^2 stage '
          f'reuses the same curves. Seconds. Cap {cap.CAP_SECONDS:.0f} s.')
    with cap.capped():
        print('\ngate: my eps_a and eps_r ARE shared.notions\' definitions')
        dg = stage_definition_gate()
        print('\n0.7 readings 1 and 2 -- slopes, and eps_r/eps_a against '
              'sqrt(2 pi A)')
        sc = stage_selfcheck(ns)
        print('\n0.7 reading 3 -- the slope ratio. NOT PREVIOUSLY RUN ANYWHERE')
        sr = stage_slope_ratio(ns)
        print('\nreading 3, REPAIRED for an n-dependent lambda_*')
        rp = stage_repaired_diagnostic([16, 32, 64, 128])
        print('\nsection C Phase 1b -- the chi^2 bridge')
        ch = stage_chi2_bridge(ns)
    rec = dict(family='graphs/complete', q=2,
               generated_by='families/graphs/complete/readouts.py',
               cost_seconds=round(time.time() - t0, 2),
               definition_gate=dg,
               selfcheck=sc, slope_ratio=sr, repaired=rp,
               chi2_bridge=ch)
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, 'reference', 'readouts.json')
    with open(path, 'w') as f:
        json.dump(rec, f, indent=1)
    print(f'\nwrote {path}  ({rec["cost_seconds"]} s)')


if __name__ == '__main__':
    main()
