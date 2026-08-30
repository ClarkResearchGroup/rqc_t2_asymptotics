#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The gate for the reduced route: `chains.py` against the dense `2^n` route.

*A fast wrong number is the cheapest thing to produce here.*  Nothing in
`chains.py` may be quoted before this file passes, and the comparison is on the
readouts a wrong multiplicity would corrupt -- **class masses and TVD** -- not
only on the transition matrix.

WHAT IS COMPARED, AND WHY EACH ONE.
  1. `W` itself against the dense kernel aggregated over orbits.  Catches a
     miscounted pair category.
  2. The orbit MASSES at every depth, against the dense row aggregated over
     orbits.  Catches a wrong initial condition or a transposed applier.
  3. The within-orbit SPREAD of the dense row.  This is the licence, measured:
     if the dense row were not constant on `Stab(b)`-orbits the lumping would be
     illegal however well the masses agreed.
  4. `TVD` and `eps_r` from both routes.  The readouts that are actually quoted.
  5. Total mass 1 at every depth, and `sum_O m(O) = 2^n`.  The two guards that
     fire on a dropped multiplicity, per correctness audit C1 Class 1 -- an
     upper-bound assertion provably cannot.
  6. Detailed balance of the lumped kernel against the lumped reference.

  7. The SUPPORT CONVENTION, at sizes where it bites (`stage_support_walls`).
     Everything above runs at n = 6, 8, where every linear mask this family has
     used is inert -- so `stage_compare` can show the support test agrees with
     the dense route and cannot show that the test matters.  And note what
     `stage_compare` now does that it did not: it gives the two sides
     **different** support tests, one per provenance (`PATTERN.md` 0.6 item 2),
     where it used to give both the same `rtol = 1e-12` mask and therefore
     agreed with itself about a mask that moves the reduced answer 145.9x at
     n = 400.  A comparison is only a check if the two sides can disagree.

AND THE GATE IS GIVEN TEETH (`PATTERN.md` rule 15).  `stage_teeth` runs the
reduced route with the multiplicities dropped -- the exact C1 Class 1
corruption, the one that "under-reports and passes every upper-bound assertion"
-- and records which guards fire and by how much.  A gate never seen to fail has
not been shown to be a gate.

COST, predicted before running.  The dense side is `C(n,2) * 2^n` per depth over
`2^n` label columns: at `n = 8` that is `28 * 256` element-ops per depth per
column, times 256 columns, times 6 depths, times 2 sectors -- under a second in
practice, and `phase0.py` already ran the same object at `n = 8`.  The reduced
side is `(h+1)(n-h+1) <= 25` states.  Nothing here is near the cap.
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

from shared import kernels as K                                    # noqa: E402
from shared import notions as N                                    # noqa: E402
from shared import budget as cap                                   # noqa: E402
from families.graphs.complete import chains                        # noqa: E402
from families.graphs.complete import phase0                        # noqa: E402

DEPTHS = (1, 2, 3, 4, 5, 6)
SIZES = (6, 8)


def tol(n):
    return 64.0*N.row_functional_floor(n)


def orbit_index(n, h):
    """ `label -> orbit index`, for the representative `b` = the label whose
    top `h` bits are 1.  `k` counts `a`'s ones inside `b`'s ones, `l` inside
    `b`'s zeros. """
    Nl = 1 << n
    a = np.arange(Nl)
    hi = (a >> (n - h)) if h else np.zeros(Nl, dtype=int)
    lo = a & ((1 << (n - h)) - 1) if h < n else np.zeros(Nl, dtype=int)
    k = np.bitwise_count(hi.astype(np.int64))
    l = np.bitwise_count(lo.astype(np.int64))
    return k*(n - h + 1) + l, k, l


def stage_compare(verbose=True):
    out = []
    for n in SIZES:
        q = 2
        for sector in K.SECTORS:
            dense = {}
            Kd = phase0.production_kernel(n, q, sector)
            P = np.eye(1 << n)
            for T in range(1, max(DEPTHS) + 1):
                P = P @ Kd
                if T in DEPTHS:
                    dense[T] = P.copy()
            for h in range(n + 1):
                b = ((1 << h) - 1) << (n - h)
                oi, _, _ = orbit_index(n, h)
                S = (h + 1)*(n - h + 1)
                W = chains.orbit_transition(n, h, q, sector)
                log_pi = chains.log_reference_masses(n, h, q, sector)
                Pi = np.exp(log_pi)
                logm = chains.log_multiplicities(n, h)
                red = chains.propagate(n, h, q, sector, DEPTHS)
                # the dense kernel aggregated over orbits: W_dense[O, O']
                rep = np.array([np.flatnonzero(oi == s)[0] for s in range(S)])
                Wd = np.zeros((S, S))
                np.add.at(Wd.T, oi, Kd[rep].T)
                dW = float(np.abs(Wd - W).max())
                # the Haar reference, aggregated the same way
                Hrow = K.haar_row(n, q, sector, b)
                Pid = np.zeros(S)
                np.add.at(Pid, oi, Hrow)
                dPi = float(np.abs(Pid - Pi).max())
                dm = float(np.abs(np.exp(logm)
                                  - np.bincount(oi, minlength=S)).max())
                for T in DEPTHS:
                    row = dense[T][b]
                    Pd = np.zeros(S)
                    np.add.at(Pd, oi, row)
                    # (3) the licence: is the dense row constant on orbits?
                    mean = Pd[oi]/np.bincount(oi, minlength=S)[oi]
                    spread = float(np.abs(row - mean).max())
                    dP = float(np.abs(Pd - red[T]).max())
                    tvd_d = 0.5*float(np.abs(row - Hrow).sum())
                    tvd_r = chains.tvd(red[T], Pi)
                    # TWO SUPPORT TESTS, ONE PER PROVENANCE, AND THAT IS THE
                    # POINT (SP2-b).  This stage used to apply the SAME
                    # `rtol = 1e-12` mask to both sides, so the two could not
                    # disagree about support however wrong either was -- and at
                    # n = 400 that mask moves the reduced answer by 145.9x.  A
                    # comparison is only a check if the two sides can disagree.
                    # `PATTERN.md` 0.6 item 2 picks the test by where the
                    # reference came from: `Hrow` is TRACED FROM THE KERNEL, so
                    # a relative tolerance (its exact zeros sit at +-1e-17);
                    # `Pi` is a CLOSED FORM, so structural support on the logs.
                    sup_d = Hrow > 1e-12*Hrow.max()
                    sup_r = chains.structural_support(log_pi)
                    er_d = float(np.abs(row[sup_d]/Hrow[sup_d] - 1.0).max())
                    er_r = chains.relative_error_row(red[T] - Pi, log_pi,
                                                     sup_r, n=n)
                    # ... and then the two INDEPENDENT support sets are
                    # compared, which is the assertion the shared mask made
                    # impossible.  Aggregate the dense one to orbits; `Hrow` is
                    # constant on orbits, so `any` and `all` must coincide and
                    # that is asserted too rather than assumed.
                    any_d = np.zeros(S, dtype=bool)
                    all_d = np.ones(S, dtype=bool)
                    np.logical_or.at(any_d, oi, sup_d)
                    np.logical_and.at(all_d, oi, sup_d)
                    assert np.array_equal(any_d, all_d), \
                        (f'dense support is not constant on orbits at n={n} '
                         f'{sector} h={h} -- the lumping licence is violated')
                    d_sup = int(np.count_nonzero(any_d != sup_r))
                    lc, le, d_count = chains.support_gate(n, h, sector, log_pi,
                                                          logm)
                    assert d_sup == 0, \
                        (f'the two routes disagree about SUPPORT at n={n} '
                         f'{sector} h={h}: {d_sup} of {S} orbits, dense '
                         f'{int(any_d.sum())} vs closed-form '
                         f'{int(sup_r.sum())}')
                    assert d_count < 1e-9, \
                        (f'support count gate: reference supported on '
                         f'exp({lc:.6f}) labels, class has exp({le:.6f})')
                    rec = dict(n=n, q=q, sector=sector, h=h, T=T,
                               d_support_orbits=d_sup,
                               n_support_dense=int(any_d.sum()),
                               n_support_reduced=int(sup_r.sum()),
                               log_support_count=lc, log_class_size=le,
                               d_transition=dW, d_reference=dPi,
                               d_multiplicity=dm, d_masses=dP,
                               within_orbit_spread=spread,
                               tvd_dense=tvd_d, tvd_reduced=tvd_r,
                               d_tvd=abs(tvd_d - tvd_r),
                               eps_r_dense=er_d, eps_r_reduced=er_r,
                               d_eps_r=abs(er_d - er_r),
                               mass_sum=float(red[T].sum()),
                               tol=tol(n))
                    rec['d_eps_r_relative'] = (abs(er_d - er_r)
                                               / max(1.0, abs(er_d)))
                    out.append(rec)
                    # `eps_r` is compared RELATIVELY and everything else
                    # absolutely, and that is not a loosened constant.  The
                    # masses are probabilities of size <= 1 known to `2^n
                    # eps_mach`; `eps_r` is their ratio to a reference whose
                    # smallest supported class mass is `3.0e-5` at n=8, so it
                    # reaches 3.3e3 and an ABSOLUTE tolerance on it is a
                    # tolerance on a different object.  Measured: n=8, same,
                    # h=8, T=1 gives `eps_r = 3288.6` from both routes and they
                    # differ by 4.5e-12 -- a relative 1.4e-15, i.e. clean, and
                    # an absolute 4.5e-12, i.e. a fail against `tol(8)=3.6e-12`.
                    worst = max(dW, dPi, dm, dP, spread, abs(tvd_d - tvd_r),
                                rec['d_eps_r_relative'])
                    assert worst < tol(n), \
                        (f'reduced route disagrees with dense at n={n} '
                         f'{sector} h={h} T={T}: {worst:.2e} > {tol(n):.1e}')
                    assert abs(red[T].sum() - 1.0) < 1e-12, 'mass leak'
            if verbose:
                sel = [r for r in out if r['n'] == n and r['sector'] == sector]
                print(f'  n={n} {sector:>5}: worst over h=0..{n}, T=1..6 -- '
                      f'W {max(r["d_transition"] for r in sel):.1e}  '
                      f'masses {max(r["d_masses"] for r in sel):.1e}  '
                      f'spread {max(r["within_orbit_spread"] for r in sel):.1e}  '
                      f'TVD {max(r["d_tvd"] for r in sel):.1e}  '
                      f'eps_r(rel) '
                      f'{max(r["d_eps_r_relative"] for r in sel):.1e}  '
                      f'(tol {tol(n):.1e})')
    return out


def stage_structure(verbose=True):
    """ The two structural guards, plus the family's own structure claims. """
    out = []
    for n in SIZES:
        q = 2
        for sector in K.SECTORS:
            for h in range(n + 1):
                logm = chains.log_multiplicities(n, h)
                cover = float(np.exp(logm).sum())
                db = chains.detailed_balance_residual(n, h, q, sector)
                W = chains.orbit_transition(n, h, q, sector)
                # bandwidth in the Hamming weight w = k+l: the one-gate rule
                # makes it 2 in same-sign and 1 in mixed.
                ks, ls = chains.orbit_states(n, h)
                w = ks + ls
                nz = np.abs(W) > 1e-15
                band = int(np.abs(w[None, :] - w[:, None])[nz].max())
                out.append(dict(n=n, q=q, sector=sector, h=h,
                                orbit_count=int(ks.size),
                                mass_cover=cover, target=float(1 << n),
                                detailed_balance=db, weight_bandwidth=band))
                assert abs(cover - (1 << n)) < 1e-6*(1 << n), \
                    'the orbit decomposition does not cover the space'
                assert db < 1e-13, f'lumped chain not reversible: {db:.2e}'
            if verbose:
                sel = [r for r in out if r['n'] == n and r['sector'] == sector]
                print(f'  n={n} {sector:>5}: sum_O m(O) = 2^n to '
                      f'{max(abs(r["mass_cover"]-r["target"]) for r in sel):.1e}, '
                      f'detailed balance <= '
                      f'{max(r["detailed_balance"] for r in sel):.1e}, '
                      f'weight bandwidth = '
                      f'{sorted(set(r["weight_bandwidth"] for r in sel))}')
    return out


def stage_teeth(verbose=True):
    """ Corrupt the reduced route on purpose: DROP THE MULTIPLICITIES.

    This is correctness audit C1 Class 1 verbatim -- carry per-representative
    values and sum over classes without reweighting.  The point is to record
    WHICH guards fire and by how much.

    **The direction is measured, never assumed (SP2-j).**  An earlier version
    said the corruption "under-reports and therefore passes every upper-bound
    assertion".  The second clause is sound where the first holds; the first is
    withdrawn -- on `graphs/star` at n=8 it over-reports in same-sign.  So this
    stage records the direction as a field instead of asserting it, and the
    guard it asserts is the one that is direction-blind: total mass.
    """
    out = []
    n, q = 6, 2
    for sector in K.SECTORS:
        Kd = phase0.production_kernel(n, q, sector)
        for h in (0, 2, 3):
            b = ((1 << h) - 1) << (n - h)
            oi, _, _ = orbit_index(n, h)
            S = (h + 1)*(n - h + 1)
            Pi = chains.reference_masses(n, h, q, sector)
            m = np.bincount(oi, minlength=S).astype(float)
            red = chains.propagate(n, h, q, sector, DEPTHS)
            Hrow = K.haar_row(n, q, sector, b)
            P = np.eye(1 << n)
            for T in range(1, max(DEPTHS) + 1):
                P = P @ Kd
                if T not in DEPTHS:
                    continue
                true_tvd = 0.5*float(np.abs(P[b] - Hrow).sum())
                bad_P, bad_Pi = red[T]/m, Pi/m       # representatives, not mass
                bad_tvd = 0.5*float(np.abs(bad_P - bad_Pi).sum())
                rec = dict(n=n, q=q, sector=sector, h=h, T=T,
                           corruption='multiplicities_dropped',
                           true_tvd=true_tvd, corrupted_tvd=bad_tvd,
                           # NAMED FOR WHAT IT IS, NOT FOR ITS SIGN (SP2-j).
                           # This field was `under_report_factor` and the
                           # docstring above it called under-reporting a
                           # property of the corruption.  **Withdrawn**: on
                           # `graphs/star` at n=8 the same corruption
                           # OVER-reports in same-sign (0.645 against 0.609)
                           # while under-reporting in mixed.  It happens to
                           # under-report at every instance measured HERE
                           # (1.4x-3.1x, n=6, both sectors) and that is a
                           # measurement on this family, not a theorem.
                           true_over_corrupted=(true_tvd/bad_tvd
                                                if bad_tvd else float('inf')),
                           direction=('under' if bad_tvd < true_tvd
                                      else 'over' if bad_tvd > true_tvd
                                      else 'equal'),
                           mass_sum=float(bad_P.sum()),
                           # NOT recorded: whether the chi^2 bridge still
                           # passes.  Not because it is a theorem -- the
                           # earlier version of this comment said it was, via
                           # the withdrawn under-reporting claim -- but because
                           # it is the WRONG guard either way: an upper bound
                           # cannot catch an under-report, and where the
                           # corruption over-reports the bridge is testing a
                           # different failure than the one being injected.
                           # The guard that fires is the normalisation, below,
                           # and the guard that fires on the ratio route (where
                           # multiplicities cancel and mass is not carried) is
                           # detailed balance.
                           caught_by_mass_sum=bool(
                               abs(float(bad_P.sum()) - 1.0) > 1e-9))
                out.append(rec)
                if verbose and T in (2, 6):
                    print(f'  n={n} {sector:>5} h={h} T={T}: true TVD '
                          f'{true_tvd:.4e}, multiplicity-dropped '
                          f'{bad_tvd:.4e} ({rec["direction"]}-report '
                          f'{rec["true_over_corrupted"]:.2f}x), mass sum '
                          f'{rec["mass_sum"]:.4f} -> '
                          f'{"CAUGHT" if rec["caught_by_mass_sum"] else "MISSED"}'
                          f' by the normalisation guard')
                assert rec['caught_by_mass_sum'], \
                    'the normalisation guard is inert on a dropped multiplicity'
    return out


#: The three linear masks this family has used and retired, kept HERE rather
#: than deleted, because `stage_support_walls` runs them: a wall nobody
#: re-measures is a docstring, and this one moved once already (SP2-a).
RETIRED_MASKS = {
    'relative_1e-12': lambda Pi: Pi > 1e-12*Pi.max(),
    'absolute_1e-300': lambda Pi: Pi > 1e-300,
    'exact_zero': lambda Pi: Pi > 0.0,
}


def stage_support_walls(verbose=True):
    """ TEETH FOR THE SUPPORT CONVENTION, which `stage_compare` cannot supply.

    `stage_compare` runs at n = 6, 8, where every mask in `RETIRED_MASKS` is
    inert -- so it can show the support test agrees with the dense route and
    cannot show that the test matters.  This stage carries the query row one
    step at sizes spanning all the walls and records, per mask:

      * whether it still contains the **argmax** (the ANSWER wall), and
      * whether it still contains every structurally supported state (the
        SUPPORT-SET wall).

    Those are different numbers -- 105 against 24 for the relative mask, 2404
    against 504 for the absolute one -- and conflating them is how this family
    filed a backwards conclusion once already.  **Only the first changes an
    answer.**

    What is ASSERTED (the rest is recorded): the structural convention keeps
    the argmax at every size; the support count equals the class size in logs
    (`PATTERN.md` 0.6 item 2's positive gate); and `relative_error_row` RAISES
    above the representability wall instead of returning a number.
    """
    out = []
    q = 2
    for n in (8, 64, 104, 105, 400, 543, 544, 2403, 2404, 2470, 2471, 3000):
        for sector in K.SECTORS:
            log_pi = chains.log_reference_masses(n, 0, q, sector)
            Pi = np.exp(log_pi)
            sup = chains.structural_support(log_pi)
            W = chains.orbit_transition_sparse(n, 0, q, sector)
            w = W.T @ (chains.initial_masses(n, 0) - Pi)
            w -= w.sum()*Pi
            nats, j, lrel = chains.max_log_ratio(w, log_pi, sup, detail=True)
            lc, le, dcount = chains.support_gate(n, 0, sector, log_pi)
            rec = dict(n=n, q=q, sector=sector, h=0, T=1,
                       log10_eps_r=nats/np.log(10), argmax_orbit=j,
                       # `PATTERN.md` 0.6 item 6: the coordinate that says
                       # whether the number is trustworthy, not the label.
                       pi_argmax_over_pi_max=float(np.exp(lrel)),
                       log10_pi_argmax_over_pi_max=lrel/np.log(10),
                       structural_support_size=int(sup.sum()),
                       log_support_count=lc, log_class_size=le,
                       d_log_count=dcount,
                       representable=bool(nats < chains.LOG_RANGE_NATS))
            for name, mk in RETIRED_MASKS.items():
                m = mk(Pi)
                rec[f'{name}__keeps_argmax'] = bool(m[j])
                rec[f'{name}__keeps_all_support'] = bool(not (sup & ~m).any())
            out.append(rec)
            assert sup[j], \
                'the structural support dropped its own argmax -- impossible ' \
                'by construction, so something else is wrong'
            assert dcount < 1e-9, \
                (f'support count gate at n={n} {sector}: reference supported '
                 f'on exp({lc:.6f}) labels, class has exp({le:.6f})')
            if rec['representable']:
                chains.relative_error_row(w, log_pi, sup, n=n)
            else:
                try:
                    chains.relative_error_row(w, log_pi, sup, n=n)
                except chains.DynamicRangeExceeded:
                    pass
                else:
                    raise AssertionError(
                        f'n={n} {sector}: the ratio is 10^'
                        f'{nats/np.log(10):.0f} and the route returned a '
                        f'number instead of raising')
            if verbose:
                flags = ' '.join(
                    f'{name.split("_")[0][:3]}:'
                    f'{"K" if rec[f"{name}__keeps_argmax"] else "DROP"}'
                    for name in RETIRED_MASKS)
                print(f'  n={n:>5} {sector:>5}: eps_r = 10^'
                      f'{rec["log10_eps_r"]:>6.1f}  argmax orbit '
                      f'{j}  pi(argmax)/pi_max = '
                      f'{rec["pi_argmax_over_pi_max"]:.2e}  '
                      f'{"repr" if rec["representable"] else "RAISES"}  '
                      f'retired masks keep argmax? {flags}')
    return out


def main():
    t0 = time.time()
    print('GATE: chains.py (reduced) vs the dense 2^n route')
    print(f'  predicted: dense side C(n,2)*4^n per depth, n in {SIZES}, '
          f'depths {DEPTHS}, both sectors -- seconds, not minutes')
    with cap.capped():
        print('\ncompare')
        comp = stage_compare()
        print('\nstructure')
        struct = stage_structure()
        print('\nteeth -- multiplicities dropped')
        teeth = stage_teeth()
        print('\nteeth -- the support convention, at sizes where masks bite')
        walls = stage_support_walls()
    rec = dict(family='graphs/complete', q=2,
               generated_by='families/graphs/complete/gate.py',
               cost_seconds=round(time.time() - t0, 2),
               compare=comp, structure=struct, teeth=teeth,
               support_walls=walls)
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, 'reference'), exist_ok=True)
    path = os.path.join(here, 'reference', 'reduced_gate.json')
    with open(path, 'w') as f:
        json.dump(rec, f, indent=1)
    print(f'\nwrote {path}  ({rec["cost_seconds"]} s)')


if __name__ == '__main__':
    main()
