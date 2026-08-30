#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 0 and Phase 0b for `brickwork/open_boundary`.

Phase 0 gates the production route against an INDEPENDENT construction; Phase 0b
feeds that gate deliberate corruptions and records the margin by which each is
caught, on the full kernel and on the diagonal alone.

WHAT IS DIFFERENT HERE, AND IT IS THE WHOLE FAMILY.  Every other cell's depth-`T`
kernel is a power of one layer operator.  This one's is an ordered ALTERNATING
PRODUCT, so both sides of the gate need a depth-cycle driver, not a power:

    production: families.brickwork.cycle_driver.apply_cycle   (proposed
                shared.kernels.apply_cycle -- see that file's header)
    oracle:     `_oracle_cycle_kernel` below, which drives
                tests/test_independent_kernel.py's twirl around the same cycle

The independent construction itself is NOT written here.  It is
`tests/test_independent_kernel.py`, which is family-general and takes a
`gatesets` mixture; it has no Weingarten calculus, no closed-form edge kernel and
no closed-form Haar reference, and it propagates the full `q^(4n)` two-copy
operator rather than a label vector, so the comparison is a real test of
A5/Markovianity rather than a restatement of it (`PATTERN.md` section 0.1).
Only the twenty lines that drive it around a *cycle* are new, because that file
has a `depth` argument and no phase argument -- and a driver is exactly what this
family was missing everywhere else too.

THE LIVE WRONG-LAYER-RULE CORRUPTION FOR THIS FAMILY IS `averaged_layers_power`:
average the even and odd half-layers into one mixture and take its `T`-th power.
That is upstream's own pinned refutation
(`tests/test_eight_notions.py::test_brickwork_is_an_alternating_product_not_a_power`,
last line `assert not np.allclose(Ks[0] @ Ks[1], avg @ avg)`), and it is the
error a "just take `K^T`" habit actually produces.

PLAN-D7, FROM THE OTHER SIDE.  Four `graphs/*` implementers found `PATTERN.md`
Phase 0b's *named* corruption -- "an edge-averaged mixture over the same edges"
-- inert, because edge-averaging is their own rule.  **On this family it is
live**, since edge-averaging over these edges is `graphs/path`, a different cell
on the same connectivity.  So this file runs it as `edge_averaged_same_edges`
and records the margin: brickwork is where the playbook's named corruption
works, and that is worth measuring rather than assuming.

A BRICKWORK-ONLY THIRD CORRUPTION: `wrong_cycle_phase`.  Start the cycle on the
odd layer instead of the even one.  No other family can express it -- a
length-1 cycle has one phase -- and it is the mistake a caller makes by
composing two depth segments without carrying `t0`.  It is also the sharpest
available test that the driver is indexing depth at all: a route that had
silently collapsed to a power would give **zero** margin here.

EXEMPTIONS, written down rather than skipped (`PATTERN.md` section 0.8 rule 5).

  * *Phase 0 is exempt from section 0.6 item 6 (carry the deviation, reproject
    every step): it compares whole kernels entrywise, so there is no reference
    row to deviate from and no tail being read.*
  * *Section 0.6 item 4's symmetrised gauge is not used anywhere in this file,
    so its `A6` precondition -- which FAILS here at even depth -- is not being
    relied on.*  It is measured instead, as `detailed_balance` per depth parity
    in `stage_oracles`, because this is the only family in the grid where that
    number depends on the depth and the measurement is nearly free.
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
from families.brickwork import cycle_driver as drv                 # noqa: E402
from families.brickwork.open_boundary import ensemble              # noqa: E402

sys.path.insert(0, os.path.join(_ROOT, 'tests'))
import test_independent_kernel as oracle                           # noqa: E402


FAMILY = 'brickwork/open_boundary'

#: `PATTERN.md` Phase 0: the tolerance scales with the size of the object.
#: Same multiple of `row_functional_floor(n) = 2^n * eps_mach` the other
#: families use, so one number is quoted in two phases.
TOL_MULTIPLE = 64.0

#: Seconds per (oracle twirl x MB of oracle state), calibrated on `graphs/path`
#: and re-calibrated from this file's own measured run -- see `stage_predict`.
SEC_PER_TWIRL_MB = 8.6e-3

#: `(n, q, depths)`, cheapest first.  Depths deliberately span BOTH parities and
#: include an odd-then-even pair, because depth parity is the one axis this
#: family has that no other does: `A1`, `A1''` and `A6` are all depth-dependent
#: here.  `n = 3` is the smallest chain with two distinct half-layers; `n = 3,
#: q = 3` catches a `q = 2` baked into a gate constant.
PLAN = [(3, 2, (1, 2, 3)),
        (4, 2, (1, 2, 3)),
        (3, 3, (1, 2)),
        (5, 2, (1, 2))]


def tol(n):
    return TOL_MULTIPLE*N.row_functional_floor(n)


# ---------------------------------------------------------------- production
def _delta_state(n):
    """ `S[..., b] = delta_b`: one column per label, sites leading. """
    Nl = 1 << n
    S = np.zeros((2,)*n + (Nl,))
    for b in range(Nl):
        S[tuple((b >> (n - 1 - s)) & 1 for s in range(n)) + (b,)] = 1.0
    return S


def _read_kernel(S, n):
    """ `out[b, a] = S[a-bits, b]`: rows carry probability. """
    Nl = 1 << n
    out = np.zeros((Nl, Nl))
    for a in range(Nl):
        out[:, a] = S[tuple((a >> (n - 1 - s)) & 1 for s in range(n))]
    return out


def production_kernel(n, q, sector, depth=1, layer_cycle=None, t0=0,
                      transpose=False, averaged=False):
    """ `K^(T)(b, a)` for this family via `apply_cycle`, ROW convention.

    `averaged=True` is CORRUPTION 1 and `transpose=True` is CORRUPTION 2; both
    live here rather than in the caller so the corrupted route differs from the
    real one by one argument, which is how a corruption models a plausible bug
    rather than a rewrite.
    """
    layer_cycle = ensemble.layers(n) if layer_cycle is None else layer_cycle
    S = _delta_state(n)
    if averaged:
        # the two half-layers flattened into ONE mixture, then a power: the
        # `K^T` habit, which is what upstream's test pins as false.
        flat = drv.averaged_layer(layer_cycle)
        for _ in range(depth):
            S = K.apply_layer(S, flat, q, sector)
    else:
        S = drv.apply_cycle(S, layer_cycle, q, sector, depth, t0=t0)
    out = _read_kernel(S, n)
    return out.T if transpose else out


def period_kernel(n, q, sector, t0=0):
    """ The ONE-PERIOD operator, `PERIOD` layers starting at phase `t0`.

    `shared.notions.notions_at_depth` wants this for the spectral gap, and its
    docstring says why in this family's own terms: the gap is a property of one
    period, and for an alternating family a period is two layers, so reading a
    gap off `K^T` would return `lambda_1^T`.
    """
    return production_kernel(n, q, sector, depth=ensemble.PERIOD, t0=t0)


# -------------------------------------------------------------------- oracle
def _oracle_cycle_kernel(n, q, sector, layer_cycle, depth=1, t0=0, rows=None):
    """ The same `K^(T)` from the independent construction, driven around the
    cycle instead of raised to a power.

    Twenty lines, and every one of them is `tests/test_independent_kernel.py`'s
    -- `projector`, `apply_layer`, `trace`, `trace_product` -- with the single
    change that step `t` uses `layer_cycle[(t0 + t) % len(cycle)]`.  That file's
    `kernel()` has a `depth` argument and no phase, which is the same missing
    driver `registry.LAYER_RULE_APPLIERS['alternating_disjoint'] is None` names
    on the production side.  **If `apply_cycle` is promoted to `shared/`, the
    matching promotion on the oracle side is a `layer_cycle=` keyword on
    `test_independent_kernel.kernel`, and this function goes away with it.**
    """
    Nl = 1 << n
    rows = range(Nl) if rows is None else rows
    P = [oracle.projector(n, q, sector, a) for a in range(Nl)]
    L = len(layer_cycle)
    out = np.zeros((Nl, Nl))
    for b in rows:
        Y = P[b]
        trb = oracle.trace(Y, n)
        for t in range(depth):
            Y = oracle.apply_layer(Y, n, layer_cycle[(t0 + t) % L], q, sector)
        for a in range(Nl):
            out[b, a] = oracle.trace_product(P[a], Y, n)/trb
    return out


def oracle_kernel(n, q, sector, depth=1, layer_cycle=None, t0=0):
    layer_cycle = ensemble.layers(n) if layer_cycle is None else layer_cycle
    return _oracle_cycle_kernel(n, q, sector, layer_cycle, depth=depth, t0=t0)


# -------------------------------------------------------------------- stages
def _twirls(n, depth, layer_cycle):
    """ Gate-twirl count for one oracle row at `depth`. """
    L = len(layer_cycle)
    return sum(len(g) for t in range(depth)
               for g in layer_cycle[t % L])


def stage_predict():
    """ `PATTERN.md` Phase 0: state the size of the object and predict the wall
    time BEFORE running.  Covers EVERY stage that builds an oracle, not just
    `PLAN` -- `graphs/path` hit the cap because its prediction modelled one
    stage and a different stage was the expensive one. """
    rows = []
    for where, (n, q, depths) in ([('PLAN', p) for p in PLAN]
                                  + [('beyond PLAN', c)
                                     for c in _oracle_calls()]):
        cyc = ensemble.layers(n)
        rows.append(dict(stage=where, n=n, q=q, depths=list(depths),
                         oracle_state_mb=round(q**(4*n)*8/1e6, 3),
                         oracle_twirls=(1 << n)*sum(_twirls(n, T, cyc)
                                                    for T in depths)))
    est = sum(r['oracle_twirls']*r['oracle_state_mb']*SEC_PER_TWIRL_MB
              for r in rows)
    return rows, est


def _oracle_calls():
    """ Every `(n, q, depths)` an oracle is built at OUTSIDE `PLAN`.  Kept
    beside the stages that make the calls so the model cannot go stale
    silently. """
    return [(4, 2, (1, 2, 3, 4)),                # stage_teeth, truth='oracle'
            (4, 2, (1, 2, 3, 4, 6, 8))]          # stage_notions


def stage_gate(verbose=True):
    """ Phase 0: production vs the independent construction, entrywise. """
    out = []
    for (n, q, depths) in PLAN:
        for sector in K.SECTORS:
            for T in depths:
                a = production_kernel(n, q, sector, depth=T)
                b = oracle_kernel(n, q, sector, depth=T)
                d = float(np.abs(a - b).max())
                dd = float(np.abs(np.diag(a) - np.diag(b)).max())
                rec = dict(n=n, q=q, sector=sector, T=T, full=d, diagonal=dd,
                           tol=tol(n), passed=bool(d < tol(n)))
                out.append(rec)
                if verbose:
                    print(f'  n={n} q={q} {sector:>5} T={T}: '
                          f'|dK|_max = {d:.2e}  (tol {tol(n):.1e})  '
                          f'{"OK" if rec["passed"] else "FAIL"}')
    return out


def stage_alternation(verbose=True):
    """ The property that DEFINES this family, as a positive measurement.

    Upstream pins it as `assert not np.allclose(K_even @ K_odd, avg @ avg)`.
    A `not allclose` is a weak assertion -- it passes on any difference at all,
    including one arising from a bug -- so the margin is recorded here and the
    assertion is made against `tol(n)` rather than against `allclose`'s
    defaults.

    Three quantities, and the third is the one that matters most:

      * `alternating_vs_averaged` -- the corruption's size at one period.
      * `even_odd_noncommuting`   -- `|K_e K_o - K_o K_e|`, which is why the
        starting phase is a real degree of freedom.
      * `period_spectra_agree`    -- the two phases' period operators are
        CONJUGATE (`K_e K_o` and `K_o K_e`), hence isospectral, so the spectral
        gap does not depend on the phase even though the kernel does.  Asserted,
        because it is what licenses reporting one gap for the family.
    """
    out = []
    q = 2
    for n in (4, 6, 8):
        cyc = ensemble.layers(n)
        for sector in K.SECTORS:
            S = _delta_state(n)
            Ke = _read_kernel(K.apply_layer(S, cyc[0], q, sector), n)
            Ko = _read_kernel(K.apply_layer(S, cyc[1], q, sector), n)
            # ROW convention: propagating with `cyc[0]` then `cyc[1]` is the
            # matrix product `Ke @ Ko`, in that order.
            prod = Ke @ Ko
            avg = 0.5*(Ke + Ko)
            d_avg = float(np.abs(prod - avg @ avg).max())
            d_avg_diag = float(np.abs(np.diag(prod) - np.diag(avg @ avg)).max())
            d_comm = float(np.abs(Ke @ Ko - Ko @ Ke).max())
            ev0 = np.sort(np.abs(np.linalg.eigvals(Ke @ Ko)))[::-1]
            ev1 = np.sort(np.abs(np.linalg.eigvals(Ko @ Ke)))[::-1]
            d_spec = float(np.abs(ev0 - ev1).max())
            rec = dict(n=n, q=q, sector=sector,
                       alternating_vs_averaged=d_avg,
                       alternating_vs_averaged_diagonal=d_avg_diag,
                       even_odd_noncommuting=d_comm,
                       period_spectra_disagree_by=d_spec, tol=tol(n))
            out.append(rec)
            if verbose:
                print(f'  n={n} {sector:>5}: |K_e K_o - avg^2| = {d_avg:.2e} '
                      f'(diagonal {d_avg_diag:.2e}), |[K_e, K_o]| = '
                      f'{d_comm:.2e}, |spec(K_eK_o) - spec(K_oK_e)| = '
                      f'{d_spec:.2e}')
            assert d_avg > tol(n), \
                'the alternating product equals the averaged power: the depth ' \
                'cycle is not being driven'
            assert d_spec < 1e-9, \
                'the two cycle phases are conjugate and must be isospectral'
    return out


def stage_oracles(verbose=True):
    """ The assert-oracles, `A7` as a positive gate, and the depth-parity
    measurement that is this family's alone.

    `detailed_balance` is computed at an ODD and an EVEN depth separately.
    `shared.kernels.assert_reversible` cannot answer this -- it takes
    `(q, sector, parity)` and no `n`, no layer word and no depth, so its answer
    is constant across the whole grid (audit F21), and it returns `2.8e-17` and
    passes at exactly the depth where `A6` is false here.  So the number is
    computed rather than delegated, and both parities are reported, because a
    single-parity measurement of a parity-dependent property is the trap.
    """
    out = []
    for (n, q, _) in PLAN:
        K.assert_sectors_complete(q)
        for sector in K.SECTORS:
            K.assert_inter_layer_local_invariance(q, sector)
            H = K.haar_kernel(n, q, sector)
            rank = int(np.linalg.matrix_rank(H, tol=1e-10))
            idem = float(np.abs(H @ H - H).max())
            P = period_kernel(n, q, sector)
            absorb = max(float(np.abs(P @ H - H).max()),
                         float(np.abs(H @ P - H).max()))
            lam1 = N.subdominant_modulus(P)
            # `T -> infinity` gives Haar.  Driven around the cycle rather than
            # by `matrix_power`, so the object converging is the one this file
            # produces.  The depth is taken from the measured mixing time of
            # the PERIOD operator and the tolerance scales with it, because
            # repeated application accumulates ~T*eps_mach.
            Tp = 1
            while lam1**Tp >= 1e-16:
                Tp *= 2
            Tdepth = ensemble.PERIOD*Tp
            far = float(np.abs(production_kernel(n, q, sector, depth=Tdepth)
                               - H).max())
            lim_tol = max(tol(n), 8.0*Tdepth*np.finfo(float).eps)
            # A6, per depth parity.  Detailed balance of `K^(T)` itself, within
            # each closed class's stationary measure.
            pis = ([K.stationary(n, q, 'same', p) for p in (0, 1)]
                   if sector == 'same' else [K.stationary(n, q, 'mixed')])
            db = {}
            for T in (3, 4):
                KT = production_kernel(n, q, sector, depth=T)
                db[T] = max(float(np.abs(pi[:, None]*KT
                                         - (pi[:, None]*KT).T).max())
                            for pi in pis)
            rec = dict(n=n, q=q, sector=sector, haar_rank=rank,
                       haar_idempotent=idem, haar_absorbing=absorb,
                       period_subdominant=float(lam1), mixing_depth=Tdepth,
                       decays_to_haar=far, limit_tol=lim_tol,
                       detailed_balance_T3_odd=db[3],
                       detailed_balance_T4_even=db[4],
                       shared_assert_reversible_says=float(
                           K.reversibility_residual(q, sector)))
            out.append(rec)
            if verbose:
                print(f'  n={n} q={q} {sector:>5}: rank K_Haar = {rank} '
                      f'(want 2), K_H^2-K_H {idem:.1e}, K K_H-K_H '
                      f'{absorb:.1e}, period lam_1 {lam1:.6f}, '
                      f'|K^{Tdepth}-K_Haar| {far:.1e} (tol {lim_tol:.1e}); '
                      f'detailed balance T=3 (odd, A6 holds) {db[3]:.1e} vs '
                      f'T=4 (even, A6 FAILS) {db[4]:.1e}')
            assert rank == 2, 'A7: the Haar limit must be the rank-2 projector'
            assert far < lim_tol, \
                'the chain does not converge to its reference'
    return out


def stage_teeth(verbose=True):
    """ Phase 0b: corrupt the route on purpose and record the margin.

    Two columns -- full kernel and diagonal alone -- because the second measures
    the blindness the gate exists to compensate for (`PATTERN.md` section 0.6
    item 1), and it is a per-family number, not a claim.
    """
    out = []
    q = 2
    for n, truth_kind in ((4, 'oracle'), (6, 'production'), (8, 'production')):
        cyc = ensemble.layers(n)
        # `PATTERN.md`'s NAMED corruption, which four graphs/* implementers
        # found inert on their own cells: an edge-averaged mixture over the
        # same edges.  On this family it is `graphs/path` -- a different cell
        # of the grid on the same connectivity -- and therefore live.
        edge_avg = [[[e] for layer in cyc for g in layer for e in g]]
        for sector in K.SECTORS:
            for T in (1, 2, 3, 4):
                truth = (oracle_kernel(n, q, sector, depth=T)
                         if truth_kind == 'oracle'
                         else production_kernel(n, q, sector, depth=T))
                bads = [
                    ('averaged_layers_power',
                     production_kernel(n, q, sector, depth=T, averaged=True)),
                    ('transposed_applier',
                     production_kernel(n, q, sector, depth=T, transpose=True)),
                    ('wrong_cycle_phase',
                     production_kernel(n, q, sector, depth=T, t0=1)),
                    ('edge_averaged_same_edges',
                     production_kernel(n, q, sector, depth=T,
                                       layer_cycle=edge_avg)),
                ]
                for name, bad in bads:
                    d = float(np.abs(bad - truth).max())
                    dd = float(np.abs(np.diag(bad) - np.diag(truth)).max())
                    rec = dict(n=n, q=q, sector=sector, T=T, corruption=name,
                               truth=truth_kind, full=d, diagonal=dd,
                               tol=tol(n), caught_on_full=bool(d > tol(n)),
                               caught_on_diagonal=bool(dd > tol(n)))
                    out.append(rec)
                    if verbose:
                        print(f'  n={n} {sector:>5} T={T} {name:>24} vs '
                              f'{truth_kind:>10}: full {d:.2e} '
                              f'{"CAUGHT" if rec["caught_on_full"] else "MISSED"}'
                              f'  diag {dd:.2e} '
                              f'{"CAUGHT" if rec["caught_on_diagonal"] else "MISSED"}')

    # The wrong Haar reference -- the auditor's C1 Class 3, this project's
    # most-repeated error class.  Feeding it here turns `stage_oracles`'
    # decay check from an assertion into a demonstrated gate.
    for sector in K.SECTORS:
        n2, q2 = 4, 2
        good = K.haar_kernel(n2, q2, sector)
        pi = ((K.stationary(n2, q2, 'same', 0)
               + K.stationary(n2, q2, 'same', 1))/2 if sector == 'same'
              else K.stationary(n2, q2, 'mixed'))
        bad = np.tile(pi, (1 << n2, 1))
        seen = float(np.abs(production_kernel(n2, q2, sector, depth=64)
                            - bad).max())
        rank_bad = int(np.linalg.matrix_rank(bad, tol=1e-10))
        out.append(dict(n=n2, q=q2, sector=sector, T=64,
                        corruption='stationary_measure_as_haar_reference',
                        residual_against_wrong_reference=seen,
                        rank_of_wrong_reference=rank_bad,
                        caught_by_decay_check=bool(seen > 1e-10),
                        caught_by_rank2_check=bool(rank_bad != 2)))
        if verbose:
            print(f'  n={n2} {sector:>5} wrong Haar reference (stationary '
                  f'measure): |K^64 - ref| = {seen:.2e} '
                  f'{"CAUGHT" if seen > 1e-10 else "MISSED"}, rank {rank_bad} '
                  f'(want 2) {"CAUGHT" if rank_bad != 2 else "MISSED"}')

    # Guards, each fed the input it exists to refuse.  A guard never seen to
    # fire is not a guard.
    guards = []
    try:
        drv.apply_cycle(_delta_state(4), ensemble.layers(4)[0][0], 2, 'same', 1)
        guards.append(('apply_cycle refuses a GATE SET as a cycle', False))
    except ValueError:
        guards.append(('apply_cycle refuses a GATE SET as a cycle', True))
    try:
        cyc = ensemble.layers(4)
        drv.apply_cycle(_delta_state(4), [cyc[0][0], cyc[1][0]], 2, 'same', 1)
        guards.append(('apply_cycle refuses [even, odd] gate sets as a cycle',
                       False))
    except ValueError:
        guards.append(('apply_cycle refuses [even, odd] gate sets as a cycle',
                       True))
    try:
        ensemble.layers(1)
        guards.append(('layers(1) refuses a 1-site chain', False))
    except ValueError:
        guards.append(('layers(1) refuses a 1-site chain', True))
    for what, fired in guards:
        out.append(dict(corruption='guard', guard=what, fired=bool(fired)))
        if verbose:
            print(f'  guard: {what}: '
                  f'{"FIRED" if fired else "DID NOT FIRE"}')
    return out


def stage_notions(verbose=True):
    """ The nine notions, from production and from the oracle, per depth.

    **`A1` IS DECLARED PER DEPTH, NOT PER FAMILY, AND THIS IS THE ONLY FAMILY
    WHERE THAT IS TRUE.**  `ensemble.a1_holds(T)` is `False` at even `T`, which
    makes `notions_at_depth` WITHHOLD the four strong notions rather than return
    them wrong -- and the direction matters: the reduced number under-reports,
    so a returned value would certify a design that has not been certified.
    Measured for this folder at `n = 4`, `T = 2`: two orientation words within
    the same-sign class give `eps_a = 0.8235` and `1.2706`, and the sector
    reduction maximises over a strict subset.

    `A1''` and `A6` are also depth-dependent here and are NOT the same
    statement; they are recorded per row as separate fields so that the three
    never get read off one another.  They agree on which half of the depths is
    safe, which is precisely why they are reported separately.
    """
    out = []
    n, q = 4, 2
    per = {s: period_kernel(n, q, s) for s in K.SECTORS}
    for T in (1, 2, 3, 4, 6, 8):
        lic = ensemble.a1_holds(T)
        prod = {s: production_kernel(n, q, s, depth=T) for s in K.SECTORS}
        orac = {s: oracle_kernel(n, q, s, depth=T) for s in K.SECTORS}
        a = N.notions_at_depth(prod, n, q, period_kernels=per,
                               sector_collapse_licensed=lic)
        b = N.notions_at_depth(orac, n, q, period_kernels=per,
                               sector_collapse_licensed=lic)
        row = dict(n=n, q=q, T=T, A1=bool(lic),
                   A1pp=bool(ensemble.a1pp_holds(T)),
                   A6=bool(ensemble.a6_holds(T)),
                   strong_notions_withheld=bool(not lic))
        worst = 0.0
        for k in N.NOTIONS:
            if k not in a:
                continue
            va, vb = float(a[k]), float(b[k])
            row[k] = va
            row[k + '__oracle_absdiff'] = abs(va - vb)
            worst = max(worst, abs(va - vb))
        row['worst_notion_absdiff'] = worst
        for k in ('arg_relative_same', 'ties_relative_same',
                  'arg_additive_same', 'ties_additive_same'):
            row[k] = int(a[k])
        row['floor'] = a['floor']
        # The diagonal collapse, measured at BOTH parities.  `PATTERN.md`
        # section 0.2's rider says it is numerically EXACT at even brickwork
        # depth where it is unlicensed, and that the max there is attained by a
        # diagonal/off-diagonal TIE rather than by dominance -- so a small-n
        # verification is actively misleading.  Measured rather than trusted,
        # and the tie count is reported beside it.
        Ks, Hs = prod['same'], K.haar_kernel(n, q, 'same')
        with np.errstate(divide='ignore', invalid='ignore'):
            R = np.where(Hs > 1e-12*Hs.max(), Ks/np.where(Hs == 0, 1, Hs) - 1,
                         0.0)
        full = float(np.abs(R).max())
        diag = float(np.abs(np.diag(R)).max())
        row['collapse_full_max'] = full
        row['collapse_diagonal_max'] = diag
        row['collapse_exact'] = bool(abs(full - diag) <= 1e-12*max(full, 1e-30))
        row['collapse_argmax_ties'] = int(
            np.count_nonzero(np.abs(np.abs(R) - full) <= 1e-12*max(full, 1e-30)))
        out.append(row)
        if verbose:
            print(f'  n={n} T={T} (A1 {lic}, A1\'\' '
                  f'{ensemble.a1pp_holds(T)}, A6 {ensemble.a6_holds(T)}): '
                  f'worst |prod-oracle| = {worst:.2e}; eps_r(weak) = '
                  f'{a["relative_weak"]:.6e} argmax {a["arg_relative_same"]} '
                  f'(ties {a["ties_relative_same"]}); collapse full '
                  f'{full:.6e} vs diagonal {diag:.6e} '
                  f'{"EXACT" if row["collapse_exact"] else "NOT exact"} '
                  f'(argmax ties {row["collapse_argmax_ties"]}); '
                  f'strong notions '
                  f'{"withheld" if not lic else "computed"}')
    return out


def run(verbose=True):
    cap.hard_cap()
    plan, est = stage_predict()
    token = cap.predict(f'{FAMILY} Phase 0 + 0b', max(est, 1.0),
                        ns=[r['n'] for r in plan])
    t0 = time.time()
    if verbose:
        print('== plan ==')
        for r in plan:
            print(f'  [{r["stage"]}] n={r["n"]} q={r["q"]} '
                  f'depths={r["depths"]}: oracle state '
                  f'{r["oracle_state_mb"]:.3f} MB/label, '
                  f'{r["oracle_twirls"]} twirls')
        print(f'  predicted {est:.1f} s')
        print('== the family property: alternating product, not a power ==')
    alt = stage_alternation(verbose)
    if verbose:
        print('== Phase 0: production vs the independent construction ==')
    gate = stage_gate(verbose)
    if verbose:
        print('== assert-oracles, A7, and A6 per depth parity ==')
    oracles = stage_oracles(verbose)
    if verbose:
        print('== Phase 0b: teeth -- corrupt on purpose, record the margin ==')
    teeth = stage_teeth(verbose)
    if verbose:
        print('== the nine notions, both routes, A1 declared per depth ==')
    notions = stage_notions(verbose)
    budget = cap.check(token)

    ok = (all(r['passed'] for r in gate)
          and all(r.get('caught_on_full', True) for r in teeth)
          and all(r.get('fired', True) for r in teeth)
          and all(r['worst_notion_absdiff'] < tol(r['n']) for r in notions))
    return dict(family=FAMILY, layer_rule=ensemble.LAYER_RULE,
                generated_by='families/brickwork/open_boundary/phase0.py',
                code_version=1, status='[V]', interpreter=sys.executable,
                cost_seconds=round(time.time() - t0, 3), budget=budget,
                plan=plan, alternation=alt, gate=gate, oracles=oracles,
                teeth=teeth, notions=notions, passed=bool(ok))


if __name__ == '__main__':
    res = run()
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference')
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, 'phase0.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(f'\nPhase 0 {"PASSED" if res["passed"] else "FAILED"} in '
          f'{res["cost_seconds"]:.1f}s -> {p}')
    sys.exit(0 if res['passed'] else 1)
