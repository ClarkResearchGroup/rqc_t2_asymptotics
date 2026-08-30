#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 0 and Phase 0b for `graphs/path`.

Phase 0 gates the production route against an INDEPENDENT construction; Phase 0b
feeds that gate two deliberate corruptions and records the margin by which each
is caught, on the full kernel and on the diagonal alone.  The second half is
where the information is: a comparison passing tells you the route is right OR
that the gate is inert, and it does not distinguish them.

THE INDEPENDENT CONSTRUCTION IS NOT WRITTEN HERE.  It is
`tests/test_independent_kernel.py`, which is family-general -- it takes a
`gatesets` mixture like `shared.kernels.apply_layer` does -- and which shares
with production only the conventions the two must agree on to be comparable.
It has no Weingarten calculus, no closed-form edge kernel, no closed-form Haar
reference, and it propagates the full `q^(4n)` two-copy operator rather than a
label vector, so a depth-2 comparison is a real test of A5/Markovianity rather
than a restatement of it (`PATTERN.md` section 0.1).  Reusing it rather than
writing a second oracle is deliberate: duplicated *physics* is a cross-check,
duplicated *plumbing* is drift (`CONVENTIONS.md` section 9).

THE FIRST CORRUPTION IS DIFFERENT FOR THIS FAMILY THAN FOR `perfect_matching`,
AND THAT IS THE POINT.  `PATTERN.md` Phase 0b says to feed the gate "the wrong
layer rule -- an edge-averaged mixture over the same edges".  For
`perfect_matching` edge-averaging IS the wrong rule.  For `graphs/path` it is
the RIGHT rule, so that corruption would be a no-op and the stage would pass
while testing nothing.  The wrong rule on this connectivity is
`alternating_disjoint` -- `brickwork/open_boundary`, the other cell of
`families/README.md`'s grid on the same graph.  So this stage measures exactly
the same-graph-therefore-same-family error the taxonomy exists to prevent, in
the direction that is live for this family.

*Recorded as a defect report, not worked around:* Phase 0b names one specific
corruption ("an edge-averaged mixture over the same edges") rather than the
general shape ("the layer rule from a different cell on the same connectivity"),
and the specific one is inert on four of the seven cells.

EXEMPTIONS, written down rather than skipped (`PATTERN.md` rule 17).

  * *Phase 0 is exempt from section 0.6 item 6 (carry the deviation, reproject
    every step): it compares whole kernels entrywise, so there is no reference
    row to deviate from and no tail being read.*  This is the exemption
    section 0.8 rule 5 uses as its worked example.
  * No exemption is needed for the 120 s cap any more.  This file was written
    against `families/perfect_matching/cap.py` with a written exemption, because
    the only working in-process cap lived in another family's folder;
    `shared/budget.py` landed mid-run and the exemption is deleted rather than
    left as residue.

THE CAP FIRED HERE, IN PRODUCTION, ON THE FIRST FULL RUN -- recorded rather than
quietly fixed, because `PATTERN.md` rule 15 says a guard never seen to fire has
not been shown to be a guard, and this one has now been seen.  `stage_predict`
covered the Phase 0 gate plan and **not** `stage_teeth`, which ran the oracle at
`n = 6`: `q^(4n) = 134 MB` per label against `0.5 MB` at `n = 4`, times 64
labels, times three depths, times two sectors.  So the prediction was not wrong
about what it modelled -- it did not model the stage that blew the cap, which is
the more common shape and the one arithmetic alone does not catch.  Fixed two
ways: the prediction now covers every stage, and Phase 0b's oracle comparison
runs at `n = 4` where the oracle is affordable, with `n = 6, 8` kept as a
corruption-margin scaling record against the already-gated production route.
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
from families.graphs.path import ensemble                          # noqa: E402

from shared import budget as cap                                   # noqa: E402

sys.path.insert(0, os.path.join(_ROOT, 'tests'))
import test_independent_kernel as oracle                           # noqa: E402


#: `PATTERN.md` Phase 0: the tolerance is not a constant, it scales like the
#: size of the object.  `row_functional_floor(n) = 2^n * eps_mach`; a small
#: multiple of it is the same scale Phase 1.1's floor-and-plateau uses, and
#: quoting one number in two phases is the point.
TOL_MULTIPLE = 64.0

#: Seconds per (oracle twirl x MB of oracle state).  Measured, not guessed
#: -- see `stage_predict`.  A cost model nobody calibrated is the thing
#: that let this file hit the cap on its first run.
SEC_PER_TWIRL_MB = 8.6e-3


def tol(n):
    return TOL_MULTIPLE*N.row_functional_floor(n)


def mixing_power(lam1, target=1e-16):
    """ The smallest power of two `T` with `lam1^T < target`.

    Used by the `T -> infinity gives Haar` check, and it has to be CHOSEN
    rather than taken large, because `matrix_power` accumulates.
    """
    if not 0.0 < lam1 < 1.0:
        raise ValueError(f'lam1={lam1} is not in (0,1)')
    T = 1
    while lam1**T >= target:
        T *= 2
    return T


def limit_tol(n, T):
    """ Tolerance for the `T -> infinity` check, which is NOT `tol(n)`.

    **Measured mechanism, not a loosened constant.** `matrix_power` reaches
    `K^T` by repeated squaring, and squaring a row-stochastic `K` carrying an
    absolute error `E` gives `K E + E K`, whose entries are again `O(|E|)` per
    row -- so each squaring DOUBLES the absolute error and the residual grows
    like `T * eps_mach`, linearly in the depth rather than in the number of
    matmuls.  Measured on this family, `q=2`, `|K^T - K_Haar|_max`:

        n=3 same   T=128: 4.0e-15   256: 7.9e-15   512: 1.6e-14
                   1024: 3.1e-14   2048: 6.2e-14   4096: 1.2e-13
        n=5 same   T=512: 2.2e-15  1024: 4.3e-15  ...  8192: 3.4e-14

    -- an exact doubling per doubling of `T`, at every `n`, in both sectors,
    and it is *above* `tol(n)` by `T=4096` while the chain has genuinely
    converged by `T=512`.  So a fixed large power makes this check fail for
    accumulation rather than for the failure it exists for, which is the worst
    kind of false alarm.  The fix is to take `T` from the mixing time and to
    scale the tolerance with it.
    """
    return max(tol(n), 8.0*T*np.finfo(float).eps)


# --------------------------------------------------------------- layer specs
def path_layer(n):
    """ This family: `n-1` gate sets, each ONE edge, averaged uniformly. """
    return ensemble.layers(n)


def brickwork_layers(n):
    """ THE WRONG RULE ON THE SAME GRAPH -- `brickwork/open_boundary`.

    Two alternating disjoint layers on the same `n-1` path edges: the even
    bonds `(0,1), (2,3), ...` then the odd bonds `(1,2), (3,4), ...`.  Each is
    a single gate set applied SIMULTANEOUSLY, i.e. a product, and the depth-`T`
    kernel is an alternating PRODUCT rather than a power.

    Present only as a corruption.  It is not this family and it is not
    implemented as a family here; `brickwork/open_boundary` is a declared,
    inactive cell of the registry and activating it is somebody's deliberate
    decision, not a side effect of needing a corruption.
    """
    even = [(i, i + 1) for i in range(0, n - 1, 2)]
    odd = [(i, i + 1) for i in range(1, n - 1, 2)]
    return [[even], [odd]] if odd else [[even]]


# --------------------------------------------------------------- production
def production_kernel(n, q, sector, depth=1, gatesets=None, transpose=False):
    """ `K^T` for this family via `shared.kernels.apply_layer`, ROW convention.

    `K[b, a] = K^T(b, a)`; row `b` is the probability vector `R_b`.  The
    delta-start and the readout are spelled out rather than hidden, because
    which index is which is section 0.6 item 1 and getting it wrong is
    invisible to every diagonal readout.

    `transpose=True` is CORRUPTION 2 and is here rather than in the caller so
    that the corrupted route differs from the real one by exactly one line.
    """
    gatesets = path_layer(n) if gatesets is None else gatesets
    Nl = 1 << n
    S = np.zeros((2,)*n + (Nl,))
    for b in range(Nl):
        S[tuple((b >> (n - 1 - s)) & 1 for s in range(n)) + (b,)] = 1.0
    for t in range(depth):
        S = K.apply_layer(S, gatesets[t % len(gatesets)] if _alternating(gatesets)
                          else gatesets, q, sector)
    out = np.zeros((Nl, Nl))
    for a in range(Nl):
        out[:, a] = S[tuple((a >> (n - 1 - s)) & 1 for s in range(n))]
    return out.T if transpose else out


def _alternating(gatesets):
    """ True for a depth-dependent layer WORD (a list of layers), False for a
    single layer (a list of gate sets).  Only `brickwork_layers` produces the
    first, and only as a corruption. """
    return bool(gatesets) and isinstance(gatesets[0], list) \
        and bool(gatesets[0]) and isinstance(gatesets[0][0], list)


def oracle_kernel(n, q, sector, depth=1, gatesets=None):
    """ The same `K^T` from the independent construction. """
    gatesets = path_layer(n) if gatesets is None else gatesets
    return oracle.kernel(n, q, sector, gatesets, depth=depth)


# ------------------------------------------------------------------- stages
def stage_predict():
    """ `PATTERN.md` Phase 0 / rule 16: state the size of the object and
    predict the wall time BEFORE running.  Done by hand; `shared/budget.py`
    does not exist yet and rule 14 says not to wait for it. """
    rows = []
    for (n, q, depths) in PLAN:
        # the oracle holds one q^(4n) float64 operator per label, and does
        # `depth * |mixture| * (one 4-site-index contraction)` on each.
        state_mb = q**(4*n)*8/1e6
        work = (1 << n)*sum(depths)*(n - 1)
        rows.append(dict(n=n, q=q, depths=list(depths),
                         oracle_state_mb=round(state_mb, 3),
                         oracle_twirls=work))
    # THE ORACLE'S COST IS THE ONLY ONE THAT MATTERS, and it is
    # `2^n` labels x depth x |mixture| twirls, each on a `q^(4n)` operator.
    # CALIBRATED AGAINST A MEASURED RUN, not guessed: the full file took 38.5 s
    # on this interpreter over 4.49e3 twirl-MB, giving `8.6e-3 s` per twirl-MB.
    #
    # **This function must cover every stage that calls the oracle, not just
    # `PLAN`.**  The first version covered `stage_gate` only, predicted 1.0 s,
    # and `stage_teeth` then ran the oracle at `n = 6` and hit the 120 s cap --
    # the prediction was not wrong about what it modelled, it did not model the
    # expensive stage.  `oracle_calls` below is the fix and it is derived from
    # the stages rather than restated, so adding a stage that skips it is
    # visible.  Sectors are run in the same process because the whole plan is
    # now milliseconds; that is a statement about size, not a repudiation of
    # PATTERN's split-by-sector rule, which applies when a sector is minutes.
    for n, q, depths in _oracle_calls():
        rows.append(dict(n=n, q=q, depths=list(depths), stage='beyond PLAN',
                         oracle_state_mb=round(q**(4*n)*8/1e6, 3),
                         oracle_twirls=(1 << n)*sum(depths)*(n - 1)))
    est = sum(r['oracle_twirls']*r['oracle_state_mb']*SEC_PER_TWIRL_MB
              for r in rows)
    return rows, est


def _oracle_calls():
    """ Every `(n, q, depths)` an oracle is built at OUTSIDE `PLAN`.

    Kept next to the stages that make the calls so the cost model cannot go
    stale silently -- which is exactly how it went stale the first time.
    """
    return [(4, 2, (2, 4, 6)),                # stage_teeth, truth='oracle'
            (4, 2, (1, 2, 3, 4, 6, 8))]       # stage_notions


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


def stage_oracles(verbose=True):
    """ The assert-oracles, and the A7 rank-2 statement as a POSITIVE gate. """
    out = []
    for (n, q, _) in PLAN:
        K.assert_sectors_complete(q)
        for sector in K.SECTORS:
            K.assert_inter_layer_local_invariance(q, sector)
            H = K.haar_kernel(n, q, sector)
            rank = int(np.linalg.matrix_rank(H, tol=1e-10))
            idem = float(np.abs(H @ H - H).max())
            Kp = production_kernel(n, q, sector)
            absorb = max(float(np.abs(Kp @ H - H).max()),
                         float(np.abs(H @ Kp - H).max()))
            # T -> infinity gives Haar.  The one habit that would have caught
            # all four of the auditor's C1 classes: assert the limiting case.
            # The power comes from the measured mixing time, not from a large
            # round number -- see `limit_tol` for the mechanism and the
            # measurement that forced it.
            lam1 = N.subdominant_modulus(Kp)
            Tmix = mixing_power(lam1)
            far = float(np.abs(np.linalg.matrix_power(Kp, Tmix) - H).max())
            # Recorded, not asserted: the residual at `T/2`.  `mixing_power`
            # returns the SMALLEST power of two that mixes, so `T/2` is still
            # falling by construction -- which is the useful thing to record,
            # because it shows the check is measuring convergence at the edge
            # rather than being satisfied at any `T`.
            #
            # An earlier version asserted `half <= 4*far` here, on the reasoning
            # that a chain which had merely not finished mixing could pass by
            # being run longer.  That reasoning is wrong and the assert failed
            # immediately: a WRONG reference gives an `O(1)` residual at every
            # depth (measured in `stage_teeth`: 1.6e-1 / 4.4e-1), so running
            # longer cannot make one look right, and there is nothing for that
            # assert to catch. Kept as a comment because the wrong version is
            # the plausible one.
            half = float(np.abs(np.linalg.matrix_power(Kp, Tmix//2) - H).max())
            # detailed balance of K^T itself (not of the edge kernel): A6 for
            # THIS family at THIS depth.  `shared.kernels.assert_reversible`
            # takes no n, no layer word and no depth, so it cannot answer this
            # (audit F21) -- computed here rather than delegated.
            pis = ([K.stationary(n, q, 'same', p) for p in (0, 1)]
                   if sector == 'same' else [K.stationary(n, q, 'mixed')])
            P5 = np.linalg.matrix_power(Kp, 5)
            db = max(float(np.abs(pi[:, None]*P5 - (pi[:, None]*P5).T).max())
                     for pi in pis)
            rec = dict(n=n, q=q, sector=sector, haar_rank=rank,
                       haar_idempotent=idem, haar_absorbing=absorb,
                       subdominant=float(lam1), mixing_power=Tmix,
                       decays_to_haar=far, decays_to_haar_half_T=half,
                       limit_tol=limit_tol(n, Tmix),
                       detailed_balance_T5=db)
            out.append(rec)
            if verbose:
                print(f'  n={n} q={q} {sector:>5}: rank K_Haar = {rank} '
                      f'(want 2), K_Haar^2-K_Haar {idem:.1e}, '
                      f'K K_Haar-K_Haar {absorb:.1e}, lam_1 {lam1:.6f}, '
                      f'|K^{Tmix} - K_Haar| {far:.1e} (tol '
                      f'{limit_tol(n, Tmix):.1e}, at T/2 {half:.1e}), '
                      f'detailed balance(T=5) {db:.1e}')
            assert rank == 2, 'A7: the Haar limit must be the rank-2 projector'
            assert far < limit_tol(n, Tmix), \
                'the chain does not converge to its reference'
    return out


def stage_teeth(verbose=True):
    """ Phase 0b: corrupt the route on purpose and record the margin.

    Two columns, and they are the point rather than decoration: the full kernel
    and the diagonal alone.  Every diagonal readout is blind to a transposed
    applier because `diag(M^t) = diag((M^T)^t)`, so the second column measures
    the blindness the gate exists to compensate for, on THIS family.
    """
    out = []
    q = 4 - 2                                   # q = 2
    # `n = 4` is the real Phase 0b: the corrupted route is compared against the
    # INDEPENDENT construction, which is what makes this the same comparison
    # Phase 0 ran.  `n = 6, 8` are compared against the already-gated
    # production route instead, and are labelled `truth='production'`: the
    # oracle holds `q^(4n)` per label -- 0.5 MB at n=4, 134 MB at n=6 -- and it
    # is what fired the cap on the first run of this file.  They are kept
    # because how the margin SCALES is the interesting half, and a margin
    # measured at one `n` is not a margin.
    for n, truth_kind in ((4, 'oracle'), (6, 'production'), (8, 'production')):
        for sector in K.SECTORS:
            for T in (2, 4, 6):
                truth = (oracle_kernel(n, q, sector, depth=T)
                         if truth_kind == 'oracle'
                         else production_kernel(n, q, sector, depth=T))
                wrong_rule = production_kernel(n, q, sector, depth=T,
                                               gatesets=brickwork_layers(n))
                transposed = production_kernel(n, q, sector, depth=T,
                                               transpose=True)
                for name, bad in (('wrong_layer_rule', wrong_rule),
                                  ('transposed_applier', transposed)):
                    d = float(np.abs(bad - truth).max())
                    dd = float(np.abs(np.diag(bad) - np.diag(truth)).max())
                    rec = dict(n=n, q=q, sector=sector, T=T, corruption=name,
                               truth=truth_kind, full=d, diagonal=dd,
                               tol=tol(n), caught_on_full=bool(d > tol(n)),
                               caught_on_diagonal=bool(dd > tol(n)))
                    out.append(rec)
                    if verbose:
                        print(f'  n={n} q={q} {sector:>5} T={T} '
                              f'{name:>18} vs {truth_kind:>10}: full {d:.2e} '
                              f'{"CAUGHT" if rec["caught_on_full"] else "MISSED"}'
                              f'   diagonal {dd:.2e} '
                              f'{"CAUGHT" if rec["caught_on_diagonal"] else "MISSED"}')

    # A third tooth, for the OTHER gate in this file: the `T -> infinity gives
    # Haar` check of `stage_oracles`.  The corruption is the auditor's C1
    # Class 3 -- the trace/stationary measure standing in for the Haar row,
    # which is this project's most-repeated error class (four instances) and
    # which every check on the PROPAGATION passes.  Feeding it here is what
    # turns that check from an assertion into a demonstrated gate.
    for sector in K.SECTORS:
        n2, q2 = 4, 2
        Kp = production_kernel(n2, q2, sector)
        good = K.haar_kernel(n2, q2, sector)
        pi = (K.stationary(n2, q2, 'same', 0) + K.stationary(n2, q2, 'same', 1))/2 \
            if sector == 'same' else K.stationary(n2, q2, 'mixed')
        bad = np.tile(pi, (1 << n2, 1))          # one measure for every row
        Tm = mixing_power(N.subdominant_modulus(Kp))
        P = np.linalg.matrix_power(Kp, Tm)
        seen = float(np.abs(P - bad).max())
        rank_bad = int(np.linalg.matrix_rank(bad, tol=1e-10))
        out.append(dict(n=n2, q=q2, sector=sector, T=Tm,
                        corruption='stationary_measure_as_haar_reference',
                        residual_against_wrong_reference=seen,
                        limit_tol=limit_tol(n2, Tm),
                        rank_of_wrong_reference=rank_bad,
                        caught_by_decay_check=bool(seen > limit_tol(n2, Tm)),
                        caught_by_rank2_check=bool(rank_bad != 2)))
        if verbose:
            print(f'  n={n2} q={q2} {sector:>5} wrong Haar reference '
                  f'(stationary measure): |K^{Tm} - ref| = {seen:.2e} '
                  f'{"CAUGHT" if seen > limit_tol(n2, Tm) else "MISSED"}, '
                  f'rank {rank_bad} (want 2) '
                  f'{"CAUGHT" if rank_bad != 2 else "MISSED"}')

    # A fourth, cheaper tooth: the guard that refuses a non-disjoint gate set.
    # A guard never seen to fire is not a guard.
    fired = False
    try:
        K.apply_layer(np.zeros((2,)*4 + (1,)), [ensemble.edges(4)], 2, 'same')
    except ValueError as exc:
        fired = 'not a set of disjoint edges' in str(exc)
    out.append(dict(corruption='path_edges_as_one_gate_set',
                    guard='shared.kernels.apply_layer disjointness check',
                    fired=bool(fired)))
    if verbose:
        print(f'  guard on a non-disjoint gate set (the whole path as one '
              f'simultaneous layer): {"FIRED" if fired else "DID NOT FIRE"}')
    return out


def stage_notions(verbose=True):
    """ All nine notions, from production and from the oracle, compared.

    A1 (transposition invariance) IS A FAMILY DECLARATION WITH NO SHARED
    SOURCE, and it is declared here as `True` with its reason, not defaulted:
    every layer of this family is one Haar gate drawn i.i.d., so the depth-`T`
    layer word is a single repeated letter and is trivially a palindrome --
    the mechanism that makes A1 fail for brickwork at even depth (a non-
    palindromic word) is absent.  Corroborating measurement in `stage_oracles`:
    detailed balance of `K^5` holds to ~1e-17 in both sectors, so the reversed
    word is the forward word at depth.  **Status [D], derived, not [V]:** no
    orientation-word sweep exists in this repo to measure it against, so the
    four strong notions below inherit that status.  Both settings are run so
    the weak numbers are visibly unaffected by the declaration.
    """
    out = []
    n, q = 4, 2
    for T in (1, 2, 3, 4, 6, 8):
        prod = {s: production_kernel(n, q, s, depth=T) for s in K.SECTORS}
        orac = {s: oracle_kernel(n, q, s, depth=T) for s in K.SECTORS}
        per = {s: production_kernel(n, q, s, depth=1) for s in K.SECTORS}
        a = N.notions_at_depth(prod, n, q, period_kernels=per,
                               sector_collapse_licensed=True)
        b = N.notions_at_depth(orac, n, q, period_kernels=per,
                               sector_collapse_licensed=True)
        weak_only = N.notions_at_depth(prod, n, q, period_kernels=per,
                                       sector_collapse_licensed=False)
        row = dict(n=n, q=q, T=T)
        worst = 0.0
        for k in N.NOTIONS:
            if k not in a:
                continue
            va, vb = float(a[k]), float(b[k])
            row[k] = va
            row[k + '__oracle_absdiff'] = abs(va - vb)
            worst = max(worst, abs(va - vb))
        for k in ('relative_weak', 'additive_weak', 'anticoncentration',
                  'measurable_weak'):
            assert abs(weak_only[k] - a[k]) < 1e-15, \
                'the A1 declaration changed a WEAK notion, which it must not'
        row['worst_notion_absdiff'] = worst
        row['arg_relative_same'] = int(a['arg_relative_same'])
        row['ties_relative_same'] = int(a['ties_relative_same'])
        row['arg_additive_same'] = int(a['arg_additive_same'])
        row['ties_additive_same'] = int(a['ties_additive_same'])
        row['floor'] = a['floor']
        out.append(row)
        if verbose:
            print(f'  n={n} q={q} T={T}: worst |production - oracle| over the '
                  f'nine notions = {worst:.2e}   eps_r(weak) = '
                  f'{a["relative_weak"]:.6e}  argmax {a["arg_relative_same"]:2d} '
                  f'(ties {a["ties_relative_same"]})')
    return out


#: `(n, q, depths)`.  Cheapest first, and small: the oracle's state is
#: `q^(4n)` float64 per label -- 0.5 MB at n=4 q=2, 8 MB at n=5 q=2, 4 MB at
#: n=3 q=3 -- so its reach is short and reached suddenly.  n=3 q=3 is here to
#: catch a `q=2` baked into a gate constant, which is the cheapest place for
#: one to hide.
PLAN = [(3, 2, (1, 2, 3)),
        (4, 2, (1, 2, 3)),
        (3, 3, (1, 2)),
        (5, 2, (1, 2))]


def run(verbose=True):
    deadline = cap.hard_cap()
    plan, est = stage_predict()
    token = cap.predict('graphs/path Phase 0 + 0b', max(est, 1.0),
                        ns=[r['n'] for r in plan])
    t0 = time.time()
    if verbose:
        print('== plan ==')
        for r in plan:
            print(f'  n={r["n"]} q={r["q"]} depths={r["depths"]}: oracle '
                  f'state {r["oracle_state_mb"]:.3f} MB/label, '
                  f'{r["oracle_twirls"]} twirls')
        print('== Phase 0: production vs the independent construction ==')
    gate = stage_gate(verbose)
    if verbose:
        print('== assert-oracles, and A7 as a positive gate ==')
    oracles = stage_oracles(verbose)
    if verbose:
        print('== Phase 0b: teeth -- corrupt on purpose, record the margin ==')
    teeth = stage_teeth(verbose)
    if verbose:
        print('== the nine notions, both routes ==')
    notions = stage_notions(verbose)
    budget = cap.check(token)

    ok = (all(r['passed'] for r in gate)
          and all(r.get('caught_on_full', True) for r in teeth)
          and all(r['worst_notion_absdiff'] < tol(r['n']) for r in notions))
    out = dict(family='graphs/path', layer_rule=ensemble.LAYER_RULE,
               generated_by='families/graphs/path/phase0.py',
               code_version=1, status='[V]',
               interpreter=sys.executable,
               cost_seconds=round(time.time() - t0, 3),
               budget=budget, plan=plan, gate=gate, oracles=oracles,
               teeth=teeth, notions=notions, passed=bool(ok))
    return out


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
