#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 0 and Phase 0b for `graphs/complete`.

Phase 0 gates the production route against an INDEPENDENT construction; Phase 0b
feeds that gate two deliberate corruptions and records the margin by which each
is caught, on the full kernel and on the diagonal alone.  The second half is
where the information is: a comparison passing tells you the route is right OR
that the gate is inert, and it does not distinguish them.

THE INDEPENDENT CONSTRUCTION IS NOT WRITTEN HERE.  It is
`tests/test_independent_kernel.py` -- family-general, no Weingarten calculus, no
closed-form edge kernel, no closed-form Haar reference, and it propagates the
full `q^(4n)` two-copy operator rather than a label vector, so a depth-2
comparison is a real test of A5/Markovianity rather than a restatement of it
(`PATTERN.md` section 0.1).  It already ships `edge_averaged(n)` -- the layer
spec for exactly this family -- so nothing new is written on the oracle side.

THE FIRST CORRUPTION FOR THIS FAMILY IS `uniform_random_matching`.
`PATTERN.md` Phase 0b names "an edge-averaged mixture over the same edges" as
the wrong-layer-rule corruption; on `graphs/complete` edge-averaging is the
RIGHT rule, so that corruption is a no-op here (defect PLAN-D7, already filed by
the `graphs/path` implementer -- this is a second sighting on a second family).
The wrong rule on THIS connectivity is `uniform_random_matching`, i.e.
`perfect_matching`: same `K_n`, same edges, one matching per layer instead of
one edge.  That is the same-graph-therefore-same-family error the taxonomy
exists to prevent, in the direction that is live here.

EXEMPTIONS, written down rather than skipped (`PATTERN.md` rule 17):
  * *Phase 0 is exempt from section 0.6 item 6 (carry the deviation, reproject
    every step): it compares whole kernels entrywise, so there is no reference
    row to deviate from and no tail being read.*

COST, predicted before running (rule 16).  The oracle holds one `q^(4n)`
float64 operator per label and does `depth * |mixture|` twirls on it:
`0.5 MB` at `n = 4`, `134 MB` at `n = 6`.  So the oracle comparison runs at
`n = 4` only -- `16 labels * 6 edges * (1+2+3) depths = 576` twirl-passes over
0.5 MB -- and `n = 6, 8` are corruption-margin records against the
already-gated production route.  `stage_predict` states this before anything
runs and covers EVERY stage, which is the fix for the failure recorded in
`families/graphs/path/phase0.py` (the prediction modelled one stage and a
different stage blew the cap).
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
from families.graphs.complete import ensemble                      # noqa: E402

sys.path.insert(0, os.path.join(_ROOT, 'tests'))
import test_independent_kernel as oracle                           # noqa: E402


#: `PATTERN.md` Phase 0: the tolerance scales with the size of the object.
TOL_MULTIPLE = 64.0

#: Seconds per (twirl-pass x MB of oracle state).  Taken from the `graphs/path`
#: calibration (8.6e-3) -- the oracle is the same code and the same operator
#: size; only the mixture size differs, and that is in the twirl count.
SEC_PER_TWIRL_MB = 8.6e-3

#: `(n, q, depths)` for the Phase 0 gate proper.
PLAN = [(3, 2, (1, 2, 3)),
        (4, 2, (1, 2, 3)),
        (3, 3, (1, 2))]


def tol(n):
    return TOL_MULTIPLE*N.row_functional_floor(n)


def mixing_power(lam1, target=1e-16):
    """ Smallest power of two `T` with `lam1^T < target`. """
    if not 0.0 < lam1 < 1.0:
        raise ValueError(f'lam1={lam1} is not in (0,1)')
    T = 1
    while lam1**T >= target:
        T *= 2
    return T


def limit_tol(n, T):
    """ Tolerance for the `T -> infinity` check.  `matrix_power` squares, and
    each squaring doubles the absolute error, so the residual grows like
    `T * eps_mach` -- a fixed large power makes this check fail for accumulation
    rather than for the failure it exists for.  Mechanism measured on
    `graphs/path`; reused rather than re-measured. """
    return max(tol(n), 8.0*T*np.finfo(float).eps)


# --------------------------------------------------------------- layer specs
def complete_layer(n):
    """ This family: `C(n,2)` gate sets, each ONE edge, averaged uniformly. """
    return ensemble.layers(n)


def matching_layers(n):
    """ THE WRONG RULE ON THE SAME GRAPH -- `perfect_matching`.

    A uniform mixture over the `(n-1)!!` perfect matchings of `K_n`, each
    matching's `n/2` gates applied SIMULTANEOUSLY (a product).  Same graph, same
    edge set, different ensemble.  Present only as a corruption; the family
    itself is `families/perfect_matching/` and nothing is imported from there.
    """
    if n % 2:
        raise ValueError('perfect matchings need an even n')
    return oracle.uniform_random_matching(n)


# --------------------------------------------------------------- production
def production_kernel(n, q, sector, depth=1, gatesets=None, transpose=False):
    """ `K^T` for this family via `shared.kernels.apply_layer`, ROW convention.

    `K[b, a] = K^T(b, a)`; row `b` is the probability vector `R_b`.  The delta
    start and the readout are spelled out rather than hidden, because which
    index is which is section 0.6 item 1 and getting it wrong is invisible to
    every diagonal readout.

    `transpose=True` is CORRUPTION 2 and lives here so the corrupted route
    differs from the real one by exactly one line.
    """
    gatesets = complete_layer(n) if gatesets is None else gatesets
    Nl = 1 << n
    S = np.zeros((2,)*n + (Nl,))
    for b in range(Nl):
        S[tuple((b >> (n - 1 - s)) & 1 for s in range(n)) + (b,)] = 1.0
    for _ in range(depth):
        S = K.apply_layer(S, gatesets, q, sector)
    out = np.zeros((Nl, Nl))
    for a in range(Nl):
        out[:, a] = S[tuple((a >> (n - 1 - s)) & 1 for s in range(n))]
    return out.T if transpose else out


def oracle_kernel(n, q, sector, depth=1, gatesets=None):
    gatesets = complete_layer(n) if gatesets is None else gatesets
    return oracle.kernel(n, q, sector, gatesets, depth=depth)


# ------------------------------------------------------------------- stages
def _oracle_calls():
    """ Every `(n, q, depths, mixture_size)` an oracle is built at, INCLUDING
    the stages outside `PLAN`.  Kept next to the stages so the cost model
    cannot go stale silently -- which is how it went stale on `graphs/path`. """
    calls = [(n, q, depths, n*(n - 1)//2) for (n, q, depths) in PLAN]
    calls.append((4, 2, (2, 4), 6))            # stage_teeth, truth='oracle'
    return calls


def stage_predict():
    rows = []
    for (n, q, depths, mix) in _oracle_calls():
        state_mb = q**(4*n)*8/1e6
        work = (1 << n)*sum(depths)*mix
        rows.append(dict(n=n, q=q, depths=list(depths),
                         oracle_state_mb=round(state_mb, 3),
                         oracle_twirls=work))
    est = sum(r['oracle_twirls']*r['oracle_state_mb']*SEC_PER_TWIRL_MB
              for r in rows)
    return rows, est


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
                assert rec['passed'], 'Phase 0 gate failed -- stop'
    return out


def stage_oracles(verbose=True):
    """ The assert-oracles, and A7's rank-2 statement as a POSITIVE gate. """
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
            lam1 = N.subdominant_modulus(Kp)
            Tmix = mixing_power(lam1)
            far = float(np.abs(np.linalg.matrix_power(Kp, Tmix) - H).max())
            half = float(np.abs(np.linalg.matrix_power(Kp, Tmix//2) - H).max())
            # detailed balance of K itself at this n and this layer word: A6
            # for THIS family.  `shared.kernels.assert_reversible` takes no n,
            # no layer word and no depth, so it cannot answer this (audit F21).
            pis = ([K.stationary(n, q, 'same', p) for p in (0, 1)]
                   if sector == 'same' else [K.stationary(n, q, 'mixed')])
            P5 = np.linalg.matrix_power(Kp, 5)
            db = max(float(np.abs(pi[:, None]*P5 - (pi[:, None]*P5).T).max())
                     for pi in pis)
            # S_n-invariance of the layer, which is THIS family's whole reach
            # story.  Checked here rather than asserted in prose: every
            # reduction in `chains.py` rests on it.
            sn = _sn_residual(Kp, n)
            rec = dict(n=n, q=q, sector=sector, haar_rank=rank,
                       haar_idempotent=idem, haar_absorbing=absorb,
                       subdominant=float(lam1), mixing_power=Tmix,
                       decays_to_haar=far, decays_to_haar_half_T=half,
                       limit_tol=limit_tol(n, Tmix),
                       detailed_balance_T5=db, sn_invariance=sn)
            out.append(rec)
            if verbose:
                print(f'  n={n} q={q} {sector:>5}: rank K_Haar = {rank} '
                      f'(want 2), K_Haar^2-K_Haar {idem:.1e}, '
                      f'K K_Haar-K_Haar {absorb:.1e}, lam_1 {lam1:.6f}, '
                      f'|K^{Tmix} - K_Haar| {far:.1e} '
                      f'(tol {limit_tol(n, Tmix):.1e}, at T/2 {half:.1e}), '
                      f'detailed balance(T=5) {db:.1e}, '
                      f'S_n invariance {sn:.1e}')
            assert rank == 2, 'A7: the Haar limit must be the rank-2 projector'
            assert far < limit_tol(n, Tmix), \
                'the chain does not converge to its reference'
            assert sn < tol(n), 'the layer does not commute with S_n'
    return out


def _sn_residual(Kp, n, gens=None):
    """ `max ||P^T K P - K||` over the adjacent transpositions, which generate
    `S_n`.  A permutation of sites acts on labels by permuting bits. """
    Nl = 1 << n
    bits = ((np.arange(Nl)[:, None] >> np.arange(n - 1, -1, -1)) & 1)
    worst = 0.0
    for s in range(n - 1):
        perm_bits = bits.copy()
        perm_bits[:, [s, s + 1]] = perm_bits[:, [s + 1, s]]
        idx = perm_bits @ (1 << np.arange(n - 1, -1, -1))
        worst = max(worst, float(np.abs(Kp[np.ix_(idx, idx)] - Kp).max()))
    return worst


def stage_teeth(verbose=True):
    """ Phase 0b: corrupt the route on purpose and record the margin.

    Two columns, and they are the point rather than decoration: the full kernel
    and the diagonal alone.  Every diagonal readout is blind to a transposed
    applier because `diag(M^t) = diag((M^T)^t)`, so the second column measures
    the blindness the gate exists to compensate for, ON THIS FAMILY.
    """
    out = []
    q = 2
    for n, truth_kind in ((4, 'oracle'), (6, 'production'), (8, 'production')):
        for sector in K.SECTORS:
            for T in (2, 4):
                truth = (oracle_kernel(n, q, sector, depth=T)
                         if truth_kind == 'oracle'
                         else production_kernel(n, q, sector, depth=T))
                bads = [('wrong_layer_rule',
                         production_kernel(n, q, sector, depth=T,
                                           gatesets=matching_layers(n))),
                        ('transposed_applier',
                         production_kernel(n, q, sector, depth=T,
                                           transpose=True))]
                for name, bad in bads:
                    d = float(np.abs(bad - truth).max())
                    dd = float(np.abs(np.diag(bad) - np.diag(truth)).max())
                    rec = dict(n=n, q=q, sector=sector, T=T, corruption=name,
                               truth=truth_kind, full=d, diagonal=dd,
                               tol=tol(n), caught_on_full=bool(d > tol(n)),
                               caught_on_diagonal=bool(dd > tol(n)))
                    out.append(rec)
                    if verbose:
                        print(f'  n={n} {sector:>5} T={T} {name:>18} vs '
                              f'{truth_kind:>10}: full {d:.2e} '
                              f'{"CAUGHT" if rec["caught_on_full"] else "MISSED"}'
                              f'   diagonal {dd:.2e} '
                              f'{"CAUGHT" if rec["caught_on_diagonal"] else "MISSED"}')
                    assert rec['caught_on_full'], f'{name} not caught -- gate inert'

    # A third tooth, for the OTHER gate in this file: `T -> infinity gives
    # Haar` in `stage_oracles`.  The corruption is the auditor's C1 Class 3 --
    # the trace/stationary measure standing in for the Haar row, this project's
    # most-repeated error class.
    for sector in K.SECTORS:
        n2, q2 = 4, 2
        Kp = production_kernel(n2, q2, sector)
        pi = ((K.stationary(n2, q2, 'same', 0)
               + K.stationary(n2, q2, 'same', 1))/2 if sector == 'same'
              else K.stationary(n2, q2, 'mixed'))
        bad = np.tile(pi, (1 << n2, 1))
        Tm = mixing_power(N.subdominant_modulus(Kp))
        seen = float(np.abs(np.linalg.matrix_power(Kp, Tm) - bad).max())
        rec = dict(n=n2, q=q2, sector=sector, T=Tm,
                   corruption='stationary_measure_as_haar_reference',
                   residual_against_wrong_reference=seen,
                   limit_tol=limit_tol(n2, Tm),
                   rank_of_wrong_reference=int(np.linalg.matrix_rank(
                       bad, tol=1e-10)),
                   caught=bool(seen > limit_tol(n2, Tm)))
        out.append(rec)
        if verbose:
            print(f'  n={n2} {sector:>5}: stationary-measure-as-Haar residual '
                  f'{seen:.2e} (tol {limit_tol(n2, Tm):.1e}), rank '
                  f'{rec["rank_of_wrong_reference"]} (Haar is 2) '
                  f'{"CAUGHT" if rec["caught"] else "MISSED"}')
        assert rec['caught'], 'the decays-to-Haar check is inert'
    return out


def main():
    t0 = time.time()
    plan, est = stage_predict()
    print('PREDICT (PATTERN.md rule 16) -- oracle cost, every stage:')
    for r in plan:
        print(f'  n={r["n"]} q={r["q"]} depths={r["depths"]}: state '
              f'{r["oracle_state_mb"]} MB, {r["oracle_twirls"]} twirl-passes')
    print(f'  estimated total: {est:.1f} s (cap {cap.CAP_SECONDS} s)')
    with cap.capped():
        print('\nPHASE 0 -- production vs the independent construction')
        gate = stage_gate()
        print('\nassert-oracles')
        orc = stage_oracles()
        print('\nPHASE 0b -- teeth')
        teeth = stage_teeth()
    rec = dict(family='graphs/complete', q=2,
               generated_by='families/graphs/complete/phase0.py',
               predicted_seconds=est, cost_seconds=round(time.time() - t0, 2),
               gate=gate, oracles=orc, teeth=teeth)
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, 'reference'), exist_ok=True)
    path = os.path.join(here, 'reference', 'phase0.json')
    with open(path, 'w') as f:
        json.dump(rec, f, indent=1)
    print(f'\nwrote {path}  ({rec["cost_seconds"]} s, predicted {est:.1f} s)')


if __name__ == '__main__':
    main()
