#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 0 and Phase 0b for `graphs/cycle`.

Phase 0 gates the production route against an INDEPENDENT construction; Phase 0b
feeds that gate deliberate corruptions and records the margin by which each is
caught, on the full kernel and on the diagonal alone.  The second half is where
the information is: a comparison passing tells you the route is right OR that the
gate is inert, and it does not distinguish them.

THE INDEPENDENT CONSTRUCTION IS NOT WRITTEN HERE.  It is
`tests/test_independent_kernel.py`, which is family-general -- it takes a
`gatesets` mixture like `shared.kernels.apply_layer` does -- and which shares
with production only the conventions the two must agree on to be comparable.  It
has no Weingarten calculus, no closed-form edge kernel, no closed-form Haar
reference, and it propagates the full `q^(4n)` two-copy operator rather than a
label vector, so a depth-2 comparison is a real test of A5/Markovianity rather
than a restatement of it (`PATTERN.md` section 0.1).  Reusing it rather than
writing a third oracle is deliberate: duplicated *physics* is a cross-check,
duplicated *plumbing* is drift (`CONVENTIONS.md` section 9).

THE FIRST CORRUPTION IS THE OTHER CELL ON THIS CONNECTIVITY.  `PATTERN.md`
Phase 0b names "an edge-averaged mixture over the same edges", which is
`perfect_matching`'s wrong rule and is this family's RIGHT rule -- running it
here would be a no-op and the stage would pass while testing nothing.  The wrong
rule on the ring is `alternating_disjoint`, i.e. `brickwork/periodic_boundary`,
the other cell of `families/README.md`'s grid on this connectivity.  (The path
Implementer filed the same defect for `graphs/path`; it is the same defect, and
it is inert on four of the seven cells.  Recorded again here because a defect
report with two independent sightings is a different object from one with one.)

**That corruption needs an even `n` and this is a fact about the ring, not about
the code.**  A periodic brickwork is a proper 2-colouring of the cycle's edges,
which exists only for even `n`; at odd `n` there is no alternating-disjoint
decomposition to be wrong with.  So the corruption is run at `n = 4, 6, 8` and
the odd sizes carry the transposed-applier corruption alone.  This is a genuine
structural difference from `graphs/path`, where the alternating decomposition
exists at every `n`.

EXEMPTIONS, written down rather than skipped (`PATTERN.md` rule 17).

  * *Phase 0 is exempt from section 0.6 item 6 (carry the deviation, reproject
    every step): it compares whole kernels entrywise, so there is no reference
    row to deviate from and no tail being read.*  This is the exemption
    section 0.8 rule 5 uses as its worked example.

THE CAP.  `shared/budget.py` enforces it in process.  The cap is 600 s for the
overnight shift by explicit user decision; this file predicts and runs in
seconds, and the prediction covers **every** stage that builds an oracle, not
just `PLAN` -- the path Implementer's first run blew the cap because the
prediction modelled the gate stage and the expensive stage was a different one.
`_oracle_calls` is that fix, inherited as a design rather than as code.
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
from families.graphs.cycle import ensemble                         # noqa: E402

sys.path.insert(0, os.path.join(_ROOT, 'tests'))
import test_independent_kernel as oracle                           # noqa: E402


#: `PATTERN.md` Phase 0: the tolerance is not a constant, it scales like the
#: size of the object.  `row_functional_floor(n) = 2^n * eps_mach`; a small
#: multiple of it is the same scale Phase 1.1's floor-and-plateau uses, and
#: quoting one number in two phases is the point.
TOL_MULTIPLE = 64.0

#: Seconds per (oracle twirl x MB of oracle state).  Taken from the path
#: family's calibrated measurement on this interpreter and RE-CHECKED by
#: `cap.check` at the end of every run -- if the ratio misses, the miss is the
#: finding and this constant is what to re-measure.  It is a property of the
#: oracle and the machine, not of the family, which is why importing the number
#: (not the code) is legitimate here.
SEC_PER_TWIRL_MB = 8.6e-3


def tol(n):
    return TOL_MULTIPLE*N.row_functional_floor(n)


def mixing_power(lam1, target=1e-16):
    """ The smallest power of two `T` with `lam1^T < target`.

    CHOSEN rather than taken large: `matrix_power` reaches `K^T` by repeated
    squaring and each squaring doubles the absolute error, so a fixed large
    power makes the `T -> infinity` check fail for accumulation rather than for
    the failure it exists for.
    """
    if not 0.0 < lam1 < 1.0:
        raise ValueError(f'lam1={lam1} is not in (0,1)')
    T = 1
    while lam1**T >= target:
        T *= 2
    return T


def limit_tol(n, T):
    """ Tolerance for the `T -> infinity gives Haar` check, which is NOT
    `tol(n)`: the squaring ladder accumulates like `T * eps_mach`. """
    return max(tol(n), 8.0*T*np.finfo(float).eps)


# --------------------------------------------------------------- layer specs
def cycle_layer(n):
    """ This family: `n` gate sets, each ONE edge of the ring, averaged. """
    return ensemble.layers(n)


def path_layer(n):
    """ A THIRD corruption, and it is the one this family is most exposed to:
    the same rule with the wraparound edge dropped, i.e. `graphs/path`.

    Not in `PATTERN.md`'s list of two.  It is here because the cycle's whole
    difference from its nearest neighbour is one edge in a mixture of `n`, so
    "somebody built the edge list with `range(n-1)`" is the off-by-one this
    family will actually meet, and it is exactly the shape
    `shared.notions.subdominant_modulus` warns about (a layer that misses an
    edge leaves the kernel row-stochastic, non-negative and reversible).  The
    margin it is caught by is the interesting number, because it is the
    smallest of the three by construction.
    """
    return [[(i, i + 1)] for i in range(n - 1)]


def brickwork_layers(n):
    """ THE WRONG RULE ON THE SAME GRAPH -- `brickwork/periodic_boundary`.

    Two alternating disjoint layers on the ring's `n` edges: the even bonds
    `(0,1), (2,3), ...` then the odd bonds `(1,2), (3,4), ..., (n-1,0)`.  Each
    is a single gate set applied SIMULTANEOUSLY, i.e. a product, and the
    depth-`T` kernel is an alternating PRODUCT rather than a power.

    Even `n` only, and that is the ring's fact rather than this function's: a
    2-colouring of the cycle's edges exists iff `n` is even.

    Present only as a corruption.  `brickwork/periodic_boundary` is a declared,
    inactive cell of the registry and activating it is somebody's deliberate
    decision, not a side effect of needing a corruption.
    """
    if n % 2:
        raise ValueError(
            f'a periodic brickwork needs even n; the cycle on n={n} has no '
            f'proper 2-colouring of its edges. There is no alternating-'
            f'disjoint rule on an odd ring to be wrong with.')
    even = [(i, i + 1) for i in range(0, n, 2)]
    odd = [(i, i + 1) for i in range(1, n - 1, 2)] + [(0, n - 1)]
    return [[even], [odd]]


# --------------------------------------------------------------- production
def production_kernel(n, q, sector, depth=1, gatesets=None, transpose=False):
    """ `K^T` for this family via `shared.kernels.apply_layer`, ROW convention.

    `K[b, a] = K^T(b, a)`; row `b` is the probability vector `R_b`.  The
    delta-start and the readout are spelled out rather than hidden, because
    which index is which is section 0.6 item 1 and getting it wrong is
    invisible to every diagonal readout.

    `transpose=True` is the transposed-applier corruption and lives here rather
    than in the caller so that the corrupted route differs from the real one by
    exactly one line.
    """
    gatesets = cycle_layer(n) if gatesets is None else gatesets
    Nl = 1 << n
    S = np.zeros((2,)*n + (Nl,))
    for b in range(Nl):
        S[tuple((b >> (n - 1 - s)) & 1 for s in range(n)) + (b,)] = 1.0
    for t in range(depth):
        S = K.apply_layer(S, gatesets[t % len(gatesets)]
                          if _alternating(gatesets) else gatesets, q, sector)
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
    gatesets = cycle_layer(n) if gatesets is None else gatesets
    return oracle.kernel(n, q, sector, gatesets, depth=depth)


# ------------------------------------------------------------------- stages
#: `(n, q, depths)`.  Cheapest first, and small: the oracle's state is
#: `q^(4n)` float64 per label -- 65 kB at n=3 q=2, 0.5 MB at n=4 q=2, 8 MB at
#: n=5 q=2, 4 MB at n=3 q=3 -- so its reach is short and reached suddenly.
#: `n = 3, q = 3` is here to catch a `q = 2` baked into a gate constant, which
#: is the cheapest place for one to hide.  `n = 3` is the triangle, which is
#: also `graphs/complete` at `n = 3`; that coincidence is a fact about small
#: rings and is not used for anything.
PLAN = [(3, 2, (1, 2, 3)),
        (4, 2, (1, 2, 3)),
        (3, 3, (1, 2)),
        (5, 2, (1, 2))]


def _oracle_calls():
    """ Every `(n, q, depths)` an oracle is built at OUTSIDE `PLAN`.

    Kept next to the stages that make the calls so the cost model cannot go
    stale silently -- which is exactly how it went stale on the neighbouring
    family, where the prediction covered the gate stage and a different stage
    blew the cap.
    """
    return [(4, 2, (2, 4, 6)),                # stage_teeth, truth='oracle'
            (4, 2, (1, 2, 3, 4, 6, 8))]       # stage_notions


def stage_predict():
    """ `PATTERN.md` Phase 0 / rule 16: state the size of the object and predict
    the wall time BEFORE running. """
    rows = []
    for (n, q, depths) in PLAN:
        rows.append(dict(n=n, q=q, depths=list(depths), stage='PLAN',
                         oracle_state_mb=round(q**(4*n)*8/1e6, 3),
                         oracle_twirls=(1 << n)*sum(depths)*n))
    for n, q, depths in _oracle_calls():
        rows.append(dict(n=n, q=q, depths=list(depths), stage='beyond PLAN',
                         oracle_state_mb=round(q**(4*n)*8/1e6, 3),
                         oracle_twirls=(1 << n)*sum(depths)*n))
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
            lam1 = N.subdominant_modulus(Kp)
            Tmix = mixing_power(lam1)
            far = float(np.abs(np.linalg.matrix_power(Kp, Tmix) - H).max())
            half = float(np.abs(np.linalg.matrix_power(Kp, Tmix//2) - H).max())
            # Detailed balance of `K^T` itself (not of the edge kernel): A6 for
            # THIS family at THIS depth.  `shared.kernels.assert_reversible`
            # takes no n, no layer word and no depth, so it cannot answer this
            # (audit F21) -- computed here rather than delegated.  A6 matters
            # here for the same reason it does on the path: i.i.d. layers make
            # the depth-T word a single repeated letter, hence a palindrome.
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
    q = 2
    # `n = 4` is the real Phase 0b: the corrupted route is compared against the
    # INDEPENDENT construction, which is what makes it the same comparison
    # Phase 0 ran.  `n = 5, 6, 8` are compared against the already-gated
    # production route and are labelled `truth='production'`: the oracle holds
    # `q^(4n)` per label -- 0.5 MB at n=4, 134 MB at n=6.  They are kept because
    # how the margin SCALES is the interesting half, and a margin measured at
    # one `n` is not a margin.  `n = 5` is the odd size, where the brickwork
    # corruption does not exist.
    for n, truth_kind in ((4, 'oracle'), (5, 'production'),
                          (6, 'production'), (8, 'production')):
        for sector in K.SECTORS:
            for T in (2, 4, 6):
                truth = (oracle_kernel(n, q, sector, depth=T)
                         if truth_kind == 'oracle'
                         else production_kernel(n, q, sector, depth=T))
                bads = [('dropped_wraparound_edge',
                         production_kernel(n, q, sector, depth=T,
                                           gatesets=path_layer(n))),
                        ('transposed_applier',
                         production_kernel(n, q, sector, depth=T,
                                           transpose=True))]
                if n % 2 == 0:
                    bads.insert(0, ('wrong_layer_rule',
                                    production_kernel(n, q, sector, depth=T,
                                                      gatesets=brickwork_layers(n))))
                for name, bad in bads:
                    d = float(np.abs(bad - truth).max())
                    dd = float(np.abs(np.diag(bad) - np.diag(truth)).max())
                    rec = dict(n=n, q=q, sector=sector, T=T, corruption=name,
                               truth=truth_kind, full=d, diagonal=dd,
                               tol=tol(n), caught_on_full=bool(d > tol(n)),
                               caught_on_diagonal=bool(dd > tol(n)))
                    out.append(rec)
                    if verbose:
                        print(f'  n={n} q={q} {sector:>5} T={T} '
                              f'{name:>24} vs {truth_kind:>10}: full {d:.2e} '
                              f'{"CAUGHT" if rec["caught_on_full"] else "MISSED"}'
                              f'   diagonal {dd:.2e} '
                              f'{"CAUGHT" if rec["caught_on_diagonal"] else "MISSED"}')

    # A tooth for the OTHER gate in this file: the `T -> infinity gives Haar`
    # check of `stage_oracles`.  The corruption is the auditor's C1 Class 3 --
    # the stationary/trace measure standing in for the Haar row, this project's
    # most-repeated error class -- and every check on the PROPAGATION passes it.
    for sector in K.SECTORS:
        n2, q2 = 4, 2
        Kp = production_kernel(n2, q2, sector)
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

    # Two cheaper teeth on the shared guards, because a guard never seen to fire
    # is not a guard.
    fired = False
    try:
        K.apply_layer(np.zeros((2,)*4 + (1,)), [ensemble.edges(4)], 2, 'same')
    except ValueError as exc:
        fired = 'not a set of disjoint edges' in str(exc)
    out.append(dict(corruption='cycle_edges_as_one_gate_set',
                    guard='shared.kernels.apply_layer disjointness check',
                    fired=bool(fired)))
    if verbose:
        print(f'  guard on a non-disjoint gate set (the whole ring as one '
              f'simultaneous layer): {"FIRED" if fired else "DID NOT FIRE"}')

    fired2 = False
    try:
        ensemble.edges(2)
    except ValueError as exc:
        fired2 = 'at least 3 sites' in str(exc)
    out.append(dict(corruption='cycle_at_n_2',
                    guard='ensemble.edges refuses the degenerate 2-cycle',
                    fired=bool(fired2)))
    if verbose:
        print(f'  guard on the degenerate 2-cycle (a multigraph, not a ring): '
              f'{"FIRED" if fired2 else "DID NOT FIRE"}')
    return out


def stage_notions(verbose=True):
    """ All nine notions, from production and from the oracle, compared.

    A1 (transposition invariance) IS A FAMILY DECLARATION WITH NO SHARED
    SOURCE, and it is declared here as `True` with its reason, not defaulted:
    every layer of this family is one Haar gate drawn i.i.d., so the depth-`T`
    layer word is a single repeated letter and is trivially a palindrome -- the
    mechanism that makes A1 fail for brickwork at even depth (a non-palindromic
    word) is absent.  Corroborating measurement in `stage_oracles`: detailed
    balance of `K^5` in both sectors.  **Status [D], derived, not [V]:** no
    orientation-word sweep exists in this repo to measure it against, so the
    four strong notions inherit that status.  Both settings are run so the weak
    numbers are visibly unaffected by the declaration.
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
        for k in ('arg_relative_same', 'ties_relative_same',
                  'arg_additive_same', 'ties_additive_same'):
            row[k] = int(a[k])
        row['floor'] = a['floor']
        out.append(row)
        if verbose:
            print(f'  n={n} q={q} T={T}: worst |production - oracle| over the '
                  f'nine notions = {worst:.2e}   eps_r(weak) = '
                  f'{a["relative_weak"]:.6e}  argmax {a["arg_relative_same"]:2d} '
                  f'(ties {a["ties_relative_same"]})')
    return out


def run(verbose=True):
    cap.hard_cap()
    plan, est = stage_predict()
    token = cap.predict('graphs/cycle Phase 0 + 0b', max(est, 1.0),
                        ns=[r['n'] for r in plan])
    t0 = time.time()
    if verbose:
        print('== plan ==')
        for r in plan:
            print(f'  n={r["n"]} q={r["q"]} depths={r["depths"]}: oracle '
                  f'state {r["oracle_state_mb"]:.3f} MB/label, '
                  f'{r["oracle_twirls"]} twirls  [{r["stage"]}]')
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
    cap.clear_cap()

    ok = (all(r['passed'] for r in gate)
          and all(r.get('caught_on_full', True) for r in teeth)
          and all(r.get('fired', True) for r in teeth)
          and all(r['worst_notion_absdiff'] < tol(r['n']) for r in notions))
    return dict(family='graphs/cycle', layer_rule=ensemble.LAYER_RULE,
                generated_by='families/graphs/cycle/phase0.py',
                code_version=1, status='[V]',
                interpreter=sys.executable,
                cost_seconds=round(time.time() - t0, 3),
                budget=budget, plan=plan, gate=gate, oracles=oracles,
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
