#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`PATTERN.md` Phase 0 and Phase 0b for `brickwork/periodic_boundary`.

The structure is `families/brickwork/open_boundary/phase0.py`'s and its
docstring states the shared reasoning -- depth-cycle driver on both sides of the
gate, the live wrong-layer-rule corruption, the exemptions.  **Only what is
different about the ring is written here**, and three things are:

**1. EVEN `n` ONLY, AND THE COST LADDER HAS A HOLE IN IT.**  A periodic
brickwork layer pair is a proper 2-edge-colouring of `C_n`, which exists iff `n`
is even (`ensemble._check_n` raises otherwise, rather than silently returning
the OPEN-boundary layers).  So the oracle's `n = 3` and `n = 5` rungs -- which
the open chain uses to cover `q = 3` cheaply and to check a second odd size --
**do not exist here**, and the next rung after `n = 4` is `n = 6`, where the
oracle state jumps from `0.5 MB` to `134 MB` per label.  That is a real
thinness in this family's Phase 0 relative to the open one and it is recorded
rather than papered over: the `q = 3` gate below runs at `n = 4` on **one row**,
via a memory-lean row-at-a-time oracle, because sixteen `q = 3` projectors at
`n = 4` is `5.5 GB`.

**2. THE SHIFT AUTOMORPHISM, WHICH IS THE FAMILY'S DEFINING STRUCTURE AND IS
MEASURED HERE RATHER THAN CITED.**  Rotating the ring by one site carries the
even bond set exactly onto the odd bond set.  Therefore:

  * the two cycle phases are related by a RELABELLING, not merely conjugate:
    `K_{t0=1} = P K_{t0=0} P^T` with `P` the one-site rotation permutation;
  * at EVEN depth the reversed layer word `(K_o K_e)^{T/2}` **is** the `t0 = 1`
    word, so the reversed kernel is a relabelling of the forward one;
  * hence every functional that is a **max over all labels** is unchanged under
    reversal, even though individual rows move.

That is the whole content of "periodic is rescued from `A1`'s even-depth
failure", and `stage_shift` measures all three parts: the permutation residual
(expected `0`), the row movement (expected `O(0.1)`), and the notion-by-notion
agreement.  **It is a property of the FUNCTIONAL, not of the ensemble** -- a
future readout that is not a max over all labels would not inherit it -- so the
rescue is recorded as its own field and is NOT folded into `a1_holds`.

**3. `wrong_cycle_phase` IS THEREFORE NOT A CORRUPTION HERE, AND THAT IS THE
POINT.**  On the open chain it is a genuinely different ensemble and the teeth
catch it at `1.5e-1` to `9.6e-1`.  On the ring it moves the kernel entrywise by
the same order and moves **no notion at all**.  It is run in `stage_teeth`
anyway, labelled `relabelling_not_corruption`, because a stage that quietly
dropped it would lose the one measurement that separates this family from the
open one.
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
from families.brickwork.periodic_boundary import ensemble          # noqa: E402

sys.path.insert(0, os.path.join(_ROOT, 'tests'))
import test_independent_kernel as oracle                           # noqa: E402


FAMILY = 'brickwork/periodic_boundary'
TOL_MULTIPLE = 64.0
SEC_PER_TWIRL_MB = 8.6e-3

#: `(n, q, depths, rows)`.  `rows=None` means every row.  See the docstring for
#: why there is no `n = 3` or `n = 5` rung and why `q = 3` runs on one row.
PLAN = [(4, 2, (1, 2, 3, 4), None),
        (4, 3, (1, 2), (9,))]


def tol(n):
    return TOL_MULTIPLE*N.row_functional_floor(n)


# ---------------------------------------------------------------- production
def _delta_state(n):
    Nl = 1 << n
    S = np.zeros((2,)*n + (Nl,))
    for b in range(Nl):
        S[tuple((b >> (n - 1 - s)) & 1 for s in range(n)) + (b,)] = 1.0
    return S


def _read_kernel(S, n):
    Nl = 1 << n
    out = np.zeros((Nl, Nl))
    for a in range(Nl):
        out[:, a] = S[tuple((a >> (n - 1 - s)) & 1 for s in range(n))]
    return out


def production_kernel(n, q, sector, depth=1, layer_cycle=None, t0=0,
                      transpose=False, averaged=False):
    """ `K^(T)(b, a)`, ROW convention, via `apply_cycle`.  `averaged=True` and
    `transpose=True` are the two corruptions, one argument away from the real
    route each. """
    layer_cycle = ensemble.layers(n) if layer_cycle is None else layer_cycle
    S = _delta_state(n)
    if averaged:
        flat = drv.averaged_layer(layer_cycle)
        for _ in range(depth):
            S = K.apply_layer(S, flat, q, sector)
    else:
        S = drv.apply_cycle(S, layer_cycle, q, sector, depth, t0=t0)
    out = _read_kernel(S, n)
    return out.T if transpose else out


def period_kernel(n, q, sector, t0=0):
    """ The ONE-PERIOD operator (two layers), for the spectral gap. """
    return production_kernel(n, q, sector, depth=ensemble.PERIOD, t0=t0)


def shift_permutation(n, k=1):
    """ The label permutation induced by rotating the ring `k` sites.

    Site `i` of the rotated chain is site `(i - k) mod n` of the original, and
    labels are bit strings with site 0 in the MOST significant position -- the
    same convention `_delta_state` and `_read_kernel` use, spelled out here
    because getting it backwards produces a permutation that is still a
    permutation and still looks plausible.
    """
    Nl = 1 << n
    perm = np.empty(Nl, dtype=int)
    for b in range(Nl):
        bits = [(b >> (n - 1 - s)) & 1 for s in range(n)]
        rot = [bits[(s - k) % n] for s in range(n)]
        perm[b] = sum(v << (n - 1 - s) for s, v in enumerate(rot))
    return perm


# -------------------------------------------------------------------- oracle
def _oracle_cycle_curve(n, q, sector, layer_cycle, depths, t0=0, rows=None,
                        lean=False):
    """ `{T: K^(T)}` from the independent construction, driven around the cycle.

    One propagation per row, reading out at every requested depth, which is
    where the saving is: a separate call per depth re-propagates from scratch.

    `lean=True` builds the readout projectors ONE AT A TIME instead of holding
    all `2^n` of them.  At `n = 4, q = 3` the full list is `16 x 344 MB =
    5.5 GB`; lean holds two operators, `688 MB`, and pays for it by rebuilding
    each projector per readout (`0.38 s` each, measured).  That trade is why
    the `q = 3` gate here is one row rather than sixteen.

    This is `tests/test_independent_kernel.py`'s machinery -- `projector`,
    `apply_layer`, `trace`, `trace_product` -- with the depth loop indexing
    `(t0 + t) % len(cycle)`.  Same missing driver as on the production side.
    """
    Nl = 1 << n
    rows = range(Nl) if rows is None else rows
    L = len(layer_cycle)
    dmax = max(depths)
    P = None if lean else [oracle.projector(n, q, sector, a)
                           for a in range(Nl)]
    out = {T: np.zeros((Nl, Nl)) for T in depths}
    for b in rows:
        Y = (oracle.projector(n, q, sector, b) if lean else P[b])
        trb = oracle.trace(Y, n)
        for t in range(dmax):
            Y = oracle.apply_layer(Y, n, layer_cycle[(t0 + t) % L], q, sector)
            T = t + 1
            if T in out:
                for a in range(Nl):
                    Pa = (oracle.projector(n, q, sector, a) if lean else P[a])
                    out[T][b, a] = oracle.trace_product(Pa, Y, n)/trb
    return out


# -------------------------------------------------------------------- stages
def _twirls(n, depth, layer_cycle):
    L = len(layer_cycle)
    return sum(len(g) for t in range(depth) for g in layer_cycle[t % L])


def stage_predict():
    """ Size of the object and predicted wall time, before anything runs, over
    EVERY stage that builds an oracle. """
    rows = []
    for where, (n, q, depths, rws) in (
            [('PLAN', p) for p in PLAN]
            + [('beyond PLAN', c) for c in _oracle_calls()]):
        cyc = ensemble.layers(n)
        nrows = (1 << n) if rws is None else len(rws)
        rows.append(dict(stage=where, n=n, q=q, depths=list(depths),
                         rows=nrows,
                         oracle_state_mb=round(q**(4*n)*8/1e6, 3),
                         oracle_twirls=nrows*_twirls(n, max(depths), cyc)))
    est = sum(r['oracle_twirls']*r['oracle_state_mb']*SEC_PER_TWIRL_MB
              for r in rows)
    # the q=3 rung is dominated by projector rebuilds, not twirls: 16 readout
    # projectors per (row, depth) at 0.38 s + 0.2 s each, measured.
    est += 2*16*0.58
    return rows, est


def _oracle_calls():
    return [(4, 2, (1, 2, 3, 4), None)]          # stage_teeth + stage_notions


def stage_gate(verbose=True):
    """ Phase 0: production vs the independent construction, entrywise. """
    out = []
    for (n, q, depths, rws) in PLAN:
        cyc = ensemble.layers(n)
        for sector in K.SECTORS:
            oc = _oracle_cycle_curve(n, q, sector, cyc, depths, rows=rws,
                                     lean=(q != 2))
            idx = np.arange(1 << n) if rws is None else np.array(rws)
            for T in depths:
                a = production_kernel(n, q, sector, depth=T)[idx]
                b = oc[T][idx]
                d = float(np.abs(a - b).max())
                dd = float(np.abs(a[:, idx].diagonal()
                                  - b[:, idx].diagonal()).max())
                rec = dict(n=n, q=q, sector=sector, T=T, rows=len(idx),
                           full=d, diagonal=dd, tol=tol(n),
                           passed=bool(d < tol(n)))
                out.append(rec)
                if verbose:
                    print(f'  n={n} q={q} {sector:>5} T={T} '
                          f'({len(idx)} rows): |dK|_max = {d:.2e}  '
                          f'(tol {tol(n):.1e})  '
                          f'{"OK" if rec["passed"] else "FAIL"}')
    return out


def stage_alternation(verbose=True):
    """ The defining property, with the margin recorded rather than a bare
    `not allclose`.  See the open chain for the reasoning. """
    out = []
    q = 2
    for n in (4, 6, 8):
        cyc = ensemble.layers(n)
        for sector in K.SECTORS:
            S = _delta_state(n)
            Ke = _read_kernel(K.apply_layer(S, cyc[0], q, sector), n)
            Ko = _read_kernel(K.apply_layer(S, cyc[1], q, sector), n)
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
                      f'{d_comm:.2e}, spectra differ by {d_spec:.2e}')
            assert d_avg > tol(n), \
                'the alternating product equals the averaged power: the depth ' \
                'cycle is not being driven'
            assert d_spec < 1e-9, \
                'the two cycle phases are conjugate and must be isospectral'
    return out


def stage_shift(verbose=True):
    """ THE RING'S OWN STRUCTURE, MEASURED: is the reversed word a relabelling?

    Three parts, and reporting all three is the point -- the first two are what
    make the third mean something rather than being a coincidence at one `n`.

      1. `phase_is_relabelling`: `max |K_{t0=1} - P K_{t0=0} P^T|` with `P` the
         one-site rotation.  Expected exactly `0` -- rotating by one site
         carries the even bond set onto the odd bond set.
      2. `rows_move_by`: `max |K_{t0=1} - K_{t0=0}|`, i.e. how far individual
         rows travel under that relabelling.  Expected `O(0.1)`; it is what
         makes the invariance a non-trivial statement.
      3. `notions_move_by`: the worst absolute difference over every notion
         computed at both phases.  Expected `0` at machine epsilon.

    **At EVEN depth the reversed layer word IS the `t0 = 1` word** (`(K_o
    K_e)^{T/2}` against `(K_e K_o)^{T/2}`), so part 3 at even depth is exactly
    the statement that this family is rescued from `A1`'s even-depth failure --
    for max-over-labels functionals, and for those only.

    The same measurement on `brickwork/open_boundary` fails at part 1: the
    chain has no such automorphism.  Recorded here as the contrasting number
    rather than left as an assertion about the other family.
    """
    out = []
    q = 2
    for n in (4, 6, 8):
        cyc = ensemble.layers(n)
        P = shift_permutation(n, 1)
        for T in (1, 2, 3, 4):
            per = {s: period_kernel(n, q, s) for s in K.SECTORS}
            k0 = {s: production_kernel(n, q, s, depth=T) for s in K.SECTORS}
            k1 = {s: production_kernel(n, q, s, depth=T, t0=1)
                  for s in K.SECTORS}
            relab = max(float(np.abs(k1[s] - k0[s][np.ix_(P, P)]).max())
                        for s in K.SECTORS)
            moved = max(float(np.abs(k1[s] - k0[s]).max()) for s in K.SECTORS)
            lic = ensemble.a1_holds(T)
            a = N.notions_at_depth(k0, n, q, period_kernels=per,
                                   sector_collapse_licensed=lic)
            b = N.notions_at_depth(k1, n, q, period_kernels=per,
                                   sector_collapse_licensed=lic)
            worst = max(abs(float(a[k]) - float(b[k]))
                        for k in N.NOTIONS if k in a)
            rec = dict(n=n, q=q, T=T, reversed_word_is_this=(T % 2 == 0),
                       phase_is_relabelling=relab, rows_move_by=moved,
                       notions_move_by=worst, A1=bool(lic))
            out.append(rec)
            if verbose:
                print(f'  n={n} T={T}: |K_1 - P K_0 P^T| = {relab:.2e}, rows '
                      f'move by {moved:.2e}, worst notion moves by '
                      f'{worst:.2e}'
                      + ('   <- reversed word, A1 false, MAX UNMOVED'
                         if T % 2 == 0 else ''))
            assert relab < tol(n), \
                'the one-site rotation does not carry the even layer to the ' \
                'odd one: either the permutation convention or the layer spec ' \
                'is wrong'
    return out


def stage_oracles(verbose=True):
    """ Assert-oracles, `A7` as a positive gate, and `A6` per depth parity.

    `shared.kernels.reversibility_residual` is reported beside the measured
    detailed balance for the same reason as in the open chain: it takes no `n`,
    no layer word and no depth, so it is green at exactly the
    depths where the property is false here.
    """
    out = []
    for (n, q, _, _) in PLAN:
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
            Tp = 1
            while lam1**Tp >= 1e-16:
                Tp *= 2
            Tdepth = ensemble.PERIOD*Tp
            far = float(np.abs(production_kernel(n, q, sector, depth=Tdepth)
                               - H).max())
            lim_tol = max(tol(n), 8.0*Tdepth*np.finfo(float).eps)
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
                      f'(want 2), period lam_1 {lam1:.6f}, '
                      f'|K^{Tdepth}-K_Haar| {far:.1e}; detailed balance T=3 '
                      f'(odd) {db[3]:.1e} vs T=4 (even, A6 FAILS) '
                      f'{db[4]:.1e}; shared assert_reversible says '
                      f'{K.reversibility_residual(q, sector):.1e}')
            assert rank == 2, 'A7: the Haar limit must be the rank-2 projector'
            assert far < lim_tol, \
                'the chain does not converge to its reference'
    return out


def stage_teeth(verbose=True):
    """ Phase 0b: corrupt on purpose, record the margin, two columns.

    `wrong_cycle_phase` is included and is **labelled a relabelling, not a
    corruption** -- see the module docstring.  It is caught entrywise and moves
    no notion, and that pair of facts is this family's whole difference from the
    open one.
    """
    out = []
    q = 2
    for n, truth_kind in ((4, 'oracle'), (6, 'production'), (8, 'production')):
        cyc = ensemble.layers(n)
        edge_avg = [[[e] for layer in cyc for g in layer for e in g]]
        truths = {}
        if truth_kind == 'oracle':
            for sector in K.SECTORS:
                truths[sector] = _oracle_cycle_curve(n, q, sector, cyc,
                                                     (1, 2, 3, 4))
        for sector in K.SECTORS:
            for T in (1, 2, 3, 4):
                truth = (truths[sector][T] if truth_kind == 'oracle'
                         else production_kernel(n, q, sector, depth=T))
                bads = [
                    ('averaged_layers_power',
                     production_kernel(n, q, sector, depth=T, averaged=True)),
                    ('transposed_applier',
                     production_kernel(n, q, sector, depth=T, transpose=True)),
                    ('edge_averaged_same_edges',
                     production_kernel(n, q, sector, depth=T,
                                       layer_cycle=edge_avg)),
                    ('wrong_cycle_phase__relabelling_not_corruption',
                     production_kernel(n, q, sector, depth=T, t0=1)),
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
                        print(f'  n={n} {sector:>5} T={T} {name:>46} vs '
                              f'{truth_kind:>10}: full {d:.2e} '
                              f'{"CAUGHT" if rec["caught_on_full"] else "MISSED"}'
                              f'  diag {dd:.2e} '
                              f'{"CAUGHT" if rec["caught_on_diagonal"] else "MISSED"}')

    for sector in K.SECTORS:
        n2, q2 = 4, 2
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
            print(f'  n={n2} {sector:>5} wrong Haar reference: |K^64 - ref| = '
                  f'{seen:.2e} {"CAUGHT" if seen > 1e-10 else "MISSED"}, '
                  f'rank {rank_bad} (want 2) '
                  f'{"CAUGHT" if rank_bad != 2 else "MISSED"}')

    guards = []
    for what, fn in (
            ('layers(5) refuses an ODD ring -- an earlier implementation silently returns the '
             'OPEN layers here', lambda: ensemble.layers(5)),
            ('layers(2) refuses a 2-site ring (the wraparound repeats the even '
             'bond)', lambda: ensemble.layers(2)),
            ('apply_cycle refuses [even, odd] gate sets as a cycle',
             lambda: drv.apply_cycle(_delta_state(4),
                                     [ensemble.layers(4)[0][0],
                                      ensemble.layers(4)[1][0]], 2, 'same', 1)),
    ):
        try:
            fn()
            fired = False
        except ValueError:
            fired = True
        guards.append((what, fired))
        out.append(dict(corruption='guard', guard=what, fired=bool(fired)))
        if verbose:
            print(f'  guard: {what}: {"FIRED" if fired else "DID NOT FIRE"}')
    return out


def stage_notions(verbose=True):
    """ The nine notions, production vs oracle, with `A1` declared per depth.

    **`A1` is false at even depth here too** -- both boundary conditions,
    measured at `n = 4` and `n = 6` -- so this stage answers
    `sector_collapse_licensed` with `ensemble.a1_holds(T)` and the four strong
    notions are withheld at even depth, exactly as in the open chain.

    **That is the honest answer to the question the parameter asks and it is
    the wrong answer to the question the caller wants**, and this family is the
    only place in the grid where the two come apart: `stage_shift` measures that
    the max over labels does not move under reversal here, so the strong
    notions withheld above are in fact correct.  The two facts are recorded
    separately -- `strong_notions_withheld` from `a1_holds`, and
    `rescued_by_shift` from `ensemble.strong_notions_rescued_by_shift` -- rather
    than reconciled by declaring `A1` true.  See `working_notes.md`; the fix
    belongs in `shared/notions.py`, which is not this family's file.
    """
    out = []
    n, q = 4, 2
    cyc = ensemble.layers(n)
    per = {s: period_kernel(n, q, s) for s in K.SECTORS}
    orac = {s: _oracle_cycle_curve(n, q, s, cyc, (1, 2, 3, 4))
            for s in K.SECTORS}
    for T in (1, 2, 3, 4):
        lic = ensemble.a1_holds(T)
        prod = {s: production_kernel(n, q, s, depth=T) for s in K.SECTORS}
        a = N.notions_at_depth(prod, n, q, period_kernels=per,
                               sector_collapse_licensed=lic)
        b = N.notions_at_depth({s: orac[s][T] for s in K.SECTORS}, n, q,
                               period_kernels=per,
                               sector_collapse_licensed=lic)
        row = dict(n=n, q=q, T=T, A1=bool(lic),
                   A1pp=bool(ensemble.a1pp_holds(T)),
                   A6=bool(ensemble.a6_holds(T)),
                   strong_notions_withheld=bool(not lic),
                   rescued_by_shift=bool(
                       ensemble.strong_notions_rescued_by_shift(T)))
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
            print(f'  n={n} T={T} (A1 {lic}): worst |prod-oracle| = '
                  f'{worst:.2e}; eps_r(weak) = {a["relative_weak"]:.6e} '
                  f'argmax {a["arg_relative_same"]} '
                  f'(ties {a["ties_relative_same"]}); collapse full '
                  f'{full:.6e} vs diagonal {diag:.6e} '
                  f'{"EXACT" if row["collapse_exact"] else "NOT exact"} '
                  f'(argmax ties {row["collapse_argmax_ties"]}); strong '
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
                  f'depths={r["depths"]} rows={r["rows"]}: oracle state '
                  f'{r["oracle_state_mb"]:.3f} MB/label, '
                  f'{r["oracle_twirls"]} twirls')
        print(f'  predicted {est:.1f} s')
        print('== the family property: alternating product, not a power ==')
    alt = stage_alternation(verbose)
    if verbose:
        print('== the shift automorphism: is the reversed word a relabelling? ==')
    shift = stage_shift(verbose)
    if verbose:
        print('== Phase 0: production vs the independent construction ==')
    gate = stage_gate(verbose)
    if verbose:
        print('== assert-oracles, A7, and A6 per depth parity ==')
    oracles = stage_oracles(verbose)
    if verbose:
        print('== Phase 0b: teeth ==')
    teeth = stage_teeth(verbose)
    if verbose:
        print('== the nine notions, both routes ==')
    notions = stage_notions(verbose)
    budget = cap.check(token)

    ok = (all(r['passed'] for r in gate)
          and all(r.get('caught_on_full', True) for r in teeth)
          and all(r.get('fired', True) for r in teeth)
          and all(r['worst_notion_absdiff'] < tol(r['n']) for r in notions))
    return dict(family=FAMILY, layer_rule=ensemble.LAYER_RULE,
                generated_by='families/brickwork/periodic_boundary/phase0.py',
                code_version=1, status='[V]', interpreter=sys.executable,
                cost_seconds=round(time.time() - t0, 3), budget=budget,
                plan=plan, alternation=alt, shift=shift, gate=gate,
                oracles=oracles, teeth=teeth, notions=notions, passed=bool(ok))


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
