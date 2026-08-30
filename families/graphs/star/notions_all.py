#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ALL NINE NOTIONS, BOTH SECTORS, for `graphs/star` -- the piece `phase1.py`
leaves out.

`phase1.py` runs the same-sign sector only, which is the whole of
`relative_weak` by definition (`PATTERN.md` 0.1) and covers four of the nine.
The other five need the mixed sector: `relative_strong` and `additive_strong`
are maxima over both sectors, `measurable_strong` follows from `additive_strong`
at `k = 2`, and the two spectral gaps are one computation (`PATTERN.md` A G2).
Nothing here is an approximation.

WHAT THIS FILE ADDS THAT IS NOT BOOKKEEPING -- one result and one declaration.

**`relative_strong` does not hit `PATTERN.md` section D's memory wall on this
family, and the reason is the automorphism group.**  Section D says the mixed
half of that notion is a max over `4^n` label PAIRS with no dominant-pair
theorem, so the only route is exhaustive evaluation of the whole `2^n x 2^n`
array, and the wall is memory.  On the star that array is `S_1 x S_{n-1}`
-invariant, so the pair max collapses to `2n` distinct rows times
`2(h+1)(n-h)` orbits -- `O(n^3)` numbers, not `4^n`.  The reduction is legal for
a RATIO readout here because `pi` is constant on orbits (`PATTERN.md` 1.3: kernel
lumpability alone is not enough), so `R_b/pi_b` is orbit-constant and the ratio
of class MASSES equals the ratio of per-label values, multiplicities cancelling.
So this family computes `relative_strong` exactly at `n = 28` where the dense
route stops near `12`, without any dominant-pair claim.  **What is NOT claimed:
that the pair max is attained on the diagonal.**  The off-diagonal orbits are
carried and maximised over explicitly, and `collapse_ratio` records how far the
diagonal falls short (it does fall short in the mixed sector -- see below).

**`A1` (transposition invariance) is DECLARED here, `True`, status `[D]`, and it
has no shared source** (`shared/notions.py::_sectors_for` refuses a default, for
the same reason `LAYER_RULE` has none).  The reason: every layer of this family
is ONE Haar gate on one uniformly drawn spoke, drawn i.i.d. across depth, so the
depth-`T` layer word is a single repeated letter and is trivially a palindrome.
The mechanism that makes `A1` fail for brickwork at even depth -- a
non-palindromic word -- cannot arise on an `edge_averaged` rule at any depth.
This is the same argument `graphs/path` records, and it is `[D]` rather than
`[V]` for the same reason: no orientation-word sweep exists in this repo to
measure it against.  The four strong notions inherit that status.  Both
settings are run in `stage_gate` so the weak numbers are visibly unaffected.

Run: python families/graphs/star/notions_all.py [nmax]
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
from families.graphs.star import ensemble, phase1, spectrum        # noqa: E402

#: `A1` for this family.  See the module docstring; not a default, and the
#: string is carried into every record so the status travels with the number.
A1_LICENSED = True
A1_STATUS = ('[D] derived: the edge_averaged layer word is a single repeated '
             'letter, hence a palindrome at every depth; no orientation-word '
             'sweep exists to make it [V]')


def compose(same, mixed):
    """ The nine notions from the two sectors' orbit-route curves.

    Mirrors `shared.notions.notions_at_depth`'s composition rules deliberately
    -- `stage_gate` then compares the two, which is a real comparison only
    because they arrive by different code paths (orbit chain vs dense `2^n`),
    not because the arithmetic differs.
    """
    out = {
        'anticoncentration': same['anticoncentration'],
        'relative_weak': same['relative_weak'],
        'additive_weak': same['additive_weak'],
        'relative_strong': max(same['relative_weak'], mixed['relative_weak']),
        'additive_strong': max(same['additive_weak'], mixed['additive_weak']),
        'relative_mixed': mixed['relative_weak'],
        'additive_mixed': mixed['additive_weak'],
        'collapse_ratio_same': same['collapse_ratio'],
        'collapse_ratio_mixed': mixed['collapse_ratio'],
        'argmax_pair_same': same['argmax_pair'],
        'argmax_pair_mixed': mixed['argmax_pair'],
        'tie_count_pair_same': same['tie_count_pair'],
        'tie_count_pair_mixed': mixed['tie_count_pair'],
    }
    # k=2 accident, applied in ONE place so the k>=3 project edits one line
    out['measurable_weak'] = out['additive_weak']
    out['measurable_strong'] = out['additive_strong']
    # which sector attains each strong notion -- a bare `>` reports 'same' on an
    # exact tie, which is a claim about the physics that nothing measured
    for k, (m, s) in (('strong_sector_relative',
                       (mixed['relative_weak'], same['relative_weak'])),
                      ('strong_sector_additive',
                       (mixed['additive_weak'], same['additive_weak']))):
        out[k] = ('tie' if abs(m - s) <= 1e-12*max(abs(m), abs(s), 1.0)
                  else ('mixed' if m > s else 'same'))
    return out


#: Relative half of the gate tolerance.  `PATTERN.md` Phase 0 prescribes an
#: ABSOLUTE tolerance, `a small multiple of row_functional_floor(n) = 2^n *
#: eps_mach`, and justifies it on the ENTRYWISE kernel residual (`3.0e-15` at
#: `n = 4`, `1.9e-14` at `n = 6`).  That is the right scale for a kernel entry
#: or a TVD, both `O(1)`.  **It is the wrong scale for the relative-error
#: notions, whose size in the pre-asymptotic regime is `~1/pi_min ~ 3^n.**
#:
#: MEASURED, and it is a rejection of two correct routes rather than a near
#: miss.  `graphs/star`, `q = 2`, `n = 10`, `T = 1`, orbit route against dense
#: `2^n`: `relative_strong = 3.185e5`, the two differ by `5.82e-11`, which is
#: `1.8e-16` RELATIVE -- under two ULP -- and the prescribed absolute tolerance
#: `1.46e-11` REJECTS it.  At `n = 8`, `T = 5` the same comparison lands on
#: `3.64e-12` against a tolerance of `3.64e-12`, i.e. exactly on the line.
#:
#: The mechanism is NOT the accumulation Phase 0 already warns about ("a fixed
#: 1e-12 starts failing around n = 12 for reasons that are pure accumulation"),
#: and it arrives two sizes earlier.  Accumulation makes the ABSOLUTE residual
#: grow; this is the absolute residual staying at a few ULP OF A NUMBER THAT IS
#: ITSELF EXPONENTIALLY LARGE.  Scaling the tolerance with `2^n` does not help,
#: because the object grows like `3^n`.
#:
#: So the gate below is `d <= max(64*2^n*eps, REL_TOL*|value|)`: the absolute
#: floor where the notion is `O(1)` (every `l1` notion), the relative arm where
#: it is not (every ratio notion).  Measured worst relative discrepancy over
#: `n = 6, 8, 10`, both sectors, depths 1..6, all seven depth-dependent
#: notions: `8.6e-16`, i.e. `REL_TOL` carries ~16x headroom.
REL_TOL = 64.0*np.finfo(float).eps


def gate_tolerance(n, value):
    """ The two-armed tolerance of `REL_TOL`'s note.  Takes the VALUE, which is
    the whole point: a tolerance that cannot see the size of the object it is
    bounding is a tolerance for one notion applied to nine. """
    return max(64.0*N.row_functional_floor(n), REL_TOL*abs(value))


def stage_gate(ns=(6, 8, 10), q=2, depths=(1, 2, 3, 4, 5, 6)):
    """ All nine notions, orbit route vs the dense `2^n` route through
    `shared.notions.notions_at_depth`.

    THE GAP THIS CLOSES: `phase1.stage_verify` gates three same-sign notions.
    Nothing had gated the five that need the mixed sector, so every number this
    file produces would otherwise rest on a route checked in one sector only --
    and `PATTERN.md` 2.4 is explicit that a fact established in one sector does
    not transfer to the other.
    """
    rows = []
    for n in ns:
        L = 1 << n
        S = {s: np.eye(L).reshape((2,)*n + (L,)) for s in K.SECTORS}
        per = {}
        red = {s: phase1.family_curve(n, q, s, list(depths)) for s in K.SECTORS}
        for t in range(1, max(depths) + 1):
            for s in K.SECTORS:
                S[s] = K.apply_layer(S[s], ensemble.layers(n), q, s)
            if t == 1:
                per = {s: S[s].reshape(L, L).T.copy() for s in K.SECTORS}
            if t not in depths:
                continue
            dense = {s: S[s].reshape(L, L).T for s in K.SECTORS}
            a = N.notions_at_depth(dense, n, q, period_kernels=per,
                                   sector_collapse_licensed=A1_LICENSED)
            weak_only = N.notions_at_depth(dense, n, q, period_kernels=per,
                                           sector_collapse_licensed=False)
            b = compose(red['same'][t], red['mixed'][t])
            rec = {'n': n, 'q': q, 'depth': t,
                   'abs_floor': 64.0*N.row_functional_floor(n),
                   'rel_tol': REL_TOL}
            worst, worst_rel, over = 0.0, 0.0, []
            for k in N.NOTIONS:
                if k.startswith('spectral_gap'):
                    continue
                v = float(a[k])
                d = abs(v - float(b[k]))
                rec['d_' + k] = d
                rec['value_' + k] = v
                rec['drel_' + k] = d/max(abs(v), 1e-300)
                worst = max(worst, d)
                worst_rel = max(worst_rel, rec['drel_' + k])
                if d > gate_tolerance(n, v):
                    over.append(k)
                # what the PATTERN.md-as-written absolute rule would have said,
                # recorded so the defect above stays visible in the data rather
                # than only in this file's prose
                if d > 64.0*N.row_functional_floor(n):
                    rec.setdefault('rejected_by_absolute_rule', []).append(k)
            # the A1 declaration must not move a WEAK notion
            for k in ('relative_weak', 'additive_weak', 'anticoncentration',
                      'measurable_weak'):
                assert abs(weak_only[k] - a[k]) < 1e-15, \
                    'the A1 declaration changed a weak notion, which it cannot'
            rec['worst'] = worst
            rec['worst_relative'] = worst_rel
            rec['pass'] = bool(not over)
            rec['over_tolerance'] = over
            rec['strong_sector_relative_dense'] = a['strong_sector_relative']
            rec['strong_sector_relative_reduced'] = b['strong_sector_relative']
            rec['strong_sector_additive_dense'] = a['strong_sector_additive']
            rec['strong_sector_additive_reduced'] = b['strong_sector_additive']
            rec['pass'] = bool(
                rec['pass']
                and a['strong_sector_relative'] == b['strong_sector_relative']
                and a['strong_sector_additive'] == b['strong_sector_additive'])
            rows.append(rec)
    return rows


def stage_gaps(ns, q=2):
    """ `spectral_gap_weak` per `PATTERN.md` A G1 + G3, and G2's theorem stated
    as a theorem rather than counted as a check.

    G1: restrict to each closed class before indexing.  Same-sign has TWO parity
    blocks and the deliverable is the max over them; mixed has the absorbing
    all-ones label and its complement, so the restriction is 'delete that row and
    column' and there are no parity blocks there at all.

    G2: the two sectors' kernels are similar, so the strong gap IS the weak gap.
    That makes any comparison of the two a comparison of a number with itself.
    It is recorded as `spectral_gap_strong_source: 'G2 similarity'` rather than
    as an agreeing check, per G2's own warning -- a check that can no longer fail
    is not evidence and must not be counted in a coverage table.
    """
    rows = []
    for n in ns:
        same = [spectrum.report(n, q, 'same', b) for b in (0, 1)]
        mix = spectrum.report(n, q, 'mixed', 'complement')
        weak = max(r['lambda_1'] for r in same)
        rows.append({
            'n': n, 'q': q,
            'spectral_gap_weak': weak,
            'spectral_gap_strong': weak,
            'spectral_gap_strong_source':
                'G2 similarity (m^{ox n}); NOT an independent measurement',
            'same_parity0_lambda_1': same[0]['lambda_1'],
            'same_parity1_lambda_1': same[1]['lambda_1'],
            'same_g_out_1': max(same, key=lambda r: r['lambda_1'])['g_out_1_distinct'],
            'same_diagnostic_ratio':
                max(same, key=lambda r: r['lambda_1'])['diagnostic_ratio'],
            'mixed_complement_lambda_1': mix['lambda_1'],
            'mixed_complement_g_out_1': mix['g_out_1_distinct'],
            # G2 in the direction it IS informative: the mixed complement class
            # is the union of the two same-sign parity blocks minus one unit
            # mode, so its lambda_1 should equal the max over the two blocks.
            'mixed_vs_same_max_lambda_1': abs(mix['lambda_1'] - weak),
        })
    return rows


def stage_curves(ns, q=2, eps=(1e-1, 1e-2, 1e-3), outpath=None):
    """ Depth-to-reach for every depth-dependent notion, both sectors. """
    rows = []
    for n in ns:
        t0 = time.time()
        # DEPTH BUDGET, and the strong notions need a different one from the
        # weak.  `phase1.py` uses `20n + 40`, which is ~12 relaxation times and
        # is right for a notion that starts at `O(1)`.  `relative_*` starts at
        # `~3^n` (`PATTERN.md` B: the depth-0 multiplicative error is `~3^n` at
        # `q = 2`), so with `1 - lambda_1 = (1 - q^-2)/n` the depth to reach a
        # fixed `eps` is `~ n(n ln 3 + ln(1/eps))/0.75 = O(n^2)`, not `O(n)`.
        # Using `20n + 40` silently returns `None` for `relative_strong` from
        # `n = 14` -- measured, and it reads as "the notion does not converge"
        # rather than "the scan was too short".
        Tmax = int(1.6*n*n + 20*n + 60)
        depths = list(range(1, Tmax + 1))
        cur = {s: phase1.family_curve(n, q, s, depths) for s in K.SECTORS}
        comp = {t: compose(cur['same'][t], cur['mixed'][t]) for t in depths}
        rec = {'n': n, 'q': q, 'Tmax': Tmax, 'h_set': 'all',
               'A1_licensed': A1_LICENSED, 'A1_status': A1_STATUS,
               'route': 'stab_orbit_chain', 'status': '[V]'}
        for e in eps:
            for key in ('anticoncentration', 'relative_weak', 'additive_weak',
                        'measurable_weak', 'relative_strong', 'additive_strong',
                        'measurable_strong'):
                rec[f'{key}@{e:g}'] = phase1.depth_to_reach(comp, key, e)
        # EVERY DIAGNOSTIC IS READ AT ITS OWN NOTION'S CROSSING DEPTH, not at
        # one common depth.  Reading them all at `relative_strong`'s crossing
        # is what the first version did and it manufactured a finding: at
        # `n = 24` that depth is `1063`, where the ADDITIVE error has decayed
        # to ~`1e-100`, so `_winning_sector`'s `max(|m|, |s|, 1.0)` tolerance
        # calls the two sectors a `tie` -- reported as "the sectors tie from
        # n = 24" when what tied was two numbers below every floor.  Same
        # hazard as `PATTERN.md` rule 11 for argmax labels, one step removed:
        # a WINNER is an argmax over sectors and inherits the rule.
        for notion, keys in (
                ('relative_strong', ('strong_sector_relative',
                                     'collapse_ratio_same',
                                     'collapse_ratio_mixed',
                                     'argmax_pair_same', 'argmax_pair_mixed',
                                     'tie_count_pair_same',
                                     'tie_count_pair_mixed')),
                ('additive_strong', ('strong_sector_additive',))):
            tref = rec[f'{notion}@0.01']
            if tref is None:
                continue
            tk = int(round(tref))
            for k in keys:
                rec[k] = comp[tk][k]
            rec[f'read_at_depth_{notion}'] = tk
            rec[f'value_at_read_{notion}'] = comp[tk][notion]
        rec['seconds'] = round(time.time() - t0, 3)
        rows.append(rec)
        print(f"n={n:3d} T_rel_strong(1e-2)={rec['relative_strong@0.01']} "
              f"T_add_strong(1e-2)={rec['additive_strong@0.01']} "
              f"winner(rel)={rec.get('strong_sector_relative')} "
              f"collapse mixed={rec.get('collapse_ratio_mixed')} "
              f"{rec['seconds']}s")
        sys.stdout.flush()
        if outpath:                      # checkpoint: a window always yields
            with open(outpath, 'w') as f:
                json.dump(rows, f, indent=1, sort_keys=True)
    return rows


def main():
    q = 2
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 28
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
    os.makedirs(outdir, exist_ok=True)
    res = {'family': 'graphs/star', 'q': q, 'code_version': 1,
           'generated_by': 'families/graphs/star/notions_all.py',
           'interpreter': sys.executable,
           'A1_licensed': A1_LICENSED, 'A1_status': A1_STATUS}
    with cap.capped(560):
        t0 = time.time()
        print('== gate: all nine notions, orbit route vs dense 2^n ==')
        res['gate'] = stage_gate()
        for r in res['gate']:
            print(f"  n={r['n']} T={r['depth']}: worst |orbit - dense| = "
                  f"{r['worst']:.2e} abs, {r['worst_relative']:.2e} rel "
                  f"(abs floor {r['abs_floor']:.1e}, rel tol "
                  f"{r['rel_tol']:.1e}) {'OK' if r['pass'] else 'FAIL'}"
                  + (f"  [the absolute rule alone would reject "
                     f"{r['rejected_by_absolute_rule']}]"
                     if r.get('rejected_by_absolute_rule') else ''))
        ok = all(r['pass'] for r in res['gate'])
        assert ok, 'the orbit route disagrees with the dense route'
        print('== spectral gaps, per class per sector (G1/G3), G2 for strong ==')
        res['gaps'] = stage_gaps([6, 8, 10, 12], q)
        for r in res['gaps']:
            print(f"  n={r['n']}: lam_1 = {r['spectral_gap_weak']:.8f} "
                  f"(same blocks {r['same_parity0_lambda_1']:.8f} / "
                  f"{r['same_parity1_lambda_1']:.8f}; mixed complement "
                  f"{r['mixed_complement_lambda_1']:.8f}, differs from the "
                  f"same-sign max by {r['mixed_vs_same_max_lambda_1']:.1e})")
        print('== depth-to-reach, all nine, both sectors ==')
        # cheapest-first, and sparser at the top: cost is ~n^4 (O(n^3) orbit
        # states x O(n) depths), measured 0.11 s at n=12 and 28 s at n=48.
        ns = [n for n in list(range(6, 25, 2)) + [28, 32, 36, 40, 44, 48, 56,
                                                  64]
              if n <= nmax]
        res['curves'] = stage_curves(ns, q, outpath=os.path.join(
            outdir, 'notions_all_curves.json'))
        res['cost_seconds'] = round(time.time() - t0, 3)
    p = os.path.join(outdir, 'notions_all.json')
    with open(p, 'w') as f:
        json.dump(res, f, indent=1, sort_keys=True)
    # PINNED REFERENCE, its own file rather than a new key inside the existing
    # `reference.json` -- that one is curated and pinned against a different
    # set of routes, and merging into it would make one file's provenance
    # depend on two scripts.  `CONVENTIONS.md` 7 allows one file per family per
    # set of values.  Only the GATED sizes go in: a reference value that was
    # never compared against the dense route is a result, not a reference.
    ref = {
        'family': 'graphs/star', 'q': q, 'code_version': 1,
        'generated_by': 'families/graphs/star/notions_all.py',
        'route': 'stab_orbit_chain, gated entry by entry against dense 2^n',
        'status': '[V] for the seven depth-dependent notions; the two spectral '
                  'gaps are [V] for weak and [D] for strong (A G2 similarity)',
        'tolerance': 'max(64*2^n*eps_mach, 64*eps_mach*|value|) -- see REL_TOL',
        'A1_licensed': A1_LICENSED, 'A1_status': A1_STATUS,
        'what': 'All nine notions for graphs/star, BOTH sectors, at the sizes '
                'and depths where the reduced route was gated against the '
                'dense 2^n route. Regenerate only when the physics changes.',
        'notions_by_n_depth': {
            f"n{r['n']}_T{r['depth']}": {k[6:]: r[k] for k in r
                                         if k.startswith('value_')}
            for r in res['gate']},
        'gate_residuals': [{k: r[k] for k in
                            ('n', 'depth', 'worst', 'worst_relative',
                             'abs_floor', 'rel_tol', 'pass',
                             'rejected_by_absolute_rule')
                            if k in r} for r in res['gate']],
        'gaps': res['gaps'],
    }
    rd = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference')
    os.makedirs(rd, exist_ok=True)
    with open(os.path.join(rd, 'notions_all.json'), 'w') as f:
        json.dump(ref, f, indent=1, sort_keys=True)
    print(f"\nALL NINE {'PASS' if ok else 'FAIL'} in {res['cost_seconds']}s -> {p}")
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
