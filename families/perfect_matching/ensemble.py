#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The perfect-matching (PM / PCG) ensemble: what one depth step is.

One layer draws a perfect matching **uniformly from all `(n-1)!!` perfect
matchings of `K_n`** (`n` even) and applies an independent Haar two-site gate to
every pair SIMULTANEOUSLY.  Layers are i.i.d. across depth, so the depth-`T`
kernel is the `T`-th power of the one-layer kernel -- a property of *this*
family, not a general one (`README.md`).

THE RULE IS NOT EDGE-AVERAGING, and that is the whole reason this module
declares `LAYER_RULE`.  `graphs/complete` sits on the same graph with the same
six edges at `n = 4` and is a different ensemble: it mixes over single edges,
this family takes a product over a matching's `n/2` disjoint gates.  Measured at
`n = 4, q = 2` the two kernels differ by `||dK||_max = 0.81` (same-sign) and the
additive error by a factor rising from 2.6 at `T = 2` to 64 at `T = 12` -- a
different decay rate, and every structural oracle passes on the wrong one
(correctness audit F3).  So `layers(n)` is handed to
`shared.kernels.apply_layer` as a MIXTURE OF MATCHINGS, never to
`apply_row_transfer`, which refuses a matching argument for exactly this reason.
"""

#: Axis 2 of the registry grid.  Required, no default: a family that has not
#: declared its rule fails to resolve rather than quietly receiving
#: edge-averaging (`shared/registry.py`).
LAYER_RULE = 'uniform_random_matching'

#: THE SIZES AT WHICH A DOMINANT-LABEL CLAIM IS VERIFIABLE HERE -- i.e. where
#: the dense `2^n` route reaches and an all-label sweep has actually been run.
#: `q = 2`; `n = 2` is a recorded exception on the mixed side.  Kept here, in
#: the family's declarative module, because FOUR files' depth grids have to
#: cover it and until 2026-08-31 none of them did: every strong/weak depth
#: series jumped `12 -> 16` and dropped `n = 14`, the LARGEST size in the
#: window and the only one on those panels carrying no assumption.  The grids
#: looked complete because nothing was missing FROM THE GRID.
LABEL_CLAIM_SIZES = (4, 6, 8, 10, 12, 14)


def assert_series_covers_label_claim(sizes, what,
                                     window=LABEL_CLAIM_SIZES):
    """ A depth series must not skip a size inside its own label-claim window.

    The window is the set of `n` at which the recorded value IS the notion
    rather than a lower bound on it, so those are the points a figure marks as
    verified and the ones a reader checks a formula against.  A grid that
    omits one is invisible in the data -- the series is complete on its own
    grid -- which is why this is an assertion and not a constant.

    Only sizes `<= max(sizes)` are required: a series that stops at `n = 12`
    is short, not holed, and this check is about holes.
    """
    have = set(int(x) for x in sizes)
    top = max(have) if have else 0
    missing = sorted(n for n in window if n <= top and n not in have)
    if missing:
        raise AssertionError(
            f'{what}: the depth series runs to n={top} but omits '
            f'{missing} -- sizes inside the dominant-label claim\'s verified '
            f'window {window}. Those are the only points on the panel where '
            f'the recorded value IS the notion rather than a lower bound, so '
            f'a gap there is a gap in exactly the load-bearing part. Add them '
            f'to the grid (they cost milliseconds on every lumped route).')
    return tuple(sorted(have))


#: THE COMMON SMALL-`n` CORE OF EVERY DEPTH / EIGENVALUE SERIES IN THIS
#: FAMILY.  A second invariant, weaker than the one above and keyed on nothing
#: -- which is the point.
#:
#: `assert_series_covers_label_claim` is keyed on a series' dominant-LABEL
#: claim, so it can only see series that HAVE one.  `lambda_*` does not: it is
#: an eigenvalue of the shell chain, not a max over labels, so there is no
#: claim to key on and that guard never looks at it.  It was accordingly the
#: one PM series still missing `n = 14` on the evening of 2026-08-31, after the
#: same-day pass had added `n = 14` to all six series the guard can see.  The
#: guard is correct; the series is exactly the one it cannot cover.
#:
#: So this window is a statement about the GRID and not about the physics:
#: every series in this family reaches `n >= 80`, and every one of them is on a
#: reduced route where these sizes cost milliseconds, so a series that skips a
#: size inside the range all the others cover has a hole rather than a reason.
#: MEASURED, 2026-08-31: the ten `figures/pm_series.py` accessors that take no
#: required argument, of which eight cover this window exactly and two are
#: exempted by name in `tests/test_pm_depth_series.py` (the anticoncentration
#: AMPLITUDE and the additive-weak depth RESIDUAL, both of which are quantities
#: whose forms are verified only at large `n`).  The window is the intersection
#: over the eight, and it is `4..16` because `18` is where `addweak` and the
#: strong series first jump to `24`.
SMALL_N_CORE = (4, 6, 8, 10, 12, 14, 16)


def assert_series_covers_small_n_core(sizes, what, core=SMALL_N_CORE):
    """ A depth or eigenvalue series must carry the family's small-`n` core.

    Unlike `assert_series_covers_label_claim` this requires the WHOLE window,
    not only the part below `max(sizes)`.  The two rules differ because the
    windows mean different things: the label-claim window is the range where a
    recorded value IS the notion, so a series that stops early is short rather
    than holed -- while this window is the set of sizes every other series in
    the family already carries, so failing to reach `16` is the same defect as
    skipping `14` and there is no reason to spell them differently.

    A series with a real reason to start late is EXEMPTED BY NAME at the call
    site, with the reason written there.  An exemption is a sentence someone
    has to write; a silent hole is not.
    """
    have = set(int(x) for x in sizes)
    missing = sorted(n for n in core if n not in have)
    if missing:
        raise AssertionError(
            f'{what}: the series omits n={missing} from this family\'s common '
            f'small-n core {core}. Every other depth/eigenvalue series here '
            f'carries all of it, on routes where these sizes cost '
            f'milliseconds, so a gap inside it is a hole and not a limit. '
            f'This check is keyed on the GRID, not on a label claim, because '
            f'the series that went wrong (lambda_*) has no label claim for '
            f'`assert_series_covers_label_claim` to key on. If the omission '
            f'is deliberate, exempt the series BY NAME with the reason at the '
            f'call site rather than widening the core.')
    return tuple(sorted(have))


def matchings(n):
    """ Every perfect matching of `K_n`, as a tuple of `(i, j)` pairs, `i < j`.

    `(n-1)!!` of them: 3 at `n = 4`, 15 at `n = 6`, 10395 at `n = 12`.  The
    recursion pairs the lowest unmatched site with each remaining site, which
    generates each matching exactly once and needs no de-duplication.
    """
    if n % 2:
        raise ValueError(f'a perfect matching needs an even number of sites, '
                         f'got n={n}')
    if n == 0:
        return [()]
    rest = tuple(range(1, n))
    out = []
    for k, j in enumerate(rest):
        others = rest[:k] + rest[k+1:]
        index = {s: t for t, s in enumerate(others)}
        for sub in matchings(n - 2):
            out.append(((0, j),) + tuple((others[a], others[b])
                                         for a, b in sub))
    return out


def layers(n):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: the outer list is averaged (uniformly, `(n-1)!!` ways), the inner
    list is a product of simultaneous disjoint gates. """
    return [list(m) for m in matchings(n)]


def routes():
    """ The named routes producing a number for this family, with the `n` range
    each is valid on.  Recorded so every value can say which route produced it
    by construction rather than by inspection (`CONVENTIONS.md` section 3). """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'all (n-1)!! matchings',
            'valid_n': (2, 10),
            'exact': True,
            'note': 'cost is (n-1)!! * (n/2) * 2^n per depth. THE DOUBLE '
                    'FACTORIAL BINDS THIS ROUTE, NOT THE FAMILY -- '
                    'dense_2n_recursive removes it exactly (speed audit SF1). '
                    'Kept, and kept gated against the recursion at n=4,6,8,10 '
                    '(phase0.recursion_gate), because that comparison is the '
                    'only thing separating "we removed the enumeration" from '
                    '"we replaced the ensemble": it takes ANY mixture, '
                    'including a weighted one, and the recursion cannot.',
        },
        'dense_2n_recursive': {
            'what': 'the same full 2^n one-period kernel, built by the '
                    'conditional-uniformity recursion A_m[b,a] = (1/(m-1)) '
                    'sum_j ek[b_0,b_j,a_0,a_j] A_{m-2}[b_rest,a_rest]; the '
                    '(n-1)!! mixture is never enumerated',
            'valid_n': (2, 14),
            'exact': True,
            'note': 'UNIFORM MEASURE ONLY -- the licence is conditional '
                    'uniformity of the PM measure and there is no argument '
                    'for a weighted mixture; the guard refuses one by name '
                    'and by value (a weighted mixture differs by max|dK| '
                    '4.5e-1 same / 3.8e-1 mixed at n=8, and is row-stochastic, '
                    'non-negative and Haar-convergent, so no oracle catches '
                    'the substitution). O(n 4^n), 1123x/1692x vs dense_2n at '
                    'n=10, and BETTER conditioned (row-sum error 5.6e-16 flat '
                    'to n=14 against 1.1e-14 and growing). No matrix-free '
                    'apply exists, so 8*4^n bytes is unavoidable: n=14 is a '
                    'MEMORY wall (2.00 GiB/layer; n=16 is 32.0 GiB), not a '
                    'time one.',
        },
        'sn_rows': {
            'what': 'the nine notions from the n+1 Hamming-weight '
                    'representative query rows instead of all 2^n, on top of '
                    'dense_2n_recursive; one sector resident at a time',
            'valid_n': (2, 14),
            'exact': True,
            'note': 'licensed by S_n-invariance of the UNIFORM PM mixture -- '
                    'both row functionals are constant on Hamming-weight '
                    'classes, measured to <= 1.5e-11 at n=6,8,10 both '
                    'sectors. Values gated key-by-key against dense_2n at '
                    'n=6,8,10, T=1,4,8,12 (worst 3.2e-14 relative). Tie '
                    'counts carry the class multiplicities C(n,w) explicitly; '
                    'the argmax LABEL is not reproducible across routes (the '
                    'full-space argmax is chosen among exact ties by '
                    'roundoff) and the argmax WEIGHT is. Not portable to '
                    'graphs/path, graphs/cycle or brickwork/*, which have no '
                    'S_n.',
        },
        'pair_chain': {
            'what': 'lumped O(n^2)-state chain on (|a & b|, |a & ~b|) per '
                    'query-row weight h; exact by Kemeny-Snell strong '
                    'lumpability under the stabiliser S_h x S_{n-h}, carried '
                    'in MASS coordinates so class multiplicities enter only '
                    'through the Haar reference',
            'valid_n': (2, 80),
            'exact': True,
            'note': 'TWO readouts on one propagation: max_C |P/Pi - 1| is the '
                    'weak RELATIVE error (phase13 sweep) and sum_C (P-Pi)^+ '
                    'is the weak ADDITIVE one (phase13 addsweep). The '
                    'positive part commutes with the lumping because R_b is '
                    'constant on Stab(b)-orbits, so the class sum IS the '
                    'label-space TVD -- checked per weight, not only at the '
                    'max. Gated against dense_2n at n=4,6,8 on every row '
                    'weight and T<=24 (504 points, 9.8e-15 relative) for the '
                    'relative readout, and at n=4..14, T<=12 against '
                    'all_notions.json for the additive one (72 cells; value, '
                    'argmax weight and LABEL tie count; worst 7.3e-15). The '
                    'ceiling is MEMORY -- matching_dp is 1.89 GB at n=80, '
                    'growing n^4.7 -- not the 120s cap (25 s at n=80); an '
                    'earlier note here named the wrong resource and said 40.',
        },
        'shell_chain': {
            'what': 'lumped O(n)-state weight chain for the EXTREMAL row '
                    'b = all-zeros only, from an independent derivation '
                    '(matching counts x a binomial). A LOWER BOUND unless the '
                    'extremal row is the argmax, and that is TWO claims, one '
                    'per readout: for eps_r measured true for every even n in '
                    '6..80 (phase13 sweep) and for 2 max_b TVD measured true '
                    'for every even n in 6..80 and every T<=96 (phase13 '
                    'addsweep). FALSE at n=4 on both. PATTERN.md C 2.1: the '
                    'two do not transfer, and they are recorded separately '
                    'because they coincide here by measurement, not by '
                    'argument.',
            'valid_n': (2, 1024),
            'exact': True,
            'note': 'gated against dense_2n row 0 at n<=10 and against '
                    'pair_chain at h=0 for n<=40; its TVD readout reproduces '
                    'the upstream ablation E0 rung at n=32,64,128 to 1e-13 '
                    'layers. Its k=0 class is the SINGLE label a=0 (C(n,0)=1), '
                    'so the class-0 ratio IS anticoncentration with no '
                    'multiplicity in it -- gated against the full 2^n route at '
                    'n=4..14 to 2.3e-14 relative. The n=1024 bound is a '
                    'REPRESENTATION wall, not a time one: shell_reference '
                    'builds C(n, n/2) as a Python int and n=1280 overflows '
                    'float64.',
        },
        'definitions_oracle': {
            'what': 'K(b,a) = Tr[Pi_a Phi(Pi_b)]/Tr Pi_b built from the Haar '
                    'moment tensor on the full (q^2)^n operator space; shares '
                    'no closed form, factorisation or Haar reference with '
                    'dense_2n',
            'valid_n': (2, 6),
            'exact': True,
            'note': 'the Phase 0 gate. Independent construction, per '
                    'PATTERN.md section 0.1.',
        },
    }
