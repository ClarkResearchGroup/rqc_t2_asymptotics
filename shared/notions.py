#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The nine notions of 2-design convergence, as pure readouts on a label kernel.

Every notion in this project is a functional of one object, the depth-`T` label
kernel `K^T(b, a)` of `shared/kernels.py`, compared against the Haar reference
kernel on the same index set.  That is what makes conversion between notions
possible at all, and it is why they share a module.  See
`theory/convergence_notions.tex` sections 1-3 for the definitions and section 5
for the relations.

    anticoncentration     K^T(0,0)/pi(0) - 1, same-sign
    spectral_gap_weak     |lam_2| of the same-sign one-period kernel
    spectral_gap_strong   the same, maximised over sectors
    relative_weak         max over PAIRS of |K/K_Haar - 1|, same-sign
    relative_strong       the same, maximised over sectors
    additive_weak         2 max_b TVD(K^T(b,.), K_Haar(b,.)), same-sign
    additive_strong       the same, maximised over sectors
    measurable_weak       = additive_weak, at k=2 only (see below)
    measurable_strong     = additive_strong, at k=2 only

NINE, NOT EIGHT.  Five base notions, four of them carrying a weak and a strong
version.  Upstream calls the same list "eight notions" and our `TASKS.md` and
`theory/convergence_notions.tex` section 2.1 have both settled on nine; the
count is closed and the old title is not inherited.  `CONVENTIONS.md` section 5
fixes these identifiers.

THIS MODULE NEVER BUILDS A KERNEL.  It takes `K` and `H` and returns numbers.
That restriction is the entire point of the surgery this file represents:
upstream's `tools/eight_notions.py` computes the same nine functionals, but its
entry points take `(n, q, layers, depths)` and build the kernels internally,
which is how a hard-coded menu of six circuit families ended up inside the
module that defines what a notion *is*.  The menu now lives in
`shared/registry.py`, kernel construction belongs to `shared/solvers.py`, and
this file has no opinion about which family produced its argument.

MEASURABLE = ADDITIVE IS A k=2 ACCIDENT.  Proposition 3 of the upstream merge
document proves the adaptive (measurable) error equals the additive error, and
a tester SDP certifies it numerically -- but the proof is specific to k=2 and
**fails at k >= 3**.  The two names are kept distinct here, and the identity is
applied in one visible place (`_measurable_from_additive`) rather than by
writing the same expression twice, so that when a third moment arrives there is
exactly one line to change and it is annotated.

THE RECURRING FAILURE CLASS: GETTING THE HAAR REFERENCE WRONG.  Three separate
instances are on record -- a reference row returning the stationary measure
where the truth is `delta_b`; a bare `H > 0` support mask admitting numerical
zeros and manufacturing a spurious relative error of 1.078 at a size where the
true value is exactly 0; and an audit that used the stationary measure as the
Haar limit when the Haar limit is a rank-2 projector onto
`span{I^(x)n, S^(x)n}`, not a rank-1 object.  All three produce plausible
numbers.  `assert_haar_reference` is here because of them, and the support mask
below is chosen BY THE KIND OF REFERENCE THE CALLER HOLDS for the same reason:
`H > 0` for a closed form, whose zeros are exact, and a relative tolerance for a
traced one, whose zeros are not.  A single fixed rule is wrong for one of the two
and has been wrong for both in this project -- see `SUPPORT_TOL` and
`REFERENCES`.

TWO ASSUMPTIONS ARE LOAD-BEARING HERE AND BOTH ARE NAMED, which they were not.
**A7** (the Haar limit is a rank-2 projector, two closed classes per sector) is
what `assert_haar_structure` and `subdominant_modulus`'s unit-mode count check;
**A1** (transposition invariance) plus **A4** (conjugation invariance) are what
license "max over these two sectors is the supremum" for the four STRONG
notions.  A1 was previously unnamed and unchecked, and it is measured false at
even brickwork depth -- so it is now a required argument
(`sector_collapse_licensed`) with no default rather than a property of whichever
family happens to be active.  A label is a collision detector: two statements
about one assumption, given one name, must eventually be read together.

PROVENANCE.  Adapted from `tools/eight_notions.py` of `graph_t2_simplified`
(read-only).  Adapted, not copied: the architecture menu, the layer-kernel
construction and the depth loop are all removed to other modules; the support
mask is chosen by the caller's declared reference kind; `assert_haar_structure`,
`assert_haar_reference`, `assert_support_gap`,
`assert_max_not_pinned_to_tolerance` and the structural-zero check are new; and
the identifiers follow
`CONVENTIONS.md` section 5 rather than upstream's `1_`..`8_` numbering,
which encoded the count we do not inherit.
"""

import numpy as np

from . import kernels as K_


#: The nine identifiers, in the order `theory/convergence_notions.tex` uses.
NOTIONS = (
    'anticoncentration',
    'spectral_gap_weak', 'spectral_gap_strong',
    'relative_weak', 'relative_strong',
    'additive_weak', 'additive_strong',
    'measurable_weak', 'measurable_strong',
)

#: Relative tolerance for "this label also attains the maximum".  Exact ties are
#: structural, not coincidental -- see `best_row` -- so an argmax is always
#: reported with a tie count.
TIE_TOL = 1e-12

#: Support mask for the pair-ratio functional ON A **TRACED** REFERENCE ONLY:
#: an entry counts as support if it exceeds this fraction of its row's largest
#: entry.  `_support_mask` applies it only when the caller declares
#: `reference='traced'`; a `closed_form` reference gets the exact test `H > 0`.
#:
#: WHY IT IS NOT THE DEFAULT ANY MORE, and this is a live bug that was found
#: rather than reasoned about.  `PATTERN.md` section 0.6 item 2 prescribes a
#: relative test **because a reference row computed from traces places its exact
#: zeros at +/-1e-17** -- upstream, a bare `> 0` on such a row manufactured
#: `eps_r = 1.078` on an ensemble whose true value is exactly 0.  The same
#: paragraph says, of the other case, "closed-form references have exact zeros
#: and are safe".  Taking the rule off the wrong half of that paragraph is what
#: produced the star family's three fake results (auditor notes, "A constant
#: that equals a tolerance is a bug"): at n=40 the mask kept **363 of 414**
#: same-parity orbits, the leader label moved, a same-sign collapse appeared to
#: break at n~52, and an upstream claim appeared to be refuted -- with nothing
#: raised, because the numbers moved smoothly.
#:
#: WHERE THE CLIFF IS, MEASURED, and it is NOT "n ~ 25" in general.  The mask
#: starts deleting genuine support once a reference row's own dynamic range
#: `pi_min/pi_max` falls below this tolerance.  That range is
#: `((q+1)/(q-1))^n` same-sign and `(q^2-1)^n` mixed, so the crossover depends
#: on `q` and the mixed sector is far more exposed.  First `n` at which
#: `haar_kernel` loses genuine support to this mask, measured:
#:
#:     q      2      3      4      5      7
#:     same   26    40+    55+    69+    (never inside any route's reach)
#:     mixed  26     15     12     10      9
#:
#: `n ~ 25` is the `q = 2` number and only the `q = 2` number.  At `q = 3` the
#: mixed crossover is `n = 15`, and the dense/row routes in this repo already
#: run at `n = 14` -- one step, not fifteen.  Quote the range with the claim.
SUPPORT_TOL = 1e-12

#: A reported max whose winning label sits within this factor of `SUPPORT_TOL`
#: in the reference measure is pinned to the tolerance, not to the physics.
#: See `assert_max_not_pinned_to_tolerance`; the star's winner had
#: `pi/pi_max = 2.4e-12, 2.6e-12, 3.2e-12` at three different `n` against a
#: tolerance of `1e-12`, which is the whole tell.
PINNED_MARGIN = 100.0

#: The smallest positive float64 a reference entry can carry.  A CLOSED-FORM
#: reference is masked with `H > 0` -- no tolerance anywhere -- but its own
#: nonzero values underflow to exactly `0.0` past some size, and those labels
#: are then dropped by the same `H > 0`.  `PATTERN.md` 0.6 item 2 calls this a
#: THIRD branch: correct provenance, expired test.  This constant is what
#: `assert_max_not_pinned_to_tolerance` compares against on the closed-form
#: branch, and its whole value is that it is NOT `SUPPORT_TOL` -- a guard
#: calibrated to the same constant as the thing it guards is one check, not two
#: (audit SH5), and one whose band an earlier guard already refuses is not a
#: check at all (audit C18/F35).
UNDERFLOW_FLOOR = 1e-308

#: The two kinds of Haar reference a caller can hold, and the caller is the
#: only one who knows which.  It **cannot be read off `H`**: a closed form at
#: large `n` and a traced row both have entries far below their row max, and
#: only the caller knows whether those entries are structural or roundoff.
#:
#:   closed_form  built from a formula (`kernels.haar_row`/`haar_kernel`,
#:                `rows.haar_block`, a family's own `orbit_haar`).  Its zeros
#:                are EXACT, so the support test is `H > 0` and there is no
#:                tolerance anywhere in the mask.
#:   traced       computed as `Tr[Pi_a M(Pi_b)]/Tr Pi_b` or any other
#:                floating-point contraction.  Its zeros are at +/-1e-17, so the
#:                support test must be relative -- and is then gated by
#:                `assert_support_gap`, which refuses when the cut lands inside
#:                the reference's own magnitude spectrum instead of in a gap.
REFERENCES = ('closed_form', 'traced')

#: Eigenvalues within this of modulus 1 are treated as stationary modes rather
#: than as decay modes.  See `subdominant_modulus` -- there is more than one
#: such mode in BOTH sectors, so "drop the largest" is wrong.
STATIONARY_TOL = 1e-9


# ------------------------------------------------------------- assert-oracles
def assert_haar_structure(H, n, sector, tol=1e-12):
    """ **A7**, checked: `H` is a rank-2 projector with this sector's block
    structure.  A NECESSARY condition, and the name says only that.

    A7 fixes the Haar limit as a rank-2 projector in both sectors, because the
    moment operator fixes both `I^(x)n` and `S^(x)n` and each sector's label
    chain is therefore reducible into exactly TWO closed classes -- the
    same-sign sector by the parity of `|a|`, the mixed sector into the absorbing
    all-ones label and its complement.  Everything below is that one sentence
    made checkable, and all of it is `O(4^n)`:

    shape, rows stochastic
        as before.
    mixed: the absorbing row
        `H[N-1]` is `delta` at itself, not the stationary measure.  Checked
        FIRST, because the recorded upstream incident is an instance of it and
        the rank clause below would catch that incident with a vaguer message.
    exactly two distinct rows
        which is `rank(H) == 2`: two DISTINCT probability vectors are
        automatically independent (`a*r0 = r1` with both summing to 1 forces
        `a = 1`), so counting distinct rows is the rank, exactly, with no `svd`
        and no singular-value threshold.
    idempotent
        `H @ H == H`, checked as `r @ H == r` for each of the two distinct rows,
        which is the same statement in two matvecs instead of a matmul.
    same-sign: the parity split
        the two row classes are the two parities of `|b|`.  Their supports
        being disjoint is NOT a separate clause: it follows from the two above,
        so a clause for it could never fire.

    WHY THE RANK CLAUSE IS THE LOAD-BEARING ONE.  The recurring incident is a
    **rank-1** stand-in -- a stationary measure broadcast over every row --
    and rank is the single sharpest discriminator against it (auditor's C1,
    companion 1).  Measured at n=4, q=2 with the same-sign parity-0 measure
    broadcast: `eps_a` pinned at exactly `2.000000` at T=2,4,8,16 while the
    truth decays `0.81 -> 0.24 -> 0.022 -> 1.7e-4`.  With the TRACE measure
    (the mixture of the two class limits, which has full support) broadcast:
    `eps_a` pinned at `1.0625`, and every other oracle in this module passes.
    Both are audit F13's; the second is the sharper one, since it also survives
    `assert_no_leakage_off_support`.
    """
    N = 1 << n
    if H.shape != (N, N):
        raise AssertionError(f'Haar reference is {H.shape}, expected {(N, N)}')
    s = H.sum(axis=1)
    if np.abs(s - 1.0).max() > tol:
        raise AssertionError(
            f'Haar reference rows are not probability vectors: worst row sums '
            f'to {s[np.abs(s - 1).argmax()]!r}. A reference that is not '
            f'stochastic makes every TVD below meaningless.')

    # --- The sector's OWN structural clause first, because it is the most
    # specific diagnosis available and the recorded incident is an instance of
    # it.  The rank clause below would also catch that incident, with a less
    # useful message.
    if sector == 'mixed':
        row = H[N - 1]
        if not (abs(row[N - 1] - 1.0) <= tol and row.sum() - row[N - 1] <= tol):
            raise AssertionError(
                'the mixed sector\'s all-ones row is the identity Pauli, which '
                'every unitary channel fixes: its Haar row is delta_b, not the '
                'stationary measure. Returning the stationary measure there is '
                'wrong by exactly 1.0 and is a bug upstream shipped.')

    # --- A7's rank 2, as "exactly two distinct rows".
    first = np.abs(H - H[0]).max(axis=1) <= tol
    if first.all():
        raise AssertionError(
            'the Haar reference has ONE distinct row, so rank 1; A7 fixes it '
            'at 2, one closed class per fixed point of the moment operator. '
            'A rank-1 reference is a stationary measure standing in for the '
            'projector -- the recurring wrong-Haar incident, which pins the '
            'additive error at a flat non-decaying value (2.000000 for the '
            'parity-0 measure, 1.0625 for the trace measure, at n=4, q=2) '
            'instead of decaying. This is a licence failure, not a tolerance '
            'failure.')
    other = int(np.flatnonzero(~first)[0])
    second = np.abs(H - H[other]).max(axis=1) <= tol
    if not (first | second).all():
        k = int(np.count_nonzero(~(first | second)))
        raise AssertionError(
            f'the Haar reference has more than two distinct rows ({k} match '
            f'neither of the first two); A7 fixes the rank at 2, one row per '
            f'closed class. More classes than that means the sector structure '
            f'is not what every readout here assumes.')

    # --- A7's idempotence.  Every row is one of these two, so this is H@H == H.
    for r in (H[0], H[other]):
        if np.abs(r @ H - r).max() > tol:
            raise AssertionError(
                'the Haar reference is not idempotent: one of its two rows is '
                'not stationary for it. K_Haar is the projector onto '
                'span{I^(x)n, S^(x)n} and must satisfy H@H == H.')

    # --- Which two classes they are.  NOTE what is deliberately NOT checked
    # here: that the two measures have DISJOINT support.  That is implied --
    # if r0 gave mass to a row carrying r1 then r0 @ H would mix the two and
    # idempotence above would already have failed -- so a separate clause for
    # it could never fire, which is the one shape this pass exists to remove.
    if sector == 'same':
        w = np.bitwise_count(np.arange(N, dtype=np.int64))
        parity = (w & 1).astype(bool)
        if not ((first == ~parity).all() or (first == parity).all()):
            raise AssertionError(
                'the same-sign sector\'s two Haar rows do not split by the '
                'parity of |b|. The parity blocks are separately invariant '
                '(A7), so a row\'s Haar limit is determined by the block it '
                'started in and by nothing else. A rank-2 idempotent that '
                'splits the labels some OTHER way is a different chain\'s '
                'equilibrium, and every readout here would still return a '
                'plausible curve against it.')


def assert_haar_reference(H, n, q, sector, tol=1e-12, reference=None):
    """ Check that `H` really IS the Haar reference kernel for `(n, q, sector)`.

    A SUFFICIENT condition, and now the name is accurate: it runs
    `assert_haar_structure` and then compares `H` entrywise against
    `kernels.haar_kernel(n, q, sector)`.  Nothing that is not the Haar
    reference gets through.

    **THE SIGNATURE GAINED `q`, AND THAT IS THE FIX.**  Without `q` this
    function could only ever check necessary conditions, and it was named for
    the sufficient one -- audit F13, the sharpest instance of this pass's
    recurring shape.  Its own docstring cited three wrong-Haar incidents as its
    reason for existing and it caught one of them; a rank-1 stand-in passed.

    WHY THE COMPARISON IS NOT CIRCULAR, and where it is.  When the caller
    SUPPLIES `haar=...` -- which is the case the three recorded incidents are
    all instances of -- this is a genuine check of the caller's object against
    the canonical construction.  When `notions_at_depth` builds `H` itself the
    comparison is vacuous by construction, and the work is done by
    `assert_haar_structure`, which is a statement about A7 rather than about
    `haar_kernel`.  Keep both for that reason; `haar_kernel` itself is gated
    from outside by `tests/test_independent_kernel.py`, which shares no formula
    with it.
    """
    assert_haar_structure(H, n, sector, tol=tol)
    want = K_.haar_kernel(n, q, sector)
    if reference == 'closed_form':
        # THE ONE SOUND AUTOMATIC CHECK ON A `reference` DECLARATION, and it
        # exists only on this branch.  Nothing about `H` alone distinguishes a
        # structural entry at 3^-n from a roundoff zero at 1e-17 -- but a
        # caller who ALSO hands us `H` lets us compare its zero SET against the
        # canonical one, and a traced reference misdeclared as closed-form has
        # a strictly smaller zero set (its zeros are at +/-1e-17, not at 0).
        # Measured: the traced witness reference has 6 exact zeros same-sign
        # and 0 mixed against the canonical 8 and 6, so this fires on it.
        miss = int(np.count_nonzero((want == 0.0) & (np.asarray(H) != 0.0)))
        if miss:
            raise AssertionError(
                f'reference="closed_form" was declared, but {miss} entries '
                f'that are structurally zero in the canonical reference are '
                f'non-zero here -- so this reference does NOT have exact '
                f'zeros and the `H > 0` support test would admit its roundoff. '
                f'It looks traced. Declare reference="traced" and take the '
                f'relative test (PATTERN.md 0.6 item 2), or find out why a '
                f'closed form has fuzzy zeros.')
    d = float(np.abs(np.asarray(H, float) - want).max())
    if d > tol:
        b, a = np.unravel_index(int(np.abs(H - want).argmax()), want.shape)
        raise AssertionError(
            f'this is not the Haar reference for (n={n}, q={q}, {sector}): it '
            f'differs from the canonical one by {d:.3e}, worst at row {b} '
            f'column {a} ({H[b, a]!r} against {want[b, a]!r}). It has the '
            f'right STRUCTURE, so every readout below would have returned a '
            f'plausible non-decaying curve.')


def assert_no_leakage_off_support(K, H, reference=None, tol=1e-12):
    """ Where the reference has no support, the kernel must have no mass.

    The pair-ratio functional is masked to the reference's support, so an entry
    with `H = 0` and `K > 0` -- an infinite relative error -- would be silently
    read as zero.  In the same-sign sector the parity blocks are invariant, so
    this cannot happen and the masking is harmless *by structure*.  Asserting it
    is how "harmless by structure" stays true after someone changes the layer
    rule: for a family whose layers do mix the blocks, the masking would hide
    the largest error in the problem.

    **IT TAKES `reference` BECAUSE IT MUST USE THE SAME SUPPORT DEFINITION THE
    READOUT USES.**  It previously hard-coded the relative form while claiming
    to be about *structural* zeros, and the mismatch made it near-inert on the
    exact failure it sits next to: an entry the relative mask deletes has
    `H <= 1e-12*rowmax <= 1e-12` by construction, and this guard's threshold is
    an absolute `1e-12`, so any deviation small enough in ABSOLUTE terms passes
    however large it is in RELATIVE terms -- which is what the masked functional
    reads.  Measured (n=10, q=5, mixed, an entry with `H = 2.5e-13`): a planted
    `K/H = 3` passes silently and `pair` reports `0.0`; only `K/H >= 10` trips
    it, because that is where the absolute mass crosses `1e-12`.  Two clauses
    calibrated to the same constant do not compose into two checks.  With
    `reference='closed_form'` the off-support set is now exactly the structural
    zeros and the constant is a numerical-zero allowance for `K` alone.
    """
    off = ~_support_mask(H, reference)
    bad = float(np.max(np.where(off, K, 0.0))) if off.any() else 0.0
    if bad > tol:
        raise AssertionError(
            f'the kernel puts mass {bad:.3e} where the Haar reference has no '
            f'support. That is an INFINITE relative error, and the pair-ratio '
            f'mask would report it as zero. Either the reference is wrong or '
            f'this family\'s layers mix the invariant blocks.')


# ------------------------------- support, and where a max was attained
def _support_mask(H, reference):
    """ Which entries of the reference count as support.  ONE definition, used
    by `row_functionals` and by `assert_no_leakage_off_support`, because a guard
    that disagrees with the readout it guards is not a guard.

    `reference=None` MEANS THE CALLER DID NOT DECLARE, AND IS NOT A DEFAULT
    ANSWER.  Nothing about `H` distinguishes a structural entry at `3^-n` from
    a roundoff zero at `1e-17`, so this function cannot pick for the caller.
    What it can do -- exactly, cheaply, and without any family data -- is check
    whether the choice MATTERS for this particular `H`:

        if the two masks agree, the declaration is immaterial here and there is
        nothing to declare; if they differ, the caller is being asked to pick
        between the two failures on record and must say which reference it has.

    That is strictly stronger than a default, which records a coincidence, and
    strictly stronger than a bare required argument, which records that someone
    thought about it once. This records that the answer is right.  It is also
    the only version that could be landed without editing `families/` in the
    same commit: it makes every undeclared call site either provably immaterial
    or loud, today, and the declarations can follow.

    Measured on this repo: the two masks agree at EVERY undeclared call site
    (all of them supply `kernels.haar_kernel`/`haar_row`/`rows.haar_block` at
    `q = 2`, `n <= 14`), and they differ on `tests/witness.py`'s traced
    reference, which declares `reference='traced'`.  So the check is neither
    vacuous nor noisy: it is silent exactly where the choice does not matter.
    """
    H = np.asarray(H, float)
    if reference == 'closed_form':
        return H > 0.0
    if reference == 'traced':
        assert_support_gap(H)
        return H > SUPPORT_TOL*np.max(H, axis=1, keepdims=True)
    if reference is None:
        exact = H > 0.0
        rel = H > SUPPORT_TOL*np.max(H, axis=1, keepdims=True)
        if np.array_equal(exact, rel):
            return exact
        b, a = np.unravel_index(int(np.argmax(exact != rel)), H.shape)
        hi = H[b].max()
        raise ValueError(
            f'this reference has {int(np.count_nonzero(exact != rel))} entries '
            f'on which the exact support test `H > 0` and the relative one '
            f'`H > {SUPPORT_TOL:.0e}*rowmax` DISAGREE (worst: row {b}, column '
            f'{a}, H = {H[b, a]:.3e}, pi/pi_max = {H[b, a]/hi if hi else 0:.3e}'
            f'), so which one is right decides the answer and only you know. '
            f'Pass reference="closed_form" if H came from a formula -- its '
            f'zeros are exact and those entries are GENUINE SUPPORT, which the '
            f'relative test would delete (three fake star-family results). '
            f'Pass reference="traced" if H was computed from traces -- its '
            f'zeros are at 1e-17 and those entries are ROUNDOFF, which the '
            f'exact test would admit (a spurious eps_r = 1.078 upstream). '
            f'These are the two halves of PATTERN.md 0.6 item 2 and this '
            f'project has now been wrong in both directions.')
    raise ValueError(
        f'reference={reference!r}: say which kind of Haar reference you hold, '
        f'one of {REFERENCES}, or None to have this function verify that the '
        f'choice is immaterial for your H.')


def assert_support_gap(H, tol=SUPPORT_TOL, margin=PINNED_MARGIN):
    """ THE GATE THAT MAKES THE RELATIVE MASK SAFE, and it needs no family data.

    A relative support test is only meaningful when the cut it makes lands in a
    GAP of the reference's own magnitude spectrum -- roundoff zeros far below,
    structural entries far above, nothing near the tolerance.  When the
    reference's dynamic range grows past the tolerance the cut lands inside the
    distribution instead, and the mask then deletes genuine support **smoothly
    and silently**: at n=40 the star kept 363 of 414 same-parity orbits and the
    reported leader had `pi/pi_max = 2.4e-12` against a `1e-12` tolerance.

    So: refuse when any positive entry of any row lies within `margin` of the
    threshold on either side.  This is a REFUSAL, not an error estimate -- it
    says the mask cannot be trusted here, not by how much it is wrong.

    Measured, and it is why this is a gate rather than a remembered `n`
    ceiling: on the traced witness reference (`tests/witness.py`, n=2, q=2) the
    nearest entry below the cut is `4.1e-17` and the nearest above is `0.11`, a
    clean gap of 11 orders, and this passes.  On `haar_kernel(15, 3, 'mixed')`
    it fires.  It carries no `n`, no `q` and no family.
    """
    H = np.asarray(H, float)
    hi = np.max(H, axis=1, keepdims=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        r = np.where(hi > 0, H/np.where(hi > 0, hi, 1.0), 0.0)
    band = (r > tol/margin) & (r < tol*margin)
    if not band.any():
        return 0
    b, a = np.unravel_index(int(np.argmax(np.where(band, r, 0.0))), r.shape)
    raise AssertionError(
        f'{int(band.sum())} entries of the reference lie within a factor '
        f'{margin:g} of the support tolerance {tol:.1e} (worst: row {b}, '
        f'column {a}, pi/pi_max = {r[b, a]:.3e}). The relative support mask '
        f'would cut INSIDE the reference\'s own magnitude spectrum, deleting '
        f'genuine support -- smoothly, plausibly, and with nothing raised. '
        f'Either this reference is a closed form (declare '
        f'reference="closed_form" and get the exact test `H > 0`) or this size '
        f'is past the traced route\'s reach and wants a log-domain reference.')


def reference_mass_ratio(H, rows, labels):
    """ `pi(label)/pi_max` in each row's own reference measure -- WHERE A MAX
    WAS ATTAINED, not merely which label attained it.

    THE STANDING RULE THIS EXISTS FOR: *when a max is reported, report where it
    was attained in the reference measure, not only the label.*  It is what
    caught the star family's three fake results: the winning orbit's
    `pi/pi_max` read `2.4e-12`, `2.6e-12`, `3.2e-12` at three different `n` --
    pinned to a `1e-12` tolerance rather than to anything physical, while the
    label and the value both looked reasonable.  **A constant that equals a
    tolerance is a bug.**

    Works for either kind of argmax and that is deliberate: `labels` may be
    query rows `b` (the TVD's max is over rows) or columns `a` within a row
    (the pair functional's is over columns).  Both reduce to
    `H[row, label]/max(H[row])`, i.e. how far into the tail of the reference
    the winner sits, which is the quantity that is diagnostic in both cases.

    `O(R)` given `H`; free next to any functional that already formed it.
    """
    H = np.asarray(H, float)
    rows = np.asarray(rows, int)
    labels = np.asarray(labels, int)
    hi = H[rows].max(axis=1)
    return np.where(hi > 0, H[rows, labels]/np.where(hi > 0, hi, 1.0), 0.0)


def assert_max_not_pinned_to_tolerance(pi_ratio, what, tol=SUPPORT_TOL,
                                       margin=PINNED_MARGIN):
    """ Refuse a max attained where a tolerance, rather than the physics,
    decides the answer.  `tol` is the tolerance in question and the CALLER
    supplies it, because which constant is deciding depends on the branch.

    WHAT THIS CAN FIRE ON, per branch, measured (audit C18/F35).

    `tol=UNDERFLOW_FLOOR`, the CLOSED-FORM branch -- **this is the live one.**
    That branch masks with `H > 0`, which has no tolerance in it, so a winner
    deep in the tail is expected physics (`PATTERN.md` 0.3: "the worst label is
    by construction in the tail of `pi`") and asserting against `SUPPORT_TOL`
    there would refuse the correct answer.  What is NOT expected physics is a
    winner sitting on the *double range*: past the size where the closed form's
    own small values underflow, `H > 0` silently drops them, and the max is
    then taken over a set whose smallest members were deleted by float64 rather
    than by the formula.  `perfect_matching`'s shell reference lost 307 of 513
    classes that way at `n = 1024`, and `SHELL_REFERENCE_COMPLETE_TO = 536` is
    that family's hand-maintained ceiling for exactly this; this is the check
    that needs no remembered ceiling.  Fires at `pi/pi_max <= 1e-306`; silent
    at `1e-100`, and silent on every reference in this repo
    (`(q^2-1)^-n >= 1e-19` at `n <= 14`, `q <= 5`).

    `tol=SUPPORT_TOL`, the TRACED branch -- **this call is subsumed and is no
    longer made.**  `_support_mask` calls `assert_support_gap` first, which
    refuses the whole band `(tol/margin, tol*margin)` this would fire on;
    below `tol` the column is masked, `dev = 0` there, and it cannot be the
    argmax of a row with any deviation at all.  Measured: the star incident
    this function was written for (`pi/pi_max = 2.4e-12`) is refused by
    `assert_support_gap`, and over 20 000 random rows with log-uniform dynamic
    range the gap gate refused 9 781 while this assertion refused **0**.  A
    guard whose band an earlier guard in the same call already refuses is not
    defence in depth; `pair_functional` now says so in a comment rather than
    calling it and looking checked.

    WHAT IT CANNOT FIRE ON, either way: a row whose max is `0` (`pi_ratio` is
    filtered on `value > 0` by the caller), and any reference whose argmax is
    simply deep in the tail without being near a representability limit -- that
    is `PATTERN.md` 0.3's expected case and refusing it would be the bug.
    """
    r = float(np.min(np.abs(np.asarray(pi_ratio, float))))
    if 0.0 < r <= margin*tol:
        floor = (' -- the float64 underflow floor, so the labels that should '
                 'have competed with this one have been deleted by the double '
                 'range and not by the formula, and the max is over a silently '
                 'truncated set') if tol <= 1e-300 else ''
        raise AssertionError(
            f'the {what} maximum is attained at a label carrying '
            f'pi/pi_max = {r:.3e} in the reference measure, within a factor '
            f'{margin:g} of {tol:.1e}{floor}. That is a max pinned to a '
            f'constant rather than to the physics: the star family read '
            f'2.4e-12, 2.6e-12 and 3.2e-12 at three different n against the '
            f'same 1e-12 and got a leader-label crossover, a broken diagonal '
            f'collapse and a refuted upstream claim, all three fake. A '
            f'constant that equals a tolerance is a bug. If this is a closed '
            f'form, evaluate the reference in log space or cap the route at '
            f'the size where its smallest nonzero value is representable.')


def pair_functional(K, H, reference, tie_tol=TIE_TOL):
    """ `(value, argmax column, pi(argmax)/pi_max, tie count)` per query row.

    The relative (multiplicative) error's row functional, `max_a |K/H - 1|`
    over the reference's support, WITH THE ATTAINMENT REPORTED ALONGSIDE.  The
    last two returns are the whole reason this function exists separately from
    `row_functionals`: they make the two standing rules of this module cheap to
    comply with -- an argmax is never reported without a tie count
    (`best_row`), and a max is never reported without where it was attained in
    the reference measure (`reference_mass_ratio`) -- so a family gets both by
    calling shared code rather than by remembering to.
    """
    K = np.asarray(K, float)
    H = np.asarray(H, float)
    support = _support_mask(H, reference)
    ratio = np.where(support, K/np.where(support, H, 1.0), 1.0)
    dev = np.abs(ratio - 1.0)
    col = dev.argmax(axis=1)
    value = dev[np.arange(dev.shape[0]), col]
    ties = np.count_nonzero(
        dev >= (value - tie_tol*np.maximum(np.abs(value), 1.0))[:, None],
        axis=1)
    at = reference_mass_ratio(H, np.arange(H.shape[0]), col)
    live = at[value > 0] if (value > 0).any() else at
    if reference == 'closed_form':
        # The live pinning check.  NOT `SUPPORT_TOL`: this branch's mask is
        # `H > 0` and has no tolerance in it, so the only constant that can be
        # deciding the answer here is the double range.  See
        # `assert_max_not_pinned_to_tolerance` for what each branch can fire on.
        assert_max_not_pinned_to_tolerance(live, 'pair-ratio',
                                           tol=UNDERFLOW_FLOOR)
    # No `SUPPORT_TOL` call on the 'traced' branch: `_support_mask` has already
    # run `assert_support_gap`, which refuses the entire band such a call would
    # fire on (0 firings in 20 000 constructed rows, audit C18/F35). Leaving it
    # here would read as a second check and be none.
    return value, col, at, ties


# ------------------------------------------------------------ row functionals
class _RefusedDiagonal:
    """ The `diagonal` return of an UNDECLARED non-square block: a value that
    raises on every use rather than a number that is wrong on every use.

    WHY THIS AND NOT AN IMMEDIATE `raise`.  The wrong entry is a wrong answer
    and must not be returned -- but `tvd` and `pair`, which come back in the
    same tuple, are row-wise reductions over the whole label axis and are
    CORRECT on a block.  A caller that wants only those two (the query-row
    route in `families/perfect_matching/rows.py` computes its own diagonal and
    discards this one) is asking a question `shared/` can answer, and refusing
    the whole call would refuse a correct computation because a value nobody
    read could not be formed.  So the refusal is attached to the value that
    cannot be formed and fires the moment anything touches it -- indexing,
    `np.asarray`, a ufunc, `float`, `len`, a truth test.

    NOT A TOLERATED STATE, AND NOT A DEFAULT.  `rows=` is the fix and the
    message says so.  Once every block caller declares it, nothing constructs
    this class and the branch that builds it should become the immediate
    `raise` it stands in for.  What it must never become is a NaN: a NaN
    compares False against every threshold and would report "this depth never
    converged" in silence, which is the same defect in a new costume.
    """

    __slots__ = ('_msg',)

    def __init__(self, msg):
        self._msg = msg

    def _refuse(self, *args, **kwargs):
        raise ValueError(self._msg)

    __array__ = _refuse
    __array_ufunc__ = _refuse
    __getitem__ = _refuse
    __iter__ = _refuse
    __len__ = _refuse
    __float__ = _refuse
    __bool__ = _refuse
    __eq__ = __ne__ = __lt__ = __le__ = __gt__ = __ge__ = _refuse
    __add__ = __radd__ = __sub__ = __rsub__ = _refuse
    __mul__ = __rmul__ = __truediv__ = __rtruediv__ = _refuse
    __hash__ = None

    def __getattr__(self, name):
        # `.max()`, `.shape`, `.sum()` -- an array-shaped attribute reached on
        # this object is a caller treating the refusal as the array it stands
        # in for.  Special methods bypass this and are listed explicitly above.
        if name == '_msg':                       # never recurse into the slot
            raise AttributeError(name)
        raise ValueError(self._msg)

    def __repr__(self):
        return '<diagonal refused: non-square block with no `rows=`>'


def row_functionals(K, H, reference=None, rows=None):
    """ `(tvd, pair, diagonal)`, one entry per query row `b`.

    `rows` says WHICH LABEL each row of `K` carries.  `None` means "`K` is the
    full square kernel and row `i` is label `i`", and on a non-square block it
    is REFUSED rather than guessed -- see the `diagonal` entry below.

    `reference` says WHICH KIND OF HAAR REFERENCE `H` IS -- `'closed_form'`
    (exact zeros, support test `H > 0`) or `'traced'` (zeros at 1e-17, relative
    support test, gated by `assert_support_gap`).  See `REFERENCES`.

    **THERE IS NO DEFAULT.**  `reference=None` is "undeclared", and it is
    checked rather than guessed: `_support_mask` computes both masks and
    proceeds only if they AGREE, i.e. only where the declaration cannot change
    any number.  Where they differ it refuses and names both options.  So an
    undeclared caller is never silently given one of the two failures on
    record; it is either provably unaffected or stopped.

    Audit SH5(a), call site by call site: every caller in `families/` supplies
    `kernels.haar_kernel`, `kernels.haar_row` or `rows.haar_block`, all closed
    forms with exact zeros, at `q = 2` and `n <= 14` -- where the two masks
    agree, measured.  The one traced reference in the repo is
    `tests/witness.py`, and it declares `reference='traced'`.  Declaring
    explicitly at every call site is still worth doing and is a follow-up in
    `TASKS.md`; what this signature guarantees meanwhile is that not declaring
    cannot be wrong, only refused.

    tvd
        `sum_a (K - H)^+`.  Written as a sum of NON-NEGATIVE terms, never as
        `0.5*sum|K - H|`: the two agree in exact arithmetic, and the positive-
        part form cannot cancel.  Note this is the TVD itself; the additive
        error is `2 * max_b tvd`, and the factor 2 is applied once, in
        `additive_error`, rather than being folded in here where it would be
        invisible.
    pair
        `max_a |K/H - 1|` over the reference's support -- the relative
        (multiplicative) error's row functional.  Use `pair_functional`
        directly to get the argmax column and `pi(argmax)/pi_max` alongside;
        this wrapper drops them only to keep its three-tuple return.
    diagonal
        `K[b,b]/H[b,b] - 1` at each query row's OWN label, the
        collision/anticoncentration functional.  `b` is `rows[i]` for block row
        `i`, and `i` itself only when `rows is None` and `K` is square.  On an
        `(R, 2^n)` representative-row block with `rows` omitted the wanted
        entry is `K[i, rows[i]]` and `K[i, i]` is a different entry of the same
        row -- a wrong number that does not raise (`-1.0` at `T = 1` in
        `perfect_matching`; exactly `0.0`, i.e. "this row has converged",
        wherever the off-label entry is outside the reference's support; a
        2.6e4 gate failure downstream before it was diagnosed).  So an
        undeclared non-square `K` gets `_RefusedDiagonal` in this slot, which
        raises on any use, rather than a number.  `tvd` and `pair` are correct
        on a block and are returned normally in the same tuple.

    WHERE `diagonal` EQUALS `pair`, AND IT IS NOT A SAME-SIGN STATEMENT.  This
    docstring used to call the collapse "a *same-sign* theorem".  Both halves
    of that are false and the correct statement is split along a different
    axis -- the ensemble's structure, not the sector.

    *The collapse is not restricted to same-sign.*  The Gram-collapse lemma of
    `theory/convergence_reductions.tex` (the one that writes the
    `pi`-symmetrised deviation `u_T(b,a) = K^T(b,a)/pi(a) - 1` as a Gram
    matrix, from PSD of the layer deviation plus orthogonal `{Pi_b}` with
    `Tr Pi_b` proportional to `pi(b)`) gives Cauchy-Schwarz
    `|u(b,a)| <= sqrt(u(b,b) u(a,a))`; the diagonal pairs lie in the index set
    of the pair max, so the two maxima are EQUAL and not merely bounded.  Its
    gate-rule corollary discharges the hypothesis for any ensemble whose layer
    is a mixture of tensor products of independent Haar gates on disjoint
    supports, i.i.d. across depth -- **both sectors, every `n`, every `q`,
    every `T`, odd depths included.**  That covers `perfect_matching` and all
    four `graphs/*` cells; `brickwork/*` fails the i.i.d. hypothesis and
    reaches the same collapse, where it reaches it, by the palindrome route
    instead.

    *And it is not true for same-sign in general.*  `tests/witness.py` carries
    a constructed same-sign counterexample: a symmetric (COE) gate at `n = 3`,
    `q = 2`, seed 101, whose layer is self-adjoint but whose one-layer
    deviation is indefinite, so PSD survives only at even depth.  Its
    same-sign pair max over diagonal max is **1.1347 at `T = 5`** and
    **1.0550 at `T = 7`** against exactly `1.0` at every even `T`, with 8 of 30
    gates failing at odd depth.  The mixed witness in the same file is the
    other instance -- pair over diagonal `4.84 / 5.10 / 4.63` at `T = 1, 3, 5`.
    Both sectors collapse when the hypothesis holds and both break when it
    fails; the sector was never the variable.

    **THIS FUNCTION AND `relative_error` STILL TAKE THE FULL PAIR MAX, AND THAT
    IS NOT AN OVERSIGHT.**  `shared/` serves families that have NOT discharged
    the gate-rule hypothesis, and the corollary licenses a *family* route that
    has discharged it to read its diagonal and report an equality.  It does not
    license `shared/` to shortcut: a module that read the diagonal here would
    be right on five folders and silently wrong on the sixth, and wrong on
    every witness built to test it.  Both functionals are returned so the
    collapse can be TESTED rather than assumed.

    **And even under the hypothesis the equality is of the GLOBAL maxima, not
    of these two arrays row by row.**  A Gram matrix controls
    `max over all (b,a)`; it gives nothing at fixed `b`, where
    `|<w_b, w_a>|` exceeds `||w_b||^2` freely whenever `||w_a|| > ||w_b||`.
    Measured, that is the generic row and not the exotic one -- for
    `perfect_matching` at `n = 10` mixed, 1013 of 1024 rows attain their own
    maximum strictly off the diagonal at every `T = 2..20`.  So
    `pair[b] == diagonal[b]` is a per-row claim, it is false, and it is not
    what the collapse says.
    """
    tvd, pair, _, _, _, diagonal = _row_functionals_detail(K, H, reference,
                                                           rows)
    return tvd, pair, diagonal


def _row_functionals_detail(K, H, reference, rows=None):
    """ `(tvd, pair, argmax column, pi(argmax)/pi_max, tie count, diagonal)`.

    The whole computation in one pass, so `notions_at_depth` can report the
    attainment without forming the `4^n` ratio array twice.  `row_functionals`
    is the three-tuple wrapper over it and is what family code calls.

    `tvd`, `pair` and the attainment are row-wise reductions over the full
    label axis and are already correct on a non-square block; `rows` exists for
    `diagonal` alone, and the shape guard below is what turns SF4's silent
    wrong answer into a refusal.
    """
    K = np.asarray(K, float)
    H = np.asarray(H, float)
    if H.shape != K.shape:
        raise ValueError(
            f'the reference has shape {H.shape} against a kernel of shape '
            f'{K.shape}. Row `i` of `H` must be the Haar reference of row `i` '
            f'of `K` -- per-row `pi_b`, not one shared row.')
    if rows is None:
        if K.ndim != 2 or K.shape[0] != K.shape[1]:
            tvd = np.maximum(K - H, 0.0).sum(axis=1)
            pair, col, at, ties = pair_functional(K, H, reference)
            return tvd, pair, col, at, ties, _RefusedDiagonal(
                f'the diagonal functional was not computed: this is a '
                f'non-square query-row block of shape {K.shape} and `rows` '
                f'was not declared. Row `i` of a block carries LABEL '
                f'`rows[i]`, not label `i`, so the entry wanted is '
                f'`K[i, rows[i]]` and `K[i, i]` is a different entry of the '
                f'same row -- a wrong number that does not raise (it reads '
                f'-1.0 at T = 1 in perfect_matching, exactly 0.0 -- "this row '
                f'has converged" -- wherever the off-label entry is outside '
                f'the reference\'s support, and it produced a 2.6e4 gate '
                f'failure before it was diagnosed). Pass `rows=` (SF4). `tvd` '
                f'and `pair` in the same return are correct on a block and '
                f'were computed normally.')
        d = np.arange(K.shape[0])
    else:
        d = np.asarray(rows, int)
        if d.shape != (K.shape[0],):
            raise ValueError(
                f'`rows` has shape {d.shape} for a block with {K.shape[0]} '
                f'rows. `rows[i]` is the label `b` of block row `i`, one per '
                f'row.')
    tvd = np.maximum(K - H, 0.0).sum(axis=1)
    pair, col, at, ties = pair_functional(K, H, reference)

    i = np.arange(K.shape[0])
    hd = H[i, d]
    ok = hd > 0
    diagonal = np.where(ok, K[i, d]/np.where(ok, hd, 1.0), 1.0) - 1.0
    return tvd, pair, col, at, ties, diagonal


def row_functional_floor(n):
    """ The depth-independent roundoff floor of the row functionals.

    `tvd` is a sum of non-negative terms, so nothing cancels in the sum -- but
    each term is a difference of two O(pi_a) numbers and `K` is accumulated to
    about machine epsilon absolute, so each term carries ~1e-16 and the sum
    carries 2^n times that.  Below this, a curve is roundoff and any amplitude
    read off it is noise.

    **This check alone is not sufficient and must never be used alone.**
    Roundoff is not monotone: upstream measured an n=4 curve that had drifted
    back ABOVE this floor by depth 90 while being pure noise, returning an
    amplitude of 2.6e9.  What catches that is a plateau check -- the relative
    drift of the extracted amplitude over the last few layers -- because a real
    amplitude has stopped moving and noise has not.  Both guards, always.
    """
    return (1 << n)*np.finfo(float).eps


def best_row(values, rows, tie_tol=TIE_TOL):
    """ `(value, argmax label, tie count)` over `rows`.

    THE TIE COUNT IS NOT DECORATION.  For the perfect-matching family the
    same-sign row TVD is exactly degenerate under `b -> ~b`, so every argmax
    comes in a pair and a bare `argmax` reports whichever index order happens
    to reach first -- all-zeros in one upstream module and all-ones in another,
    *from the same numbers*.  Reporting the count is what stops "the optimal
    label is the collision one" being read off a tie.  A separate n=4 anomaly
    has all six weight-2 labels attaining the same-sign maximum, where there is
    no canonical "the" worst label at all.
    """
    rows = np.asarray(rows)
    v = np.asarray(values, float)[rows]
    i = int(np.argmax(v))
    top = float(v[i])
    ties = int(np.count_nonzero(v >= top - tie_tol*max(abs(top), 1.0)))
    return top, int(rows[i]), ties


# ------------------------------------------------------------------ spectral
def subdominant_modulus(K, tol=STATIONARY_TOL, unit_modes=2):
    """ The largest `|eigenvalue|` strictly below 1: the one-period decay rate.

    DROPS EVERY near-unit eigenvalue, not exactly one -- **and asserts how many
    it dropped, which A7 fixes at 2.**  Both sectors carry exactly two
    stationary modes: the same-sign sector's two separately-invariant parity
    blocks, and the mixed sector's stationary measure plus its absorbing
    identity-Pauli row.  "Sort and take the second" silently returns 1 for
    either of them, which is why every near-unit mode is dropped; but dropping
    them *without counting* is the opposite error and it is worse.

    WHY THE COUNT IS THE CHECK.  A family whose `layers(n)` misses an edge --
    an off-by-one in a path graph, a matching that fails to cover an odd `n` --
    leaves sites frozen, which MULTIPLIES the unit eigenspace and is invisible
    to every other oracle here: the kernel stays row-stochastic, non-negative
    and reversible.  Measured (audit F14), same-sign, `q = 2`:

        n=3, all edges     2 unit eigenvalues   ->  0.600000
        n=3, only (0,1)    4 unit eigenvalues   ->  1.11e-16
        n=4, all edges     2 unit eigenvalues   ->  0.753729
        n=4, only (0,1)    8 unit eigenvalues   ->  1.11e-16

    `1.11e-16` reads as "converges in one layer", on a chain that never
    converges at all.  Under-reporting is the dangerous direction: it
    manufactures a design certificate.

    Also asserted: the near-unit eigenvalues are `+1`, on the SIGNED spectrum.
    The drop is by modulus, so a periodic chain's `-1` would otherwise be
    discarded too and the function would report a decay rate for a chain that
    oscillates forever.

    WHAT THIS RETURNS, precisely: the max over BOTH ergodic classes, not
    `lambda_2` within the class of any one starting label `b`.  That is the
    conservative choice for a strong notion and it is a **different quantity**
    from the one `eq:gaptotvd` bounds a TVD by (audit F5) -- do not substitute
    one for the other.

    A MODULUS, NOT A MODE, and that restriction is deliberate.  The eigenvalue
    is well conditioned; an individual eigenvector near the top of this spectrum
    is not.  For the perfect-matching family the top two mixed-sector
    eigenvalues are separated by ~q^{-N} (8.66e-24 at n=96, in exact rational
    arithmetic), so at a 1e-13 perturbation the top eigenvector rotates by 3e-2
    while the projector onto the top PAIR moves by 1e-13.  Anything that needs
    a mode must therefore ask for the spectral projector of a CLUSTER and
    truncate by whole clusters, never inside one; that machinery belongs in
    `shared/solvers.py` and `shared/koenigs.py`, and this function deliberately
    offers no `dominant_eigenvector` for callers to reach for.  (Earlier
    material in this repo called the pair "doubly degenerate"; that framing is
    retracted -- the eigenvalue is simple at every finite n and the issue is
    conditioning, not basis ambiguity.  See `TASKS.md` T9a.)
    """
    raw = np.linalg.eigvals(np.asarray(K, float))
    ev = np.abs(raw)
    near = raw[ev >= 1 - tol]
    if unit_modes is not None and near.size != unit_modes:
        raise AssertionError(
            f'{near.size} eigenvalues of modulus 1, not the {unit_modes} that '
            f'A7 fixes. The layer probably does not cover every site: a frozen '
            f'site multiplies the unit eigenspace, and nothing else here sees '
            f'it -- the kernel is still row-stochastic, non-negative and '
            f'reversible, and this function would have returned ~1e-16, i.e. '
            f'"converges in one layer", for a chain that never converges. '
            f'Pass unit_modes=None only if you know the closed classes.')
    if near.size and np.abs(near - 1.0).max() > 1e-6:
        raise AssertionError(
            f'a modulus-1 eigenvalue is not +1: '
            f'{near[np.abs(near - 1).argmax()]!r}. '
            f'The drop above is by MODULUS, so a periodic chain\'s -1 would be '
            f'discarded as stationary and this function would report a decay '
            f'rate for a chain that oscillates forever.')
    below = ev[ev < 1 - tol]
    if below.size == 0:
        raise ValueError('every eigenvalue is within tol of modulus 1; there '
                         'is no decay mode to report')
    return float(below.max())


# -------------------------------------------------------------- the notions
def _sectors_for(by_sector, strong, what, licensed=None):
    """ Which sectors a weak/strong notion ranges over, with both ways of
    getting it wrong made loud.

    TWO ASSUMPTIONS LICENSE "max over these two sectors is the supremum", and
    this module used to name only one of them.

    **A4** (conjugation invariance) is what makes `(0,2)` a relabelling of
    `(2,0)` rather than a third sector to maximise over.  It is checked by
    `kernels.assert_sectors_complete`, and a sector absent from the argument
    is caught below -- absence does not weaken the answer, it silently drops
    out of it and the number still looks like an error curve.

    **A1** (transposition invariance) is what collapses the sixteen orientation
    words onto these two classes in the first place.  It was never named here,
    and grep for `A1` in `shared/` returned nothing (audit F15).  It is not
    hypothetical: `theory/convergence_reductions.tex` section 3 records A1 as
    **measured false at even brickwork depth**, for both boundary conditions,
    which costs notions #6 and #8 there.  So a strong notion computed for
    `families/brickwork/*` at even depth would be wrong and every oracle in
    this module would pass.  This module was correct only because
    `perfect_matching` happens to be the active family -- correctness by which
    family is active is exactly the condition `shared/registry.py` exists to
    remove, so A1 is an ARGUMENT here, with no default.

    Weak notions are unaffected: they collapse nothing, and `licensed` is not
    consulted for them.
    """
    if not strong:
        return ('same',)
    if licensed is not True:
        state = ('declared FALSE here' if licensed is False else
                 'not declared (pass sector_collapse_licensed=True/False)')
        raise ValueError(
            f'strong {what} error collapses the orientation words onto two '
            f'sectors. That needs A1 (transposition invariance) as well as A4 '
            f'(conjugation invariance), and A1 is {state}. A1 is measured '
            f'FALSE at even brickwork depth for both boundary conditions '
            f'(convergence_reductions.tex section 3, where it costs notions #6 '
            f'and #8) and TRUE for perfect_matching -- so it has no default, '
            f'for the same reason LAYER_RULE has none: a default makes the '
            f'answer depend on which family happens to be active.')
    missing = [s for s in K_.SECTORS if s not in by_sector]
    if missing:
        raise ValueError(
            f'strong {what} error is a maximum over sectors and {missing} '
            f'is/are missing; the result would be a max over a subset, which '
            f'is not a supremum and does not announce itself.')
    return K_.SECTORS


def anticoncentration(K, H):
    """ `K^T(0,0)/K_Haar(0,0) - 1` at the all-zeros label, same-sign sector.

    The collision-probability readout, and the only notion that is a single
    ENTRY of the kernel rather than a max over rows.  That is why it is the
    cheapest of the nine and why a family can have an anticoncentration depth
    that separates from its 2-design depth -- the star graph does.
    """
    return float(K[0, 0]/H[0, 0] - 1.0)


def additive_error(tvd_by_sector, rows_by_sector, strong,
                   sector_collapse_licensed=None):
    """ `2 * max_b TVD(K^T(b,.), K_Haar(b,.))`, weak or strong.

    weak
        same-sign sector only.
    strong
        the maximum over sectors.  A GENUINE max, never shortcut to the mixed
        sector.  The mixed sector does dominate for every graph family measured
        so far -- path, cycle, complete, star and perfect matching, at every
        depth tested -- but that is an empirical statement with a known
        counterexample: a deliberately constructed non-perfect-matching ensemble
        is same-sign dominant.  Hard-coding the observed winner would make the
        supremum silently wrong on the first family that breaks it, which is
        precisely the family a negative test would use.
    """
    sectors = _sectors_for(tvd_by_sector, strong, 'additive',
                           sector_collapse_licensed)
    return 2.0*max(float(np.asarray(tvd_by_sector[s])[rows_by_sector[s]].max())
                   for s in sectors)


def relative_error(pair_by_sector, strong, sector_collapse_licensed=None):
    """ `max over PAIRS (b,a) of |K/K_Haar - 1|`, weak or strong.

    Maximised over EVERY row, not over `valid_rows`.  The mixed sector's
    absorbing row contributes a genuine generalized eigenvalue 1 to the Choi
    spectrum that this quantity is identified with, so dropping it makes the
    multiset disagree with that identification.  It contributes `|1-1| = 0`, so
    no number changes either way -- the reason to keep it is that the identity
    stays true, not that the value moves.

    THIS MAX IS OVER PAIRS AND STAYS OVER PAIRS.  `relative_strong` may not be
    read off diagonal entries HERE, in either sector -- not because the
    diagonal collapse is a same-sign fact (it is not; see `row_functionals`),
    but because the collapse needs a hypothesis on the ENSEMBLE that `shared/`
    is not told and cannot check: a layer that is a mixture of Haar tensor
    products on disjoint supports, i.i.d. across depth.  A family that has
    discharged it may read its own diagonal and call the result an equality; a
    module serving families that have not must take the pair max.  Both
    witnesses in `tests/witness.py` -- mixed at ~5x, same-sign COE at 1.1347 --
    are ensembles built to violate the hypothesis, and both would be reported
    wrong by a diagonal shortcut here.
    """
    sectors = _sectors_for(pair_by_sector, strong, 'relative',
                           sector_collapse_licensed)
    return max(float(np.asarray(pair_by_sector[s]).max()) for s in sectors)


def _winning_sector(mixed, same, tie_tol=TIE_TOL):
    """ Which sector attains a strong notion: `'mixed'`, `'same'` or `'tie'`.

    A BARE `>` REPORTS `'same'` ON AN EXACT TIE, which is a silent wrong answer
    rather than a close call -- audit F20.  A tie here is not exotic: the two
    sectors' label kernels are conjugate and share a spectrum, so the SPECTRAL
    notions tie exactly by construction, and any family that is exactly Haar at
    some `n` ties at zero in every notion.  Reporting `'same'` there would be
    read as "the same-sign sector dominates", which is a claim about the
    physics that nothing measured.

    Same tolerance and same reasoning as `best_row`'s tie count: an argmax over
    equals is arbitrary, so say so rather than pick.
    """
    if abs(mixed - same) <= tie_tol*max(abs(mixed), abs(same), 1.0):
        return 'tie'
    return 'mixed' if mixed > same else 'same'


def _measurable_from_additive(value):
    """ The measurable (adaptive) error equals the additive error -- AT k=2.

    THE ONE PLACE THIS IDENTITY IS APPLIED.  It is Proposition 3 of the
    upstream merge document, proved there and separately certified by a tester
    SDP, and it is **a k=2 accident: it fails at k >= 3**.  Routing both
    measurable notions through this function rather than duplicating the
    additive expression means the third-moment project changes one annotated
    line instead of hunting for two copies of the same formula.

    The certifying SDP takes ~9 minutes and therefore breaks this project's
    120s cap; it is inherited as a recorded external certification and is not
    re-run here (`CONVENTIONS.md` section 4).
    """
    return value


# ------------------------------------------------------------- the collector
def notions_at_depth(kernels, n, q, haar=None, period_kernels=None,
                     check=True, sector_collapse_licensed=None,
                     reference=None):
    """ All nine notions from a set of depth-`T` kernels, one per sector.

    Parameters
    ----------
    sector_collapse_licensed : bool
        does **A1** (transposition invariance) hold for the ensemble and depth
        that produced these kernels?  **Required for the four strong notions,
        and it has no default.**  See `_sectors_for`: A1 is what collapses the
        sixteen orientation words onto these two sectors, it is measured false
        at even brickwork depth, and it is true for `perfect_matching`.
        `True` computes the strong notions; `False` OMITS them from the result
        and records why under `strong_notions_withheld`, so a consumer reading
        `out['additive_strong']` gets a `KeyError` rather than a wrong number;
        leaving it unset raises when a strong notion is reached.  The weak
        notions are unaffected either way.
    kernels : {sector: (2^n, 2^n) array}
        `K^T` per sector, ROW convention -- entry `[b, a]` is `K^T(b, a)`, and
        each row is a probability vector.  The transpose carries columns, which
        are not probability vectors, so a TVD taken against them is meaningless;
        the two agree on the diagonal, which is why the distinction never
        mattered for diagonal-ratio notions and matters for every row
        functional here.
    period_kernels : {sector: array}, optional
        the ONE-PERIOD kernel per sector, for the spectral gap.  Required
        because the gap is a property of one period and not of depth `T`: for an
        alternating family a period is two layers, and reading a gap off `K^T`
        would return `lam_2^T`.  Omit only if you do not want the gap notions.
    reference : {'closed_form', 'traced', None}
        which kind of Haar reference `haar` is -- see `REFERENCES` and
        `row_functionals`.  `None` is UNDECLARED, not a default answer: the
        support mask then refuses unless the two possible masks agree on this
        `H`, so an undeclared call is either provably unaffected or stopped.
        A caller supplying `haar=` should state it. A traced reference read
        with the closed-form test manufactured `eps_r = 1.078` upstream; a
        closed form read with the relative test deleted genuine support and
        produced three fake star-family results. This project has been wrong
        in both directions, which is why neither is the default.
    check : bool
        run the assert-oracles.  They are cheap next to the kernel construction
        that produced the argument, and they guard the failure class this
        project has hit three times.

    Returns a dict carrying the nine `NOTIONS` keys plus diagnostics: the
    argmax label and tie count of each max-over-rows notion, and which sector
    won each strong notion.  The provenance is returned alongside the value
    because "which label/sector produced this" is a question upstream could
    only answer by re-running with a print statement.
    """
    if check:
        K_.assert_sectors_complete(q)
    kernels = dict(kernels)
    H = dict(haar) if haar is not None else {
        s: K_.haar_kernel(n, q, s) for s in kernels}

    tvd, pair, diag, rows = {}, {}, {}, {}
    pair_col, pair_ties = {}, {}
    for s, K in kernels.items():
        if check:
            assert_haar_reference(H[s], n, q, s, reference=reference)
            assert_no_leakage_off_support(K, H[s], reference=reference)
        (tvd[s], pair[s], pair_col[s], _,
         pair_ties[s], diag[s]) = _row_functionals_detail(K, H[s], reference)
        rows[s] = K_.valid_rows(n, s)

    lic = sector_collapse_licensed
    out = {}
    out['anticoncentration'] = anticoncentration(kernels['same'], H['same'])
    out['additive_weak'] = additive_error(tvd, rows, strong=False)
    out['relative_weak'] = relative_error(pair, strong=False)
    out['measurable_weak'] = _measurable_from_additive(out['additive_weak'])
    if lic is not False:
        out['additive_strong'] = additive_error(tvd, rows, strong=True,
                                                sector_collapse_licensed=lic)
        out['relative_strong'] = relative_error(pair, strong=True,
                                                sector_collapse_licensed=lic)
        out['measurable_strong'] = _measurable_from_additive(
            out['additive_strong'])
    else:
        out['strong_notions_withheld'] = (
            'A1 (transposition invariance) is declared false for this ensemble '
            'and depth, so the sixteen orientation words do not collapse onto '
            'these two sectors and no max over them is a supremum. Withheld '
            'rather than returned wrong.')

    if period_kernels is not None:
        gaps = {s: subdominant_modulus(P) for s, P in period_kernels.items()}
        out['spectral_gap_weak'] = gaps['same']
        out['gap_by_sector'] = gaps
        if lic is not False:
            # The strong gap is a max over sectors, so it needs A1 too.
            _sectors_for(gaps, True, 'spectral gap', lic)
            out['spectral_gap_strong'] = max(gaps.values())

    all_rows = np.arange(1 << n)
    for s in kernels:
        v, arg, ties = best_row(tvd[s], rows[s])
        out[f'tvd_{s}'] = v
        out[f'arg_additive_{s}'] = arg
        out[f'ties_additive_{s}'] = ties
        # WHERE THE MAX WAS ATTAINED IN THE REFERENCE MEASURE, not only which
        # label attained it.  `pi(argmax)/pi_max` in the winning row's own
        # reference row; for a max over QUERY ROWS the winner's own label is
        # the one to place, and `H[b, b]/max(H[b])` is that placement.  This is
        # the diagnostic that caught the star family's three fake results, and
        # it is reported on every max in this module so that complying with the
        # rule costs a family nothing (auditor notes, "A constant that equals a
        # tolerance is a bug").  It is REPORTED, never asserted on, for the
        # closed-form reference: PATTERN.md 0.3 says the worst label is by
        # construction in the tail of `pi`, so a small value here is expected
        # physics and only a value PINNED TO A TOLERANCE is a symptom.
        out[f'pi_at_arg_additive_{s}'] = float(
            reference_mass_ratio(H[s], [arg], [arg])[0])
        # THROUGH `best_row`, AND OVER EVERY ROW.  Both halves matter.  The
        # module's own rule is that an argmax is never reported without a tie
        # count (see `best_row`: upstream read all-zeros in one module and
        # all-ones in another from the same numbers), and this was the one
        # argmax in the file exempt from it -- audit F20.  The relative
        # functional is where a tie is MOST expected: F12 found the pair
        # maximum attained by a diagonal/off-diagonal tie rather than by
        # diagonal dominance.  `all_rows` rather than `rows[s]` because
        # `relative_error` maxes over every row (see its docstring), so a
        # diagnostic on a different index set would name a label the reported
        # value did not come from.
        v, arg, ties = best_row(pair[s], all_rows)
        out[f'relative_{s}'] = v
        out[f'arg_relative_{s}'] = arg
        out[f'ties_relative_{s}'] = ties
        # The pair max is over PAIRS, so the label that attains it is the
        # column, not the query row -- report both, and place the column in the
        # query row's reference measure.  Reading only `arg_relative` and
        # calling it "the worst label" is the reading the star family's bug
        # survived behind.
        col = int(pair_col[s][arg])
        out[f'arg_relative_col_{s}'] = col
        # ITS OWN TIE COUNT, because it is its own argmax.  `ties_relative_*`
        # counts tied ROWS; this counts tied COLUMNS within the winning row,
        # and F12's instance -- the pair maximum attained by a
        # diagonal/off-diagonal tie rather than by diagonal dominance -- is a
        # tie in THIS index, invisible to the other count.
        out[f'ties_relative_col_{s}'] = int(pair_ties[s][arg])
        out[f'pi_at_arg_relative_{s}'] = float(
            reference_mass_ratio(H[s], [arg], [col])[0])
    if set(kernels) == set(K_.SECTORS) and lic is not False:
        out['strong_sector_additive'] = _winning_sector(
            out['tvd_mixed'], out['tvd_same'])
        out['strong_sector_relative'] = _winning_sector(
            out['relative_mixed'], out['relative_same'])
    out['floor'] = row_functional_floor(n)
    return out
