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
below is a tolerance rather than `> 0` for the same reason.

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
mask is a tolerance; `assert_haar_structure`, `assert_haar_reference` and the
structural-zero check are new; and the identifiers follow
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

#: Support mask for the pair-ratio functional: an entry of the reference counts
#: as support if it exceeds this fraction of its row's largest entry.
#:
#: NOT `H > 0`.  A bare positivity mask admits numerical zeros, and upstream
#: recorded exactly that: PCG at n=2 is exactly Haar, so its relative error is
#: exactly 0, and `> 0` returned 1.078.  The tolerance is safe here because the
#: legitimate dynamic range of a reference row on the dense 2^n route is modest
#: -- (q^2-1)^n, about 5e5 at n=12, q=2 -- so 1e-12 sits far below every real
#: entry and far above every numerical zero.  **That reasoning does not survive
#: to large n**: the mixed stationary measure spans e^{-177} at n=128, where
#: this mask would discard genuine support.  It is sound only for the dense
#: route, which is capped near n=12 anyway; the large-n routes are log-domain
#: and never form `H` densely.
SUPPORT_TOL = 1e-12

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


def assert_haar_reference(H, n, q, sector, tol=1e-12):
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
    d = float(np.abs(np.asarray(H, float) - want).max())
    if d > tol:
        b, a = np.unravel_index(int(np.abs(H - want).argmax()), want.shape)
        raise AssertionError(
            f'this is not the Haar reference for (n={n}, q={q}, {sector}): it '
            f'differs from the canonical one by {d:.3e}, worst at row {b} '
            f'column {a} ({H[b, a]!r} against {want[b, a]!r}). It has the '
            f'right STRUCTURE, so every readout below would have returned a '
            f'plausible non-decaying curve.')


def assert_no_leakage_off_support(K, H, tol=1e-12):
    """ Where the reference is structurally zero, the kernel must be too.

    The pair-ratio functional is masked to the reference's support, so an entry
    with `H = 0` and `K > 0` -- an infinite relative error -- would be silently
    read as zero.  In the same-sign sector the parity blocks are invariant, so
    this cannot happen and the masking is harmless *by structure*.  Asserting it
    is how "harmless by structure" stays true after someone changes the layer
    rule: for a family whose layers do mix the blocks, the masking would hide
    the largest error in the problem.
    """
    off = H <= SUPPORT_TOL*np.max(H, axis=1, keepdims=True)
    bad = float(np.max(np.where(off, K, 0.0))) if off.any() else 0.0
    if bad > tol:
        raise AssertionError(
            f'the kernel puts mass {bad:.3e} where the Haar reference has no '
            f'support. That is an INFINITE relative error, and the pair-ratio '
            f'mask would report it as zero. Either the reference is wrong or '
            f'this family\'s layers mix the invariant blocks.')


# ------------------------------------------------------------ row functionals
def row_functionals(K, H):
    """ `(tvd, pair, diagonal)`, one entry per query row `b`.

    tvd
        `sum_a (K - H)^+`.  Written as a sum of NON-NEGATIVE terms, never as
        `0.5*sum|K - H|`: the two agree in exact arithmetic, and the positive-
        part form cannot cancel.  Note this is the TVD itself; the additive
        error is `2 * max_b tvd`, and the factor 2 is applied once, in
        `additive_error`, rather than being folded in here where it would be
        invisible.
    pair
        `max_a |K/H - 1|` over the reference's support -- the relative
        (multiplicative) error's row functional.  See `SUPPORT_TOL`.
    diagonal
        `K[b,b]/H[b,b] - 1`, the collision/anticoncentration functional.  Equal
        to `pair` only where the diagonal collapse holds, which is a *same-sign*
        theorem: in the mixed sector a test ensemble beats the diagonal by ~5x
        at odd depth.  Both are returned so the collapse can be TESTED rather
        than assumed.
    """
    K = np.asarray(K, float)
    H = np.asarray(H, float)
    tvd = np.maximum(K - H, 0.0).sum(axis=1)

    support = H > SUPPORT_TOL*np.max(H, axis=1, keepdims=True)
    ratio = np.where(support, K/np.where(support, H, 1.0), 1.0)
    pair = np.abs(ratio - 1.0).max(axis=1)

    d = np.arange(K.shape[0])
    hd = H[d, d]
    ok = hd > 0
    diagonal = np.where(ok, K[d, d]/np.where(ok, hd, 1.0), 1.0) - 1.0
    return tvd, pair, diagonal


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

    There is NO diagonal collapse in the mixed sector: `relative_strong` cannot
    be read off diagonal entries.  See `row_functionals`.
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
                     check=True, sector_collapse_licensed=None):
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
    for s, K in kernels.items():
        if check:
            assert_haar_reference(H[s], n, q, s)
            assert_no_leakage_off_support(K, H[s])
        tvd[s], pair[s], diag[s] = row_functionals(K, H[s])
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
    if set(kernels) == set(K_.SECTORS) and lic is not False:
        out['strong_sector_additive'] = _winning_sector(
            out['tvd_mixed'], out['tvd_same'])
        out['strong_sector_relative'] = _winning_sector(
            out['relative_mixed'], out['relative_same'])
    out['floor'] = row_functional_floor(n)
    return out
