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

PROVENANCE.  Adapted from `tools/eight_notions.py` of `graph_t2_simplified`
(read-only).  Adapted, not copied: the architecture menu, the layer-kernel
construction and the depth loop are all removed to other modules; the support
mask is a tolerance; `assert_haar_reference` and the structural-zero check are
new; and the identifiers follow `CONVENTIONS.md` section 5 rather than
upstream's `1_`..`8_` numbering, which encoded the count we do not inherit.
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
def assert_haar_reference(H, n, sector, tol=1e-12):
    """ Check that `H` really is the Haar reference kernel for this sector.

    An assert-oracle, not a test: `CONVENTIONS.md` section 6 puts these in the
    physics module because they are what licenses the readouts being what they
    claim.  Three separate incidents on record trace to a wrong Haar reference,
    and every one of them returned a plausible number, so this is cheap
    insurance against the most expensive recurring bug in the material we
    inherited.

    Checks: shape; every row a probability vector; and, in the mixed sector,
    that the all-ones row is `delta` at itself rather than the stationary
    measure.  That last one is the specific error upstream shipped -- the
    identity Pauli is fixed by every unitary channel, so its reference row is a
    point mass, and returning the stationary measure there is wrong by exactly
    1.0.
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
    if sector == 'mixed':
        row = H[N - 1]
        if not (abs(row[N - 1] - 1.0) <= tol and row.sum() - row[N - 1] <= tol):
            raise AssertionError(
                'the mixed sector\'s all-ones row is the identity Pauli, which '
                'every unitary channel fixes: its Haar row is delta_b, not the '
                'stationary measure. Returning the stationary measure there is '
                'wrong by exactly 1.0 and is a bug upstream shipped.')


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
def subdominant_modulus(K, tol=STATIONARY_TOL):
    """ The largest `|eigenvalue|` strictly below 1: the one-period decay rate.

    DROPS EVERY near-unit eigenvalue, not exactly one.  Both sectors carry more
    than one stationary mode -- the same-sign sector's two parity blocks are
    separately invariant, and the mixed sector has the stationary measure plus
    the absorbing identity-Pauli row -- so "sort and take the second" silently
    returns 1 for one of them.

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
    ev = np.abs(np.linalg.eigvals(np.asarray(K, float)))
    below = ev[ev < 1 - tol]
    if below.size == 0:
        raise ValueError('every eigenvalue is within tol of modulus 1; there '
                         'is no decay mode to report')
    return float(below.max())


# -------------------------------------------------------------- the notions
def _sectors_for(by_sector, strong, what):
    """ Which sectors a weak/strong notion ranges over, with the missing-sector
    case made loud.

    A strong notion is a supremum over sectors, so a sector that is absent from
    the argument does not weaken the answer -- it silently drops out of it, and
    the number still looks like an error curve.  This is the same shape as the
    `(0,2)` sector that `kernels.assert_sectors_complete` exists to rule out.
    """
    if not strong:
        return ('same',)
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


def additive_error(tvd_by_sector, rows_by_sector, strong):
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
    sectors = _sectors_for(tvd_by_sector, strong, 'additive')
    return 2.0*max(float(np.asarray(tvd_by_sector[s])[rows_by_sector[s]].max())
                   for s in sectors)


def relative_error(pair_by_sector, strong):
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
    sectors = _sectors_for(pair_by_sector, strong, 'relative')
    return max(float(np.asarray(pair_by_sector[s]).max()) for s in sectors)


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
                     check=True):
    """ All nine notions from a set of depth-`T` kernels, one per sector.

    Parameters
    ----------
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
            assert_haar_reference(H[s], n, s)
            assert_no_leakage_off_support(K, H[s])
        tvd[s], pair[s], diag[s] = row_functionals(K, H[s])
        rows[s] = K_.valid_rows(n, s)

    out = {}
    out['anticoncentration'] = anticoncentration(kernels['same'], H['same'])
    out['additive_weak'] = additive_error(tvd, rows, strong=False)
    out['additive_strong'] = additive_error(tvd, rows, strong=True)
    out['relative_weak'] = relative_error(pair, strong=False)
    out['relative_strong'] = relative_error(pair, strong=True)
    out['measurable_weak'] = _measurable_from_additive(out['additive_weak'])
    out['measurable_strong'] = _measurable_from_additive(out['additive_strong'])

    if period_kernels is not None:
        gaps = {s: subdominant_modulus(P) for s, P in period_kernels.items()}
        out['spectral_gap_weak'] = gaps['same']
        out['spectral_gap_strong'] = max(gaps.values())
        out['gap_by_sector'] = gaps

    for s in kernels:
        v, arg, ties = best_row(tvd[s], rows[s])
        out[f'tvd_{s}'] = v
        out[f'arg_additive_{s}'] = arg
        out[f'ties_additive_{s}'] = ties
        out[f'relative_{s}'] = float(np.max(pair[s]))
        out[f'arg_relative_{s}'] = int(np.argmax(pair[s]))
    if set(kernels) == set(K_.SECTORS):
        out['strong_sector_additive'] = (
            'mixed' if out['tvd_mixed'] > out['tvd_same'] else 'same')
        out['strong_sector_relative'] = (
            'mixed' if out['relative_mixed'] > out['relative_same'] else 'same')
    out['floor'] = row_functional_floor(n)
    return out
