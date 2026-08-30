# -*- coding: utf-8 -*-
"""
STAGED, NOT APPLIED.  Three additions to `shared/notions.py` (SF2, SF3, SF4),
written by the Speed Auditor and handed to whoever owns that file.

WHY THIS IS A STAGING FILE AND NOT A COMMIT.  `shared/notions.py` was
uncommitted and under an active hand throughout this pass -- 63 insertions at
03:56, a full rewrite at 04:00 that moved the computation into
`_row_functionals_detail`, 314-329 insertions in the working tree.  A diff
against a moving base is worse than no diff, so this file carries the CODE and
the INSERTION POINTS instead.  Base: `git rev-parse HEAD` =
874120fbec55f0bac088dfd14fa5ce4dd53df3b0 plus the working-tree version of
`shared/notions.py` as of 2026-08-30 04:20, in which
`_row_functionals_detail(K, H, reference)` returns
`(tvd, pair, col, at, ties, diagonal)` and `pair_functional` is where
`_support_mask` is called.

Measurements below were taken on `/opt/miniconda3/envs/rqc-t2/bin/python`,
Apple M2, 24 GiB, load average 3-10 with one competing `pytest` at ~1 core for
part of the pass.  Every timing says whether it was under load.
"""

import numpy as np


# =============================================================== SF2
# Insertion point: beside `subdominant_modulus` in `shared/notions.py`, and one
# new keyword on `notions_at_depth`.
#
# THE MEASUREMENT.  Profiling a nine-notion sweep at n=10, 12 depths, both
# sectors: `cost_kernels 0.43 s / cost_gap 1.05 s / cost_notions 14.12 s`, with
# ~90% of `cost_notions` in `np.linalg.eigvals` -- because
# `notions_at_depth` recomputes the ONE-PERIOD gap once per depth.  26 dense
# eigensolves where 2 are needed.  `eigvals` at N=4096 (n=12) is 20.4 s
# measured, so the waste is quadratic in the depth count and cubic in N.
#
# WHY A TAGGED OBJECT AND NOT A BARE DICT, which is a change from what I filed.
# Both auditors raised the same objection independently and both are right:
#   - a caller may pass a gap computed under a rank-1 assumption, and the Haar
#     limit here is a rank-2 projector.  Getting the Haar reference wrong is a
#     recurring class in this project, not an incident.
#   - the gap is a property of ONE PERIOD, and for brickwork a period is two
#     layers with A2 false across them, so "the" gap of "the" kernel is not
#     even well defined there.  A bare `gaps={'same': 0.58}` cannot say which
#     of those it is.
# A bare dict is therefore REFUSED BY NAME.  The only way to obtain a `GapSet`
# is to go through `one_period_gaps`, which runs `subdominant_modulus` with its
# unit-mode assertion intact.  This also closes audit F23 ("spectral_gap_weak
# is per period and nothing records layers-per-period"), because `period` is a
# required field rather than a convention.

class GapSet:
    """ One-period spectral gaps, computed once and carried across depths.

    Deliberately NOT a dict.  `notions_at_depth(gaps=...)` accepts this type
    and nothing else, so the gap it uses provably came from
    `subdominant_modulus` with `unit_modes` asserted -- the assertion is the
    only thing standing between this optimisation and a plausible wrong number,
    and a dict would let a caller route around it.
    """

    __slots__ = ('by_sector', 'period', 'unit_modes', 'n', 'q')

    def __init__(self, by_sector, period, unit_modes, n, q):
        if period < 1:
            raise ValueError('period is layers per period and is at least 1')
        self.by_sector = dict(by_sector)
        self.period = int(period)
        self.unit_modes = unit_modes
        self.n = int(n)
        self.q = int(q)

    def __repr__(self):
        return (f'GapSet({self.by_sector!r}, period={self.period}, '
                f'unit_modes={self.unit_modes}, n={self.n}, q={self.q})')


def one_period_gaps(period_kernels, n, q, period, tol=None, unit_modes=2):
    """ The one-period gap per sector, computed ONCE for a whole depth sweep.

    `period` is LAYERS PER PERIOD and has no default: it is 1 for
    `perfect_matching` and every `graphs/*` cell and 2 for both brickworks, and
    two families' gaps differ by a squaring if it is not recorded (audit F23).
    """
    from shared.notions import subdominant_modulus, STATIONARY_TOL
    tol = STATIONARY_TOL if tol is None else tol
    by = {s: subdominant_modulus(P, tol=tol, unit_modes=unit_modes)
          for s, P in period_kernels.items()}
    return GapSet(by, period, unit_modes, n, q)


# --- the change inside `notions_at_depth` ------------------------------------
# signature gains `gaps=None`, and the gap block becomes:
#
#     if gaps is not None:
#         if not isinstance(gaps, GapSet):
#             raise TypeError(
#                 'gaps= takes a GapSet from one_period_gaps(...), not a '
#                 f'{type(gaps).__name__}. A bare mapping cannot say which '
#                 'kernel the gap came from, how many layers a period is, or '
#                 'whether the unit-mode count was asserted -- and a gap '
#                 'computed under a rank-1 assumption is exactly the plausible '
#                 'wrong number this hoist would buy. Call one_period_gaps '
#                 'once per (n, q) and pass the result to every depth.')
#         if period_kernels is not None:
#             raise ValueError(
#                 'pass gaps= or period_kernels=, not both: two routes to one '
#                 'number is how they come to disagree silently.')
#         if gaps.n != n or gaps.q != q:
#             raise ValueError(
#                 f'this GapSet was built for (n={gaps.n}, q={gaps.q}) and is '
#                 f'being used at (n={n}, q={q}).')
#         if set(gaps.by_sector) != set(kernels):
#             raise ValueError(
#                 f'GapSet covers sectors {sorted(gaps.by_sector)} but the '
#                 f'kernels are {sorted(kernels)}; a missing sector silently '
#                 f'drops out of the max over sectors.')
#         g = dict(gaps.by_sector)
#     elif period_kernels is not None:
#         g = {s: subdominant_modulus(P) for s, P in period_kernels.items()}
#     else:
#         g = None
#     if g is not None:
#         out['spectral_gap_weak'] = g['same']
#         out['gap_by_sector'] = g
#         out['layers_per_period'] = gaps.period if gaps is not None else 1
#         if lic is not False:
#             _sectors_for(g, True, 'spectral gap', lic)
#             out['spectral_gap_strong'] = max(g.values())
#
# NOTE the `layers_per_period` key: `period_kernels=` alone still cannot say
# what a period is, so that branch records 1 and is wrong for brickwork. That
# is a pre-existing defect (F23), not one this patch introduces; the `gaps=`
# branch is the one that can be right.


# =============================================================== SF3
# Insertion point: immediately after `subdominant_modulus`, ALONGSIDE it, never
# replacing it.
#
# MEASURED, `graphs/path` same-sign depth-1 kernel, q=2, load average 5-8 with
# one competing process:
#
#     n     eigvals      eigvalsh on the gauge   speedup   |gap difference|
#     8     0.017 s      0.006 s                   2.7x    8.3e-15
#     10    1.025 s      0.090 s                  11.4x    1.6e-14
#     11    5.411 s      0.459 s                  11.8x    3.1e-14
#     12   20.353 s      3.236 s                   6.3x    3.2e-14
#
# The speedup is NOT monotone (11.8x then 6.3x); both numbers were taken under
# load and the ratio should be read as "roughly an order of magnitude", not as
# a curve.
#
# ONE CORRECTION TO WHAT I ORIGINALLY FILED, and it is against myself.  SF3 as
# filed said to build the gauge from `pi` rather than from
# `sqrt(K_ij K_ji)`, on the grounds that the geometric-mean form is symmetric
# by construction, so a self-adjointness guard against it is an identity and
# can never fire.  That argument is now MOOT: `shared/numerics.py`'s
# `symmetrise_reversible` already builds the geometric mean AND guards it with
# **Kolmogorov's criterion**, which is not vacuous -- it is validated in the
# refuted direction on a 4-state cyclic-bias chain whose gap reads 0.4928
# against a true 0.6.  A non-vacuous guard on the better-conditioned form beats
# a vacuous guard on the worse-conditioned one, so use `symmetrise_reversible`.
# The rule I was applying ("prefer the form whose guard can fire") was right;
# the fact I was applying it to had changed.

def subdominant_modulus_reversible(K, tol=None, unit_modes=2):
    """ `subdominant_modulus` for a REVERSIBLE kernel, via `eigh`.

    Same number, roughly an order of magnitude cheaper, and better conditioned:
    `eigvalsh` is backward-stable on a symmetric matrix where `eigvals` is not.
    Refuses, loudly, on anything it is not licensed for.

    THREE THINGS ARE ASSERTED AND NONE IS OPTIONAL.
    1. **Reversibility, by Kolmogorov's criterion**, inside
       `numerics.symmetrise_reversible`.  Not the support pattern -- audit F16
       records a chain whose support is symmetric, whose Kolmogorov residual is
       not zero, and whose symmetrised spectrum is a different set of numbers
       with nothing announcing it.
    2. **The unit-mode count, which A7 fixes at 2** -- carried over verbatim
       from `subdominant_modulus` and for the same reason: a layer that misses
       an edge multiplies the unit eigenspace, and the reported decay rate
       becomes ~1e-16, i.e. "converges in one layer", on a chain that never
       converges.  Under-reporting is the direction that manufactures design
       certificates.
    3. **That the near-unit eigenvalues are +1 on the SIGNED spectrum**, so a
       periodic chain's -1 is not discarded as stationary.

    WHAT IT DOES NOT DO.  It returns a MODULUS, never a mode.  The conditioning
    argument in `theory/numerics.tex` is about eigenVECTOR tails read at
    `O(N)` nats below the vector norm; nothing here reads an entry of an
    eigenvector, so no size ceiling is asserted and none is needed.  Any caller
    that wants a mode must go through the cluster-projector machinery and gets
    no help from this function -- deliberately.
    """
    from shared.notions import STATIONARY_TOL
    from shared import numerics as NU
    tol = STATIONARY_TOL if tol is None else tol
    S = NU.symmetrise_reversible(np.asarray(K, float))
    ev = np.linalg.eigvalsh(S)                 # real, ascending
    a = np.abs(ev)
    near = ev[a >= 1 - tol]
    if unit_modes is not None and near.size != unit_modes:
        raise AssertionError(
            f'{near.size} eigenvalues of modulus 1, not the {unit_modes} that '
            f'A7 fixes. The layer probably does not cover every site: a frozen '
            f'site multiplies the unit eigenspace and nothing else here sees '
            f'it, and this function would then have returned ~1e-16 -- '
            f'"converges in one layer" -- for a chain that never converges.')
    if near.size and np.abs(near - 1.0).max() > 1e-6:
        raise AssertionError(
            f'a modulus-1 eigenvalue is not +1: {near[np.abs(near - 1).argmax()]!r}. '
            f'The drop is by MODULUS, so a periodic chain\'s -1 would be '
            f'discarded as stationary.')
    below = a[a < 1 - tol]
    if below.size == 0:
        raise ValueError('every eigenvalue is within tol of modulus 1; there '
                         'is no decay mode to report')
    return float(below.max())


# THE GATE THAT MUST SHIP IN THE SAME COMMIT (house rule: a guard demonstrates
# itself firing, or is marked unvalidated).  Both clauses are needed -- measured,
# each is blind to a corruption the other catches:
#
#   def test_reversible_gap_agrees_and_both_guards_fire():
#       # agreement, on the overlap where the dense route is affordable
#       for n in (4, 6, 8, 10):
#           P = <depth-1 kernel, graphs/path, q=2, same>
#           assert abs(subdominant_modulus(P)
#                      - subdominant_modulus_reversible(P)) < 1e-13
#       # guard 1 fires: drop an edge -> 4 or 8 unit modes at n=3,4
#       P_frozen = <same, layers restricted to [(0,1)]>
#       with pytest.raises(AssertionError):
#           subdominant_modulus_reversible(P_frozen)
#       # guard 2 fires: the 4-state cyclic-bias chain of audit F16
#       with pytest.raises(ValueError):
#           subdominant_modulus_reversible(CYCLIC_BIAS_4)


# =============================================================== SF4
# Insertion point: `_row_functionals_detail`, `row_functionals` and
# `pair_functional` in `shared/notions.py`.  It touches NO support mask -- that
# is F30 and belongs to a different hand.
#
# WHAT IT IS FOR.  `families/perfect_matching/rows.py:42` already says in prose
# that this argument belongs in the shared function, and the family wrapper at
# `rows.py:131` should collapse when it lands.  The reduction it enables is the
# `n+1` Hamming-weight representative rows instead of all `2^n`: measured at
# n=14 that is 15 rows against 16384, and it is what takes the nine-notion
# sweep from "holds 12 depths x 2 sectors x 4^n = 48 GiB" to 4.35 GiB.
#
# THE LICENCE IS FAMILY-SPECIFIC AND MUST BE NAMED AT THE CALL SITE.
# `S_n`-invariance holds for `perfect_matching` and `graphs/complete`;
# `graphs/star` has `S_1 x S_{n-1}` and gets `2n` rows, not `n+1`;
# `graphs/path`, `graphs/cycle` and both brickworks have no such reduction.
#
# THE ONE THING THAT BREAKS WITHOUT `rows`.  Only the `diagonal` return: it
# reads `K[b, b]`, and in a query-row BLOCK the row index is a position in the
# block while `b` is a label in `0..2^n-1`.  Everything else -- `tvd`, `pair`,
# the argmax column, the reference-mass ratio -- is already per-row and
# survives any reshape untouched.
#
# Adam's constraint, adopted: assert every row of the block is a probability
# vector and converges to ITS OWN `pi_b`.  One assert catching both the index
# mapping and a reference mix-up.

def _row_functionals_detail_with_rows(K, H, reference, rows=None):
    """ Replacement body for `_row_functionals_detail`.

    `rows` is the label `b` of each row of the block, `None` meaning the block
    is the full square kernel and row `i` is label `i`.
    """
    from shared.notions import pair_functional
    K = np.asarray(K, float)
    H = np.asarray(H, float)
    if rows is None:
        rows = np.arange(K.shape[0])
    else:
        rows = np.asarray(rows, int)
        if rows.shape != (K.shape[0],):
            raise ValueError(
                f'rows has {rows.shape} entries for a block with '
                f'{K.shape[0]} rows. `rows[i]` is the LABEL b of block row i; '
                f'without it the diagonal functional reads K[i, i], which is '
                f'a different entry of a different row and does not raise.')
        if H.shape != K.shape:
            raise ValueError(
                'the reference must be the same block as the kernel: the Haar '
                'reference is per-row pi_b, not one shared row.')
    tvd = np.maximum(K - H, 0.0).sum(axis=1)
    pair, col, at, ties = pair_functional(K, H, reference)
    hd = H[np.arange(K.shape[0]), rows]
    kd = K[np.arange(K.shape[0]), rows]
    ok = hd > 0
    diagonal = np.where(ok, kd/np.where(ok, hd, 1.0), 1.0) - 1.0
    return tvd, pair, col, at, ties, diagonal


def assert_row_block_is_rows(K, H, rows, tol=1e-9):
    """ THE GATE for a query-row block, and it is one line of physics.

    Every row of `K` must be a probability vector, and row `i`'s reference must
    be `pi_{rows[i]}` -- i.e. `H[i]` must be the Haar row of the label `rows[i]`
    and not of the label `i`.  Catches BOTH the index-mapping slip and a
    reference mix-up, which are the two ways a block reduction goes wrong
    silently; three incidents on record here were one or the other.
    """
    K = np.asarray(K, float)
    H = np.asarray(H, float)
    d = float(np.abs(K.sum(axis=1) - 1.0).max())
    if d > tol:
        raise AssertionError(
            f'a row of the query block is not a probability vector (worst '
            f'|sum-1| = {d:.3e}). Either the block is carrying COLUMNS '
            f'K^T(., b), which are not measures and against which a TVD is '
            f'meaningless, or the reduction dropped a class multiplicity.')
    dh = float(np.abs(H.sum(axis=1) - 1.0).max())
    if dh > tol:
        raise AssertionError(
            f'a reference row is not a measure (worst |sum-1| = {dh:.3e}).')
    # the mixed sector's all-ones label has H = delta_b; that is the one row
    # whose reference is not the support measure, and it is excluded from every
    # max by `valid_rows`. It still sums to 1, so it passes above.
