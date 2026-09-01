#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The nine notions from `n+1` query rows instead of `2^n` -- the change that puts
the whole sweep at `n = 14` inside the cap and inside memory.

WHY IT IS A MEMORY FIX, NOT A SPEED FIX.  With the enumeration gone
(`recursion.py`) the sweep's wall is `8 * 4^n` bytes: one dense sector-layer is
2.00 GiB at `n = 14` and 32.0 GiB at `n = 16`, and `all_notions.stage_sweep` as
originally written holds `12 depths x 2 sectors x 4^n` = **48 GiB** at `n = 14`.
The step is 16x per size, so no memory fraction moves it -- any fraction that
admits `n = 14` refuses `n = 16`.  Speed-audit findings SF4 and SF5.  This
module keeps ONE layer per sector resident and propagates an `(n+1) x 2^n`
block of query rows, which is 15 * 128 KB and free.

THE LICENCE, AND IT IS FAMILY-SPECIFIC.  Carrying `n+1` rows instead of `2^n`
is licensed by the `S_n`-invariance of the UNIFORM perfect-matching mixture:
the set of perfect matchings of `K_n` is permuted by `S_n` and weighted
uniformly, so `K(sigma b, sigma a) = K(b, a)`, and the Haar references
(`shared.kernels.stationary`, `haar_row`) depend on a label only through its
Hamming weight and parity.  Both row functionals are therefore constant on
Hamming-weight classes, and the max over `2^n` rows equals the max over `n+1`
representatives.  That is CHECKED, not assumed -- `assert_row_functionals_
constant_on_weight` -- because `PATTERN.md` 1.3's standing guard for a
symmetry-reduced route is a class-multiplicity error, and the multiplicities do
not cancel in a tie count (see below).

**`graphs/complete` has this licence; `graphs/path`, `graphs/cycle` and both
brickworks do NOT** (SF6).  A path's symmetry group is reflection, order 2, so
the reduction is `2^n / 2` rows -- i.e. nothing.  Do not port the row idea on
the grounds that the kernel trick ported.

WHERE THE MULTIPLICITIES COME BACK, and it is the one number that is not free.
`PATTERN.md` section 0.6 item 3: a symmetry-reduced route is wrong by the class
multiplicities, *plausibly*.  Here every VALUE is a max, and a max over
representatives equals the max over labels with no multiplicity in it.  But the
TIE COUNT is a count, and `n+1` representatives tied is not `n+1` labels tied:
the true count is `sum over tied weights of C(n, w)`.  Reported that way below.
Getting it wrong would say "2 labels are optimal" where 6 are -- which is
exactly the recorded `n = 4` relative-error anomaly.

**THE `rows=` ARGUMENT BELONGS IN `shared.notions.row_functionals`** (SF4's
suggested fix).  That function assumes a square `K`: it reads `K[d, d]` with
`d = arange(K.shape[0])`, which on an `(R, 2^n)` block is the wrong entry.
`tvd` and `pair` are already correct on a block; only the diagonal is not.
`row_functionals` here is a thin wrapper that calls the shared one and
repairs the third return value, so there is one implementation of the two
functionals that matter and this file adds no arithmetic.  Promoting the
`rows=` argument turns the wrapper into a call.
"""

import numpy as np

from shared import kernels as K_
from shared import notions as NO
# Private, and imported deliberately rather than re-expressed.  Each of these
# is the SINGLE place a rule lives -- the k=2 measurable/additive identity, the
# A1 sector-collapse licence, the tie-aware sector comparison -- and this file
# exists to reach the same rules from a different row set, not to restate them.
from shared.notions import (_measurable_from_additive, _sectors_for,
                            _winning_sector)


def representative_rows(n):
    """ One label per Hamming weight, ascending: `(1 << w) - 1` for `w = 0..n`.

    Ascending weight is load-bearing, not cosmetic: the LAST representative is
    the all-ones label, which is the mixed sector's absorbing identity Pauli
    and the one row `shared.kernels.valid_rows` excludes from a max over query
    rows.  `valid_block_rows` below relies on that position.
    """
    return np.array([(1 << w) - 1 for w in range(n + 1)], dtype=np.int64)


def valid_block_rows(n, sector):
    """ `shared.kernels.valid_rows`, translated to positions in the block.

    The mixed sector's all-ones label carries no information -- every unitary
    channel fixes it -- and contributes exactly 0 to every error functional, so
    it is dropped from a max over query rows and KEPT in the pair-ratio max
    (which ranges over every row; it contributes a genuine generalized
    eigenvalue 1 to the Choi spectrum this quantity is identified with).  Same
    split as the full-space route; stated here because the index sets differ.
    """
    R = n + 1
    return np.arange(R - 1) if sector == 'mixed' else np.arange(R)


def haar_block(n, q, sector, rows):
    """ The Haar reference for just those rows, `(R, 2^n)`.

    NEVER `shared.kernels.haar_kernel(n, q, sector)[rows]`, which materialises
    `4^n` bytes -- 2.00 GiB at `n = 14` -- to keep `n+1` rows of it.  Built row
    by row from `haar_row`, which is the same closed form the full kernel is
    stacked out of, so nothing new is being trusted.
    """
    return np.stack([K_.haar_row(n, q, sector, int(b)) for b in rows])


def assert_reference_is_the_layers_fixed_point(H, layer, tol=1e-12):
    """ `h K = h` for every reference row `h` supplied.

    THE CHECK THE ROW ROUTE CANNOT DO ANY OTHER WAY, and it is a better one.
    `shared.notions.assert_haar_reference` compares against
    `kernels.haar_kernel`, which at `n = 14` is the 2 GiB array this module
    exists to avoid -- and, when the caller did not supply `haar=`, that
    comparison is vacuous by construction (its own docstring says so).  This
    checks the reference against THE FAMILY'S OWN LAYER instead: a Haar
    reference that is not stationary under the layer is not the Haar
    reference, whatever formula produced it.

    Audit F24 records that no gate in `shared/` does this.  It is the cheapest
    live form of the correctness audit's Class-3 standing check ("every
    distance-to-Haar must go to zero as `T -> infinity`"), costs one
    `(R, 2^n) x (2^n, 2^n)` matmul, and it fires on a stationary-measure
    stand-in, on the mixed all-ones row returning the support measure, and on
    a measure taken from the wrong parity class.
    """
    d = float(np.abs(np.asarray(H, float) @ np.asarray(layer, float)
                     - np.asarray(H, float)).max())
    if d > tol:
        raise AssertionError(
            f'the Haar reference is not stationary under this family\'s own '
            f'layer: max|hK - h| = {d:.3e}. Whatever it is, it is not the '
            f'Haar limit, and every readout below would still have returned a '
            f'plausible curve -- a wrong reference is finite, positive and '
            f'non-decaying, not obviously broken.')
    return d


def row_functionals(Kblock, Hblock, rows):
    """ `(tvd, pair, diagonal)` for an `(R, 2^n)` block of query rows.

    `tvd` and `pair` come straight from `shared.notions.row_functionals`, which
    is already correct on a non-square block -- both are row-wise reductions
    over the full label axis.  Only `diagonal` needs `rows`: the shared version
    reads `K[i, i]`, and the entry wanted is `K[i, rows[i]]`.  This is SF4's
    `rows=` argument, implemented outside `shared/` until it can be promoted
    into it.

    **`reference='closed_form'` IS DECLARED, NOT LEFT TO THE DEFAULT** (audit
    F30).  Every reference this family hands in comes from `haar_block` above,
    i.e. from `shared.kernels.haar_row` -- a closed form whose zeros are exact
    -- so the support test is `H > 0` and no tolerance is involved.  Leaving it
    undeclared was correct here only because the two masks happen to agree at
    `q = 2, n <= 14`; at `q = 3` mixed they part company at `n = 16`, and this
    family's fitted box names `q = 3`.  `support_audit.py` measures the range.
    A declaration that is right by declaration and one that is right by
    coincidence are different states, and only the first survives a new `q`.
    """
    # SF4 has been promoted: `shared` now takes `rows=` and reads
    # `K[i, rows[i]]`, so this wrapper is a call.  The hand-rolled diagonal it
    # used to carry agreed with the promoted one to 0.0 exactly -- checked over
    # both sectors, n = 6, 8, 10, T = 1, 4, 8 -- before it was removed.
    return NO.row_functionals(Kblock, Hblock, reference='closed_form',
                              rows=rows)


def best_row_with_multiplicity(values, block_rows, rows, n,
                               tie_tol=NO.TIE_TOL):
    """ `(value, argmax LABEL, tie count over all 2^n labels)`.

    `shared.notions.best_row` with the class multiplicities put back.  It
    returns the number of TIED ENTRIES it was given; here an entry is a
    Hamming-weight class of size `C(n, w)`, so the count it returns is a count
    of classes and reporting it as a count of labels is the Class-1 error in
    its smallest form.  The value and the argmax label need no correction --
    a max over class representatives is the max over labels.
    """
    v = np.asarray(values, float)[block_rows]
    labels = np.asarray(rows)[block_rows]
    i = int(np.argmax(v))
    top = float(v[i])
    tied = v >= top - tie_tol*max(abs(top), 1.0)
    weights = [int(bin(int(b)).count('1')) for b in labels[tied]]
    from math import comb
    return top, int(labels[i]), int(sum(comb(n, w) for w in weights))


def assert_row_functionals_constant_on_weight(n, q, sector, layer, depths,
                                              tol=1e-10):
    """ The `S_n` licence, measured rather than assumed.

    For every depth in `depths`, every Hamming-weight class, and both row
    functionals: the spread within the class must be zero.  This is the check
    `PATTERN.md` 1.3 calls the standing guard of a symmetry reduction, and it
    is affordable only at small `n` -- it builds the full `2^n x 2^n` depth
    kernel, which is the object the reduction exists to avoid.  Run it on the
    overlap and quote the range; do not run it at `n = 14` and do not assume
    it there without saying so.

    Returns the worst spread seen, so the range can be recorded with the claim.
    """
    N = 1 << n
    w = np.bitwise_count(np.arange(N, dtype=np.int64))
    H = K_.haar_kernel(n, q, sector)
    K = np.eye(N)
    worst = 0.0
    for t in range(1, max(depths) + 1):
        K = K @ np.asarray(layer, float)
        if t not in depths:
            continue
        tvd, pair, _ = NO.row_functionals(K, H, reference='closed_form')
        for f in (tvd, pair):
            for wt in range(n + 1):
                v = f[w == wt]
                worst = max(worst, float(v.max() - v.min()))
    if worst > tol:
        raise AssertionError(
            f'the row functionals are NOT constant on Hamming-weight classes: '
            f'worst spread {worst:.3e} at n={n}, {sector}. The `n+1`-'
            f'representative reduction is licensed by S_n-invariance of the '
            f'uniform PM mixture; if this fails, either the mixture is not '
            f'uniform or the reference is not S_n-covariant, and a max over '
            f'representatives is then a max over a SUBSET.')
    return worst


def propagate(layer, rows, depths):
    """ `{T: (R, 2^n) block of K^T rows}` for `T` in `depths`, one pass.

    ROW CONVENTION, and it is the whole of `PATTERN.md` section 0.6 item 1:
    `block @ layer` propagates rows, which are probability vectors.
    `layer @ block.T` would propagate columns, which are not, and the two agree
    on the diagonal -- so a transposed version of this function passes every
    ratio check in the file and produces a meaningless TVD.

    Powers of ONE layer rather than a re-applied gate mixture, which is legal
    here because PM's layers are i.i.d. across depth (`README.md`); it is false
    for permuted brickwork and this function must not be reused there.
    """
    layer = np.asarray(layer, float)
    depths = sorted(set(int(t) for t in depths))
    R, N = len(rows), layer.shape[0]
    block = np.zeros((R, N))
    block[np.arange(R), np.asarray(rows)] = 1.0
    out = {}
    if depths and depths[0] == 0:
        out[0] = block.copy()
    for t in range(1, (depths[-1] if depths else 0) + 1):
        block = block @ layer
        if t in depths:
            out[t] = block.copy()
    return out


def gap_notions(gaps, sector_collapse_licensed=None):
    """ The three spectral-gap keys, from gap VALUES rather than from kernels.

    SF2, as one function so there is one copy.  `notions_at_depth` takes
    `period_kernels` and recomputes `subdominant_modulus` inside it, which is
    fine once and is 13 dense eigensolves where 1 is needed when it sits in a
    depth loop -- 90% of the run at `n = 10`, measured.  The gap is a property
    of ONE PERIOD and does not depend on `T`, so it is hoisted and the value
    passed; this function is what "passed" means, and it keeps the A1 licence
    check (`_sectors_for`) on the strong gap where the shared route has it.
    """
    out = {'spectral_gap_weak': gaps['same'], 'gap_by_sector': dict(gaps)}
    if sector_collapse_licensed is not False:
        _sectors_for(gaps, True, 'spectral gap', sector_collapse_licensed)
        out['spectral_gap_strong'] = max(gaps.values())
    return out


def notions_from_rows(blocks, H, rows, n, q, gaps=None,
                      sector_collapse_licensed=None):
    """ `shared.notions.notions_at_depth`, evaluated on row blocks.

    Same keys, same values, same rules -- gated key-by-key against the
    full-matrix route at `n = 8, 10` by `all_notions.stage_rows_gate`.  Two
    deliberate differences, both of which the gate accounts for:

      * `ties_*` are counts over all `2^n` labels, reconstructed from the class
        multiplicities (`best_row_with_multiplicity`);
      * `gaps` is a VALUE, not a pair of one-period kernels.  The spectral gap
        is a property of one period and not of depth `T`, so recomputing it
        inside a depth loop is 13 dense eigensolves where 1 is needed -- SF2,
        measured at 90% of the run at `n = 10`.  This signature is the shape
        SF2 asks `notions_at_depth` to grow.
    """
    lic = sector_collapse_licensed
    tvd, pair, diag, vrows = {}, {}, {}, {}
    for s, B in blocks.items():
        NO.assert_no_leakage_off_support(B, H[s], reference='closed_form')
        tvd[s], pair[s], diag[s] = row_functionals(B, H[s], rows)
        vrows[s] = valid_block_rows(n, s)

    out = {}
    i0 = 0                       # the weight-0 representative is the all-zeros
    out['anticoncentration'] = NO.anticoncentration(
        blocks['same'][i0:i0 + 1], H['same'][i0:i0 + 1])
    out['additive_weak'] = NO.additive_error(tvd, vrows, strong=False)
    out['relative_weak'] = NO.relative_error(pair, strong=False)
    out['measurable_weak'] = _measurable_from_additive(out['additive_weak'])
    if lic is not False:
        out['additive_strong'] = NO.additive_error(
            tvd, vrows, strong=True, sector_collapse_licensed=lic)
        out['relative_strong'] = NO.relative_error(
            pair, strong=True, sector_collapse_licensed=lic)
        out['measurable_strong'] = _measurable_from_additive(
            out['additive_strong'])
    else:
        out['strong_notions_withheld'] = (
            'A1 (transposition invariance) is declared false for this ensemble '
            'and depth, so the sixteen orientation words do not collapse onto '
            'these two sectors and no max over them is a supremum. Withheld '
            'rather than returned wrong.')

    if gaps is not None:
        out.update(gap_notions(gaps, lic))

    all_block_rows = np.arange(len(rows))
    for s in blocks:
        v, arg, ties = best_row_with_multiplicity(tvd[s], vrows[s], rows, n)
        out[f'tvd_{s}'] = v
        out[f'arg_additive_{s}'] = arg
        out[f'ties_additive_{s}'] = ties
        # `pi(argmax)/pi_max` for the TVD's max, which is a max over QUERY
        # ROWS: the winner's own label is the one to place, in its own
        # reference row.  On the reduced route the reference row lives at the
        # BLOCK INDEX and the label is the column, so this is
        # `H[i, arg]/max(H[i])` where `H[i]` is representative `i`'s row --
        # the same number the full route writes as `H[b, b]/max(H[b])`.
        vr = np.asarray(vrows[s], int)
        ia = int(vr[int(np.argmax(np.asarray(tvd[s], float)[vr]))])
        out[f'pi_at_arg_additive_{s}'] = float(
            NO.reference_mass_ratio(np.asarray(H[s], float), [ia], [arg])[0])
        v, arg, ties = best_row_with_multiplicity(pair[s], all_block_rows,
                                                  rows, n)
        out[f'relative_{s}'] = v
        out[f'arg_relative_{s}'] = arg
        out[f'ties_relative_{s}'] = ties
        # THE ATTAINMENT OF THE PAIR MAX, three keys, matching
        # `shared.notions.notions_at_depth` key for key.  The pair max is a max
        # over PAIRS, so the label attaining it is the COLUMN, not the query
        # row, and it carries its own tie count -- ties among columns inside
        # the winning row are invisible to `ties_relative_*`, which counts
        # rows.  `pi_at_arg_relative_*` is the coordinate that says whether the
        # number is trustworthy (`PATTERN.md` 0.6 item 6): deep in the tail of
        # the reference, the amplitude is ill-conditioned, and a constant equal
        # to a tolerance is a bug.
        #
        # `reference='closed_form'` is DECLARED here for the same reason as in
        # `row_functionals` above: `haar_block` is a closed form with exact
        # zeros.  A second pass over the ratio array, which the shared route
        # avoids by fusing; here the block is `(n+1) x 2^n` rather than
        # `2^n x 2^n`, so the pass is `2^n`-cheap and not worth fusing for.
        _, col_s, at_s, ties_s = NO.pair_functional(
            np.asarray(blocks[s], float), np.asarray(H[s], float),
            'closed_form')
        i = int(np.argmax(np.asarray(pair[s], float)))
        out[f'arg_relative_col_{s}'] = int(col_s[i])
        out[f'ties_relative_col_{s}'] = int(ties_s[i])
        out[f'pi_at_arg_relative_{s}'] = float(at_s[i])
    if set(blocks) == set(K_.SECTORS) and lic is not False:
        out['strong_sector_additive'] = _winning_sector(out['tvd_mixed'],
                                                        out['tvd_same'])
        out['strong_sector_relative'] = _winning_sector(out['relative_mixed'],
                                                        out['relative_same'])
    out['floor'] = NO.row_functional_floor(n)
    return out
