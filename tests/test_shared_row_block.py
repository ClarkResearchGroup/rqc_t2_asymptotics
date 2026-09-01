"""
Tier-1 tests for the `rows=` argument of `shared.notions.row_functionals`
(speed-audit SF4), i.e. for the ONE functional that a query-row block breaks.

WHAT WAS WRONG, AND WHY NO EXISTING TEST SAW IT.  `row_functionals` read the
diagonal as `K[i, i]` with `i` a POSITION in the array it was handed.  On the
full `2^n x 2^n` kernel position and label coincide and that is right.  On an
`(n+1) x 2^n` representative-row block -- the reduction that puts the `n = 14`
sweep inside memory -- row `i` carries label `rows[i]`, the wanted entry is
`K[i, rows[i]]`, and `K[i, i]` is a different entry of the same row.  It has
the right shape, the right dtype and a plausible magnitude, so it returned a
wrong number in silence: `-1.0` at `T = 1` (where the row has not yet reached
column `i` at all, so the ratio is `0/pi - 1`), and a 2.6e4 gate failure
downstream before it was diagnosed.  `tvd` and `pair` are row-wise reductions
over the whole label axis and are correct on a block either way, which is why
everything around the defect kept agreeing with itself.

**A fix without a guard would be half a fix**, because the old call signature
still accepts a block and every caller that predates the argument still omits
it.  So the non-square-without-`rows` case is REFUSED rather than made to guess
a convention, and `test_undeclared_block_is_refused` is the test that fails on
the old behaviour: against the old function it returns three arrays and raises
nothing.

The kernel here is a depth-`T` complete-graph edge layer at `n = 4`, `q = 2`,
built the way `test_notions.py` builds one -- chosen because it is the cheapest
nontrivial kernel available without a family module, and because none of this
is a claim about a family.  The `n+1` representative rows are used as a shape,
not as a licence: the `S_n` reduction is licensed for `perfect_matching` and
`graphs/complete` and nowhere else, and nothing below reads a max over them.
"""

from itertools import combinations

import numpy as np
import pytest

from shared import kernels as K_
from shared import notions as NO

N_SITES = 4
Q = 2


def _dense_kernel(n, q, sector, depth):
    """ The dense `2^n x 2^n` depth-`depth` label kernel, ROW convention.

    One delta per label pushed through `kernels.apply_row_transfer`, the same
    construction `test_notions.dense_kernel` uses; duplicated rather than
    imported because a test importing another test file's helper couples two
    files that are meant to fail independently.
    """
    edges = list(combinations(range(n), 2))
    N = 1 << n
    S = np.zeros((2,)*n + (N,))
    for b in range(N):
        S[tuple((b >> (n - 1 - i)) & 1 for i in range(n)) + (b,)] = 1.0
    for _ in range(depth):
        S = K_.apply_row_transfer(S, edges, q, sector)
    out = np.zeros((N, N))
    for a in range(N):
        out[:, a] = S[tuple((a >> (n - 1 - i)) & 1 for i in range(n))]
    return out


def _reps(n):
    """ One label per Hamming weight: the block shape the reduction produces.
    """
    return np.array([(1 << w) - 1 for w in range(n + 1)], dtype=np.int64)


@pytest.fixture(scope='module')
def square():
    """ `(K, H)` for the full square kernel, mixed sector, depth 3. """
    K = _dense_kernel(N_SITES, Q, 'mixed', depth=3)
    H = K_.haar_kernel(N_SITES, Q, 'mixed')
    return K, H


# ------------------------------------------------- the guard on the old shape
def test_undeclared_block_is_refused(square):
    """ **THE TEST THAT FAILS ON THE OLD BEHAVIOUR.**

    A non-square block with no `rows` is exactly the call that used to return a
    wrong diagonal and no error.  The value must now refuse -- on indexing, on
    `np.asarray`, on a ufunc, on a comparison -- and the message must name the
    argument that fixes it, since a refusal that does not say `rows` sends the
    caller to reshape the kernel instead.

    The refusal rides on the VALUE and not on the call because `tvd` and
    `pair`, in the same tuple, are correct on a block; the next test pins that
    half, and the two together are the contract.
    """
    K, H = square
    reps = _reps(N_SITES)
    _, _, diag = NO.row_functionals(K[reps], H[reps], reference='closed_form')
    for use in (lambda d: d[0],
                lambda d: np.asarray(d),
                lambda d: d.max(),
                lambda d: d > 0.5,
                lambda d: float(d),
                lambda d: len(d),
                lambda d: bool(d),
                lambda d: np.maximum(d, 0.0)):
        with pytest.raises(ValueError) as e:
            use(diag)
        assert 'rows' in str(e.value)


def test_the_functionals_that_are_correct_on_a_block_still_come_back(square):
    """ `tvd` and `pair` are row-wise reductions over the full label axis and
    do not depend on the labelling at all, so an undeclared block must still
    get them -- refusing the whole call would refuse a correct computation
    because of a value the caller never asked for.
    """
    K, H = square
    reps = _reps(N_SITES)
    tvd, pair, _ = NO.row_functionals(K[reps], H[reps],
                                      reference='closed_form')
    ftvd, fpair, _ = NO.row_functionals(K, H, reference='closed_form')
    assert np.allclose(tvd, ftvd[reps], rtol=0, atol=1e-14)
    assert np.allclose(pair, fpair[reps], rtol=0, atol=1e-14)


def test_the_refusal_is_about_the_block_and_not_about_squareness(square):
    """ The same block WITH `rows` goes through.  Otherwise the guard would be
    refusing the reduction rather than refusing the ambiguity in it.
    """
    K, H = square
    reps = _reps(N_SITES)
    tvd, pair, diag = NO.row_functionals(K[reps], H[reps],
                                         reference='closed_form', rows=reps)
    assert tvd.shape == pair.shape == diag.shape == (N_SITES + 1,)


def test_mismatched_reference_is_refused(square):
    """ Row `i` of `H` must be the reference OF ROW `i` OF `K`.  Handing the
    full square reference alongside a block is the reference mix-up that
    accompanies the index slip, and it is the other way a block reduction goes
    wrong without raising.
    """
    K, H = square
    reps = _reps(N_SITES)
    with pytest.raises(ValueError):
        NO.row_functionals(K[reps], H, reference='closed_form', rows=reps)


def test_rows_must_be_one_label_per_row(square):
    K, H = square
    reps = _reps(N_SITES)
    with pytest.raises(ValueError):
        NO.row_functionals(K[reps], H[reps], reference='closed_form',
                           rows=reps[:-1])


# ------------------------------------------------------- the value it repairs
def test_block_diagonal_is_the_full_kernels_diagonal(square):
    """ The block route and the full route must agree ENTRY BY ENTRY on the
    rows they share -- for all three functionals, not only the repaired one.
    """
    K, H = square
    reps = _reps(N_SITES)
    full = NO.row_functionals(K, H, reference='closed_form')
    block = NO.row_functionals(K[reps], H[reps], reference='closed_form',
                               rows=reps)
    for a, b in zip(full, block):
        assert np.allclose(np.asarray(a)[reps], b, rtol=0, atol=1e-14)


@pytest.mark.parametrize('sector', ['same', 'mixed'])
@pytest.mark.parametrize('depth', [1, 2, 5])
def test_the_old_reading_is_a_different_number(sector, depth):
    """ The defect pinned as a quantity, so that reinstating `K[i, i]` fails
    here rather than somewhere downstream with a plausible curve.

    Position-as-label is not a small perturbation of label-as-label, and on
    this kernel it fails in the worst available direction.  In the SAME-SIGN
    sector the reference is supported only on labels of the row's own parity,
    and the representatives whose label and position differ in parity land off
    that support -- so the old reading took the `H == 0` branch and returned
    **exactly `0.0`, i.e. "this row has converged"**, at every depth, where the
    true deviations at `T = 1` are `6.56`, `11.0` and `12.6`.  (In
    `perfect_matching`'s block the same slip showed as `-1.0` at `T = 1`
    instead; which floor it lands on is a property of the family, that it is a
    floor is not.)
    """
    K = _dense_kernel(N_SITES, Q, sector, depth=depth)
    H = K_.haar_kernel(N_SITES, Q, sector)
    reps = _reps(N_SITES)
    Kb, Hb = K[reps], H[reps]
    _, _, diag = NO.row_functionals(Kb, Hb, reference='closed_form',
                                  rows=reps)

    i = np.arange(len(reps))
    old = np.where(Hb[i, i] > 0, Kb[i, i]/np.where(Hb[i, i] > 0, Hb[i, i], 1.0),
                   1.0) - 1.0
    assert not np.allclose(old, diag, rtol=0, atol=1e-9)
    if sector == 'same':
        # positions 2..4 are labels 2, 3, 4, of the opposite parity to the
        # representatives 3, 7, 15 that occupy those rows.
        assert np.array_equal(old[2:], np.zeros(3))
        assert (diag[2:] > 0.3).all()
    if sector == 'same' and depth == 1:
        assert np.allclose(diag[2:], [6.5556, 11.0, 12.6], atol=1e-3)


# ----------------------------------------------------- the square path is not
def test_square_path_is_unchanged(square):
    """ `rows=None` on a square kernel is the identity labelling, and adding
    the argument must not have moved the route every existing caller is on.
    """
    K, H = square
    a = NO.row_functionals(K, H, reference='closed_form')
    b = NO.row_functionals(K, H, reference='closed_form',
                           rows=np.arange(K.shape[0]))
    for x, y in zip(a, b):
        assert np.array_equal(x, y)
