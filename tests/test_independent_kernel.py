#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
PATTERN.md Phase 0: the label kernel, rebuilt from scratch and compared.

`theory/convergence_reductions.tex` section 1 states the reason this file
exists, and states it as a consequence rather than as a preference:

    A bug in K is a bug in all nine numbers simultaneously and in a correlated
    way.  Cross-checking one notion against another therefore certifies almost
    nothing.  The kernel has to be gated against an INDEPENDENT construction --
    one that does not share the closed forms, the factorisation, or the Haar
    reference.

This is that construction.  It was written during the correctness audit, it is
what caught `apply_row_transfer` applying a matching as a mixture (audit F3),
and it is landed here because a gate that lives in a scratchpad is not a gate.

WHAT "INDEPENDENT" MEANS HERE, PRECISELY.  Nothing below imports from `shared/`
except inside the test functions, where the two routes are compared.  In
particular this file does not use, and must never be refactored to use:

  * `shared.kernels.edge_kernel` -- the 4x4 closed form.  Here the one-gate
    channel is obtained by projecting onto the commutant `span{I, S}` (same
    sign) or `span{I, |Om><Om|}` (mixed) using the two invariants that fix it.
  * `shared.kernels.moment_tensor` / `weingarten_s2`.  **There is no Weingarten
    calculus in this file.**  The twirl is exact and comes from invariant
    theory: the image of the 2-fold twirl is two-dimensional, so the map is
    determined by `(Tr X, Tr BX)` and a 2x2 Gram matrix.
  * `shared.kernels.haar_row` / `stationary` / `haar_kernel` -- the Haar
    reference.  Here it is the SAME twirl applied to all `n` sites at once,
    which is the definition rather than a closed form.  Getting the Haar
    reference wrong is this project's most-repeated error class (four recorded
    instances), and a closed form checked against itself cannot see it.
  * the factorisation `K^T = K^T`.  This route propagates the FULL two-copy
    operator, never a label vector, so it never assumes the label process is
    Markov.  Comparing depth 2 against `apply_layer` applied twice is therefore
    a real test of assumption A5, not a restatement of it.

The only things shared with `shared/kernels.py` are the conventions they must
agree on to be comparable at all: labels are bit strings with site 0 in the
most significant bit, `K[b, a]` is the ROW convention, same-sign label 0 is
`(I+S)/2` and mixed label 1 is the rank-one `|Om><Om|`.  Those are stated in
`theory/convergence_notions.tex` section 1, not read out of the code.

RELATION TO `tests/witness.py`.  The witness is also Weingarten-free, and the
two overlap deliberately -- but they are independent OF EACH OTHER too (neither
imports the other), and they reach different things.  The witness is a fixed
non-family ensemble at n=2 whose job is to FAIL identities; this file is our
families' layer rules at n=4-5 whose job is to reproduce `apply_layer` exactly.
Neither substitutes for the other: the witness never exercises a layer rule,
and this file never exercises a non-family ensemble.

COST.  Every operator here is `q^(4n)` numbers -- 65 kB at n=4 and 1 MB at
n=5, per label -- and the whole file is a few seconds at n=4.  The n=5 case is
row-subset only and marked `slow`; the cap is a design constraint, not a
surprise (`CONVENTIONS.md` section 4).
"""

import itertools

import numpy as np
import pytest


# =====================================================================
#  The independent construction.  No import from `shared/` in this half.
# =====================================================================
#
# An operator on the two-copy space is carried as a real array with `4n` legs
# of dimension `q`:
#
#     legs      0 .. n-1     row index, copy 1, one per site
#               n .. 2n-1    row index, copy 2
#              2n .. 3n-1    column index, copy 1
#              3n .. 4n-1    column index, copy 2
#
# All the projectors and twirls involved are real, so nothing here is complex.


def _letters(n):
    pool = ([chr(97 + k) for k in range(26)] + [chr(65 + k) for k in range(26)])
    if 4*n > len(pool):
        raise ValueError(f'n={n} needs {4*n} einsum indices; 52 available')
    return pool[:4*n]


def _gram(d, sector):
    """ The 2x2 Gram matrix of `{I, B}` on the block's two-copy space.

    `B` is the swap `S` (same-sign) or `|Om><Om|` (mixed), on a block of total
    dimension `d`.  `Tr I = d^2`, `Tr S = d`, `Tr S^2 = d^2`; `Tr Om = 1`,
    `Tr Om^2 = 1`.  Two numbers, written down from the definitions.
    """
    if sector == 'same':
        return np.array([[d*d, d], [d, d*d]], float)
    if sector == 'mixed':
        return np.array([[d*d, 1.0], [1.0, 1.0]], float)
    raise ValueError(sector)


def twirl(X, n, sites, q, sector):
    """ The EXACT Haar twirl of one gate acting on `sites`, in both copies.

    `X -> E_U[(U (x) U^s) X (U (x) U^s)^dag]` with `U` Haar on `U(q^|sites|)`
    and `s` the identity (same-sign) or complex conjugation (mixed).

    No Weingarten calculus.  The image of the twirl is the commutant, which is
    `span{I, B}` on the block tensored with everything on the rest, so the
    output is `I (x) alpha + B (x) beta` for two operators on the rest, and
    those are fixed by the two partial traces `Tr_blk X` and `Tr_blk[B X]`
    through the Gram matrix above.  That is the whole derivation.

    Works for a block of any size, which is what makes the Haar reference a
    special case rather than a separate formula: `sites = range(n)` is the
    global twirl, i.e. the exact 2-design.
    """
    sites = tuple(sorted(sites))
    m = len(sites)
    d = q**m
    block = ([s for s in sites] + [n + s for s in sites]
             + [2*n + s for s in sites] + [3*n + s for s in sites])
    perm = block + [k for k in range(4*n) if k not in block]
    inv = np.argsort(perm)

    shape = X.shape
    Xp = np.transpose(X, perm).reshape(d, d, d, d, -1)

    m1 = np.einsum('abab r->r', Xp, optimize=True)
    if sector == 'same':
        # Tr_blk[S X] with S[(a,b),(c,d)] = delta_ad delta_bc.
        m2 = np.einsum('baab r->r', Xp, optimize=True)
    else:
        # Tr_blk[Om X] with Om[(a,b),(c,d)] = delta_ab delta_cd / d.
        m2 = np.einsum('aabb r->r', Xp, optimize=True)/d

    ainv = np.linalg.inv(_gram(d, sector))
    al = ainv[0, 0]*m1 + ainv[0, 1]*m2
    be = ainv[1, 0]*m1 + ainv[1, 1]*m2

    eye = np.eye(d)
    Ib = np.einsum('ac,bd->abcd', eye, eye)
    if sector == 'same':
        Bb = np.einsum('ad,bc->abcd', eye, eye)
    else:
        Bb = np.einsum('ab,cd->abcd', eye, eye)/d

    out = (np.einsum('abcd,r->abcdr', Ib, al, optimize=True)
           + np.einsum('abcd,r->abcdr', Bb, be, optimize=True))
    out = out.reshape(tuple(shape[k] for k in perm))
    return np.transpose(out, inv)


def _site_projector(q, sector, bit):
    """ `Pi_bit` on one site's two-copy space; legs `(r1, r2, c1, c2)`. """
    eye = np.eye(q)
    I = np.einsum('ac,bd->abcd', eye, eye)
    if sector == 'same':
        S = np.einsum('ad,bc->abcd', eye, eye)
        return (I + S)/2 if bit == 0 else (I - S)/2
    if sector == 'mixed':
        Om = np.einsum('ab,cd->abcd', eye, eye)/q
        return I - Om if bit == 0 else Om
    raise ValueError(sector)


def projector(n, q, sector, b):
    """ `Pi_b = (x)_sites Pi_{b_site}`, site 0 in the MOST significant bit. """
    L = _letters(n)
    subs, ops = [], []
    for s in range(n):
        subs.append(L[s] + L[n + s] + L[2*n + s] + L[3*n + s])
        ops.append(_site_projector(q, sector, (b >> (n - 1 - s)) & 1))
    return np.einsum(','.join(subs) + '->' + ''.join(L), *ops, optimize=True)


def trace(X, n):
    L = _letters(n)
    sub = list(L)
    for k in range(2*n):
        sub[2*n + k] = sub[k]
    return float(np.einsum(''.join(sub) + '->', X, optimize=True))


def trace_product(A, B, n):
    L = _letters(n)
    return float(np.einsum(''.join(L) + ',' + ''.join(L[2*n:] + L[:2*n])
                           + '->', A, B, optimize=True))


def apply_layer(X, n, gatesets, q, sector, probs=None):
    """ One layer: a MIXTURE (outer list) of gate sets, each gate set a
    PRODUCT of simultaneous disjoint gates (inner list).

    The same two-level structure as `shared.kernels.apply_layer`, because that
    structure is the physics -- `families/README.md`'s layer-rule axis -- and
    not an implementation choice.  Reached independently: here a gate set is
    applied by composing per-gate twirls on the full operator.
    """
    if probs is None:
        probs = np.full(len(gatesets), 1.0/len(gatesets))
    out = np.zeros_like(X)
    for p, g in zip(probs, gatesets):
        Y = X
        for e in g:
            Y = twirl(Y, n, e, q, sector)
        out = out + p*Y
    return out


def kernel(n, q, sector, gatesets, depth=1, rows=None, probs=None):
    """ `K^depth(b, a) = Tr[Pi_a Phi^depth(Pi_b)] / Tr Pi_b`, ROW convention.

    `Phi` is applied to the FULL two-copy operator `depth` times.  Nothing
    assumes the result stays in the span of the label projectors, so a nonzero
    row defect would show up as a row that does not sum to 1 -- which is why
    `test_rows_are_probability_vectors` is not redundant with the comparison
    tests.
    """
    N = 1 << n
    rows = range(N) if rows is None else rows
    P = [projector(n, q, sector, a) for a in range(N)]
    K = np.zeros((N, N))
    for b in rows:
        Y = P[b]
        trb = trace(Y, n)
        for _ in range(depth):
            Y = apply_layer(Y, n, gatesets, q, sector, probs)
        for a in range(N):
            K[b, a] = trace_product(P[a], Y, n)/trb
    return K


def haar_kernel(n, q, sector, rows=None):
    """ The exact 2-design's label kernel: ONE twirl over all `n` sites.

    This is the Haar reference from its definition.  `shared.kernels` gets the
    same object from closed forms (`stationary`, plus `delta_b` at the mixed
    all-ones label); the two agreeing is the check that matters most in this
    file, because a wrong Haar reference is the failure this project has hit
    four times and every structural oracle passes on it.
    """
    return kernel(n, q, sector, [[tuple(range(n))]], rows=rows)


# ------------------------------------------------------------ layer specs
def edges_complete(n):
    return [tuple(e) for e in itertools.combinations(range(n), 2)]


def perfect_matchings(n):
    """ Every perfect matching of `n` sites, as lists of disjoint edges. """
    def rec(free):
        if not free:
            yield []
            return
        a = free[0]
        for k in range(1, len(free)):
            b, rest = free[k], free[1:k] + free[k + 1:]
            for m in rec(rest):
                yield [(a, b)] + m
    if n % 2:
        raise ValueError('perfect matchings need an even number of sites')
    return [m for m in rec(list(range(n)))]


def edge_averaged(n):
    """ `graphs/complete`: one uniformly random EDGE per layer. """
    return [[e] for e in edges_complete(n)]


def uniform_random_matching(n):
    """ `perfect_matching`: one uniformly random MATCHING per layer, all of
    its gates applied together. """
    return [list(m) for m in perfect_matchings(n)]


# =====================================================================
#  The gate.  `shared/` appears from here down and nowhere above.
# =====================================================================

from shared import kernels as K_          # noqa: E402


def _shared_kernel(n, q, sector, gatesets, depth=1):
    """ The same kernel via `shared.kernels.apply_layer`, as a 2^n x 2^n array.

    The only adapter in this file: `apply_layer` carries a batch of label
    columns rather than a matrix, so the delta start and the readout are
    spelled out here.  `K[b, a] = S[label a][b]`, per its docstring.
    """
    N = 1 << n
    S = np.zeros((2,)*n + (N,))
    for b in range(N):
        S[tuple((b >> (n - 1 - s)) & 1 for s in range(n)) + (b,)] = 1.0
    for _ in range(depth):
        S = K_.apply_layer(S, gatesets, q, sector)
    K = np.zeros((N, N))
    for a in range(N):
        K[:, a] = S[tuple((a >> (n - 1 - s)) & 1 for s in range(n))]
    return K


SECTORS = ('same', 'mixed')


# ------------------------------------------------- the construction itself
@pytest.mark.parametrize('sector', SECTORS)
@pytest.mark.parametrize('n', [2, 3, 4])
def test_rows_are_probability_vectors(n, sector):
    """ Independently of `shared/`: the construction is a Markov kernel.

    Non-trivial here rather than automatic.  This route propagates the full
    two-copy operator, so `sum_a Tr[Pi_a Y] = Tr Y` only because the `Pi_a`
    resolve the identity and the twirl is trace-preserving.  If either failed
    -- a wrong Gram matrix, a mis-permuted leg -- the rows would not sum to 1,
    and every comparison below would be comparing two wrong things.
    """
    K = kernel(n, 2, sector, edge_averaged(n))
    assert np.abs(K.sum(axis=1) - 1.0).max() < 1e-12
    assert K.min() > -1e-14


# ------------------------------------------------------ the one-gate kernel
@pytest.mark.parametrize('sector', SECTORS)
def test_edge_kernel_matches_the_closed_form(q, sector):
    """ The 4x4 closed form of `shared.kernels.edge_kernel`, from invariant
    theory instead of from Weingarten. """
    ours = kernel(2, q, sector, [[(0, 1)]])
    assert np.abs(ours - K_.edge_kernel(q, sector)).max() < 1e-12


# ------------------------------------------------------- the layer appliers
@pytest.mark.parametrize('sector', SECTORS)
@pytest.mark.parametrize('depth', [1, 2])
def test_edge_averaged_layer_matches_apply_layer(sector, depth):
    """ `graphs/complete` at n=4, against `shared.kernels.apply_layer`.

    At `depth = 2` this also tests **A5** (`convergence_reductions.tex` section
    3): `shared` composes the label kernel with itself, while this route
    applies the channel twice to the full operator and only then reads labels.
    The two agree only if the label process really is Markov.
    """
    n = 4
    ours = kernel(n, 2, sector, edge_averaged(n), depth=depth)
    theirs = _shared_kernel(n, 2, sector, edge_averaged(n), depth=depth)
    assert np.abs(ours - theirs).max() < 1e-12


@pytest.mark.parametrize('sector', SECTORS)
@pytest.mark.parametrize('depth', [1, 2])
def test_matching_layer_matches_apply_layer(sector, depth):
    """ `perfect_matching` at n=4: a PRODUCT over each matching's gates,
    averaged over matchings. """
    n = 4
    ours = kernel(n, 2, sector, uniform_random_matching(n), depth=depth)
    theirs = _shared_kernel(n, 2, sector, uniform_random_matching(n),
                            depth=depth)
    assert np.abs(ours - theirs).max() < 1e-12


def test_q3_is_not_hard_coded_to_qubits():
    """ One n=3, q=3 case. The gate constants `p = (1+2c)/2` and
    `w1 = 1/(q^2+1)` are the easiest place for a `q=2` to be baked in. """
    for sector in SECTORS:
        ours = kernel(3, 3, sector, edge_averaged(3))
        theirs = _shared_kernel(3, 3, sector, edge_averaged(3))
        assert np.abs(ours - theirs).max() < 1e-12


# ---------------------------------------------------- the Haar reference
@pytest.mark.parametrize('sector', SECTORS)
@pytest.mark.parametrize('n', [2, 3, 4])
def test_haar_kernel_matches_the_closed_form(n, sector):
    """ THE ONE THAT MATTERS MOST.  `shared.kernels.haar_kernel` against a
    global twirl built from the definition.

    Four recorded instances of a wrong Haar reference are on file, all of them
    returning plausible numbers that every structural oracle accepts.  The two
    routes here share no formula: `shared` builds `stationary` from Hamming
    weights and patches the mixed all-ones row to `delta_b`; this one twirls
    all `n` sites at once and never mentions either.
    """
    ours = haar_kernel(n, 2, sector)
    assert np.abs(ours - K_.haar_kernel(n, 2, sector)).max() < 1e-12


@pytest.mark.parametrize('sector', SECTORS)
@pytest.mark.parametrize('n', [2, 3, 4])
def test_haar_kernel_is_the_rank_two_projector(n, sector):
    """ Assumption **A7** (`convergence_reductions.tex` section 3), checked on
    the independent object rather than on ours.

    A7's own one-line statement: `rank K_Haar = 2`, `K_Haar^2 = K_Haar`, and
    `K K_Haar = K_Haar K = K_Haar`.  The point of running it here is that a
    rank-ONE stand-in -- the stationary measure used as the Haar limit, which
    is exactly what one audit pass did -- passes row-stochasticity, positivity,
    detailed balance and the chi-squared identity, and fails only this.
    """
    H = haar_kernel(n, 2, sector)
    sv = np.linalg.svd(H, compute_uv=False)
    assert np.sum(sv > 1e-10*sv.max()) == 2
    assert np.abs(H @ H - H).max() < 1e-12
    K = kernel(n, 2, sector, edge_averaged(n))
    assert np.abs(K @ H - H).max() < 1e-12
    assert np.abs(H @ K - H).max() < 1e-12


@pytest.mark.parametrize('sector', SECTORS)
def test_the_chain_actually_converges_to_that_reference(sector):
    """ `K^T -> K_Haar`.  The single standing check from the audit notes that
    catches all four recorded wrong-reference instances.

    Cheap because it is done on the 2^n x 2^n label kernel, not on the full
    operator -- but the reference it converges TO is the independent one.
    """
    n = 4
    K = kernel(n, 2, sector, edge_averaged(n))
    H = haar_kernel(n, 2, sector)
    assert np.abs(np.linalg.matrix_power(K, 256) - H).max() < 1e-12


# -------------------------------------------- the layer rule, in the refuted
#                                               direction (audit F3)
@pytest.mark.parametrize('sector,expected', [('same', 0.81), ('mixed', 0.40)])
def test_the_two_layer_rules_are_different_operators(sector, expected):
    """ PINNED IN THE REFUTED DIRECTION.  `graphs/complete` and
    `perfect_matching` share a connectivity -- the same six edges at n=4 -- and
    differ only in the layer rule.  They are not the same operator.

    This is audit F3 rebuilt from the independent side: the two kernels here
    are both constructed without `shared/`, so the test would still hold if
    `apply_layer` were deleted.  It exists because the wrong reading is
    numerically silent: the mixture is row-stochastic, non-negative, and
    converges to the SAME Haar rows, so every assert-oracle passes on it.

    A test asserting the two AGREE would have passed for the wrong reason
    before F3 was fixed; this one cannot.
    """
    n = 4
    Kavg = kernel(n, 2, sector, edge_averaged(n))
    Kpm = kernel(n, 2, sector, uniform_random_matching(n))
    assert abs(np.abs(Kavg - Kpm).max() - expected) < 0.01
    assert np.abs(Kavg.sum(axis=1) - 1).max() < 1e-12
    assert np.abs(Kpm.sum(axis=1) - 1).max() < 1e-12


@pytest.mark.parametrize('sector', SECTORS)
def test_the_wrong_reading_has_the_same_haar_limit(sector):
    """ The other half of F3, and the reason it was silent: BOTH layer rules
    converge to the same Haar reference, so `assert_decays_to_haar` -- the
    audit's own standing check -- cannot tell them apart.  Recorded here so
    nobody proposes it as the guard for this class.
    """
    n = 4
    H = haar_kernel(n, 2, sector)
    for spec in (edge_averaged(n), uniform_random_matching(n)):
        K = kernel(n, 2, sector, spec)
        assert np.abs(np.linalg.matrix_power(K, 256) - H).max() < 1e-12


# --------------------------------------------------------------- reach
@pytest.mark.slow
@pytest.mark.parametrize('sector', SECTORS)
def test_n5_rows(sector):
    """ n=5, a subset of rows: the reach of this route on the 120s cap.

    Row-subset rather than the whole kernel because each row costs a `q^(4n)`
    propagation -- 1 MB per operator at n=5 -- and four rows are enough to
    exercise the same code on a larger index set.  Marked slow, per
    `CONVENTIONS.md` section 6.
    """
    n, rows = 5, (0, 1, 5, (1 << 5) - 1)
    ours = kernel(n, 2, sector, edge_averaged(n), rows=rows)
    theirs = _shared_kernel(n, 2, sector, edge_averaged(n))
    for b in rows:
        assert np.abs(ours[b] - theirs[b]).max() < 1e-12
    H = haar_kernel(n, 2, sector, rows=rows)
    Hs = K_.haar_kernel(n, 2, sector)
    for b in rows:
        assert np.abs(H[b] - Hs[b]).max() < 1e-12
