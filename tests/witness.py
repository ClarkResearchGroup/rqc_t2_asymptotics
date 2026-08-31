#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The counterexample ensemble: a deliberately NON-family circuit whose job is to
fail identities that hold for our families.

    E_T  =  V_T G V_{T-1} G ... G V_0

on n=2 qubits, with each `V_i` a product of independent single-site Haar
unitaries and `G` one fixed entangling gate.  Locally invariant on both sides by
construction, non-trivial at finite `T`, and **not** any cell of the grid in
`families/README.md`.

WHY IT EXISTS.  Several claims this repo relies on are true of our families and
false in general, and a suite made only of our families cannot tell the two
apart.  The sharpest is the **diagonal collapse**: in the same-sign sector the
relative error sits on the diagonal `a = b` (Theorem 1 of the Belkin paper), and
in the mixed sector it need not -- this ensemble beats the diagonal by ~5x at
odd `T`.  Without it, `shared/notions.py`'s decision to maximise the pair ratio
over all pairs rather than over the diagonal is a claim we can only cite.  With
it, it is a claim we can fail.

**At `n=2` the same-sign half of that sentence is FORCED, and for two depths of
the audit it was tested nowhere (F53).**  The same-sign sector's Haar-supported
blocks are `2x2` there, so once the stationary mode is removed the deviation
`u = K/K_Haar - 1` has **rank one** in each block, and a rank-one symmetric
`u = +-ff^T` obeys `|u(b,a)| <= max_c |u(c,c)|` whatever the sign of its
eigenvalue.  Measured here: both `n=2` same-sign blocks have exactly one
non-zero singular value, and the pair/diagonal ratio is `1.0000` for every gate,
depth and sign.  `n=2` is degenerate rather than merely small -- every 2-state
chain is reversible, so detailed balance is forced there too, and two of the
three hypotheses in play cannot be probed.

**The control is at `n=3`, and it is why this file is no longer pinned to two
qubits.**  With a symmetric (COE) gate `G = U U^T` every layer is self-adjoint,
so `lem:palindrome` (1) gives A6 and (2) gives A1'' *at even `T` only*; the
middle letter of an odd word is indefinite and unprotected.  The blocks are
`4x4`, `u` has rank three, and the collapse is falsifiable in both directions.
Measured (`COE_SEED = 101`): pair/diagonal `1.1347` at `T=5` and `1.0550` at
`T=7`, against `1.000000000000` at every even `T`.  That makes it simultaneously
the missing negative control for the same-sign collapse **and** the first
non-vacuous confirmation of `lem:palindrome` (2) -- even-`T` collapse checked at
a rank where it could have failed and did not.

CONVENTIONS.md section 6 tier 3 asks for exactly this ("the deliberately
non-family counterexample ensemble that shows which identities are general and
which are not"), and it is the one thing the correctness audit named as absent.

WHY IT LIVES IN `tests/` AND NOT IN `families/` OR THE REGISTRY.  It is not an
architecture.  `families/README.md` closes the taxonomy at seven cells and says
adding one is a deliberate decision rather than a side effect of finding an
ensemble somewhere; putting a counterexample in the registry would make every
"sweep over all families" quietly include a thing that is not a family and is
*designed* to violate the identities the sweep assumes.  It is test material,
so it lives in the test tree.  An audit script outside `tests/` can still import
it by putting `tests/` on `sys.path`.

WHY IT IS ALSO AN INDEPENDENT ROUTE TO THE MOMENT CHANNEL.  Nothing here uses
`shared/kernels.py`.  The twirls are rebuilt from invariant theory -- the image
of the 2-fold twirl is `span{I, S}` in the same-sign sector and
`span{I, |Om><Om|}` in the mixed one, and the map is fixed by its two invariants
-- so there is no Weingarten calculus anywhere in this file.  That makes it a
genuinely separate route, which is what lets it check
`shared.kernels.haar_kernel` rather than merely agree with it.  Keep it that
way: an import of `shared.kernels` here would silently turn the cross-check into
a tautology.

PROVENANCE.  Adapted from `pm_ensemble/strong_designs_code/verify_identities.py`
of `graph_t2_simplified` (read-only).  Adapted, not copied: the ensemble and the
invariant-theory twirls are the reusable part and are what came across; the
upstream file's `report()`-callback plumbing and its `main()` printer are
replaced by ordinary assertions in `test_witness.py`; the entangled-input
search runs at 20 samples rather than 60, after measuring what it costs; and
`shared/notions.py` supplies the row functionals, so the counterexample tests
the code we ship instead of a private copy of the same formula.  Upstream, this
file sits INSIDE the PCG package it exists to be a counterexample to.
"""

import itertools
from functools import lru_cache

import numpy as np

#: The DEFAULT size, not a limit.  Two qubits is where the mixed-sector
#: counterexample already appears, and every published number in this repo that
#: cites the witness was computed here, so `N` stays 2 and nothing moves.
#:
#: The old comment justified the pin by the cost of the `(q^n)^2`-square
#: superoperators -- 256x256 at n=2, 4096x4096 at n=3.  **That was true of the
#: superoperator route and false of the label kernel**, which never needs the
#: superoperator: it needs the channel applied to the `2^n` label projectors,
#: which at n=3 is 8 applications of a 64x64 map.  A full n=3 sweep over
#: `T=1..8` including the Haar reference costs 0.4 s.  The pin cost the repo its
#: only chance at a same-sign negative control (F54); the size-`n` route below
#: is the fix.  What genuinely does not survive n=3 is `half_trace_dist`, and
#: that is scoped in its own docstring.
Q, N = 2, 2
D = Q**N                  # system dimension
D2 = D*D                  # two-copy dimension

#: The seed for the fixed entangling gate.  Fixed so the counterexample is the
#: same object on every run: a randomly-reseeded counterexample that stops
#: failing tells you nothing about whether the identity was restored or the
#: witness merely wandered.
SEED = 7

#: The seed for the fixed SYMMETRIC gate of the n=3 control, fixed for the same
#: reason as `SEED`.  Its measured behaviour at n=3, same-sign sector, is the
#: whole point of the control and is pinned in `test_witness.py`:
#: pair/diagonal `1.134665` at T=5 and `1.054965` at T=7, `1.000000000000` at
#: T=2,4,6,8.
COE_SEED = 101

LABELS = list(itertools.product([0, 1], repeat=N))


def labels(n=N):
    """ Label tuples in integer-label order, site 0 most significant. """
    return list(itertools.product([0, 1], repeat=n))


# ----------------------------------------------------- twirls from invariants
def swap(dim):
    S = np.zeros((dim*dim, dim*dim))
    for a in range(dim):
        for b in range(dim):
            S[a*dim + b, b*dim + a] = 1.0
    return S


def omega(dim):
    """ |Om><Om| for the maximally entangled |Om> on C^dim (x) C^dim. """
    v = np.eye(dim).reshape(-1)/np.sqrt(dim)
    return np.outer(v, v)


def super_from_map(f, dim):
    """ Matrix of a linear map on B(C^dim), row-major vec. """
    M = np.zeros((dim*dim, dim*dim), dtype=complex)
    for k in range(dim*dim):
        E = np.zeros(dim*dim, dtype=complex)
        E[k] = 1
        M[:, k] = f(E.reshape(dim, dim)).reshape(-1)
    return M


def twirl(dim, sector):
    """ `X -> E_U[(U (x) U^s) X (U (x) U^s)^dag]`, `s` identity or conjugation.

    Built from invariant theory, NOT from Weingarten calculus: the image is
    two-dimensional and the map is fixed by the two invariants `(Tr X, Tr SX)`
    in the same-sign sector and `(Tr X, <Om|X|Om>)` in the mixed one.  This is
    what makes the whole file an independent route.
    """
    I = np.eye(dim*dim)
    if sector == 'same':
        B = swap(dim)
        A = np.array([[dim*dim, dim], [dim, dim*dim]], float)
    elif sector == 'mixed':
        B = omega(dim)
        A = np.array([[dim*dim, 1.0], [1.0, 1.0]], float)
    else:
        raise ValueError(sector)

    def f(X):
        al, be = np.linalg.solve(A, np.array([np.trace(X), np.trace(B @ X)]))
        return al*I + be*B
    return f


@lru_cache(maxsize=None)
def site_twirl_super(sector):
    """ The one-site twirl as a `q^4 x q^4` superoperator.  Cached: it is the
    same tiny object at every site, every depth and every `n`. """
    return super_from_map(twirl(Q, sector), Q*Q)


def apply_local_twirl(X, sector, n=N):
    """ Independent single-site Haar on every site, on the two-copy space.

    `X` is `(q^2n, q^2n)`; as a `4n`-axis tensor its axes are
    `(copy-1 row site i) = i`, `(copy-2 row site i) = n+i`,
    `(copy-1 col site i) = 2n+i`, `(copy-2 col site i) = 3n+i`, which is the
    ordering `projector` builds and the ordering the n=2 form used.  Site `i`'s
    twirl is the `q^4 x q^4` superoperator applied along `(i, n+i, 2n+i, 3n+i)`.

    Written for general `n` rather than the old hardcoded 8-axis n=2 reshape.
    Checked against that form, not merely substituted for it:
    `test_the_projector_route_reproduces_the_superoperator_route` compares the
    resulting kernels at n=2 and they agree to 7e-16.
    """
    Msite = site_twirl_super(sector)
    T = X.reshape(*(Q,)*(4*n))
    for i in range(n):
        ax = (i, n + i, 2*n + i, 3*n + i)
        rest = tuple(a for a in range(4*n) if a not in ax)
        perm = ax + rest
        T = T.transpose(perm)
        shape = T.shape
        T = (Msite @ T.reshape(Q**4, -1)).reshape(shape)
        T = T.transpose(np.argsort(perm))
    return T.reshape(Q**(2*n), Q**(2*n))


# ------------------------------------------------------------- the ensemble
def haar_unitary(dim, rng):
    z = (rng.normal(size=(dim, dim)) + 1j*rng.normal(size=(dim, dim)))/np.sqrt(2)
    q_, r_ = np.linalg.qr(z)
    return q_*(np.diag(r_)/abs(np.diag(r_)))


@lru_cache(maxsize=None)
def entangling_gate(seed=SEED, n=N):
    return haar_unitary(Q**n, np.random.default_rng(seed))


@lru_cache(maxsize=None)
def symmetric_gate(seed=COE_SEED, n=N):
    """ A fixed gate from the circular ORTHOGONAL ensemble: `G = U U^T`.

    `G = G^T` makes the whole layer self-adjoint on the two-copy space, hence
    the label kernel `pi`-self-adjoint (measured `1.1e-16` at n=3 against
    `1.3e-1` for `entangling_gate`).  That is the hypothesis of
    `lem:palindrome`, and it is what splits this ensemble's behaviour by the
    PARITY of `T` instead of destroying the collapse at every depth: (1) gives
    A6 at all `T`, (2) gives A1'' at even `T` only.

    Not one of the seven families and not claimed to be one -- it is
    counterexample material, and by the argument in this module's docstring it
    belongs in `tests/`, not the registry.
    """
    U = haar_unitary(Q**n, np.random.default_rng(seed))
    return U @ U.T


_SUPER_CACHE = {}


def channel_supers(sector, G):
    """ `(Lt, Gm)`: the per-site local twirl and the fixed entangling gate as
    superoperators on the two-copy space.

    Both are depth-independent and building them is the bulk of the cost, so
    they are cached per sector.  The cache is keyed on the gate's bytes, so a
    different gate cannot silently reuse another's superoperator.
    """
    key = (sector, G.tobytes())
    if key not in _SUPER_CACHE:
        W = np.kron(G, G) if sector == 'same' else np.kron(G, G.conj())
        _SUPER_CACHE[key] = (
            super_from_map(lambda X: apply_local_twirl(X, sector), D2),
            super_from_map(lambda X: W @ X @ W.conj().T, D2))
    return _SUPER_CACHE[key]


def moment_super(T, sector, G=None):
    """ `(E_T, L)`: the depth-`T` moment superoperator and the local twirl.

    The ensemble opens and closes with a local twirl, which is what makes it
    locally invariant on BOTH sides -- the property that puts it in the same
    class as our families for the identities that are general, while leaving it
    free to violate the ones that are not.
    """
    Lt, Gm = channel_supers(sector, entangling_gate() if G is None else G)
    M = Lt
    for _ in range(T):
        M = Lt @ Gm @ M
    return M, Lt


def haar_super(sector):
    """ The exact 2-design: the global twirl on the two-copy space. """
    return super_from_map(twirl(D, sector), D2)


# ------------------------------------------------------ labels / projectors
def site_projectors(sector):
    """ The two minimal projectors of the per-site commutant.

    Ordering matches `shared/kernels.py`: same-sign label 0 is `(I+S)/2`, mixed
    label 1 is the rank-one `|Om><Om|`.  Site 0 is the most significant bit, so
    the tuple `b` maps to the integer label `b[0]*2 + b[1]` and `LABELS` is in
    integer-label order.  Getting this ordering wrong would make every
    comparison against `shared/` a comparison of two different quantities that
    happen to have the same shape.
    """
    I = np.eye(Q*Q)
    if sector == 'same':
        S = swap(Q)
        return [(I + S)/2, (I - S)/2]
    P = omega(Q)
    return [I - P, P]


@lru_cache(maxsize=None)
def projector(b, sector):
    """ `Pi_b` on the two-copy space, for a label tuple `b` of any length.

    Axis order matches `apply_local_twirl`: the per-site four-axis blocks
    `(copy-1 row, copy-2 row, copy-1 col, copy-2 col)` are interleaved so that
    all copy-1 rows come first, then copy-2 rows, then the columns.  At n=2 this
    is the `abcdpqst` einsum it replaces, tuple for tuple.
    """
    n = len(b)
    p = site_projectors(sector)
    out = np.array(1.0)
    for bi in b:
        out = np.multiply.outer(out, p[bi].reshape(Q, Q, Q, Q))
    perm = ([4*i for i in range(n)] + [4*i + 1 for i in range(n)]
            + [4*i + 2 for i in range(n)] + [4*i + 3 for i in range(n)])
    return out.transpose(perm).reshape(Q**(2*n), Q**(2*n))


def label_kernel_from_map(f, sector, n=N):
    """ `K(b, a) = Tr[Pi_a f(Pi_b)] / Tr Pi_b`, ROW convention.

    Same object and same convention as `shared/kernels.py` -- row `b` is a
    probability vector -- reached from the two-copy channel instead of from an
    edge-averaged transfer.  That is the point: it can express an ensemble that
    is not built out of per-edge operators at all.

    `f` is the channel as a MAP on `(q^2n, q^2n)` matrices, not as a
    superoperator.  That is the whole cost argument of F54: the kernel needs
    `2^n` images, so it needs `2^n` applications of a `q^2n`-square map, never
    the `q^4n`-square matrix of the map.
    """
    L = labels(n)
    K = np.zeros((len(L), len(L)))
    for ib, b in enumerate(L):
        Pb = projector(b, sector)
        out = f(Pb)
        trb = np.trace(Pb).real
        for ia, a in enumerate(L):
            K[ib, ia] = np.trace(projector(a, sector) @ out).real/trb
    return K


def label_kernel(M, sector):
    """ The kernel of a two-copy SUPEROPERATOR `M`, at the default size.

    Kept because the n=2 identity tests below are stated on superoperators
    (`Delta`, the Choi map, the diamond norm).  For the kernel alone, prefer
    `moment_kernel` / `haar_label_kernel`, which never build `M`.
    """
    return label_kernel_from_map(
        lambda X: (M @ X.reshape(-1)).reshape(D2, D2), sector, N)


# -------------------------------------------- the size-`n` route (no superop)
def moment_kernel(T, sector, n=N, G=None):
    """ The depth-`T` label kernel at `n` sites, via the projector route.

    The channel is applied to each `Pi_b` in turn --
    `Pi_b -> L(Pi_b) -> L(W . W^dag) -> ...` for `T` gate layers, opening and
    closing with a local twirl exactly as `moment_super` does.  `G` defaults to
    the fixed entangling gate at this `n`; pass `symmetric_gate(n=n)` for the
    COE control.
    """
    if G is None:
        G = entangling_gate(SEED, n)
    Wg = np.kron(G, G) if sector == 'same' else np.kron(G, G.conj())

    def f(X):
        Y = apply_local_twirl(X, sector, n)
        for _ in range(T):
            Y = apply_local_twirl(Wg @ Y @ Wg.conj().T, sector, n)
        return Y
    return label_kernel_from_map(f, sector, n)


def haar_label_kernel(sector, n=N):
    """ The exact-2-design reference at `n` sites, same route, no superoperator.

    Still built from invariant theory and still touching no part of `shared/`,
    so it remains an independent check of `shared.kernels.haar_kernel` -- which
    `test_witness.py` now runs at n=3 as well.
    """
    f = twirl(Q**n, sector)
    return label_kernel_from_map(f, sector, n)


def choi(M, dim):
    J = np.zeros((dim*dim, dim*dim), dtype=complex)
    for i in range(dim):
        for j in range(dim):
            E = np.zeros((dim, dim), dtype=complex)
            E[i, j] = 1
            J[i*dim:(i + 1)*dim, j*dim:(j + 1)*dim] = (
                M @ E.reshape(-1)).reshape(dim, dim)
    return J


def half_trace_dist(Delta, rho, R):
    """ `(1/2)||(Delta (x) id_R)(rho)||_1` for `rho` on `C^D2 (x) C^R`.

    The diamond-norm half of the additive-error identity.  With `R = D2` this
    is a 256x256 Hermitian eigendecomposition per input at n=2 -- cheap here,
    and 4096x4096 at n=3, which is why THIS function and the identity tests
    built on it stay at the default size.  It is not a reason to pin the label
    kernel, which never forms an object this large (F54); `moment_kernel` runs
    at n=3 for 0.4 s and the same-sign control depends on its doing so.
    """
    X = rho.reshape(D2, R, D2, R).transpose(0, 2, 1, 3).reshape(D2*D2, R*R)
    Y = (Delta @ X).reshape(D2, D2, R, R).transpose(0, 2, 1, 3).reshape(D2*R,
                                                                       D2*R)
    return 0.5*np.abs(np.linalg.eigvalsh((Y + Y.conj().T)/2)).sum()


def generalized_spectrum(ME, MH, tol=1e-10):
    """ The generalized spectrum of `J(E)` with respect to `J(Haar)`.

    Identity (3): this set equals the set of kernel ratios `K/K_Haar` over the
    pairs where the reference has support.  It is what licenses the relative
    error being a max over PAIRS.
    """
    JE, JH = choi(ME, D2), choi(MH, D2)
    w, V = np.linalg.eigh((JH + JH.conj().T)/2)
    keep = w > tol*w.max()
    Vk = V[:, keep]/np.sqrt(w[keep])
    Mr = Vk.conj().T @ JE @ Vk
    return np.linalg.eigvalsh((Mr + Mr.conj().T)/2)


def kernels_at_depth(T, sector):
    """ `(K_E, K_Haar, Delta_super, L)` for the witness at depth `T`. """
    ME, Lt = moment_super(T, sector)
    MH = haar_super(sector)
    return label_kernel(ME, sector), label_kernel(MH, sector), ME - MH, Lt
