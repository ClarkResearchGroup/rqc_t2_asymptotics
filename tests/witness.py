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

#: The witness is fixed at 2 qubits.  Not a limitation being worked around: the
#: identities it tests are structural, the counterexample already appears at
#: n=2, and the objects here are `(q^n)^2`-square superoperators -- 256x256 at
#: n=2 and 4096x4096 at n=3, which the 120s cap would not survive.
Q, N = 2, 2
D = Q**N                  # system dimension
D2 = D*D                  # two-copy dimension

#: The seed for the fixed entangling gate.  Fixed so the counterexample is the
#: same object on every run: a randomly-reseeded counterexample that stops
#: failing tells you nothing about whether the identity was restored or the
#: witness merely wandered.
SEED = 7

LABELS = list(itertools.product([0, 1], repeat=N))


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


def apply_local_twirl(X, sector):
    """ Independent single-site Haar on every site, on the two-copy space. """
    Msite = super_from_map(twirl(Q, sector), Q*Q)
    T = X.reshape(*(Q,)*8)                       # s0c1 s1c1 s0c2 s1c2 | primed
    T = T.transpose(0, 2, 4, 6, 1, 3, 5, 7)      # site-0 legs, then site-1
    T = T.reshape(Q**4, Q**4)                    # vec(site-0 op) x vec(site-1)
    T = Msite @ T
    T = (Msite @ T.T).T
    T = T.reshape(*(Q,)*8).transpose(0, 4, 1, 5, 2, 6, 3, 7)
    return T.reshape(D2, D2)


# ------------------------------------------------------------- the ensemble
def haar_unitary(dim, rng):
    z = (rng.normal(size=(dim, dim)) + 1j*rng.normal(size=(dim, dim)))/np.sqrt(2)
    q_, r_ = np.linalg.qr(z)
    return q_*(np.diag(r_)/abs(np.diag(r_)))


@lru_cache(maxsize=None)
def entangling_gate(seed=SEED):
    return haar_unitary(D, np.random.default_rng(seed))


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
    p = site_projectors(sector)
    A = p[b[0]].reshape(Q, Q, Q, Q)
    B = p[b[1]].reshape(Q, Q, Q, Q)
    return np.einsum('acps,bdqt->abcdpqst', A, B).reshape(D2, D2)


def label_kernel(M, sector):
    """ `K(b, a) = Tr[Pi_a M(Pi_b)] / Tr Pi_b`, ROW convention.

    Same object and same convention as `shared/kernels.py` -- row `b` is a
    probability vector -- reached from the superoperator instead of from an
    edge-averaged transfer.  That is the point: it can express an ensemble that
    is not built out of per-edge operators at all.
    """
    K = np.zeros((len(LABELS), len(LABELS)))
    for ib, b in enumerate(LABELS):
        Pb = projector(b, sector)
        out = (M @ Pb.reshape(-1)).reshape(D2, D2)
        trb = np.trace(Pb).real
        for ia, a in enumerate(LABELS):
            K[ib, ia] = np.trace(projector(a, sector) @ out).real/trb
    return K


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
    and the reason the whole witness is pinned at two qubits: at n=3 the same
    object is 4096x4096.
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
