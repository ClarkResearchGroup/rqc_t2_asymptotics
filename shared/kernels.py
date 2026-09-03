#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The label kernel and its sector structure -- the one object every notion reads.

    K^(p,q)(b, a)  =  Tr[Pi_a Phi^(p,q)(Pi_b)] / Tr Pi_b

a row-stochastic 2^n x 2^n Markov kernel on the minimal projectors of the local
commutant, indexed by LABELS (bit strings a in {0,1}^n).  Labels are bit strings
because at t = 2 the per-site commutant is 2-dimensional, spanned by identity
and swap (Schur-Weyl).  See `theory/convergence_notions.tex` Section 1.

Two sectors at k = 2:

    same-sign (2,0):  Pi_0 = (I+S)/2, Pi_1 = (I-S)/2 per site.
    mixed     (1,1):  Pi_1 = |Om><Om| (rank one), Pi_0 = I - Pi_1.

(0,2) is NOT a third sector -- but only for a conjugation-invariant gate set,
which is a property of the gate set rather than of the architecture.  It is
therefore CHECKED (`assert_conjugation_invariance`), never assumed.

WHY THIS BASIS.  Everything here is in the Hadamard / domain-wall (irrep-label)
basis, where the averaged gate is entrywise NON-NEGATIVE.  That is not a
cosmetic choice: a label's state starts as a delta, stays non-negative forever,
and the error reads off a single component.  In the permutation basis the same
number comes out of an alternating sum whose terms are exponentially larger
than the result, which loses all precision somewhere above n ~ 35.  Do not
"simplify" back to the permutation basis.

STRUCTURAL ASYMMETRY BETWEEN THE SECTORS -- the recurring source of error here:

                | same-sign                     | mixed
    ------------+-------------------------------+------------------------------
    conserved   | parity of |b| -> two blocks   | nothing, but the all-ones
                |                               | label is ABSORBING (identity
                |                               | Pauli)
    stationary  | TWO measures, one per parity  | ONE measure, plus the
                | block                         | absorbing row
    reversible  | yes                           | yes (heat-bath)

Reaching for "the" stationary measure is wrong in the same-sign sector.

PROVENANCE.  Adapted from `tools/sector_kernels.py` of `graph_t2_simplified`
(read-only), merged with the gate coefficients from its
`multiplicative_errors_t2.py`.  Adapted, not copied: the two modules are joined
because they are one concern; the upstream constraint of reproducing cached
curves bit-for-bit is deliberately NOT inherited (see `SOURCE_INVENTORY.md`
Section 6.1 -- the cache must never dictate code shape); and
`assert_reversible` is new here, per `CONVENTIONS.md` Section 6.
"""

import os
from functools import lru_cache
from itertools import permutations

import numpy as np


#: Dispatch flag for `apply_layer`'s fused-`numba` fast path
#: (`shared.kernels_numba.apply_layer_numba`, see that module and
#: `families/graphs/random_regular/optimizations.md`'s F-rr-speed-3).
#: Default: on if `shared.kernels_numba` imports (numba installed), off
#: otherwise -- overridable either way with `RQC_USE_NUMBA=0`/`1`.  The fast
#: path only ever fires for the edge-averaged, uniformly-mixed shape it
#: implements (`apply_layer`'s own guard, not this flag, restricts it further
#: -- see there); anything else falls straight through to `_spread`,
#: unchanged, regardless of this flag.
try:
    from . import kernels_numba as _KN
    USE_NUMBA = True
except ImportError:
    _KN = None
    USE_NUMBA = False
_env_use_numba = os.environ.get('RQC_USE_NUMBA')
if _env_use_numba is not None:
    USE_NUMBA = _env_use_numba not in ('0', 'false', 'False', '')
    if USE_NUMBA and _KN is None:
        # env var says on, but the import failed -- surface it now, at
        # import time, rather than silently ignoring RQC_USE_NUMBA=1.
        from . import kernels_numba as _KN  # re-raise the real ImportError

#: Number of numba threads to use on the fast path's `parallel=True` kernels.
#: Off (single-thread, `parallel=False`) by default; set `RQC_NUMBA_THREADS`
#: (an integer > 1) to opt in.  Does not change numerics -- see
#: `kernels_numba`'s determinism note -- only wall time.
RQC_NUMBA_THREADS = int(os.environ.get('RQC_NUMBA_THREADS', '1') or '1')


#: The k=2 sectors that are actually computed.  (0,2) is absent because it is a
#: relabelling of (2,0) for any conjugation-invariant gate ensemble -- asserted,
#: not assumed, by `assert_conjugation_invariance`.
SECTORS = ('same', 'mixed')

#: Entries of a derived 4x4 kernel below this in absolute value are snapped to
#: zero.  The moment-tensor route lands the structural zeros on +-1e-17, and a
#: sparse operator assembled from those carries tiny NEGATIVE entries -- which
#: is exactly the entrywise non-negativity the whole numerically-safe story
#: rests on.  Snapping is load-bearing, not tidying.
KERNEL_TOL = 1e-12

#: `moment_tensor(q*q)` has (q^2)^8 entries: 64 KB at q=2, 344 MB at q=3,
#: 34 GB at q=4.  Above this the derivation is out of reach and only the closed
#: forms of `edge_kernel` are available.  The structural asserts are
#: moment-tensor identities and are capped with it.
MOMENT_MAX_Q = 3


# ------------------------------------------------------------ gate constants
def gate_coefficient(q):
    """ c = q/(q^2+1): the weight the mixed pair sends to each equal pair. """
    return q/(q*q + 1.0)


def gate_weights(q):
    """ (p, r): the same-sign two-site gate in the Hadamard basis.

    p = (1+2c)/2, r = (1-2c)/2.  At q = 2 this is (0.9, 0.1).
    """
    c = gate_coefficient(q)
    return (1 + 2*c)/2, (1 - 2*c)/2


# ----------------------------------------------------------------- Weingarten
def weingarten_s2(d):
    """ Wg(sigma, d) for sigma in S_2, keyed by (sigma(0), sigma(1)).

        Wg(e) = 1/(d^2-1),   Wg((12)) = -1/(d(d^2-1)).
    """
    return {(0, 1): 1.0/(d*d - 1.0),
            (1, 0): -1.0/(d*(d*d - 1.0))}


def moment_tensor(d):
    """ M[i1,j1,i2,j2,k1,l1,k2,l2] = E[U_{i1j1} U_{i2j2} cU_{k1l1} cU_{k2l2}]
    for U Haar on U(d), cU = conj(U).  Shape (d,)*8.
    """
    wg = weingarten_s2(d)
    I = np.eye(d)
    M = np.zeros((d,)*8)
    for sigma in permutations(range(2)):
        if sigma == (0, 1):
            up = np.einsum('ac,bd->abcd', I, I)      # i1~k1, i2~k2
        else:
            up = np.einsum('ad,bc->abcd', I, I)      # i1~k2, i2~k1
        for tau in permutations(range(2)):
            if tau == (0, 1):
                dn = np.einsum('ac,bd->abcd', I, I)  # j1~l1, j2~l2
            else:
                dn = np.einsum('ad,bc->abcd', I, I)
            tinv = tuple(np.argsort(tau))
            comp = (sigma[tinv[0]], sigma[tinv[1]])
            M += wg[comp]*np.einsum('acik,bdjl->abcdijkl', up, dn)
    return M


def sector_superoperator(d, sector):
    """ The Haar-average channel of one d-dimensional gate, as a tensor on
    operators of C^d (x) C^d (two copies, copy-major).

    Read as Phi[i1,i2,k1,k2, j1,j2,l1,l2].

        'same'  :  X -> E[(U (x) U)  X (U (x) U)^dag]     (2,0)
        'mixed' :  X -> E[(U (x) cU) X (U (x) cU)^dag]    (1,1)
        'conj'  :  X -> E[(cU (x) cU) X (cU (x) cU)^dag]  (0,2)

    All three come from the SAME moment tensor by a permutation of its legs.
    That is the only difference between the sectors at this level, and it is
    why the mixed sector is the partial transpose of the same-sign one.
    """
    M = moment_tensor(d)
    if sector == 'same':
        return np.einsum('ajbkcldm->abcdjklm', M)
    if sector == 'mixed':
        # copy 2 carries conj(U): U slots are (i1,j1) and (k2,l2); cU slots are
        # (i2,j2) and (k1,l1).  M's slot order is U, U, cU, cU.
        return np.einsum('ajdmbkcl->abcdjklm', M)
    if sector == 'conj':
        return np.einsum('cldmajbk->abcdjklm', M)
    raise ValueError(sector)


# ------------------------------------------------------- per-site projectors
def site_projectors(q, sector):
    """ (Pi_0, Pi_1) on one site's two-copy space C^q (x) C^q, copy-major. """
    if sector == 'mixed':
        omega = np.eye(q).reshape(-1)/np.sqrt(q)
        P1 = np.outer(omega, omega)
        return np.eye(q*q) - P1, P1
    if sector in ('same', 'conj'):
        # (I+S)/2 and (I-S)/2 are real, so (0,2) has the same minimal
        # projectors as (2,0); only the channel differs.
        S = np.zeros((q*q, q*q))
        for a in range(q):
            for b in range(q):
                S[a*q + b, b*q + a] = 1.0
        return (np.eye(q*q) + S)/2, (np.eye(q*q) - S)/2
    raise ValueError(sector)


def two_site_projector(q, sector, b1, b2):
    """ Pi_{b1} (x) Pi_{b2} on two sites, as a (d,d,d,d) tensor, d = q^2. """
    d = q*q
    P = site_projectors(q, sector)
    A = P[b1].reshape(q, q, q, q)
    B = P[b2].reshape(q, q, q, q)
    T = np.einsum('acps,bdqt->abcdpqst', A, B)
    return T.reshape(d, d, d, d)


# ------------------------------------------------------------ the edge kernel
@lru_cache(maxsize=None)
def edge_kernel_from_moments(q, sector):
    """ k_e[b, a] for one Haar gate on two sites, DERIVED from the moment
    tensor.  4x4, row-stochastic, row/column index 2*b_i + b_j.

    This is the DERIVATION, not the production path -- it is capped at
    `MOMENT_MAX_Q`.  `edge_kernel` is the closed form it implies, valid at any
    q.  The two being pinned equal wherever both run is a genuine cross-check
    rather than a restatement, because they come from independent routes.
    """
    if q > MOMENT_MAX_Q:
        raise NotImplementedError(
            f'the moment tensor is (q^2)^8 entries and is capped at '
            f'q={MOMENT_MAX_Q}; use `edge_kernel(q, sector)`, the closed form')
    d = q*q
    Phi = sector_superoperator(d, sector)
    K = np.zeros((4, 4))
    for b in range(4):
        Pib = two_site_projector(q, sector, b >> 1, b & 1)
        out = np.einsum('abcdjklm,jklm->abcd', Phi, Pib)
        trb = np.einsum('abab->', Pib)
        for a in range(4):
            Pia = two_site_projector(q, sector, a >> 1, a & 1)
            K[b, a] = np.einsum('abcd,cdab->', Pia, out)/trb
    K[np.abs(K) < KERNEL_TOL] = 0.0
    K.flags.writeable = False
    return K


@lru_cache(maxsize=None)
def edge_kernel(q, sector):
    """ The 4x4 ROW-stochastic kernel k_e[b, a] for one Haar gate on two sites
    of local dimension q.  Row/column index 2*b_i + b_j; rows sum to 1.

        same:   rows 00 and 11 are (p, 0, 0, r); rows 01 and 10 are
                (0, 1/2, 1/2, 0), with (p, r) = `gate_weights(q)`.
                q=2: [[.9 0 0 .1], [0 .5 .5 0], [0 .5 .5 0], [.9 0 0 .1]].
                NOTE rows 00 and 11 are IDENTICAL -- a site-covering layer
                sends a label and its complement to the same distribution.
        mixed:  rows 00, 01, 10 are all (w0, w1, w1, 0) with w1 = 1/(q^2+1),
                w0 = (q^2-1)/(q^2+1); row 11 is delta_11, the ABSORBING
                identity Pauli.  q=2: the (3/5, 1/5, 1/5) support rule.

    'conj' is deliberately NOT accepted: the whole content of
    `conjugation_residual` is that (0,2) and (2,0) give the same kernel, and a
    closed form returning the same array for both would make the check vacuous.
    """
    if sector == 'same':
        p, r = gate_weights(q)
        K = np.array([[p, 0.0, 0.0, r],
                      [0.0, 0.5, 0.5, 0.0],
                      [0.0, 0.5, 0.5, 0.0],
                      [p, 0.0, 0.0, r]])
    elif sector == 'mixed':
        w1 = 1.0/(q*q + 1.0)
        w0 = (q*q - 1.0)/(q*q + 1.0)
        K = np.array([[w0, w1, w1, 0.0],
                      [w0, w1, w1, 0.0],
                      [w0, w1, w1, 0.0],
                      [0.0, 0.0, 0.0, 1.0]])
    else:
        raise ValueError(
            f'{sector!r}: SECTORS is {SECTORS}; the conjugate sector (0,2) has '
            f'no closed form here on purpose -- see the docstring')
    K.flags.writeable = False
    return K


@lru_cache(maxsize=None)
def edge_transfer(q, sector):
    """ `edge_kernel(q, sector).T`: the COLUMN-stochastic form.

    CONVENTION TRAP, and the easiest thing here to get wrong.  Which of the two
    you want is purely whether labels are ROWS or COLUMNS.  Row-carrying code
    (every notion functional -- a row is a probability vector whose TVD against
    a Haar row is meaningful) uses `edge_kernel`.  Column-carrying code uses
    this.  The two are transposes and agree on the DIAGONAL only, since
    diag(M^t) = diag((M^T)^t) -- which is why diagonal-ratio notions never
    noticed the difference and row functionals do.
    """
    T = np.ascontiguousarray(edge_kernel(q, sector).T)
    T.flags.writeable = False
    return T


# --------------------------------------------------------- the assert-oracles
#
# These are properties of the GATE ENSEMBLE, not identities of linear algebra,
# so they are checked rather than assumed.  Per `CONVENTIONS.md` Section 6 they
# are part of the physics, not the tests: they are what licenses the sector loop
# being a genuine supremum, so production code calls them.
#
# The first three are moment-tensor identities and inherit its q cap.  Above it
# they RAISE rather than quietly pass: a structural check that no-ops when it
# gets expensive is worse than no check, since every caller then believes it ran.


def _assert_moment_route(q, what):
    if q > MOMENT_MAX_Q:
        raise NotImplementedError(
            f'{what} is a moment-tensor identity and is capped at '
            f'q={MOMENT_MAX_Q} ((q^2)^8 entries); the closed-form kernels of '
            f'`edge_kernel` are valid at q={q} but nothing here re-derives '
            f'this check there')


@lru_cache(maxsize=None)
def conjugation_residual(q):
    """ max |k_e^{(0,2)} - k_e^{(2,0)}| for one Haar gate on two sites. """
    return float(np.abs(edge_kernel_from_moments(q, 'conj')
                        - edge_kernel_from_moments(q, 'same')).max())


def assert_conjugation_invariance(q, tol=1e-12):
    """ Assert (0,2) == (2,0) -- the identification every sector sweep uses.

    Raises rather than warns: a gate set for which this fails needs a THIRD
    sector, and silently dropping it would UNDERSTATE the strong error.
    Assumption A4 of `theory/convergence_reductions.tex`.
    """
    _assert_moment_route(q, 'assert_conjugation_invariance')
    r = conjugation_residual(q)
    if r >= tol:
        raise AssertionError(
            f'the (0,2) sector is not the (2,0) one at q={q} (residual '
            f'{r:.3e}): this gate ensemble is not conjugation-invariant, so '
            f'(0,2) must be computed too')
    return r


def assert_sectors_complete(q):
    """ Assert `SECTORS` really is every k=2 sector.

    Call wherever a max is taken OVER sectors -- that is where a missing (0,2)
    would silently drop out of the answer.
    """
    return assert_conjugation_invariance(q)


@lru_cache(maxsize=None)
def local_twirl_residual(q, sector):
    """ (max|Phi - L.Phi|, max|Phi - Phi.L|) for the one-gate channel Phi and
    the per-site local twirl L(X) = sum_b Tr[Pi_b X]/Tr[Pi_b] * Pi_b.

    Phi = L o Phi o L says the channel neither sees nor produces anything
    outside the commutant span -- precisely the statement that the label
    process is Markov.
    """
    d = q*q
    Phi = np.asarray(sector_superoperator(d, sector)).reshape(d**4, d**4)
    L = np.zeros((d**4, d**4))
    for b in range(4):
        Pib = two_site_projector(q, sector, b >> 1, b & 1)
        v = Pib.reshape(-1)
        L += np.outer(v, v)/np.einsum('abab->', Pib)
    return (float(np.abs(Phi - L @ Phi).max()),
            float(np.abs(Phi - Phi @ L).max()))


def assert_inter_layer_local_invariance(q, sector, tol=1e-12):
    """ Assert that composing layers is legitimate: K^T = (K)^T.

    A depth-T kernel is the T-th power of the one-layer kernel ONLY when the
    ensemble is locally invariant BETWEEN layers, so the label at the seam is
    all the next layer can depend on.  Independent Haar gates supply it; a
    FIXED GATE SET does not, and there the T-layer kernel is not a power at all.
    Assumption A5 of `theory/convergence_reductions.tex`.
    """
    _assert_moment_route(q, 'assert_inter_layer_local_invariance')
    left, right = local_twirl_residual(q, sector)
    if max(left, right) >= tol:
        raise AssertionError(
            f'one-gate channel is not locally invariant on both sides at '
            f'q={q}, sector={sector} (residuals {left:.3e}, {right:.3e}): the '
            f'label process is not Markov, so K^T != (K)^T and no depth is '
            f'valid')
    return left, right


def reversibility_residual(q, sector, parity=0):
    """ max |pi(b) k(b,a) - pi(a) k(a,b)| for the one-EDGE kernel lifted to the
    2-site label space, against the sector's stationary measure.

    Detailed balance on the edge kernel is what makes every layer, and hence
    every depth, reversible -- which is in turn what licenses the symmetrised
    eigensolve routes and the spectral arguments that assume a real spectrum.
    """
    k = edge_kernel(q, sector)
    pi = stationary(2, q, sector, parity)
    F = pi[:, None]*k
    return float(np.abs(F - F.T).max())


def assert_reversible(q, sector, parity=0, tol=1e-12):
    """ Assert detailed balance for the edge kernel against `stationary`.

    NOT in the upstream repo -- added here per `CONVENTIONS.md` Section 6,
    because reversibility is relied on in several places (the symmetrised
    eigensolve; the claim that the spectrum is real; the rank-collapse argument
    in `families/perfect_matching/`) and was nowhere checked.  An assumption
    relied on but unchecked is exactly what this module's assert-oracles exist
    to prevent.

    The mixed sector's absorbing row makes its stationary measure zero on the
    all-ones label; detailed balance still holds on the support, which is what
    is checked.
    """
    r = reversibility_residual(q, sector, parity)
    if r >= tol:
        raise AssertionError(
            f'edge kernel is not reversible w.r.t. its stationary measure at '
            f'q={q}, sector={sector}, parity={parity} (residual {r:.3e}): the '
            f'symmetrised eigensolve routes and every real-spectrum argument '
            f'are invalid for this ensemble')
    return r


def layer_psd_lam_min(L, pi, sym_tol=1e-10):
    """ `lam_min` of the `pi`-symmetrised layer kernel `S = D L D^-1`,
    `D = diag(sqrt(pi))`.

    `L` is one LAYER's label kernel (row convention) and `pi` the weights it is
    reversible against -- `Tr Pi_b`, or any measure proportional to it on the
    block being examined.  `S` is then symmetric, and `S` PSD is the hypothesis
    of the diagonal-collapse theorem (F46): an i.i.d. word of a PSD self-adjoint
    layer has `Phi^T` PSD at every `T`, its Gram structure gives
    `|u(b,a)| <= sqrt(u(b,b) u(a,a))`, and the global pair max lands on the
    diagonal.

    Raises if `S` is not symmetric to `sym_tol`, because then `eigvalsh` is
    answering a question about `(S + S^T)/2` that nobody asked: without detailed
    balance the whole route is unavailable and a `lam_min` from it means nothing.
    """
    pi = np.asarray(pi, dtype=float)
    if pi.min() <= 0:
        raise ValueError('layer_psd_lam_min needs a strictly positive measure; '
                         'restrict to the support first (the mixed sector\'s '
                         'absorbing label has pi = 0)')
    d = np.sqrt(pi)
    S = (d[:, None]*np.asarray(L, dtype=float))/d[None, :]
    asym = float(np.abs(S - S.T).max())
    if asym >= sym_tol:
        raise AssertionError(
            f'the pi-symmetrised layer is not symmetric (asymmetry {asym:.3e}): '
            f'this kernel is not reversible against the measure given, so its '
            f'eigenvalues are not real and the PSD route does not apply')
    return float(np.linalg.eigvalsh((S + S.T)/2).min())


def assert_layer_psd(L, pi, tol=1e-12, what='layer kernel'):
    """ Assert that the `pi`-symmetrised layer kernel is PSD.  **ONE-SIDED.**

    Read this before acting on a failure.  Passing licenses the diagonal
    collapse by the route of F46.  **Failing does NOT mean the collapse is
    false** -- it means *this route* does not license it, and there are others:
    `T` even with a self-adjoint layer, A1'' (a mirror-square word), or the
    plain fact that a low-rank deviation can obey the collapse with no PSD
    anywhere in sight.

    That is not a hypothetical hedge, it is measured, and the witness that
    measures it is in this repo.  `tests/witness.py`'s SAME-SIGN layer has
    `lam_min = -7.8555e-2` -- it trips this assertion -- and its pair/diagonal
    ratio is nevertheless `1.0000` at every `T=1..6` and every gate tried,
    because at n=2 the Haar-supported blocks are 2x2 and a rank-one deviation
    obeys the collapse whatever the sign of its eigenvalue (F53).  The same
    number `-7.8555e-2` is `lam_min` of the witness's MIXED layer, where the
    collapse genuinely fails by ~5x at odd `T`.  One value of this function,
    two opposite truths: it cannot discriminate, and it was recorded as
    two-directional evidence once already.

    **The same-sign pass at `n = 2` is vacuous, and the same-sign collapse does
    fail once the blocks are big enough to hold a violation.**  At `n = 2` the
    Haar-supported same-sign classes are two-state, so `u` has rank one and the
    ratio is `1` for every ensemble and every depth -- no gate could have shown
    otherwise.  At `n = 3` the classes are 4x4, `u` has rank 3, and a symmetric
    (COE) gate gives same-sign pair/diagonal `1.1347` at `T = 5` and `1.0550`
    at `T = 7` against exactly `1.0` at every even `T` (8 of 30 gates fail;
    `tests/witness.py`).  So do not read "same-sign" as the licence -- the
    licence is the hypothesis, and it is stated in
    `shared.notions.row_functionals`.

    So: do not relax this assertion when it fires on an ensemble whose collapse
    you have checked holds.  It is doing its job.  Record the ensemble as
    "collapse holds, not by the PSD route" and reach for a different licence.
    `tests/test_witness.py::test_assert_layer_psd_is_one_sided` pins both halves.
    """
    lam = layer_psd_lam_min(L, pi)
    if lam <= -tol:
        raise AssertionError(
            f'{what}: the pi-symmetrised layer is not PSD (lam_min '
            f'{lam:.4e} < -{tol:.1e}).  The diagonal collapse is NOT LICENSED '
            f'by the PSD route for this ensemble -- which is not the same as '
            f'the collapse being false (this check is one-sided; see the '
            f'docstring, and tests/witness.py where it fires on a sector whose '
            f'collapse holds).')
    return lam


# ------------------------------------------------------ stationary/Haar rows
def _hamming(n):
    """ Hamming weight of every label, as float.

    `np.bitwise_count` (numpy >= 2.0) rather than a popcount loop: at n = 20
    that is 2 ms against 240 ms, and this runs several times per curve.
    """
    return np.bitwise_count(np.arange(1 << n, dtype=np.int64)).astype(float)


#: `2^n` doubles is 8 MB at n=20 and 34 GB at n=32.  Below this size the
#: allocation is not worth a line of output; above it, it is checked against
#: `shared.budget.memory_ceiling()` and REFUSED by name rather than left to the
#: OOM killer.  Audit F31.
_QUIET_ALLOC_BYTES = 64 << 20            # 64 MB, i.e. n <= 23 at 8 bytes


def _refuse_if_too_large(what, n, itemsize=8):
    """ Refuse a `2^n`-entry allocation that will not fit, by name.

    Silent below `_QUIET_ALLOC_BYTES`, so the common small-`n` path costs one
    comparison and prints nothing.  Imported lazily because `shared/budget.py`
    is a leaf and this keeps the dependency one-way and out of import time.
    """
    nbytes = (1 << n)*itemsize
    if nbytes < _QUIET_ALLOC_BYTES:
        return None
    from . import budget as _b
    return _b.predict_bytes(f'{what}(n={n}): 2^n doubles', nbytes, ns=n)


def stationary(n, q, sector, parity=0):
    """ The stationary measure of the n-site layer kernel, length 2^n.

    mixed:  pi(a) = (q^2-1)^{|A|}/(q^{2n}-1), A = {i : a_i = 0} -- the uniform
            measure on non-identity Pauli strings pushed to labels.  ZERO on the
            all-ones label, which is a SECOND stationary measure (the absorbing
            identity Pauli), not part of this one.  `parity` is ignored.
    same:   supported on the parity class `parity` of |a|, proportional to
            Tr Pi_a.  BOTH parity blocks are invariant, so there are TWO of
            these and no single stationary measure; `parity` says which.

    In both sectors `haar_row` is one of these -- the statement that the exact
    2-design is the chain's equilibrium.

    **IT ALLOCATES `2^n` DOUBLES AND SAYS SO BEFORE IT DOES** (audit F31).  It
    was found by an auditor's process being KILLED at `n = 32` on a 34 GB
    request, which is the failure mode `shared/budget.py` exists to prevent:
    one huge allocation is one bytecode, so a wall-clock cap fires after it and,
    on a machine already swapping, after everything.  A killed process reports
    no reason at all, and the `n` at which it happens then gets written down as
    a reach.  `assert_fits` turns it into a named refusal instead.
    """
    _refuse_if_too_large('stationary', n)
    N = 1 << n
    w = _hamming(n)
    if sector == 'mixed':
        row = (q*q - 1.0)**(n - w)
        row[N - 1] = 0.0
        return row/row.sum()
    if sector == 'same':
        if parity not in (0, 1):
            raise ValueError('the same-sign sector has one block per parity')
        D = float(q)**n
        tr = D*((q + 1)/2.0)**(n - w)*((q - 1)/2.0)**w
        row = np.where((np.bitwise_count(np.arange(N, dtype=np.int64)) & 1)
                       == parity, tr, 0.0)
        return row/(D*(D + 1)/2 if parity == 0 else D*(D - 1)/2)
    raise ValueError(sector)


def haar_row(n, q, sector, b):
    """ K_Haar(b, .) as a length-2^n vector: the row of the EXACT 2-design.

    mixed: `stationary(...)` for every b EXCEPT the all-ones label, which is
           the identity Pauli.  The global twirl fixes it, so its row is
           delta_b; returning the stationary measure there is wrong by exactly
           1.0.  Every functional maxes over `valid_rows`, which excludes it, so
           no production number ever saw the difference -- handled anyway so the
           function is right on its own terms.
    same:  `stationary(..., parity of |b|)`.  TWO references, not one: the
           parity blocks never mix, so a row's Haar limit depends on which
           block it started in.
    """
    N = 1 << n
    if sector == 'mixed':
        if b == N - 1:
            row = np.zeros(N)
            row[N - 1] = 1.0
            return row
        return stationary(n, q, 'mixed')
    if sector == 'same':
        return stationary(n, q, 'same', int(bin(b).count('1')) & 1)
    raise ValueError(sector)


def haar_kernel(n, q, sector):
    """ Every `haar_row`, stacked: the 2^n x 2^n Haar reference kernel. """
    N = 1 << n
    return np.stack([haar_row(n, q, sector, b) for b in range(N)])


def valid_rows(n, sector):
    """ The starting labels b an outer max over QUERY rows ranges over.

    The mixed sector's all-ones label is the identity Pauli, and every unitary
    channel fixes it: K^T(b,.) = K_Haar(b,.) = delta_b whatever the ensemble.
    It carries no information and contributes exactly zero, so it is dropped.

    NB the pair-ratio functional (relative error) ranges over EVERY row, not
    this subset: that row contributes a genuine generalized eigenvalue 1, and
    dropping it makes the multiset disagree with the Choi spectrum.  It
    contributes |1-1| = 0, so no error functional changes either way.
    """
    N = 1 << n
    return np.arange(N - 1) if sector == 'mixed' else np.arange(N)


# ------------------------------------------------------------- the appliers
#
# TWO appliers, because there are THREE layer rules and they are not the same
# operator.  `families/README.md`'s grid has `edge_averaged`,
# `alternating_disjoint` and `uniform_random_matching` as a whole axis, and the
# axis is doing real work: `graphs/complete` and `perfect_matching` share a
# connectivity and differ EXACTLY here.
#
# The distinction is worth stating in one place because getting it wrong is
# silent.  A mixture over the edges of a matching is row-stochastic,
# non-negative, and converges to the same Haar rows as the product over that
# matching's gates -- so every assert-oracle in this module passes on the wrong
# operator.  Measured at n=4, q=2 (correctness audit F3): `||dK||_max = 0.81`
# same-sign and `0.40` mixed, with the additive error wrong by a factor rising
# from 2.6 at T=2 to 64 at T=12.  A DIFFERENT DECAY RATE, not a different
# constant, and nothing in the output announces it.
def _spread(S, edges, q, sector, out, scale=1.0, scratch=None):
    """ Apply the per-edge transfer SIMULTANEOUSLY on a set of disjoint edges,
    accumulating `scale *` the result into `out`.  Internal; callers use
    `apply_layer`.

    ALLOCATION, WHICH IS THE BINDING RESOURCE ON THIS ROUTE AND NOT A DETAIL.
    Every array here is `8 * 4^n` bytes for a full row set -- 2.00 GiB at
    `n = 14` -- so the count of live temporaries multiplies the family's memory
    wall directly.  Measured before this was written (speed audit, 2026-08-30),
    `apply_layer`'s transient peak was **3.25x |S| for single-edge gate sets**
    (`graphs/*`) and **5.00x |S| for `n/2`-edge gate sets** (`brickwork/*`,
    `perfect_matching`), flat in `n` at `n = 8, 10, 11, 12` in both cases, so
    structural rather than a fringe effect.  On `graphs/path` at `n = 13` that
    was 4.07 GiB of peak RSS against a 0.5 GiB object.

    Two changes remove it, both value-neutral:

      1. **The LAST edge writes straight into `out`, with `scale` folded in.**
         `out` is an accumulator over gate sets, so it starts at zero and each
         gate set adds -- which is exactly the operation the last edge performs.
         A single-edge gate set therefore needs no temporary at all, which is
         the `graphs/*` case.
      2. **Intermediate edges ping-pong two reusable buffers** supplied by the
         caller, instead of `np.zeros_like` per edge.  At most two are ever
         live, whatever `len(edges)`.

    `scratch` is a list the caller owns; buffers are created lazily, so a
    single-edge family never allocates one.  `S` is never written.
    """
    K = edge_transfer(q, sector)
    # nonzeros only: 8 of 16 terms same-sign, 9 mixed
    terms = [(dst, src, K[dst, src]) for dst in range(4) for src in range(4)
             if K[dst, src] != 0.0]
    edges = list(edges)
    if not edges:
        # no gate at all: the identity on this factor.  Kept explicit because
        # the loop below would otherwise write `scale*S` through the `last`
        # branch and read and write the same buffer.
        out += scale*S if scale != 1.0 else S
        return out
    if scratch is None:
        scratch = []
    cur = S
    for k, (i, j) in enumerate(edges):
        last = (k == len(edges) - 1)
        if last:
            # accumulate into `out` directly: no zeroing, no temporary, and the
            # mixture weight folded into the coefficient.
            o = np.moveaxis(out, (i, j), (0, 1))
            a = np.moveaxis(cur, (i, j), (0, 1))
            for dst, src, w in terms:
                o[dst >> 1, dst & 1] += (scale*w)*a[src >> 1, src & 1]
            return out
        while len(scratch) < 2:
            scratch.append(np.empty_like(S))
        nxt = scratch[k & 1]
        if nxt is cur:                      # never read and write one buffer
            nxt = scratch[(k + 1) & 1]
        nxt.fill(0.0)
        a = np.moveaxis(cur, (i, j), (0, 1))
        o = np.moveaxis(nxt, (i, j), (0, 1))
        for dst, src, w in terms:
            o[dst >> 1, dst & 1] += w*a[src >> 1, src & 1]
        cur = nxt
    return out


def apply_layer(S, gatesets, q, sector, probs=None, out=None):
    """ One layer, in the direction that CARRIES ROWS. The general applier.

    `gatesets` is a MIXTURE of gate sets, each gate set a list of pairwise
    disjoint edges applied SIMULTANEOUSLY:

        edge_averaged            [[e] for e in edges]       -- graphs/*
        alternating_disjoint     [matching]                 -- brickwork/*
                                 (one deterministic set; alternate across depth)
        uniform_random_matching  [m for m in matchings(n)]  -- perfect_matching

    The outer list is averaged (uniformly, or by `probs`); the inner list is a
    product.  Both are needed and neither reduces to the other: `[[e1, e2]]` is
    one layer applying both gates, `[[e1], [e2]]` is one layer applying one of
    them at random.  Those are different operators with different decay rates.

    S has shape (2,)*n + (L,): one column per label, sites leading, site 0 the
    leading axis.  A column that starts as the delta at b is K^t(b, .) after t
    applications -- the row R_b -- and is a probability vector at every step.

    This is the ROW direction on purpose.  Its transpose carries columns
    K^t(., b), which are NOT probability vectors, so their TVD against a Haar
    row is meaningless.  The two agree on the diagonal, which is why the
    distinction never mattered for diagonal-ratio notions and matters for every
    row functional.  See `edge_transfer`.
    """
    gatesets = [list(g) for g in gatesets]
    if not gatesets:
        raise ValueError('a layer needs at least one gate set')
    for g in gatesets:
        seen = set()
        for i, j in g:
            if i == j or i in seen or j in seen:
                raise ValueError(
                    f'gate set {g} is not a set of disjoint edges. A gate set '
                    f'is applied SIMULTANEOUSLY, so its edges must be '
                    f'disjoint; a mixture goes in the outer list.')
            seen.update((i, j))
    if probs is None:
        probs = np.full(len(gatesets), 1.0/len(gatesets))
    probs = np.asarray(probs, float)
    if abs(probs.sum() - 1.0) > 1e-12 or (probs < 0).any():
        raise ValueError('gate-set probabilities must be non-negative and '
                         'sum to 1')

    if out is None:
        out = np.zeros_like(S)
    else:
        if out is S:
            raise ValueError(
                'out is S: this applier reads every entry of S for every gate '
                'set, so writing the result over it would return a kernel '
                'that is neither the old one nor the new one and would not '
                'raise. Pass a different buffer.')
        out[...] = 0

    # Fast path: `shared.kernels_numba.apply_layer_numba`, ONLY when every
    # gate set is a single edge (the `edge_averaged` shape -- `graphs/*`)
    # and the mixture is uniform (`probs` was not overridden by the caller,
    # i.e. still the `np.full(len(gatesets), 1/len(gatesets))` default set
    # above).  A multi-edge gate set (`brickwork/*`, `perfect_matching`) or
    # an explicit non-uniform `probs` falls straight through to `_spread`,
    # unchanged -- see `families/graphs/random_regular/optimizations.md`,
    # F-rr-speed-3, and `kernels_numba`'s own scope note.
    if USE_NUMBA and _uniform_single_edge_layer(gatesets, probs):
        try:
            _KN.apply_layer_numba(S, gatesets, q, sector, out=out,
                                   parallel=(RQC_NUMBA_THREADS > 1))
            return out
        except ValueError:
            # e.g. `out` not C-contiguous: fall through to `_spread`, which
            # has no such requirement.  `out` was already zeroed above, so
            # falling through re-runs from a clean accumulator either way.
            pass

    # ONE scratch pair for the whole layer, created lazily inside `_spread`,
    # and the mixture weight folded into the last edge's coefficient rather
    # than applied to a full-sized accumulator afterwards.  See `_spread`:
    # this is what takes the transient peak from 3.25x/5.00x |S| to 0x/2x.
    scratch = []
    for p, g in zip(probs, gatesets):
        _spread(S, g, q, sector, out, scale=p, scratch=scratch)
    return out


def _uniform_single_edge_layer(gatesets, probs):
    """ True iff `gatesets`/`probs`, as normalized by `apply_layer`, are the
    `edge_averaged` shape `shared.kernels_numba.apply_layer_numba` implements:
    every gate set a single edge, mixed uniformly. """
    if not all(len(g) == 1 for g in gatesets):
        return False
    uniform = 1.0 / len(gatesets)
    return bool(np.allclose(probs, uniform, atol=0.0, rtol=1e-15))


def apply_row_transfer(S, edges, q, sector, out=None):
    """ The EDGE-AVERAGED layer rule: one uniformly random edge per layer.

    `graphs/*` only.  Thin wrapper on `apply_layer` with the mixture spelled
    out, kept because the edge-averaged rule is common enough to deserve a
    name -- but see the guard: an argument that is a matching on more than two
    sites is refused rather than mixed over.

    A perfect-matching layer is a PRODUCT over the matching's disjoint gates,
    not a mixture over its edges, and `[(0,1), (2,3)]` is a plausible argument
    for either reading.  Since the wrong reading is numerically silent (see the
    section comment above), the ambiguous case raises and the caller says which
    it means by calling `apply_layer` directly.
    """
    edges = [tuple(e) for e in edges]
    sites = [s for e in edges for s in e]
    if len(edges) > 1 and len(set(sites)) == len(sites):
        raise ValueError(
            f'{edges} is a MATCHING (pairwise disjoint, covering '
            f'{len(set(sites))} sites), and this function would average over '
            f'its edges rather than apply them together. If you want the '
            f'matching layer call apply_layer(S, [edges], ...); if you really '
            f'want the mixture call apply_layer(S, [[e] for e in edges], ...). '
            f'Measured cost of the confusion at n=4: additive error wrong by '
            f'2.6x at T=2, rising to 64x at T=12.')
    return apply_layer(S, [[e] for e in edges], q, sector, out=out)
